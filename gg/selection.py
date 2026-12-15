"""Atom selection and structural regions.

One declarative selection language usable by every modifier. A selection is built from a plain
Python/YAML specification (see :func:`parse_selection`) and evaluated on a structure through a
:class:`Context` that caches the connectivity graph, layers and exposure depths of that structure.
Nothing is cached across structures, so regions (surface, subsurface, bulk, ...) are recomputed
whenever the structure reconstructs.

Connectivity is a *structural representation*: two atoms are connected when their distance is at
most ``max(max_bond, max_bond_ratio * (r_cov_i + r_cov_j))``. It says nothing about bond order or
valence.

Specification summary (a dict with several keys means *all* of them, i.e. AND)::

    "all" | "none"                      every / no atom
    "<name>"                            a named selection (``named`` argument / ``selections:`` block)
    "@X"                                the atom matched by pattern label X (inside transformations)
    {element: [Cu, Zn]}                 chemical elements
    {index: [0, 1, -1]}                 current indices
    {id: [12, 13]}                      persistent identifiers (``gg_id`` array, see ensure_ids)
    {tag: -1} | {tag: [1, 2]} | {tag: {min: 1, max: 3}}
    {constrained: true}                 atoms fixed by FixAtoms
    {position: {z: [10.0, null], x: [0, 5]}}          Cartesian ranges (null = open)
    {fractional: {c: [0.5, 1.0]}}                     fractional ranges (a, b, c)
    {layer: 1} | {layer: {value: [1, 2], within: substrate, tol: 0.7, axis: z, from: top}}
    {depth: 1} | {depth: {value: {min: 3}, within: substrate, direction: z, cone: 50}}
    {surface: substrate} {subsurface: substrate} {bulk: substrate}   depth 1 / 2 / >= 3 sugar
    {coordination: {min: 3, max: 9, element: [O], select: <spec>}}
    {neighbors: {of: <spec>, hops: 1, include_self: false}}           graph neighbourhood
    {distance: {from: <spec>, min: 0.0, max: 3.0}}                   to the nearest atom of <spec>
    {line: {through: <spec>, direction: a, width: 0.8}}              atoms on a lattice row
    {component: {within: <spec>, min_size: 1, max_size: 3, largest: false}}
    {fragment: {of: <spec>, within: <spec>}}   atoms connected to <of> through <within>
    {com: 0.5}                          historical FlexibleSites ``com`` filter
    {and: [..]} {or: [..]} {not: <spec>}
"""

import hashlib
import uuid
from typing import Iterable, Optional, Union
import numpy as np
import networkx as nx
from ase import Atoms
from ase.constraints import FixAtoms
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from gg.sites import Sites, get_com_sites
from gg.graph import connectivity_graph, coordination  # noqa: F401  (re-exported)

ID_ARRAY = "gg_id"
#: ``atoms.info`` key of the identity namespace (see :func:`ensure_ids`).
NAMESPACE_KEY = "gg_namespace"
_AXES = {"x": 0, "y": 1, "z": 2, "a": 0, "b": 1, "c": 2}


# ----------------------------------------------------------------------------- persistent ids
def ensure_ids(atoms: Atoms) -> np.ndarray:
    """Give every atom a persistent integer identifier (``atoms.arrays['gg_id']``) if missing.

    ASE carries per-atom arrays through copies, slicing, deletion and sorting, so the identifier
    follows the atom. A structure that receives identifiers for the first time also receives an
    identity namespace (``atoms.info['gg_namespace']``, see :mod:`gg.identity`); identifiers are
    only comparable inside one namespace. Atoms appended later without an identifier (value 0 or
    duplicates) get identifiers (2^24 .. 2^31, so they fit int32 file columns) hashed from the namespace, element and position, so atoms
    inserted independently into sibling structures (different proposals, walkers or runs) do not
    collide, while identical inputs give identical identifiers (reproducibility).
    """
    if ID_ARRAY not in atoms.arrays:
        atoms.new_array(ID_ARRAY, np.arange(1, len(atoms) + 1, dtype=np.int64))
        atoms.info.setdefault(NAMESPACE_KEY, uuid.uuid4().hex[:16])
        return atoms.arrays[ID_ARRAY]
    if atoms.arrays[ID_ARRAY].dtype != np.int64:  # file formats may narrow the integer type
        atoms.arrays[ID_ARRAY] = atoms.arrays[ID_ARRAY].astype(np.int64)
    ids = atoms.arrays[ID_ARRAY]
    atoms.info.setdefault(NAMESPACE_KEY, uuid.uuid4().hex[:16])
    seen = set()
    for i, v in enumerate(ids):
        if v <= 0 or v in seen:
            key = f"{atoms.info[NAMESPACE_KEY]}|{int(atoms.numbers[i])}|{np.round(atoms.positions[i], 3).tolist()}|{i}"
            new = int(hashlib.sha256(key.encode()).hexdigest()[:13], 16) % ((1 << 31) - (1 << 24)) + (1 << 24)
            while new in seen:
                new += 1
            ids[i] = new
        seen.add(int(ids[i]))
    return ids


def index_of_ids(atoms: Atoms, ids: Iterable[int]) -> list:
    """Current indices of the atoms with persistent identifiers ``ids`` (missing ids skipped)."""
    lookup = {int(v): i for i, v in enumerate(ensure_ids(atoms))}
    return [lookup[int(v)] for v in ids if int(v) in lookup]


# ----------------------------------------------------------------------------- geometry helpers
def edge_vector(g: nx.Graph, a: int, b: int) -> np.ndarray:
    """Minimum-image vector from atom ``a`` to its graph neighbour ``b``."""
    data = g.edges[a, b]
    return data["vector"] if data["start"] == a else -data["vector"]


_SHIFTS = {
    tuple(bool(b) for b in key): np.array(
        np.meshgrid(*[[-1, 0, 1] if p else [0] for p in key], indexing="ij")).reshape(3, -1).T
    for key in np.ndindex(2, 2, 2)
}


def mic_vectors(atoms: Atoms, origin: np.ndarray, points: np.ndarray) -> np.ndarray:
    """Minimum-image vectors from ``origin`` (3,) to ``points`` (n, 3).

    Fractional rounding followed by a search over the neighbouring images (27, or 9 for slabs),
    which is exact for any cell that is not extremely skewed; much faster than
    ``ase.geometry.find_mic`` for the many small calls made by placement code.
    """
    vec = np.atleast_2d(np.asarray(points, float) - np.asarray(origin, float))
    pbc = np.asarray(atoms.pbc, bool)
    if not pbc.any():
        return vec
    cell = atoms.cell.array
    frac = np.linalg.solve(cell.T, vec.T).T
    frac[:, pbc] -= np.round(frac[:, pbc])
    shifts = _SHIFTS[tuple(pbc)]
    cand = (frac[:, None, :] + shifts[None, :, :]) @ cell  # (n, images, 3)
    best = np.argmin(np.einsum("nij,nij->ni", cand, cand), axis=1)
    return cand[np.arange(len(vec)), best]


def layer_indices(z: np.ndarray, tol: float = 0.7) -> np.ndarray:
    """Layer number of each coordinate, 1 = highest; a new layer starts after a gap > ``tol``."""
    if len(z) == 0:
        return np.zeros(0, int)
    order = np.argsort(-z)
    layers = np.zeros(len(z), int)
    current, last = 1, z[order[0]]
    for k in order:
        if last - z[k] > tol:
            current += 1
        layers[k] = current
        last = z[k]
    return layers


def exposure_depth(
    atoms: Atoms,
    reference: np.ndarray,
    direction: Union[str, list] = "z",
    cone: float = 50.0,
    cover_ratio: float = 1.75,
    max_depth: int = 50,
) -> np.ndarray:
    """Exposure depth of every atom in ``reference`` (0 elsewhere): 1 = surface, 2 = subsurface ...

    An atom is *exposed* if no other remaining reference atom lies within ``cover_ratio * (r_i + r_j)``
    inside a cone of half-angle ``cone`` (degrees) around its outward direction. Exposed atoms
    get the current depth and are peeled off; the procedure repeats. ``direction`` is an axis
    (``"z"``, ``"-z"``, ``"x"`` ...), a vector, or ``"radial"`` (away from the reference centroid,
    for nanoparticles). No lattice type is assumed, so reconstructed, stepped and distorted
    surfaces work; the result is recomputed from the current geometry every time.
    """
    ref = np.flatnonzero(reference)
    depth = np.zeros(len(atoms), int)
    if len(ref) == 0:
        return depth
    pos = atoms.positions
    radii = covalent_radii[atoms.numbers]
    cutoff = cover_ratio * 2 * float(radii[ref].max())
    sub = atoms[ref]
    i, j, dvec = neighbor_list("ijD", sub, cutoff)
    dist = np.linalg.norm(dvec, axis=1)
    within = dist <= cover_ratio * (radii[ref][i] + radii[ref][j])
    i, j, dvec, dist = i[within], j[within], dvec[within], dist[within]
    if isinstance(direction, str) and direction == "radial":
        center = pos[ref].mean(axis=0)
        out = pos[ref] - center
        norms = np.linalg.norm(out, axis=1)
        out[norms < 1e-8] = (0.0, 0.0, 1.0)  # an atom at the centre: any direction
        norms[norms < 1e-8] = 1.0
        out = out / norms[:, None]
    else:
        if isinstance(direction, str):
            sign = -1.0 if direction.startswith("-") else 1.0
            vec = np.zeros(3)
            vec[_AXES[direction.lstrip("+-")]] = sign
        else:
            vec = np.asarray(direction, float)
        out = np.tile(vec / np.linalg.norm(vec), (len(ref), 1))
    cosang = np.einsum("ij,ij->i", dvec, out[i]) / np.maximum(dist, 1e-12)
    covers = cosang >= np.cos(np.radians(cone))
    ci, cj = i[covers], j[covers]
    remaining = np.ones(len(ref), bool)
    level = 1
    while remaining.any() and level <= max_depth:
        active = remaining[ci] & remaining[cj]
        covered = np.zeros(len(ref), bool)
        covered[ci[active]] = True
        exposed = remaining & ~covered
        if not exposed.any():  # fully enclosed remainder (should not happen for finite systems)
            exposed = remaining
        depth[ref[exposed]] = level
        remaining &= ~exposed
        level += 1
    depth[ref[remaining]] = max_depth + 1
    return depth


def _range_mask(values: np.ndarray, rng) -> np.ndarray:
    """``rng`` is a scalar (equality), list of values, [lo, hi] pair or {min, max}."""
    values = np.asarray(values)
    if isinstance(rng, dict):
        lo, hi = rng.get("min"), rng.get("max")
    elif isinstance(rng, (list, tuple)) and len(rng) == 2 and any(v is None for v in rng):
        lo, hi = rng
    elif isinstance(rng, (list, tuple)):
        return np.isin(values, list(rng))
    else:
        return values == rng
    mask = np.ones(len(values), bool)
    if lo is not None:
        mask &= values >= lo
    if hi is not None:
        mask &= values <= hi
    return mask


def _interval_mask(values, rng) -> np.ndarray:
    """Closed interval [lo, hi] given as a two-element list or {min, max}; None = open."""
    if isinstance(rng, dict):
        lo, hi = rng.get("min"), rng.get("max")
    else:
        lo, hi = rng
    mask = np.ones(len(values), bool)
    if lo is not None:
        mask &= values >= lo
    if hi is not None:
        mask &= values <= hi
    return mask


# ----------------------------------------------------------------------------- context
class Context:
    """Per-structure evaluation context: connectivity graph, distances, layers and depths are
    computed lazily and cached for *this* structure only."""

    def __init__(
        self,
        atoms: Atoms,
        named: Optional[dict] = None,
        labels: Optional[dict] = None,
        max_bond_ratio: float = 1.2,
        max_bond: float = 0.0,
    ):
        self.atoms = atoms
        self.named = named or {}
        self.labels = labels or {}
        self.max_bond_ratio = max_bond_ratio
        self.max_bond = max_bond
        self._graph = None
        self._dist = None
        self.cache = {}
        self._resolving = set()

    @property
    def n(self) -> int:
        return len(self.atoms)

    @property
    def graph(self) -> nx.Graph:
        if self._graph is None:
            self._graph = connectivity_graph(self.atoms, self.max_bond_ratio, self.max_bond)
        return self._graph

    @property
    def distances(self) -> np.ndarray:
        """All minimum-image distances (n x n), computed once."""
        if self._dist is None:
            self._dist = self.atoms.get_all_distances(mic=bool(np.any(self.atoms.pbc)))
        return self._dist

    def mask(self, spec) -> np.ndarray:
        return parse_selection(spec).mask(self)

    def indices(self, spec) -> np.ndarray:
        return np.flatnonzero(self.mask(spec))

    def named_mask(self, name: str) -> np.ndarray:
        if name in self.cache:
            return self.cache[name].copy()
        if name not in self.named:
            raise KeyError(f"Unknown selection '{name}'. Known: {sorted(self.named)}")
        if name in self._resolving:
            raise RuntimeError(f"Selection '{name}' refers to itself")
        self._resolving.add(name)
        try:
            mask = parse_selection(self.named[name]).mask(self)
        finally:
            self._resolving.discard(name)
        self.cache[name] = mask
        return mask.copy()

    def default_within(self) -> np.ndarray:
        """Reference set for regions: the ``substrate`` selection when defined, else all atoms."""
        if "substrate" in self.named:
            return self.named_mask("substrate")
        return np.ones(self.n, bool)


# ----------------------------------------------------------------------------- selection classes
class Selection:
    """Base class: ``mask(ctx)`` returns a boolean array over the atoms."""

    def mask(self, ctx: Context) -> np.ndarray:
        raise NotImplementedError

    def indices(self, atoms: Atoms, named: Optional[dict] = None, **kw) -> list:
        """Sorted list of selected indices of ``atoms``."""
        ctx = atoms if isinstance(atoms, Context) else Context(atoms, named=named, **kw)
        return [int(i) for i in np.flatnonzero(self.mask(ctx))]

    def __and__(self, other):
        return And([self, parse_selection(other)])

    def __or__(self, other):
        return Or([self, parse_selection(other)])

    def __invert__(self):
        return Not(self)


class _Fn(Selection):
    def __init__(self, fn, desc=""):
        self.fn, self.desc = fn, desc

    def mask(self, ctx):
        return np.asarray(self.fn(ctx), bool)

    def __repr__(self):
        return f"Selection({self.desc})"


class And(Selection):
    def __init__(self, parts):
        self.parts = [parse_selection(p) for p in parts]

    def mask(self, ctx):
        m = np.ones(ctx.n, bool)
        for p in self.parts:
            m &= p.mask(ctx)
        return m


class Or(Selection):
    def __init__(self, parts):
        self.parts = [parse_selection(p) for p in parts]

    def mask(self, ctx):
        m = np.zeros(ctx.n, bool)
        for p in self.parts:
            m |= p.mask(ctx)
        return m


class Not(Selection):
    def __init__(self, part):
        self.part = parse_selection(part)

    def mask(self, ctx):
        return ~self.part.mask(ctx)


class SitesSelection(Selection):
    """Wrap an existing :class:`gg.sites.Sites` (``get_sites``) as a selection."""

    def __init__(self, sites: Sites):
        self.sites = sites

    def mask(self, ctx):
        m = np.zeros(ctx.n, bool)
        m[list(self.sites.get_sites(ctx.atoms))] = True
        return m


def _mask_from(ctx, idx) -> np.ndarray:
    m = np.zeros(ctx.n, bool)
    if len(idx):
        m[np.asarray(list(idx), int)] = True
    return m


def _constrained(ctx):
    idx = set()
    for c in ctx.atoms.constraints:
        if isinstance(c, FixAtoms):
            idx.update(int(i) for i in c.index)
    return _mask_from(ctx, idx)


def _value_and_opts(arg, key="value"):
    if isinstance(arg, dict) and key in arg:
        opts = dict(arg)
        return opts.pop(key), opts
    if isinstance(arg, dict) and not ({"min", "max"} & set(arg)):
        return None, dict(arg)
    return arg, {}


def _within(ctx, opts) -> np.ndarray:
    if "within" in opts and opts["within"] is not None:
        return ctx.mask(opts["within"])
    return ctx.default_within()


def _layer(ctx, arg):
    value, opts = _value_and_opts(arg)
    within = _within(ctx, opts)
    axis = opts.get("axis", "z")
    tol = float(opts.get("tol", 0.7))
    key = ("layer", axis, tol, opts.get("from", "top"), str(opts.get("within")))
    if key not in ctx.cache:
        idx = np.flatnonzero(within)
        coord = ctx.atoms.positions[idx, _AXES[axis]]
        if opts.get("from", "top") == "bottom":
            coord = -coord
        layers = np.zeros(ctx.n, int)
        layers[idx] = layer_indices(coord, tol)
        ctx.cache[key] = layers
    layers = ctx.cache[key]
    return within & (layers > 0 if value is None else _range_mask(layers, value))


def _depth_array(ctx, opts):
    within = _within(ctx, opts)
    key = ("depth", str(opts.get("within")), str(opts.get("direction", "z")), opts.get("cone", 50.0),
           opts.get("cover_ratio", 1.75))
    if key not in ctx.cache:
        ctx.cache[key] = exposure_depth(
            ctx.atoms, within, opts.get("direction", "z"), float(opts.get("cone", 50.0)),
            float(opts.get("cover_ratio", 1.75)),
        )
    return within, ctx.cache[key]


def _depth(ctx, arg):
    value, opts = _value_and_opts(arg)
    within, depth = _depth_array(ctx, opts)
    return within & (depth > 0) & (True if value is None else _range_mask(depth, value))


def _region_sugar(value):
    def build(arg):
        if isinstance(arg, dict):
            opts = dict(arg)
        elif arg is True or arg is None:
            opts = {}
        else:
            opts = {"within": arg}
        opts["value"] = value
        return _Fn(lambda ctx: _depth(ctx, opts), f"depth={value}")
    return build


def _coordination(ctx, arg):
    opts = dict(arg) if isinstance(arg, dict) else {"min": arg, "max": arg}
    counted = np.ones(ctx.n, bool)
    if "element" in opts:
        els = opts["element"]
        els = [els] if isinstance(els, str) else els
        counted &= np.isin(ctx.atoms.get_chemical_symbols(), els)
    if "select" in opts:
        counted &= ctx.mask(opts["select"])
    g = ctx.graph
    cn = np.array([coordination(g, i, counted=lambda nb: counted[nb]) for i in range(ctx.n)])
    return _interval_mask(cn, [opts.get("min"), opts.get("max")])


def _neighbors(ctx, arg):
    opts = dict(arg) if isinstance(arg, dict) else {"of": arg}
    src = ctx.indices(opts["of"])
    hops = int(opts.get("hops", 1))
    g = ctx.graph
    found = set()
    for s in src:
        found.update(nx.single_source_shortest_path_length(g, int(s), cutoff=hops))
    if not opts.get("include_self", False):
        found -= set(int(s) for s in src)
    return _mask_from(ctx, found)


def _distance(ctx, arg):
    opts = dict(arg)
    src = ctx.indices(opts["from"])
    if len(src) == 0:
        return np.zeros(ctx.n, bool)
    d = ctx.distances[:, src].min(axis=1)
    m = _interval_mask(d, [opts.get("min"), opts.get("max")])
    if not opts.get("include_self", False):
        m[src] = False
    return m


def lattice_direction(atoms: Atoms, direction) -> np.ndarray:
    """Unit vector for ``a``/``b``/``c`` (cell vectors), ``x``/``y``/``z`` or an explicit vector."""
    if isinstance(direction, str):
        if direction in ("a", "b", "c"):
            vec = np.array(atoms.cell[_AXES[direction]], float)
        else:
            vec = np.zeros(3)
            vec[_AXES[direction]] = 1.0
    else:
        vec = np.asarray(direction, float)
    return vec / np.linalg.norm(vec)


def _line(ctx, arg):
    opts = dict(arg)
    src = ctx.indices(opts["through"])
    if len(src) == 0:
        return np.zeros(ctx.n, bool)
    u = lattice_direction(ctx.atoms, opts.get("direction", "a"))
    width = float(opts.get("width", 0.8))
    m = np.zeros(ctx.n, bool)
    for s in src:
        vec = mic_vectors(ctx.atoms, ctx.atoms.positions[s], ctx.atoms.positions)
        perp = vec - np.outer(vec @ u, u)
        if opts.get("in_plane", True):  # ignore the surface-normal component
            perp[:, 2] = 0.0
        m |= np.linalg.norm(perp, axis=1) <= width
    return m


def _component(ctx, arg):
    opts = dict(arg) if isinstance(arg, dict) else {}
    within = ctx.mask(opts["within"]) if "within" in opts else np.ones(ctx.n, bool)
    idx = np.flatnonzero(within)
    if len(idx) == 0:
        return within
    pos = {int(a): k for k, a in enumerate(idx)}
    rows, cols = [], []
    for a, b in ctx.graph.edges():
        if a in pos and b in pos:
            rows += [pos[a], pos[b]]
            cols += [pos[b], pos[a]]
    mat = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(idx), len(idx)))
    _, label = connected_components(mat, directed=False)
    sizes = np.bincount(label)
    if opts.get("largest"):
        keep = sizes == sizes.max()
    else:
        keep = _interval_mask(sizes, [opts.get("min_size"), opts.get("max_size")])
    m = np.zeros(ctx.n, bool)
    m[idx[keep[label]]] = True
    return m


def _fragment(ctx, arg):
    """Atoms connected to ``of`` through atoms of ``within`` (the fragment/cluster/island of ``of``)."""
    opts = dict(arg) if isinstance(arg, dict) else {"of": arg}
    allowed = ctx.mask(opts.get("within", "all"))
    start = [int(i) for i in ctx.indices(opts["of"]) if allowed[i]]
    seen, stack = set(start), list(start)
    while stack:
        a = stack.pop()
        for b in ctx.graph.neighbors(a):
            if b not in seen and allowed[b]:
                seen.add(b)
                stack.append(b)
    return _mask_from(ctx, seen)


def _label(ctx, name):
    if name not in ctx.labels:
        raise KeyError(f"Pattern label @{name} is not defined here")
    v = ctx.labels[name]
    return _mask_from(ctx, v if isinstance(v, (list, tuple, np.ndarray)) else [v])


def _ranges(ctx, arg, fractional):
    coords = ctx.atoms.get_scaled_positions(wrap=True) if fractional else ctx.atoms.positions
    m = np.ones(ctx.n, bool)
    for axis, rng in arg.items():
        m &= _interval_mask(coords[:, _AXES[axis]], rng)
    return m


def _as_list(v):
    return [v] if isinstance(v, (str, int, np.integer)) else list(v)


_PRIMITIVES = {
    "element": lambda a: _Fn(lambda ctx: np.isin(ctx.atoms.get_chemical_symbols(), _as_list(a)), f"element={a}"),
    "index": lambda a: _Fn(lambda ctx: _mask_from(ctx, [i % ctx.n for i in _as_list(a) if -ctx.n <= i < ctx.n]), f"index={a}"),
    "id": lambda a: _Fn(lambda ctx: np.isin(ensure_ids(ctx.atoms), _as_list(a)), f"id={a}"),
    "tag": lambda a: _Fn(lambda ctx: _range_mask(ctx.atoms.get_tags(), a), f"tag={a}"),
    "constrained": lambda a: _Fn(lambda ctx: _constrained(ctx) == bool(a), f"constrained={a}"),
    "position": lambda a: _Fn(lambda ctx: _ranges(ctx, a, False), f"position={a}"),
    "fractional": lambda a: _Fn(lambda ctx: _ranges(ctx, a, True), f"fractional={a}"),
    "layer": lambda a: _Fn(lambda ctx: _layer(ctx, a), f"layer={a}"),
    "depth": lambda a: _Fn(lambda ctx: _depth(ctx, a), f"depth={a}"),
    "surface": _region_sugar(1),
    "subsurface": _region_sugar(2),
    "bulk": _region_sugar({"min": 3}),
    "coordination": lambda a: _Fn(lambda ctx: _coordination(ctx, a), f"coordination={a}"),
    "neighbors": lambda a: _Fn(lambda ctx: _neighbors(ctx, a), f"neighbors={a}"),
    "distance": lambda a: _Fn(lambda ctx: _distance(ctx, a), f"distance={a}"),
    "line": lambda a: _Fn(lambda ctx: _line(ctx, a), f"line={a}"),
    "component": lambda a: _Fn(lambda ctx: _component(ctx, a), f"component={a}"),
    "fragment": lambda a: _Fn(lambda ctx: _fragment(ctx, a), f"fragment={a}"),
    "com": lambda a: _Fn(lambda ctx: _mask_from(ctx, get_com_sites(ctx.atoms, fraction=a)) if ctx.n else np.zeros(0, bool), f"com={a}"),
    "and": lambda a: And(a),
    "or": lambda a: Or(a),
    "not": lambda a: Not(a),
}

SELECTION_KEYS = sorted(_PRIMITIVES)


def parse_selection(spec) -> Selection:
    """Build a :class:`Selection` from a specification (see the module docstring)."""
    if isinstance(spec, Selection):
        return spec
    if isinstance(spec, Sites):
        return SitesSelection(spec)
    if spec is None or spec is True or spec == "all":
        return _Fn(lambda ctx: np.ones(ctx.n, bool), "all")
    if spec is False or spec == "none":
        return _Fn(lambda ctx: np.zeros(ctx.n, bool), "none")
    if isinstance(spec, str):
        if spec.startswith("@"):
            return _Fn(lambda ctx: _label(ctx, spec[1:]), spec)
        return _Fn(lambda ctx: ctx.named_mask(spec), spec)
    if callable(spec):  # function atoms -> indices (as in RuleSites)
        return _Fn(lambda ctx: _mask_from(ctx, spec(ctx.atoms)), getattr(spec, "__name__", "callable"))
    if isinstance(spec, (list, tuple)):  # a list of specs means OR
        return Or(spec)
    if isinstance(spec, dict):
        unknown = set(spec) - set(_PRIMITIVES)
        if unknown:
            raise ValueError(f"Unknown selection keys {sorted(unknown)}; known: {SELECTION_KEYS}")
        parts = [_PRIMITIVES[k](v) for k, v in spec.items()]
        return parts[0] if len(parts) == 1 else And(parts)
    raise ValueError(f"Cannot interpret selection {spec!r}")


def select(atoms: Atoms, spec, named: Optional[dict] = None, **kw) -> list:
    """Indices of ``atoms`` selected by ``spec`` (convenience wrapper)."""
    return parse_selection(spec).indices(atoms, named=named, **kw)


class SelectionSites(Sites):
    """A :class:`gg.sites.Sites` driven by a selection specification, so every existing modifier
    (``Add``, ``Remove``, ``Swap``, ``Rattle``, ``ClusterRotate`` ...) can use the selection language.

    Example::

        SelectionSites({"surface": {"element": ["Cu", "Zn"]}, "not": {"constrained": True}})
    """

    def __init__(
        self,
        spec,
        named: Optional[dict] = None,
        max_bond_ratio: float = 1.2,
        max_bond: float = 0,
        contact_error: float = 0.3,
    ):
        super().__init__(max_bond_ratio, max_bond, contact_error)
        self.spec = spec
        self.selection = parse_selection(spec)
        self.named = named or {}

    def context(self, atoms: Atoms) -> Context:
        return Context(atoms, named=self.named, max_bond_ratio=self.max_bond_ratio or 1.2,
                       max_bond=self.max_bond or 0.0)

    def get_sites(self, atoms: Atoms) -> list:
        return self.selection.indices(self.context(atoms))
