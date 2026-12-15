"""Declarative graph transformation engine.

A :class:`Rule` = a graph :class:`~gg.transform.patterns.Pattern` (what to look for) + a list of
*actions* (what to do with the matched atoms) + *validators* (what a valid candidate must satisfy).
:class:`TransformModifier` wraps one or more rules (e.g. a forward and a reverse transformation) as a
regular gg modifier, so it works with ``Gcbh.add_modifier``, modifier policies, ``ModifierAdder``,
population walkers, checkpoints and the visited-structure filter.

Rules generate *structures*. They encode no energetics, charges or mechanisms: the configured
calculator decides whether a candidate is favourable. A candidate is **invalid** only if it breaks a
geometric/bookkeeping rule (overlap, protected atom touched, composition window, expected
connectivity not achieved); invalid candidates raise :class:`TransformationError` (a
``NoReasonableStructureFound``), exactly like the historical modifiers.

Rule specification (YAML or dict)::

    pattern: {...}            # see gg.transform.patterns
    actions:                  # applied in order; labels refer to pattern atoms / added atoms
      - remove: [H]                           # or {atoms: [..]} / {select: <selection>}
      - replace: {M: Zn}                      # element change in place
      - swap: [A, B]                          # exchange positions of two atoms (or a list of pairs)
      - add: {element: O, label: Onew, to: <site>, tag: -1}
      - move: {atom: H, to: <site>, carry: [..]}            # relocate (carry rigid partners)
      - bond: {atom: H, to: O2, length: null, direction: free, carry: [..]}
      - displace: {atoms: [A], vector: {random: [0.3, 0.3, 0]}}
    expect: {bonded: [[O2, H]], not_bonded: [[O1, H]]}     # checked on the new graph
    composition: {conserve: true, min: {O: 0}, max: {O: 12}}
    protect: {constrained: true}       # atoms that may not be removed/moved/changed (default)
    contact_error: 0.3                 # overlap tolerance for new/moved atoms
    max_matches: 5000                  # enumerate at most this many matches, else sample lazily
    max_attempts: 50                   # matches tried before giving up
    max_search: null                   # bound on pattern-search steps (reported as truncated)

Site specifications (``to:``) are described in :mod:`gg.transform.placement`.
"""

import hashlib
import json
from itertools import islice
from typing import Optional, Union
import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.geometry import get_distances, minkowski_reduce
from gg.transform.proposal import ParentModifier
from gg.reference import ReferenceError, get_ref_coeff  # pylint: disable=redefined-builtin
from gg.selection import Context, ensure_ids, index_of_ids, lattice_direction, mic_vectors
from gg.transform.patterns import Pattern
from gg.transform.placement import bonded_positions, free_direction, generate_sites, random_unit_vectors
from gg.utils import NoReasonableStructureFound, custom_copy
from gg.utils_graph import get_unique_atoms


class TransformationError(NoReasonableStructureFound):
    """The transformation cannot produce a valid candidate here (not an energetic judgement)."""


class PlacementsExhausted(TransformationError):
    """Enumeration of the placements of a fragment action has reached its end."""


# ----------------------------------------------------------------------------- working state
class _State:
    """Structure being transformed. Labels refer to persistent ids, so they survive deletions."""

    def __init__(self, atoms: Atoms, rule, match: dict, protected=frozenset()):
        self.atoms = atoms
        ids = ensure_ids(atoms)
        self.rule = rule
        self.protected = protected  # persistent ids that actions may not change
        self.labels = {lab: int(ids[i]) for lab, i in match.items()}
        self.changed, self.removed, self.added = set(), set(), set()
        self.records = []  # molecular provenance of fragment actions (see gg.transform.molecular)
        self.skipped_overlaps = 0
        self.variant = None  # index of the placement to build (exhaustive enumeration), None: sample
        self._ctx = None

    def invalidate(self):
        self._ctx = None

    def index(self, label) -> int:
        if label not in self.labels:
            raise ValueError(f"Unknown label '{label}' in actions")
        found = index_of_ids(self.atoms, [self.labels[label]])
        if not found:
            raise TransformationError(f"atom '{label}' no longer exists")
        return found[0]

    def ctx(self) -> Context:
        if self._ctx is None:
            present = {}
            lookup = {int(v): i for i, v in enumerate(ensure_ids(self.atoms))}
            for lab, aid in self.labels.items():
                if aid in lookup:
                    present[lab] = lookup[aid]
            self._ctx = Context(self.atoms, named=self.rule.named, labels=present,
                                max_bond_ratio=self.rule.max_bond_ratio, max_bond=self.rule.max_bond)
        return self._ctx

    def targets(self, arg) -> list:
        """Indices named by a label, a list of labels, or ``{atoms: [...], select: <selection>}``."""
        if isinstance(arg, str):
            return [self.index(arg)]
        if isinstance(arg, (list, tuple)):
            return [self.index(a) for a in arg]
        out = [self.index(a) for a in arg.get("atoms", [])]
        if "atom" in arg:
            out.append(self.index(arg["atom"]))
        if "select" in arg:  # selections silently skip protected atoms; explicit labels do not
            ids = ensure_ids(self.atoms)
            out += [int(i) for i in self.ctx().indices(arg["select"]) if int(ids[i]) not in self.protected]
        if arg.get("include_attached"):
            out = self.attached(out, arg["include_attached"])
        return list(dict.fromkeys(out))

    def attached(self, indices, spec) -> list:
        """``indices`` plus every atom of selection ``spec`` connected to them through atoms of ``spec``
        (e.g. adsorbates riding on a translated layer)."""
        ctx = self.ctx()
        allowed = ctx.mask("adsorbate" if spec is True else spec)
        seen = set(indices)
        stack = [b for a in indices for b in ctx.graph.neighbors(a) if allowed[b] and b not in seen]
        while stack:
            a = stack.pop()
            if a in seen:
                continue
            seen.add(a)
            stack += [b for b in ctx.graph.neighbors(a) if allowed[b] and b not in seen]
        return list(indices) + sorted(seen - set(indices))

    def id_of(self, index: int) -> int:
        return int(ensure_ids(self.atoms)[index])

    def mark(self, indices):
        self.changed.update(self.id_of(i) for i in indices)


def cached_sites(state: "_State", spec: dict, element, ignore) -> list:
    """``generate_sites`` with a per-proposal cache keyed on the current geometry and labels: retries
    of the same (match, action) and other moving atoms (for void/vacancy sites) reuse the raw site
    list exactly instead of recomputing tessellations."""
    atoms = state.atoms
    key = (atoms.positions.tobytes(), atoms.numbers.tobytes(), tuple(sorted(state.ctx().labels.items())))
    store = state.rule.site_cache
    if key not in store:
        if len(store) > 64:
            store.clear()
        store[key] = {}
    return generate_sites(state.ctx(), spec, element, ignore, state.rule.contact_error, cache=store[key])


# ----------------------------------------------------------------------------- actions
ACTIONS = {}


def register_action(name: str):
    """Decorator: register ``fn(state, arg, rng)`` as a transformation action."""

    def deco(fn):
        ACTIONS[name] = fn
        return fn

    return deco


@register_action("remove")
def _remove(state: _State, arg, rng):
    idx = state.targets(arg)
    if not idx:
        raise TransformationError("nothing to remove")
    state.removed.update(state.id_of(i) for i in idx)
    del state.atoms[idx]
    state.invalidate()


@register_action("replace")
def _replace(state: _State, arg, rng):
    if "element" in arg:
        pairs = [(i, arg["element"]) for i in state.targets(arg)]
    else:
        pairs = [(state.index(lab), el) for lab, el in arg.items()]
    symbols = state.atoms.get_chemical_symbols()
    for i, el in pairs:
        symbols[i] = el
    state.atoms.set_chemical_symbols(symbols)
    state.mark(i for i, _ in pairs)
    state.invalidate()


@register_action("swap")
def _swap(state: _State, arg, rng):
    """Exchange two atoms: ``[A, B]``, a list of pairs, or ``{atoms: [A, B], accommodate: true}`` where the atom of
    the larger element is then moved along its free normal until its bonds to its neighbours have the bond length
    sum of covalent radii (as the former ``Swap`` modifier)."""
    accommodate = False
    if isinstance(arg, dict):
        accommodate, arg = bool(arg.get("accommodate", False)), arg["atoms"]
    pairs = [arg] if isinstance(arg[0], str) else arg
    pos = state.atoms.positions
    moved = []
    for a, b in pairs:
        i, j = state.index(a), state.index(b)
        if state.atoms[i].symbol == state.atoms[j].symbol:
            raise TransformationError("swapping two atoms of the same element changes nothing")
        pos[[i, j]] = pos[[j, i]]
        state.mark([i, j])
        moved.append((i, j))
    state.atoms.positions = pos
    state.invalidate()
    if accommodate:
        for i, j in moved:
            r = covalent_radii[state.atoms.numbers]
            big = i if r[i] >= r[j] else j
            ctx = state.ctx()
            nbrs = list(ctx.graph.neighbors(big))
            if not nbrs:
                continue
            d = np.linalg.norm(mic_vectors(state.atoms, state.atoms.positions[big], state.atoms.positions[nbrs]), axis=1)
            offset = float(np.mean(r[nbrs] + r[big] - d))
            new = state.atoms.positions
            new[big] = new[big] + free_direction(ctx, [big]) * offset
            state.atoms.positions = new
            state.invalidate()


def _pick(positions, rng, what):
    if not positions:
        raise TransformationError(f"no valid site for {what}")
    return np.asarray(positions[int(rng.integers(len(positions)))], float)


@register_action("add")
def _add(state: _State, arg, rng):
    element = arg["element"]
    pos = _pick(cached_sites(state, arg["to"], element, ()), rng, f"adding {element}")
    tag = arg.get("tag", -1)
    if isinstance(tag, str):  # inherit the tag of a labelled atom
        tag = int(state.atoms.get_tags()[state.index(tag.lstrip("@"))])
    new = Atoms(element, positions=[pos], tags=[tag])
    state.atoms.extend(new)
    ids = ensure_ids(state.atoms)
    aid = int(ids[-1])
    state.added.add(aid)
    state.changed.add(aid)
    if arg.get("label"):
        state.labels[arg["label"]] = aid
    state.invalidate()


def rotation_between(u, n) -> np.ndarray:
    """Rotation matrix taking direction ``u`` onto direction ``n``."""
    u = np.asarray(u, float) / np.linalg.norm(u)
    n = np.asarray(n, float) / np.linalg.norm(n)
    c = float(u @ n)
    if c > 1 - 1e-12:
        return np.eye(3)
    if c < -1 + 1e-12:  # 180 degrees about any axis perpendicular to u
        perp = np.cross(u, [1.0, 0, 0] if abs(u[0]) < 0.9 else [0, 1.0, 0])
        perp /= np.linalg.norm(perp)
        return 2 * np.outer(perp, perp) - np.eye(3)
    k = np.cross(u, n)
    s = np.linalg.norm(k)
    k /= s
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + s * kx + (1 - c) * kx @ kx


def _carried(state: _State, arg, lead: int) -> list:
    """Atoms moving rigidly with ``lead``: explicit ``carry`` labels plus, with ``fragment``, the
    connected fragment of ``lead`` (graph paths through atoms of the ``fragment`` selection, default
    ``adsorbate`` if defined else everything, never through other pattern atoms or the substrate)."""
    carry = state.targets(arg.get("carry", []))
    frag = arg.get("fragment", False)
    if frag:
        ctx = state.ctx()
        spec = frag if not isinstance(frag, bool) else ("adsorbate" if "adsorbate" in ctx.named else "all")
        allowed = ctx.mask(spec)
        for lab, i in ctx.labels.items():  # other pattern atoms are boundaries
            allowed[i] = False
        allowed[carry] = True
        seen, stack = {lead}, [lead]
        while stack:
            a = stack.pop()
            for b in ctx.graph.neighbors(a):
                if b not in seen and allowed[b]:
                    seen.add(b)
                    stack.append(b)
        carry = list(dict.fromkeys(carry + sorted(seen - {lead})))
    return carry


def _outward(ctx: Context, p, moving) -> np.ndarray:
    """Direction away from the non-moving atoms near ``p`` (orientation of carried fragments)."""
    keep = np.ones(ctx.n, bool)
    keep[list(moving)] = False
    vec = mic_vectors(ctx.atoms, p, ctx.atoms.positions[keep])
    d = np.linalg.norm(vec, axis=1)
    near = vec[d < 3.5]
    if len(near) == 0:
        return np.array([0.0, 0.0, 1.0])
    out = -near.mean(axis=0)
    return out / np.linalg.norm(out) if np.linalg.norm(out) > 1e-6 else np.array([0.0, 0.0, 1.0])


def _try_relocate(state: _State, lead: int, carry: list, positions, orient, rng, what):
    """Move ``lead`` (+ ``carry``) to the first position whose moved atoms all keep clear of the
    others. ``orient``: ``keep`` (rigid translation), ``normal`` (point the fragment away from the
    neighbouring atoms) or ``random`` (random fragment orientation)."""
    atoms, ctx = state.atoms, state.ctx()
    moving = [lead] + list(carry)
    offsets = mic_vectors(atoms, atoms.positions[lead], atoms.positions[carry]) if carry else np.zeros((0, 3))
    others = np.ones(len(atoms), bool)
    others[moving] = False
    ce = state.rule.contact_error
    radii = (1.0 - ce) * covalent_radii[atoms.numbers]
    for p in positions:
        p = np.asarray(p, float)
        off = offsets
        if len(carry) and orient != "keep":
            u = offsets.mean(axis=0)
            if orient == "random":
                rot = rotation_between([0, 0, 1.0], random_unit_vectors(rng, 1)[0])
            elif np.linalg.norm(u) > 1e-6:
                rot = rotation_between(u, _outward(ctx, p, moving))
            else:
                rot = np.eye(3)
            off = offsets @ rot.T
        new = np.vstack([p, p + off])
        ok = True
        if others.any():
            for k, m in enumerate(moving):
                d = np.linalg.norm(mic_vectors(atoms, new[k], atoms.positions[others]), axis=1)
                if np.any(d < radii[m] + radii[others]):
                    ok = False
                    break
        if ok:
            pos = atoms.positions
            pos[moving] = new
            atoms.positions = pos
            state.mark(moving)
            state.invalidate()
            return
    raise TransformationError(f"no valid site for {what}")


@register_action("move")
def _move(state: _State, arg, rng):
    lead = state.index(arg["atom"])
    carry = _carried(state, arg, lead)
    element = state.atoms[lead].symbol
    positions = cached_sites(state, arg["to"], element, [lead] + carry)
    order = rng.permutation(len(positions)) if positions else []
    _try_relocate(state, lead, carry, [positions[k] for k in order], arg.get("orient", "normal"), rng,
                  f"moving {arg['atom']}")


@register_action("bond")
def _bond(state: _State, arg, rng):
    lead = state.index(arg["atom"])
    target = state.index(arg["to"])
    carry = _carried(state, arg, lead)
    ctx = state.ctx()
    positions = bonded_positions(
        ctx, target, state.atoms[lead].symbol, rng, length=arg.get("length"),
        direction=arg.get("direction", "free"), ignore=[lead] + carry,
        contact_error=state.rule.contact_error, cone=float(arg.get("cone", 75.0)),
        bond_scale=float(arg.get("bond_scale", 1.0)),
    )
    _try_relocate(state, lead, carry, positions, arg.get("orient", "normal"), rng,
                  f"bonding {arg['atom']} to {arg['to']}")


def draw_vector(spec, atoms: Atoms, rng: np.random.Generator) -> np.ndarray:
    """Displacement from a vector specification.

    ``[x, y, z]`` fixed; ``{random: [dx, dy, dz]}`` uniform in +-d per axis;
    ``{along: a|b|c|x|y|z|[..], length: [lo, hi]}`` along a direction (random sign);
    ``{in_plane: max}`` random in-plane (xy) direction, length uniform in [0, max].
    """
    if isinstance(spec, (list, tuple)):
        return np.asarray(spec, float)
    if "random" in spec:
        d = np.asarray(spec["random"], float)
        return rng.uniform(-d, d)
    if "along" in spec:
        u = lattice_direction(atoms, spec["along"])
        lo, hi = spec.get("length", [0.0, 1.0])
        return u * rng.uniform(lo, hi) * rng.choice([-1.0, 1.0])
    if "in_plane" in spec:
        phi = rng.uniform(0, 2 * np.pi)
        return rng.uniform(0, float(spec["in_plane"])) * np.array([np.cos(phi), np.sin(phi), 0.0])
    raise ValueError(f"Cannot interpret vector specification {spec}")


@register_action("displace")
def _displace(state: _State, arg, rng):
    idx = state.targets(arg)
    if not idx:
        raise TransformationError("nothing to displace")
    vec = draw_vector(arg["vector"], state.atoms, rng)
    pos = state.atoms.positions
    pos[idx] += vec
    state.atoms.positions = pos
    state.mark(idx)
    state.invalidate()


def _unwrapped(atoms: Atoms, idx: list) -> np.ndarray:
    """Positions of ``idx`` unwrapped around the first one (rigid groups across the cell boundary)."""
    ref = atoms.positions[idx[0]]
    return ref + mic_vectors(atoms, ref, atoms.positions[idx])


@register_action("translate")
def _translate(state: _State, arg, rng):
    """Collective translation of a group (labels, ``select``, ``include_attached``)."""
    _displace(state, arg, rng)


@register_action("rotate")
def _rotate(state: _State, arg, rng):
    """Rigid rotation of a group about ``axis`` (``x``/``y``/``z``/``a``/``b``/``c``/vector/``normal``)
    through ``center`` (``centroid`` or ``@X``) by ``angle`` degrees (scalar m: uniform in [-m, m];
    ``[lo, hi]``: uniform in the range)."""
    idx = state.targets(arg)
    if len(idx) < 1:
        raise TransformationError("nothing to rotate")
    atoms = state.atoms
    pos = _unwrapped(atoms, idx)
    center = arg.get("center", "centroid")
    if isinstance(center, str) and center.startswith("@"):
        c_idx = state.index(center[1:])
        c = pos[0] + mic_vectors(atoms, pos[0], [atoms.positions[c_idx]])[0]
    else:
        c = pos.mean(axis=0)
    axis = arg.get("axis", "z")
    if axis == "normal":
        u = free_direction(state.ctx(), idx)
    else:
        u = lattice_direction(atoms, axis)
    ang = arg.get("angle", 180.0)
    theta = np.radians(rng.uniform(ang[0], ang[1]) if isinstance(ang, (list, tuple)) else rng.uniform(-ang, ang))
    kx = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    rot = np.eye(3) + np.sin(theta) * kx + (1 - np.cos(theta)) * kx @ kx
    new = atoms.positions
    new[idx] = (pos - c) @ rot.T + c
    atoms.positions = new
    state.mark(idx)
    state.invalidate()


@register_action("rattle")
def _rattle(state: _State, arg, rng):
    """Independent Gaussian displacements (``stdev`` Angstrom; ``axes`` mask) of a group."""
    idx = state.targets(arg)
    if not idx:
        raise TransformationError("nothing to rattle")
    disp = rng.normal(0.0, float(arg.get("stdev", 0.1)) * getattr(state.rule, "rattle_scale", 1.0), (len(idx), 3))
    disp *= np.asarray(arg.get("axes", [1, 1, 1]), float)
    pos = state.atoms.positions
    pos[idx] += disp
    state.atoms.positions = pos
    state.mark(idx)
    state.invalidate()


GEOMETRIC_ACTIONS = {"displace", "translate", "rotate", "rattle"}  # connectivity unchanged by intent
DISCRETE_ACTIONS = {"remove", "replace", "swap"}  # outcome fully determined by the match


def definition_hash(spec) -> str:
    """SHA-256 (16 hex digits) of the canonical JSON of a rule / composite definition."""
    return hashlib.sha256(json.dumps(spec, sort_keys=True, default=str).encode()).hexdigest()[:16]


# ----------------------------------------------------------------------------- validation
def contacts_involving(atoms: Atoms, indices, contact_error: float) -> bool:
    """True if any atom in ``indices`` is closer than ``(1 - contact_error) * (r_i + r_j)`` to any
    other atom or to its own periodic image."""
    indices = np.asarray(sorted(indices), int)
    if len(indices) == 0 or len(atoms) < 1:
        return False
    radii = (1.0 - contact_error) * covalent_radii[atoms.numbers]
    _, dist = get_distances(atoms.positions[indices], atoms.positions, cell=atoms.cell, pbc=atoms.pbc)
    dist[np.arange(len(indices)), indices] = np.inf
    if np.any(dist < radii[indices][:, None] + radii[None, :]):
        return True
    pbc = np.asarray(atoms.pbc)
    if pbc.any():
        reduced, _ = minkowski_reduce(atoms.cell, pbc)
        lattice_min = min(np.linalg.norm(reduced[i]) for i in range(3) if pbc[i])
        return bool(np.any(lattice_min < 2.0 * radii[indices]))
    return False


def _counts(atoms: Atoms) -> dict:
    out = {}
    for s in atoms.get_chemical_symbols():
        out[s] = out.get(s, 0) + 1
    return out


# ----------------------------------------------------------------------------- rule
_RULE_KEYS = {"pattern", "actions", "expect", "composition", "protect", "contact_error", "max_matches",
              "max_attempts", "name", "chemical_potential", "substrate_elements", "repeat", "max_search", "max_variants",
              "samples"}


class Rule:
    """One declarative transformation (see module docstring)."""

    def __init__(self, spec: dict, named: Optional[dict] = None, max_bond_ratio: float = 1.2,
                 max_bond: float = 0.0):
        unknown = set(spec) - _RULE_KEYS
        if unknown:
            raise ValueError(f"Unknown rule keys {sorted(unknown)}; known: {sorted(_RULE_KEYS)}")
        self.spec = spec
        self.name = spec.get("name", "rule")
        self.named = named or {}
        self.max_bond_ratio, self.max_bond = max_bond_ratio, max_bond
        self.pattern = Pattern(spec.get("pattern") or {})
        self.actions = []
        for act in spec.get("actions", []):
            if not isinstance(act, dict) or len(act) != 1:
                raise ValueError(f"Each action must be a one-key mapping, got {act}")
            (name, arg), = act.items()
            if name not in ACTIONS:
                raise ValueError(f"Unknown action '{name}'. Known: {sorted(ACTIONS)}")
            self.actions.append((name, arg))
        if not self.actions:
            raise ValueError("A rule needs at least one action")
        self.expect = spec.get("expect", {})
        self.composition = spec.get("composition", {})
        self.protect = spec.get("protect", {"constrained": True})
        self.contact_error = float(spec.get("contact_error", 0.3))
        self.max_matches = int(spec.get("max_matches", 5000))
        self.max_attempts = int(spec.get("max_attempts", 50))
        self.max_search = spec.get("max_search")  # bound on search steps (None: unbounded)
        self.mu = spec.get("chemical_potential")
        self.site_cache = {}  # see cached_sites; cleared at every proposal
        self.substrate_elements = spec.get("substrate_elements")

    def n_repeat(self, rng: np.random.Generator) -> int:
        """Number of consecutive applications (``repeat: n`` or ``repeat: [min, max]``)."""
        rep = self.spec.get("repeat", 1)
        if isinstance(rep, (list, tuple)):
            return int(rng.integers(rep[0], rep[1] + 1))
        return int(rep)

    @property
    def geometric_only(self) -> bool:
        return all(name in GEOMETRIC_ACTIONS for name, _ in self.actions) and not self.expect

    def context(self, atoms: Atoms) -> Context:
        return Context(atoms, named=self.named, max_bond_ratio=self.max_bond_ratio, max_bond=self.max_bond)

    def matches(self, atoms: Atoms, rng: Optional[np.random.Generator] = None):
        """``(list of matches, truncated)``; with more than ``max_matches`` matches and an ``rng``
        a lazily drawn, randomly ordered iterator is returned instead of the list."""
        ctx = self.context(atoms)
        found = list(islice(self.pattern.iter_matches(ctx, max_steps=self.max_search), self.max_matches + 1))
        if len(found) <= self.max_matches or rng is None:
            return found[: self.max_matches], False
        return self.pattern.iter_matches(ctx, rng, max_steps=self.max_search), True

    @property
    def hash(self) -> str:
        """Definition hash of the rule specification (see :func:`definition_hash`)."""
        return definition_hash(self.spec)

    @property
    def deterministic(self) -> bool:
        """True if every action is a discrete relabelling (remove / replace / swap): the
        candidate is then fully determined by the match (finite, exactly enumerable)."""
        return all(name in DISCRETE_ACTIONS for name, _ in self.actions)

    @property
    def enumerates_placements(self) -> bool:
        """True if the rule contains a fragment action with several placements per match."""
        return any(n in ("add_fragment", "move_fragment", "reanchor_fragment") for n, _ in self.actions)

    def apply(self, atoms: Atoms, match: dict, rng: np.random.Generator) -> Atoms:
        """New structure from ``atoms`` (not modified) and one pattern match; raises
        :class:`TransformationError` if the candidate is invalid."""
        return self.apply_traced(atoms, match, rng)[0]

    def apply_traced(self, atoms: Atoms, match: dict, rng: np.random.Generator, variant: Optional[int] = None):
        """:meth:`apply` plus the change record ``{changed, removed, added, labels, molecular}``
        (persistent ids; ``labels`` maps pattern / added labels to ids; ``molecular`` lists the
        fragment-action records: fragment, anchors, sites, images, residuals)."""
        work = custom_copy(atoms)
        ensure_ids(work)
        before = {int(i): (n, p) for i, n, p in zip(work.arrays["gg_id"], work.numbers, work.positions)}
        protected = set(int(i) for i in work.arrays["gg_id"][self.context(work).indices(self.protect)]) \
            if self.protect else set()
        state = _State(work, self, match, frozenset(protected))
        state.variant = variant
        for name, arg in self.actions:
            ACTIONS[name](state, arg, rng)
        self._validate(state, before, protected, atoms)
        self.last_molecular = list(state.records)
        moved = [i for i, aid in enumerate(work.arrays["gg_id"]) if int(aid) in state.changed]
        if moved and np.any(work.pbc):  # wrap only atoms that moved; the rest stays bit-identical
            pos = work.positions
            frac = work.cell.scaled_positions(pos[moved])
            frac[:, work.pbc] %= 1.0
            pos[moved] = work.cell.cartesian_positions(frac)
            work.positions = pos
        changes = {"changed": sorted(state.changed - state.added - state.removed),
                   "removed": sorted(state.removed), "added": sorted(state.added - state.removed),
                   "labels": dict(state.labels), "molecular": list(state.records)}
        return work, changes

    def _validate(self, state: _State, before: dict, protected: set, original: Atoms):
        atoms = state.atoms
        touched = (state.changed | state.removed) - state.added
        hit = touched & protected
        if hit:
            raise TransformationError(f"protected atoms would change (ids {sorted(hit)})")
        # unaffected atoms must be bit-identical (guards against bookkeeping errors)
        moved = state.changed | state.added
        for i, aid in enumerate(atoms.arrays["gg_id"]):
            aid = int(aid)
            if aid in moved:
                continue
            n, p = before[aid]
            if n != atoms.numbers[i] or not np.allclose(p, atoms.positions[i]):
                raise RuntimeError(f"internal error: atom id {aid} changed without being marked")
        present = [i for i, aid in enumerate(atoms.arrays["gg_id"]) if int(aid) in moved]
        if contacts_involving(atoms, present, self.contact_error):
            raise TransformationError("new or moved atoms overlap with other atoms")
        comp = self.composition
        if comp:
            new, old = _counts(atoms), _counts(original)
            if comp.get("conserve") and new != old:
                raise TransformationError(f"composition changed {old} -> {new}")
            for el, lo in (comp.get("min") or {}).items():
                if new.get(el, 0) < lo:
                    raise TransformationError(f"fewer than {lo} {el}")
            for el, hi in (comp.get("max") or {}).items():
                if new.get(el, 0) > hi:
                    raise TransformationError(f"more than {hi} {el}")
        if self.mu:
            try:
                get_ref_coeff(self.mu, atoms.get_chemical_formula(), fixed_elements=self.substrate_elements)
            except ReferenceError as exc:
                raise TransformationError(f"composition not representable by reservoirs: {exc}") from exc
        if self.expect:
            ctx = state.ctx()
            g = ctx.graph
            for key, want in (("bonded", True), ("not_bonded", False)):
                for a, b in self.expect.get(key, []):
                    if g.has_edge(state.index(a), state.index(b)) != want:
                        raise TransformationError(f"expected {a}-{b} {'bonded' if want else 'not bonded'}")


# ----------------------------------------------------------------------------- modifier
class TransformModifier(ParentModifier):
    """A gg modifier built from one or more declarative rules.

    Args:
        rules: a rule specification (dict), a :class:`Rule`, or a list of them (e.g. forward and
            reverse). Each call tries the rules in random order and returns the first valid candidate.
        named (dict): named selections usable in patterns, sites and actions (e.g. ``substrate``).
        max_bond_ratio (float): connectivity criterion (see :mod:`gg.selection`).
        max_bond (float): connectivity criterion (see :mod:`gg.selection`).
        weight (float): modifier weight for ``Gcbh``.
        seed (int): private random stream (see :class:`~gg.transform.proposal.ParentModifier`).
        print_movie (bool): return one candidate per match (all rules) instead of one random one.
        unique (bool): with ``print_movie``, keep only graph-unique candidates.
        graph_filter (bool): whether ``Gcbh`` may discard proposals whose graph was visited.
            Default: True unless every rule only displaces atoms.
    """

    def __init__(
        self,
        rules: Union[dict, Rule, list],
        named: Optional[dict] = None,
        max_bond_ratio: float = 1.2,
        max_bond: float = 0.0,
        weight: float = 1.0,
        seed: Optional[int] = None,
        print_movie: bool = False,
        unique: bool = True,
        graph_filter: Optional[bool] = None,
    ):
        super().__init__(weight, seed)
        self.named = named or {}
        rules = rules if isinstance(rules, list) else [rules]
        self.rules = [r if isinstance(r, Rule) else Rule(r, self.named, max_bond_ratio, max_bond) for r in rules]
        self.max_bond_ratio, self.max_bond = max_bond_ratio, max_bond
        self.print_movie = print_movie
        self.unique = unique
        self._graph_filter = graph_filter

    def _rattles(self) -> list:
        return [arg for r in self.rules for name, arg in r.actions if name == "rattle"]

    @property
    def stdev(self) -> float:
        """Rattle amplitude (A) of a rattle modifier (``Gcbh`` scales it with ``stagnation.rattle_scale``); modifiers
        without a rattle action have no such attribute. Scaling does not change the rule definition or its hash."""
        args = self._rattles()
        if not args:
            raise AttributeError("stdev")
        return float(args[0].get("stdev", 0.1)) * getattr(self.rules[0], "rattle_scale", 1.0)

    @stdev.setter
    def stdev(self, value: float):
        base = float(self._rattles()[0].get("stdev", 0.1))
        for r in self.rules:
            r.rattle_scale = float(value) / base

    @property
    def graph_filter(self) -> bool:
        if self._graph_filter is not None:
            return self._graph_filter
        return not all(r.geometric_only for r in self.rules)

    def _apply_rule(self, rule: Rule, atoms: Atoms, reasons: list):
        matches, lazy = rule.matches(atoms, self.rng)
        if lazy:
            candidates = islice(matches, rule.max_attempts)
        else:
            if not matches:
                reasons.append(f"{rule.name}: pattern not found")
                return None
            # every match once in random order, then random redraws (a match can have several
            # placements) until ``max_attempts`` attempts have been made
            order = list(self.rng.permutation(len(matches))[: rule.max_attempts])
            extra = rule.max_attempts - len(order)
            if extra > 0:
                order += list(self.rng.integers(len(matches), size=extra))
            candidates = (matches[k] for k in order)
        for match in candidates:
            try:
                out = self._apply_repeated(rule, atoms, match)
            except TransformationError as exc:
                reasons.append(f"{rule.name}: {exc}")
                continue
            ids = ensure_ids(atoms)
            self.last_proposal = {"rule": rule.name, "rule_hash": rule.hash,
                                  "match": {k: int(ids[v]) for k, v in match.items()},
                                  "molecular": getattr(rule, "last_molecular", []),
                                  "match_index": {k: int(v) for k, v in match.items()},
                                  "lazy": bool(lazy), "rejected": list(reasons)}
            return out
        return None

    def _apply_repeated(self, rule: Rule, atoms: Atoms, match: dict) -> Atoms:
        """Apply ``rule`` once with ``match``, then ``repeat - 1`` more times, each on the updated
        structure with a fresh random match (correlated multi-atom / multi-defect moves)."""
        out = rule.apply(atoms, match, self.rng)
        for _ in range(rule.n_repeat(self.rng) - 1):
            matches, lazy = rule.matches(out, self.rng)
            pool = list(islice(matches, rule.max_attempts)) if lazy else \
                [matches[k] for k in self.rng.permutation(len(matches))[: rule.max_attempts]]
            for m in pool:
                try:
                    out = rule.apply(out, m, self.rng)
                    break
                except TransformationError:
                    continue
            else:
                raise TransformationError("repeated application failed")
        return out

    def get_modified_atoms(self, atoms: Atoms):
        self.atoms = atoms
        self.last_proposal = None  # provenance of the returned candidate (rule, match, rejections)
        for rule in self.rules:
            rule.site_cache.clear()
        if self.print_movie:
            return self._movie()
        reasons = []
        for k in self.rng.permutation(len(self.rules)):
            out = self._apply_rule(self.rules[k], self.atoms, reasons)
            if out is not None:
                return out
        summary = "; ".join(dict.fromkeys(reasons)) or "no rule applies"
        self.last_proposal = {"rule": None, "match": None, "rejected": list(dict.fromkeys(reasons))}
        raise TransformationError(summary[:500])

    def _movie(self) -> list:
        movie = []
        for rule in self.rules:
            matches, _ = rule.matches(self.atoms)
            for match in matches:
                if rule.enumerates_placements and rule.n_repeat(self.rng) == 1:
                    # every placement of the fragment action, not one random draw
                    rule.enum_cache = {}
                    for k in range(int(rule.spec.get("max_variants", 100000))):
                        try:
                            movie.append(rule.apply_traced(self.atoms, match, self.rng, variant=k)[0])
                        except PlacementsExhausted:
                            break
                        except TransformationError:
                            continue
                    continue
                for _ in range(int(rule.spec.get("samples", 1))):  # stochastic moves: several independent draws
                    try:
                        movie.append(self._apply_repeated(rule, self.atoms, match))
                    except TransformationError:
                        continue
        if not movie:
            raise TransformationError("no valid candidate")
        if self.unique:
            return get_unique_atoms(movie, max_bond=self.max_bond, max_bond_ratio=self.max_bond_ratio)
        return movie
