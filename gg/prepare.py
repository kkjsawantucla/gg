"""Structure and surface preparation (bulk -> slab -> sites -> initial configurations).

Thin layer over ASE (``ase.io``, ``ase.build.surface``, ``ase.cluster``) and GG's own selection,
site-generation and graph code; nothing here duplicates functionality that exists there.

Python::

    from gg.prepare import read_structure, make_slab, find_sites
    bulk = read_structure("Cu.cif")
    slab = make_slab(bulk, (1, 1, 1), layers=4, vacuum=10, size=(3, 3), fix_layers=2)
    sites = find_sites(slab)           # ontop / bridge / hollow, grouped by local environment

CLI: ``gg generate slab``, ``gg sites`` (see :mod:`gg.cli`).

Conventions: layers are numbered from the top (1 = outermost, as :func:`gg.selection.layer_indices`
and ASE's slab builders); slab atoms are tagged with their layer number, added adsorbates get tag
``-1`` (historical GG convention: tags >= 1 are substrate).

Site equivalence: :func:`find_sites` groups sites whose element-resolved distance spectrum to the
surrounding atoms agrees within ``env_tol``. For ideal surfaces this coincides with symmetry
equivalence; it is a geometric criterion, no space-group analysis is performed (no symmetry
dependency is required).
"""

from dataclasses import dataclass, field
from typing import Optional, Sequence, Union
import numpy as np
from ase import Atoms
from ase.build import molecule, surface
from ase.constraints import FixAtoms
from ase.data import chemical_symbols, covalent_radii
from ase.io import read

from gg.selection import Context, ensure_ids, layer_indices, mic_vectors
from gg.transform.placement import free_direction, periodic_surface_cliques

__all__ = [
    "read_structure", "identify_layers", "layer_signature", "enumerate_terminations", "make_slab",
    "fix_layers", "Site", "find_sites", "subsurface_sites", "interstitial_sites", "vacancy_sites",
    "sites_as_atoms", "vacancy_structures", "dopant_structures", "add_coverage", "make_particle",
    "add_particle", "add_overlayer",
]

SITE_KINDS = {1: "ontop", 2: "bridge", 3: "hollow", 4: "fourfold"}


# ============================================================================ input
def read_structure(path: str, index: Union[int, str] = -1, format: Optional[str] = None) -> Atoms:  # noqa: A002
    """Any ASE-readable file (CIF, POSCAR/CONTCAR, XYZ, extended XYZ, traj, ...); last image."""
    atoms = read(path, index=index, format=format)
    if isinstance(atoms, list):
        raise ValueError(f"{path}: index {index!r} selects several images; give one")
    return atoms


# ============================================================================ layers
def identify_layers(atoms: Atoms, tol: float = 0.7, axis: int = 2) -> np.ndarray:
    """Layer number of each atom along ``axis``, 1 = top; a new layer starts after a gap > ``tol``."""
    return layer_indices(atoms.positions[:, axis], tol)


def layer_signature(atoms: Atoms, tol: float = 0.7) -> tuple:
    """Top-down sequence of layer compositions, e.g. ``('O2', 'O2Ti2', ...)``."""
    layers = identify_layers(atoms, tol)
    sym = np.array(atoms.get_chemical_symbols())
    out = []
    for k in range(1, layers.max(initial=0) + 1):
        els, counts = np.unique(sym[layers == k], return_counts=True)
        out.append("".join(f"{e}{c if c > 1 else ''}" for e, c in zip(els, counts)))
    return tuple(out)


def fix_layers(atoms: Atoms, n: int, tol: float = 0.7) -> Atoms:
    """Add ``FixAtoms`` for the ``n`` bottom layers (kept with existing constraints). In place."""
    if n <= 0:
        return atoms
    layers = identify_layers(atoms, tol)
    bottom = layers.max(initial=0)
    idx = np.flatnonzero(layers > bottom - n)
    atoms.set_constraint(list(atoms.constraints) + [FixAtoms(indices=idx)])
    return atoms


# ============================================================================ slabs
def _raw_slab(bulk: Atoms, miller, layers: int, vacuum: float, shift: np.ndarray) -> Atoms:
    b = bulk.copy()
    b.positions -= shift
    b.wrap()
    return surface(b, tuple(int(m) for m in miller), layers, vacuum=vacuum, periodic=True)


def enumerate_terminations(bulk: Atoms, miller: Sequence[int], layers: int = 4, vacuum: float = 10.0,
                           tol: float = 0.7) -> list:
    """Distinct terminations of the ``miller`` surface: ``[(signature, slab), ...]``.

    Every basis atom of ``bulk`` is tried as the cutting origin; slabs are distinct when their
    top-down layer-composition sequences differ (stacking variants with identical layer
    compositions, e.g. ABC planes of fcc(111), are one termination). Ordered by signature.
    """
    found = {}
    for p in bulk.positions:
        slab = _raw_slab(bulk, miller, layers, vacuum, p - 1e-3)
        sig = layer_signature(slab, tol)
        found.setdefault(sig, slab)
    return sorted(found.items(), key=lambda kv: kv[0])


def _symmetrize(slab: Atoms, tol: float, max_remove: int) -> Atoms:
    """Remove top layers until the layer sequence is a palindrome (same top and bottom)."""
    for k in range(max_remove + 1):
        layers = identify_layers(slab, tol)
        trial = slab[layers > k]
        sig = layer_signature(trial, tol)
        if sig and sig == sig[::-1]:
            return trial
    raise ValueError("no symmetric termination found by removing top layers; use symmetric=False")


def make_slab(
    bulk: Atoms,
    miller: Sequence[int],
    layers: int = 4,
    vacuum: float = 10.0,
    size: Sequence[int] = (1, 1),
    termination: int = 0,
    symmetric: bool = False,
    fix: int = 0,
    tol: float = 0.7,
    orthogonal: bool = False,
) -> Atoms:
    """Slab of ``bulk`` cut along ``miller``.

    Args:
        layers: repeat units of the oriented cell (ASE ``surface`` convention).
        vacuum: Angstrom on each side.
        size: lateral repetition (a, b).
        termination: index into :func:`enumerate_terminations`.
        symmetric: remove top layers until top and bottom layers have the same composition
            sequence (raises if impossible). The result may be non-stoichiometric
            (``atoms.info['stoichiometric']``).
        fix: number of bottom layers fixed with ``FixAtoms``.
        orthogonal: make the in-plane cell orthogonal when possible (ASE ``Cell.minkowski_reduce``
            is applied otherwise to keep the cell compact).

    Atom tags are layer numbers (1 = top); ``atoms.info`` records the provenance.
    """
    terms = enumerate_terminations(bulk, miller, layers + (1 if symmetric else 0), vacuum, tol)
    if not 0 <= termination < len(terms):
        raise ValueError(f"termination {termination} out of range: {len(terms)} distinct terminations")
    sig, slab = terms[termination]
    if symmetric:
        slab = _symmetrize(slab, tol, max_remove=len(layer_signature(slab, tol)) // max(layers + 1, 1) + 2)
        slab.center(vacuum, axis=2)
    if orthogonal:
        cell = slab.cell.array.copy()
        a, b = cell[0], cell[1]
        b_perp = b - (b @ a) / (a @ a) * a
        if np.linalg.norm(b_perp - b) > 1e-6:
            # orthogonal supercell exists only for some lattices; try b' = b + k a
            for k in range(-3, 4):
                for m in (1, 2):
                    cand = m * b + k * a
                    if abs(cand @ a) < 1e-6:
                        from ase.build import make_supercell  # pylint: disable=import-outside-toplevel
                        slab = make_supercell(slab, [[1, 0, 0], [k, m, 0], [0, 0, 1]])
                        break
                else:
                    continue
                break
    slab = slab.repeat((int(size[0]), int(size[1]), 1))
    slab.pbc = (True, True, False)
    slab.set_tags(identify_layers(slab, tol))
    fix_layers(slab, fix, tol)
    ensure_ids(slab)
    formula_bulk = bulk.symbols.formula.reduce()[0]
    slab.info.update({
        "miller": [int(m) for m in miller], "termination": int(termination),
        "layer_signature": list(layer_signature(slab, tol)), "n_terminations": len(terms),
        "stoichiometric": slab.symbols.formula.reduce()[0] == formula_bulk,
    })
    return slab


# ============================================================================ sites
@dataclass
class Site:
    position: np.ndarray
    kind: str  # ontop / bridge / hollow-fcc / hollow-hcp / hollow / fourfold / subsurface / ...
    members: tuple = ()  # indices of the surface atoms defining the site
    normal: np.ndarray = field(default_factory=lambda: np.array([0.0, 0.0, 1.0]))
    group: int = -1  # environment-equivalence class

    def todict(self):
        return {"position": [float(x) for x in self.position], "kind": self.kind,
                "members": [int(m) for m in self.members], "group": int(self.group),
                "normal": [float(x) for x in self.normal]}


def _context(atoms, max_bond_ratio=1.2, surface=None):
    named = {"surface": surface} if surface is not None else None
    return Context(atoms, named=named, max_bond_ratio=max_bond_ratio)


def _normal(ctx: Context, members, pts) -> np.ndarray:
    """Outward site normal: plane normal of hollow sites, otherwise the direction away from the
    members' other neighbours (every periodic image counted), oriented like +z for slabs."""
    if len(members) >= 3:
        _, _, vt = np.linalg.svd(pts - pts.mean(axis=0))
        n = vt[-1]
        ref = free_direction(ctx, members)
        return n if n @ ref >= 0 else -n
    return free_direction(ctx, members)



def _hollow_kind(ctx: Context, members, center) -> str:
    """fcc / hcp distinction for threefold sites: is there an atom right below the site in the
    second or the third layer (below the members)?"""
    pos = ctx.atoms.positions
    zmin = pos[list(members), 2].min()
    below = np.flatnonzero(pos[:, 2] < zmin - 0.5)
    if len(below) == 0:
        return "hollow"
    v = mic_vectors(ctx.atoms, center, pos[below])
    lateral = np.linalg.norm(v[:, :2], axis=1)
    close = lateral < 0.6
    if not close.any():
        return "hollow"
    nearest = below[close][np.argmax(pos[below[close], 2])]
    second = zmin - pos[nearest, 2] < 3.0  # first layer below the surface atoms
    return "hollow-hcp" if second else "hollow-fcc"


def _environment(ctx, p, per_element=6):
    """Per element, the ``per_element`` shortest minimum-image distances from point ``p``."""
    d = np.linalg.norm(mic_vectors(ctx.atoms, p, ctx.atoms.positions), axis=1)
    sym = np.array(ctx.atoms.get_chemical_symbols())
    return {el: np.sort(d[sym == el])[:per_element] for el in np.unique(sym)}


def _same_env(e1, e2, tol):
    return e1.keys() == e2.keys() and all(
        len(e1[k]) == len(e2[k]) and np.abs(e1[k] - e2[k]).max(initial=0.0) <= tol for k in e1)


def _group(ctx, sites, env_tol=0.1):
    """Environment-equivalence classes: same kind and per-element nearest distances within
    ``env_tol`` of the class representative (first site of the class)."""
    reps = []  # (kind, env, group)
    for s in sites:
        env = _environment(ctx, s.position)
        for kind, renv, gid in reps:
            if kind == s.kind and _same_env(env, renv, env_tol):
                s.group = gid
                break
        else:
            s.group = len(reps)
            reps.append((s.kind, env, s.group))
    return sites


def find_sites(
    atoms: Atoms,
    kinds: Sequence[str] = ("ontop", "bridge", "hollow"),
    surface=None,
    element: str = "H",
    height: Optional[float] = None,
    unique: bool = False,
    max_bond_ratio: float = 1.2,
    env_tol: float = 0.1,
) -> list:
    """Adsorption sites above graph cliques of surface atoms (no lattice type assumed).

    ``kinds``: ``ontop``, ``bridge``, ``hollow`` (threefold; labelled ``hollow-fcc`` /
    ``hollow-hcp`` when a subsurface atom sits below), ``fourfold``. ``surface``: selection of
    surface atoms (default: exposure depth 1). ``height``: above the site centre (default: bond
    length of ``element`` to the members). ``unique``: one site per environment group.
    """
    ctx = _context(atoms, max_bond_ratio, surface)
    want = {k.split("-")[0] for k in kinds}
    sizes = sorted(n for n, k in SITE_KINDS.items() if k in want)
    if not sizes:
        raise ValueError(f"unknown site kinds {list(kinds)}; choose from {list(SITE_KINDS.values())}")
    surf = ctx.mask("surface") if surface is not None else ctx.mask({"depth": 1})
    sites = []
    r_el = covalent_radii[chemical_symbols.index(element)]
    for members, pts in periodic_surface_cliques(ctx, np.flatnonzero(surf), sizes):
        center = pts.mean(axis=0)
        normal = _normal(ctx, members, pts)
        if height is None:
            bond = r_el + np.mean(covalent_radii[atoms.numbers[list(members)]])
            rho = np.mean(np.linalg.norm(pts - center, axis=1))
            h = np.sqrt(max(bond ** 2 - rho ** 2, (0.5 * bond) ** 2))
        else:
            h = float(height)
        kind = SITE_KINDS[len(members)]
        if kind == "hollow":
            kind = _hollow_kind(ctx, members, center)
        sites.append(Site(center + h * normal, kind, tuple(int(m) for m in members), normal))
    _group(ctx, sites, env_tol=env_tol)
    if unique:
        seen, out = set(), []
        for s in sites:
            if s.group not in seen:
                seen.add(s.group)
                out.append(s)
        sites = out
    return sites


def _void_sites(atoms, spec, kind_label, element=None, max_bond_ratio=1.2, env_tol=0.1):
    from gg.transform.placement import SITE_TYPES, generate_sites  # pylint: disable=import-outside-toplevel
    import gg.transform.voids  # noqa: F401  pylint: disable=import-outside-toplevel,unused-import

    ctx = _context(atoms, max_bond_ratio)
    pos = generate_sites(ctx, spec, element, contact_error=1.0) if element else \
        SITE_TYPES[spec["type"]](ctx, spec, None, (), {})
    sites = [Site(np.asarray(p, float), kind_label) for p in pos]
    return _group(ctx, sites, env_tol=env_tol)


def subsurface_sites(atoms: Atoms, host=None, kind: str = "any", element: Optional[str] = None, **kw) -> list:
    """Interstitial voids below the surface (``exposed: false``) of ``host`` (selection)."""
    spec = {"type": "void", "kind": kind, "exposed": False}
    if host is not None:
        spec["host"] = host
    return _void_sites(atoms, spec, "subsurface", element, **kw)


def interstitial_sites(atoms: Atoms, host=None, kind: str = "any", element: Optional[str] = None, **kw) -> list:
    """All interstitial voids of ``host`` (bulk or slab, exposed or not)."""
    spec = {"type": "void", "kind": kind, "exposed": None}
    if host is not None:
        spec["host"] = host
    return _void_sites(atoms, spec, "interstitial", element, **kw)


def vacancy_sites(atoms: Atoms, element: str, method: str = "geometry", **options) -> list:
    """Vacant lattice sites for ``element`` (see :mod:`gg.transform.voids`: methods geometry,
    reference, lattice)."""
    from gg.transform.voids import vacancy_sites as _vac  # pylint: disable=import-outside-toplevel

    ctx = _context(atoms)
    pos = _vac(ctx, {"method": method, **options}, element)
    return _group(ctx, [Site(np.asarray(p, float), "vacancy") for p in pos])


def sites_as_atoms(atoms: Atoms, sites: list, marker: str = "X") -> Atoms:
    """``atoms`` plus one marker atom per site (``X`` = ASE dummy atom), for visual inspection
    with ``ase gui``. Per-atom arrays ``site_kind`` / ``site_group`` are '' / -1 for real atoms."""
    out = atoms.copy()
    out.set_constraint()
    n0 = len(out)
    if sites:
        out += Atoms(marker * len(sites) if marker == "X" else [marker] * len(sites),
                     positions=[s.position for s in sites])
    kind = np.array([""] * n0 + [s.kind for s in sites], dtype="U16")
    group = np.array([-1] * n0 + [s.group for s in sites], int)
    out.new_array("site_kind", kind)
    out.new_array("site_group", group)
    return out


# ============================================================================ configurations
def _unique(structures, max_bond_ratio=1.2):
    from gg.utils_graph import get_unique_atoms  # pylint: disable=import-outside-toplevel

    return get_unique_atoms(structures, max_bond_ratio=max_bond_ratio) if structures else []


def vacancy_structures(atoms: Atoms, select, n: int = 1, max_structures: int = 50, seed: int = 0,
                       unique: bool = True) -> list:
    """Structures with ``n`` atoms of selection ``select`` removed (exhaustive for n = 1, seeded
    random draws otherwise); graph-unique unless ``unique=False``."""
    cand = Context(atoms).indices(select)
    if len(cand) < n:
        raise ValueError(f"selection has {len(cand)} atoms, cannot remove {n}")
    rng = np.random.default_rng(seed)
    combos = [(int(i),) for i in cand] if n == 1 else [
        tuple(sorted(rng.choice(cand, n, replace=False).tolist())) for _ in range(max_structures * 4)]
    out = []
    for combo in dict.fromkeys(combos):
        a = atoms.copy()
        ensure_ids(a)
        del a[list(combo)]
        out.append(a)
    out = _unique(out) if unique else out
    return out[:max_structures]


def dopant_structures(atoms: Atoms, select, dopant: str, n: int = 1, max_structures: int = 50,
                      seed: int = 0, unique: bool = True) -> list:
    """Structures with ``n`` atoms of selection ``select`` replaced by ``dopant`` (alloys, dopants)."""
    if dopant not in chemical_symbols:
        raise ValueError(f"'{dopant}' is not a chemical element")
    cand = Context(atoms).indices(select)
    if len(cand) < n:
        raise ValueError(f"selection has {len(cand)} atoms, cannot replace {n}")
    rng = np.random.default_rng(seed)
    combos = [(int(i),) for i in cand] if n == 1 else [
        tuple(sorted(rng.choice(cand, n, replace=False).tolist())) for _ in range(max_structures * 4)]
    out = []
    for combo in dict.fromkeys(combos):
        a = atoms.copy()
        ensure_ids(a)
        a.symbols[list(combo)] = dopant
        out.append(a)
    out = _unique(out) if unique else out
    return out[:max_structures]


def _adsorbate(ads: Union[str, Atoms]) -> Atoms:
    if isinstance(ads, Atoms):
        return ads.copy()
    if ads in chemical_symbols:
        return Atoms(ads)
    return molecule(ads)


def add_coverage(atoms: Atoms, adsorbate: Union[str, Atoms], n: int, sites: Optional[list] = None,
                 min_distance: float = 2.5, seed: int = 0, binding_index: int = 0, tag: int = -1,
                 max_tries: int = 200) -> Atoms:
    """Place ``n`` copies of ``adsorbate`` on randomly drawn (seeded) ``sites`` (default:
    :func:`find_sites`) at least ``min_distance`` apart. The molecule is oriented with its centre
    of mass along the site normal from the binding atom ``binding_index``."""
    sites = list(sites) if sites is not None else find_sites(atoms, element=_adsorbate(adsorbate)[binding_index].symbol)
    rng = np.random.default_rng(seed)
    for _ in range(max_tries):
        order = rng.permutation(len(sites))
        chosen = []
        for k in order:
            p = sites[k].position
            if all(np.linalg.norm(mic_vectors(atoms, p, sites[c].position[None])[0]) >= min_distance for c in chosen):
                chosen.append(k)
            if len(chosen) == n:
                break
        if len(chosen) == n:
            break
    else:
        raise ValueError(f"cannot place {n} adsorbates {min_distance} A apart on {len(sites)} sites")
    out = atoms.copy()
    ensure_ids(out)
    for k in chosen:
        mol = _adsorbate(adsorbate)
        s = sites[k]
        mol.positions -= mol.positions[binding_index]
        if len(mol) > 1:
            com = mol.get_center_of_mass()
            if np.linalg.norm(com) > 1e-6:
                mol.rotate(com, s.normal)
        mol.positions += s.position
        mol.set_tags(tag)
        out += mol
    ensure_ids(out)
    return out


def make_particle(element: str, shape: str = "octahedron", size: int = 3, **kw) -> Atoms:
    """Metal particle from :mod:`ase.cluster` (octahedron, icosahedron, decahedron, cuboctahedron)."""
    from ase import cluster  # pylint: disable=import-outside-toplevel

    if shape == "octahedron":
        return cluster.Octahedron(element, size, kw.get("cutoff", 0))
    if shape == "cuboctahedron":
        return cluster.Octahedron(element, size, kw.get("cutoff", (size - 1) // 2))
    if shape == "icosahedron":
        return cluster.Icosahedron(element, size)
    if shape == "decahedron":
        return cluster.Decahedron(element, size, kw.get("q", 1), kw.get("r", 0))
    raise ValueError(f"unknown particle shape '{shape}'")


def add_particle(slab: Atoms, particle: Atoms, height: float = 2.2, xy: Optional[Sequence[float]] = None,
                 tag: int = 0) -> Atoms:
    """Supported nanoparticle: ``particle`` placed with its lowest atoms ``height`` Angstrom above
    the slab, centred at fractional in-plane position ``xy`` (default cell centre). Raises if the
    particle overlaps its periodic image (lateral cell too small)."""
    p = particle.copy()
    p.cell, p.pbc = slab.cell, slab.pbc
    span = np.ptp(p.positions[:, :2], axis=0)
    lat = np.linalg.norm(slab.cell.array[:2, :2], axis=1)
    if np.any(span + 2.5 > lat):
        raise ValueError(f"particle ({span.round(1)} A) does not fit the lateral cell ({lat.round(1)} A)")
    xy = (0.5, 0.5) if xy is None else xy
    target = np.array([xy[0], xy[1], 0.0]) @ slab.cell.array
    p.positions += target - np.r_[p.positions[:, :2].mean(axis=0), 0.0]
    p.positions[:, 2] += slab.positions[:, 2].max() + height - p.positions[:, 2].min()
    p.set_tags(tag)
    out = slab.copy()
    ensure_ids(out)
    out += p
    ensure_ids(out)
    return out


def add_overlayer(slab: Atoms, film: Atoms, height: float = 2.2, max_strain: float = 0.05, tag: int = 0) -> Atoms:
    """Oxide (or any) overlayer: ``film`` with a commensurate in-plane cell is strained onto the
    slab cell (fractional in-plane coordinates kept) and stacked ``height`` Angstrom above it.
    Raises if the in-plane strain exceeds ``max_strain``; ``info['overlayer_strain']`` records it."""
    a_s, a_f = slab.cell.array[:2, :2], film.cell.array[:2, :2]
    strain = np.linalg.solve(a_f, a_s) - np.eye(2)
    eps = float(np.abs(strain).max())
    if eps > max_strain:
        raise ValueError(f"in-plane strain {eps:.3f} exceeds max_strain {max_strain}; build a commensurate supercell")
    f = film.copy()
    frac = f.get_scaled_positions(wrap=False)
    z = f.positions[:, 2] - f.positions[:, 2].min()
    f.cell = slab.cell
    f.positions = frac @ slab.cell.array
    f.positions[:, 2] = slab.positions[:, 2].max() + height + z
    f.set_tags(tag)
    f.set_constraint()
    out = slab.copy()
    ensure_ids(out)
    out += f
    ensure_ids(out)
    out.info["overlayer_strain"] = eps
    return out
