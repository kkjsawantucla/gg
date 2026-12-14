"""Interstitial voids and vacancy sites from a periodic Delaunay tessellation.

No lattice type is assumed: voids are circumcentres of the Delaunay tetrahedra of the *host* atoms
(periodic images included), merged when closer than ``merge_tol`` (an octahedral hole is the common
circumcentre of four tetrahedra; a vacancy is a cluster of circumcentres in a large cavity). Each
void keeps the point of largest clearance in its cluster and is characterised by

* ``clearance``: distance to the nearest host atom;
* ``coordination``: host atoms within ``clearance * (1 + shell_tol)`` (4 = tetrahedral,
  6 = octahedral, ...);
* ``enclosure``: distance between the void and the centroid of its coordinating atoms relative to
  the clearance; small values mean the void is surrounded (true interstitial), large values mean it
  sits above an open face (excluded by default);
* ``exposed``: whether host atoms cover it in a cone around the outward direction (same
  definition as atom exposure in :mod:`gg.selection`): ``exposed: false`` keeps subsurface and bulk
  voids only.

Site specification (``type: void`` or ``type: vacancy``)::

    to:
      type: void
      kind: any | tetrahedral | octahedral   # shortcut for coordination 4 / 6
      coordination: [4, 6]          # allowed coordination numbers (overrides kind)
      host: substrate               # atoms that form voids (default: substrate or all)
      within: <selection>           # every coordinating atom must belong to it (region filter)
      exposed: false                # true / false / null (no filter)
      direction: z                  # outward direction for the exposure test (or radial)
      min_clearance: 0.0            # Angstrom
      max_clearance: 3.5
      merge_tol: 0.6
      shell_tol: 0.2
      max_enclosure: 0.5
      fit: null                     # require clearance >= fit * (r_new + r_host)

``type: vacancy`` finds empty lattice sites without a reference lattice. Candidates are the
Delaunay voids (``fit: 0.85``: the new atom fits with nearly bulk-like distances) plus
*sublattice-completion* positions (``p_i - v`` for nearest like-like vectors ``v``; these also cover
the outermost layer, which has no enclosing tetrahedra). A candidate is kept only if its first
neighbour shell (per element: count within 1.25 x the nearest distance and the nearest distance)
matches that of an existing atom of ``like`` (default: the inserted element) within ``like_tol``
atoms and ``like_dist_tol`` Angstrom. This separates vacancies from intrinsic interstitial holes of
the same size (e.g. the empty cubes of fluorite) and works on surfaces and distorted lattices.
"""

import numpy as np
from ase.data import chemical_symbols, covalent_radii
from scipy.spatial import Delaunay, QhullError, cKDTree
from gg.selection import Context, mic_vectors
from gg.transform.placement import radius, register_site_type

_DEFAULTS = {"merge_tol": 0.6, "shell_tol": 0.2, "max_enclosure": 0.5, "min_clearance": 0.0,
             "max_clearance": 3.5, "direction": "z", "cone": 75.0}


def _extended(atoms, idx):
    pos = atoms.positions[idx]
    pbc = np.asarray(atoms.pbc, bool)
    shifts = np.array(np.meshgrid(*[[-1, 0, 1] if p else [0] for p in pbc], indexing="ij")).reshape(3, -1).T
    ext = (pos[None, :, :] + (shifts @ atoms.cell.array)[:, None, :]).reshape(-1, 3)
    owner = np.tile(idx, len(shifts))
    return ext, owner


def _circumcenters(points, simplices):
    a = points[simplices[:, 0]]
    m = points[simplices[:, 1:]] - a[:, None, :]  # (n, 3, 3)
    rhs = 0.5 * np.einsum("nij,nij->ni", m, m)
    det = np.linalg.det(m)
    ok = np.abs(det) > 1e-8
    c = np.full((len(simplices), 3), np.nan)
    c[ok] = a[ok] + np.linalg.solve(m[ok], rhs[ok][..., None])[..., 0]
    return c


def find_voids(ctx: Context, spec: dict) -> list:
    """List of dicts ``{position, clearance, coordination, members, enclosure, exposed}``."""
    opts = dict(_DEFAULTS)
    opts.update(spec)
    atoms = ctx.atoms
    host = ctx.mask(opts["host"]) if "host" in opts else ctx.default_within()
    ignore = list(opts.get("_ignore", ()))
    host[ignore] = False
    idx = np.flatnonzero(host)
    if len(idx) < 4:
        return []
    ext, owner = _extended(atoms, idx)
    try:
        tri = Delaunay(ext)
    except QhullError:
        tri = Delaunay(ext, qhull_options="QJ")
    cen = _circumcenters(ext, tri.simplices)
    cen = cen[np.all(np.isfinite(cen), axis=1)]
    # keep centres that belong to the central cell (periodic) / the host's extent (open)
    pbc = np.asarray(atoms.pbc, bool)
    frac = np.linalg.solve(atoms.cell.array.T, cen.T).T if pbc.any() else None
    keep = np.ones(len(cen), bool)
    if pbc.any():
        keep &= np.all((frac[:, pbc] >= -1e-9) & (frac[:, pbc] < 1 - 1e-9), axis=1)
    lo, hi = atoms.positions[idx].min(axis=0), atoms.positions[idx].max(axis=0)
    for ax in range(3):
        if not pbc[ax]:
            keep &= (cen[:, ax] >= lo[ax] - 0.5) & (cen[:, ax] <= hi[ax] + 0.5)
    cen = cen[keep]
    tree = cKDTree(ext)
    d0, _ = tree.query(cen)
    keep = (d0 >= opts["min_clearance"]) & (d0 <= opts["max_clearance"])
    cen, d0 = cen[keep], d0[keep]
    # merge: greedily keep the point of largest clearance, absorb neighbours within merge_tol
    order = np.argsort(-d0, kind="stable")
    taken = np.zeros(len(cen), bool)
    reps = []
    ctree = cKDTree(cen) if len(cen) else None
    for k in order:
        if taken[k]:
            continue
        near = ctree.query_ball_point(cen[k], opts["merge_tol"])
        taken[near] = True
        reps.append(k)
    radii = covalent_radii[atoms.numbers]
    voids = []
    cos_cone = np.cos(np.radians(opts["cone"]))
    for k in reps:
        p, d = cen[k], d0[k]
        members_ext = tree.query_ball_point(p, d * (1 + opts["shell_tol"]))
        members = sorted(set(int(owner[m]) for m in members_ext))
        centroid = ext[members_ext].mean(axis=0)
        enclosure = float(np.linalg.norm(centroid - p) / d)
        # exposure of the void: a host atom within reach inside the outward cone covers it
        if opts["direction"] == "radial":
            out = p - atoms.positions[idx].mean(axis=0)
            out = out / max(np.linalg.norm(out), 1e-9)
        else:
            out = np.zeros(3)
            out[{"x": 0, "y": 1, "z": 2}[opts["direction"].lstrip("+-")]] = -1.0 if opts["direction"].startswith("-") else 1.0
        reach = tree.query_ball_point(p, 1.75 * (d + float(np.max(radii[idx]))))
        vec = ext[reach] - p
        nv = np.linalg.norm(vec, axis=1)
        covered = np.any((vec @ out) >= cos_cone * np.maximum(nv, 1e-9))
        voids.append({"position": p, "clearance": float(d), "coordination": len(members_ext),
                      "members": members, "enclosure": enclosure, "exposed": not covered})
    return voids


def _shell(symbols, dists, scale):
    """``{element: (count, nearest distance)}`` within ``scale`` x the nearest-neighbour distance."""
    if len(dists) == 0:
        return {}
    lim = scale * dists.min()
    out = {}
    for sym, d in zip(symbols, dists):
        if d <= lim:
            n, dmin = out.get(sym, (0, np.inf))
            out[sym] = (n + 1, min(dmin, float(d)))
    return out


def _shell_match(env, refs, tol, dist_tol):
    for ref in refs:
        if set(ref) == set(env) and all(
                abs(ref[k][0] - env[k][0]) <= tol and abs(ref[k][1] - env[k][1]) <= dist_tol for k in ref):
            return True
    return False


def like_filter(ctx: Context, positions: list, like, ignore=(), scale: float = 1.25, tol: int = 1,
                dist_tol: float = 0.2) -> list:
    """Keep positions whose first neighbour shell matches the shell of an atom of selection ``like``
    (an element symbol or a selection). The shell is, per element, the number of atoms within
    ``scale`` x the nearest distance and the nearest distance itself; counts may differ by ``tol``
    and nearest distances by ``dist_tol``. Separates vacancies from intrinsic interstitial holes of
    the same size, on any lattice and at surfaces (where shells are truncated)."""
    if not positions:
        return []
    spec = {"element": like} if isinstance(like, str) and like in chemical_symbols else like
    keep_atoms = np.ones(ctx.n, bool)
    keep_atoms[list(ignore)] = False
    symbols = np.array(ctx.atoms.get_chemical_symbols())
    refs = []
    for i in ctx.indices(spec):
        if not keep_atoms[i]:
            continue
        mask = keep_atoms.copy()
        mask[i] = False
        refs.append(_shell(symbols[mask], ctx.distances[i, mask], scale))
    out = []
    for p in positions:
        d = np.linalg.norm(mic_vectors(ctx.atoms, p, ctx.atoms.positions[keep_atoms]), axis=1)
        if _shell_match(_shell(symbols[keep_atoms], d, scale), refs, tol, dist_tol):
            out.append(p)
    return out


def _filter(ctx, spec, voids, element):
    kinds = {"tetrahedral": [4], "octahedral": [6], "any": None}
    coord = spec.get("coordination", kinds.get(spec.get("kind", "any")))
    if isinstance(coord, int):
        coord = [coord]
    within = ctx.mask(spec["within"]) if "within" in spec else None
    out = []
    for v in voids:
        if coord is not None and v["coordination"] not in coord:
            continue
        if v["coordination"] < spec.get("min_coordination", 3):
            continue
        if v["enclosure"] > spec.get("max_enclosure", _DEFAULTS["max_enclosure"]):
            continue
        if spec.get("exposed") is not None and v["exposed"] != bool(spec["exposed"]):
            continue
        if within is not None and not all(within[m] for m in v["members"]):
            continue
        if spec.get("fit") is not None and element is not None:
            need = spec["fit"] * (radius(element) + np.mean(covalent_radii[ctx.atoms.numbers[v["members"]]]))
            if v["clearance"] < need:
                continue
        out.append(v["position"])
    return out


def _sites(ctx, spec, element, ignore):
    pos = _filter(ctx, spec, find_voids(ctx, {**spec, "_ignore": ignore}), element)
    if spec.get("like") is not None:
        pos = like_filter(ctx, pos, spec["like"], ignore, spec.get("like_scale", 1.25), spec.get("like_tol", 1),
                          spec.get("like_dist_tol", 0.2))
    return pos


@register_site_type("void")
def void_sites(ctx: Context, spec: dict, element=None, ignore=(), labels=None) -> list:
    """Interstitial voids (tetrahedral, octahedral, general)."""
    return _sites(ctx, spec, element, ignore)


def completion_candidates(ctx: Context, like, ignore=(), shell: float = 1.15, occupied: float = 0.6) -> list:
    """Sublattice completion: ``p_i + v`` for every atom ``i`` of selection ``like`` and every vector
    ``v`` from ``i`` to another ``like`` atom within ``shell`` x the shortest like-like distance,
    keeping unoccupied positions (no atom within ``occupied`` x that distance). Finds missing
    lattice sites that are not enclosed (e.g. in the outermost layer) without a reference lattice."""
    spec = {"element": like} if isinstance(like, str) and like in chemical_symbols else like
    keep = np.ones(ctx.n, bool)
    keep[list(ignore)] = False
    idx = [i for i in ctx.indices(spec) if keep[i]]
    if len(idx) < 2:
        return []
    d = ctx.distances[np.ix_(idx, idx)].copy()
    np.fill_diagonal(d, np.inf)
    dmin = d.min()
    if not np.isfinite(dmin):
        return []
    pos = ctx.atoms.positions
    others = pos[keep]
    # a vacancy lies inside the host's extent along non-periodic directions (no lattice extrapolation
    # into the vacuum: that would be an adsorption site, not a vacancy)
    lo, hi = others.min(axis=0) - 0.25, others.max(axis=0) + 0.25
    open_axes = ~np.asarray(ctx.atoms.pbc, bool)
    cands = []
    for a, i in enumerate(idx):
        nbs = [idx[b] for b in np.flatnonzero(d[a] <= shell * dmin)]
        if not nbs:
            continue
        vec = mic_vectors(ctx.atoms, pos[i], pos[nbs])
        for v in vec:
            p = pos[i] - v  # the image of neighbour k through i
            if np.any((p[open_axes] < lo[open_axes]) | (p[open_axes] > hi[open_axes])):
                continue
            if np.linalg.norm(mic_vectors(ctx.atoms, p, others), axis=1).min() > occupied * dmin:
                cands.append(p)
    out = []
    groups = []  # cluster candidates closer than dmin / 2 (distorted lattices) and average them
    for p in cands:
        for g in groups:
            v = mic_vectors(ctx.atoms, g[0], [p])[0]
            if np.linalg.norm(v) < 0.5 * dmin:
                g.append(g[0] + v)
                break
        else:
            groups.append([p])
    return [np.mean(g, axis=0) for g in groups]


def _fits(ctx, p, element, fit, ignore):
    keep = np.ones(ctx.n, bool)
    keep[list(ignore)] = False
    d = np.linalg.norm(mic_vectors(ctx.atoms, p, ctx.atoms.positions[keep]), axis=1)
    nearest = ctx.atoms.numbers[keep][d <= d.min() * 1.2]
    return d.min() >= fit * (radius(element) + np.mean(covalent_radii[nearest]))


@register_site_type("vacancy")
def vacancy_sites(ctx: Context, spec: dict, element=None, ignore=(), labels=None) -> list:
    """Empty lattice sites: voids (and sublattice-completion positions) in which ``element`` fits
    with bulk-like distances and whose neighbour shell looks like that of an existing ``like`` atom
    (default: the same element)."""
    spec = {"fit": 0.85, "min_coordination": 3, "max_enclosure": 0.8, "merge_tol": 1.0,
            "like": element, **spec}
    voids = _filter(ctx, spec, find_voids(ctx, {**spec, "_ignore": ignore}), element)
    if spec.get("like") is None:
        return voids
    pos = []
    if spec.get("completion", True):  # exact lattice positions take precedence over circumcentres
        pos = [p for p in completion_candidates(ctx, spec["like"], ignore)
               if element is None or _fits(ctx, p, element, spec["fit"], ignore)]
    for p in voids:
        if all(np.linalg.norm(mic_vectors(ctx.atoms, p, [q])[0]) > spec["merge_tol"] for q in pos):
            pos.append(p)
    pos = like_filter(ctx, pos, spec["like"], ignore, spec.get("like_scale", 1.25), spec.get("like_tol", 1),
                      spec.get("like_dist_tol", 0.2))
    return pos
