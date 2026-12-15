"""Site generators and geometric placement operators for transformations.

A *site* is a candidate position for an atom. Generators are registered in :data:`SITE_TYPES`
and selected by ``type`` in a site specification::

    to:
      type: adsorption           # surface top/bridge/hollow sites from graph cliques
      coordination: [1, 2, 3]    # 4 = four-fold hollow (chord-free 4-cycles)
      surface: <selection>       # atoms that may form the site (default: exposed substrate)
      near: {atom: O, max: 3.5}  # only sites within this distance of a pattern atom
      min_distance: 0.0          # extra absolute clearance (Angstrom) to every other atom
      bond_scale: 1.0            # target distance = bond_scale * (r_cov(new) + r_cov(site atom))
      height: null               # fixed height above the site instead of the bond-length rule

    to: {type: custom, positions: [[0.5, 0.5, 0.6]], fractional: true}

Every placement is checked for clearance against all atoms that are not moving:
``d >= (1 - contact_error) * (r_i + r_j)`` and ``d >= min_distance`` (periodic images included).
"""

from typing import Callable, Optional
import numpy as np
from ase.data import atomic_numbers, covalent_radii
from gg.graph import edge_vectors
from gg.selection import Context, edge_vector, mic_vectors

SITE_TYPES = {}


def register_site_type(name: str):
    """Decorator: register ``fn(ctx, spec, element, ignore, labels) -> list[np.ndarray]``."""

    def deco(fn: Callable):
        SITE_TYPES[name] = fn
        return fn

    return deco


def radius(element) -> float:
    return float(covalent_radii[atomic_numbers[element] if isinstance(element, str) else element])


def clearance_ok(ctx: Context, position, element, ignore=(), contact_error: float = 0.3,
                 min_distance: float = 0.0) -> bool:
    """True if an atom ``element`` at ``position`` keeps clear of every atom not in ``ignore``."""
    atoms = ctx.atoms
    keep = np.ones(len(atoms), bool)
    keep[list(ignore)] = False
    if not keep.any():
        return True
    vec = mic_vectors(atoms, position, atoms.positions[keep])
    d = np.linalg.norm(vec, axis=1)
    lim = np.maximum((1.0 - contact_error) * (radius(element) + covalent_radii[atoms.numbers[keep]]),
                     min_distance)
    return bool(np.all(d >= lim))


def default_direction(ctx: Context, position=None) -> np.ndarray:
    """Outward direction: +z for slabs, radial for fully periodic-free clusters."""
    atoms = ctx.atoms
    if position is not None and not np.any(atoms.pbc):
        v = np.asarray(position) - atoms.positions.mean(axis=0)
        if np.linalg.norm(v) > 1e-6:
            return v / np.linalg.norm(v)
    return np.array([0.0, 0.0, 1.0])


def free_direction(ctx: Context, members, ignore=()) -> np.ndarray:
    """Direction pointing away from the graph neighbours of ``members`` (excluding ``ignore``):
    the normalised sum of neighbour->member vectors. Falls back to :func:`default_direction`."""
    g = ctx.graph
    members = list(members)
    center = site_center(ctx, members)
    total = np.zeros(3)
    skip = set(members) | set(ignore)
    for m in members:
        for n in g.neighbors(m):
            if n not in skip:  # every bonded image counts (small periodic cells)
                total -= edge_vectors(g, m, n).sum(axis=0)
    ref = default_direction(ctx, center)
    if np.linalg.norm(total) < 1e-6:
        return ref
    total /= np.linalg.norm(total)
    if len(members) >= 3:  # for hollow sites use the plane normal, oriented like ``total``
        pts = member_positions(ctx, members)
        _, _, vt = np.linalg.svd(pts - pts.mean(axis=0))
        n = vt[-1]
        if np.linalg.norm(n) > 0:
            return n if n @ total >= 0 else -n
    return total


def member_positions(ctx: Context, members) -> np.ndarray:
    """Unwrapped positions of ``members`` around the first one (graph edge vectors when the
    members are bonded to it, which is the case for cliques; minimum image otherwise)."""
    atoms, g = ctx.atoms, ctx.graph
    members = list(members)
    ref = atoms.positions[members[0]]
    if all(g.has_edge(members[0], m) for m in members[1:]):
        return np.array([ref] + [ref + edge_vector(g, members[0], m) for m in members[1:]])
    return ref + mic_vectors(atoms, ref, atoms.positions[members])


def site_center(ctx: Context, members) -> np.ndarray:
    """Centroid of ``members`` with minimum-image unwrapping around the first one."""
    return member_positions(ctx, members).mean(axis=0)


def periodic_surface_cliques(ctx: Context, surface: np.ndarray, sizes) -> list:
    """``[(members, positions)]`` of top (1), bridge (2), hollow (3: triangles) and fourfold
    (4: chord-free squares) groups of surface atoms, periodic images included.

    Nodes are (atom, lattice shift) pairs of :func:`gg.graph.periodic_multigraph`, and groups are
    distinct up to a lattice translation. In small cells a pair bonded through two images gives
    two bridges, and rings that only close by wrapping around the cell are not hollows.
    ``positions`` are the unwrapped member positions. Order: by size, then lexicographic, which
    for cells without multi-image bonds is the historical :func:`surface_cliques` order.
    """
    from gg.graph import periodic_multigraph  # pylint: disable=import-outside-toplevel

    atoms, cell = ctx.atoms, ctx.atoms.cell.array
    surf = set(int(i) for i in surface)
    zero = (0, 0, 0)
    out = {1: [], 2: [], 3: [], 4: []}
    if 1 in sizes:
        out[1] = [((i,), atoms.positions[[i]]) for i in sorted(surf)]
    if {2, 3, 4} & set(sizes):
        mg = periodic_multigraph(atoms, max_bond_ratio=ctx.max_bond_ratio, max_bond=ctx.max_bond)
        nbrs = {i: set() for i in surf}  # node (i, 0) -> bonded nodes (j, shift)
        for i, j, key in mg.edges(keys=True):
            if i in surf and j in surf:
                nbrs[i].add((j, tuple(key)))
                nbrs[j].add((i, tuple(-k for k in key)))

        def rel(n, origin):  # node n as seen from node origin
            return n[0], tuple(int(v) for v in np.subtract(n[1], origin[1]))

        def bonded(n1, n2):
            return rel(n2, n1) in nbrs[n1[0]]

        def canon(nodes):  # group up to a lattice translation
            return min(tuple(sorted(rel(n, o) for n in nodes)) for o in nodes)

        def place(nodes):
            return np.array([atoms.positions[x] + np.asarray(sx) @ cell for x, sx in nodes])

        seen = set()

        def emit(size, nodes, check=None):
            key = canon(nodes)
            if key in seen:
                return
            pts = place(nodes)
            if check is None or check(pts):
                seen.add(key)
                out[size].append((tuple(x for x, _ in nodes), pts))

        for a in sorted(surf):
            A = (a, zero)
            nb = sorted(nbrs[a])
            if 2 in sizes:
                for n in nb:
                    emit(2, [A, n])
            if 3 in sizes:
                for k, nb1 in enumerate(nb):
                    for nb2 in nb[k + 1:]:
                        if bonded(nb1, nb2):
                            emit(3, [A, nb1, nb2], _planar_triangle)
            if 4 in sizes:
                for k, nb1 in enumerate(nb):
                    for nb3 in nb[k + 1:]:
                        if bonded(nb1, nb3):
                            continue
                        for c_rel in sorted(nbrs[nb1[0]]):
                            c = (c_rel[0], tuple(int(v) for v in np.add(c_rel[1], nb1[1])))
                            if c == A or c in (nb1, nb3) or not bonded(c, nb3) or bonded(c, A):
                                continue
                            emit(4, [A, nb1, c, nb3])
    return [item for size in (1, 2, 3, 4) if size in sizes for item in out[size]]


def surface_cliques(ctx: Context, surface: np.ndarray, sizes) -> list:
    """Member indices of :func:`periodic_surface_cliques` (historical interface)."""
    return [members for members, _ in periodic_surface_cliques(ctx, surface, sizes)]


def _planar_triangle(pts, tol=0.05):
    return np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0])) > tol


def _not_collinear(ctx, members, tol=0.05):
    p = member_positions(ctx, members)
    return np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) > tol


def _default_surface(ctx: Context):
    if "surface" in ctx.named:
        return ctx.mask("surface")
    return ctx.mask({"depth": 1})


@register_site_type("adsorption")
def adsorption_sites(ctx: Context, spec: dict, element, ignore=(), labels=None) -> list:
    """Adsorption positions above graph cliques of surface atoms (no lattice type assumed)."""
    sizes = spec.get("coordination", [1, 2, 3])
    sizes = [sizes] if isinstance(sizes, int) else list(sizes)
    surface = ctx.mask(spec["surface"]) if "surface" in spec else _default_surface(ctx)
    surface[list(ignore)] = False
    scale = float(spec.get("bond_scale", 1.0))
    positions = []
    for members, pts in periodic_surface_cliques(ctx, np.flatnonzero(surface), sizes):
        center = pts.mean(axis=0)
        normal = free_direction(ctx, members, ignore)
        if spec.get("height") is not None:
            h = float(spec["height"])
        else:
            bond = scale * (radius(element) + np.mean(covalent_radii[ctx.atoms.numbers[list(members)]]))
            rho = np.mean(np.linalg.norm(pts - center, axis=1))
            h = np.sqrt(max(bond ** 2 - rho ** 2, (0.5 * bond) ** 2))
        positions.append(center + h * normal)
    return positions


@register_site_type("custom")
def custom_sites(ctx: Context, spec: dict, element=None, ignore=(), labels=None) -> list:
    """User-defined positions (Cartesian, or fractional with ``fractional: true``)."""
    pos = np.atleast_2d(np.asarray(spec["positions"], float))
    if spec.get("fractional", False):
        pos = pos @ ctx.atoms.cell.array
    return list(pos)


def generate_sites(ctx: Context, spec: dict, element, ignore=(), contact_error: float = 0.3,
                   cache: Optional[dict] = None) -> list:
    """All valid positions for ``element`` described by ``spec`` (filtered by ``near``/``far``
    windows around pattern atoms and by clearance); deterministic order.

    Site types whose function has ``uses_ignore = False`` (voids, vacancies) are generated from the
    full structure (the moving atoms still define the lattice) and the moving atoms are only ignored
    in the clearance test; their raw positions are then reusable across moving atoms (``cache``)."""
    kind = spec.get("type", "adsorption")
    if kind not in SITE_TYPES:
        raise ValueError(f"Unknown site type '{kind}'. Known: {sorted(SITE_TYPES)}")
    fn = SITE_TYPES[kind]
    raw_ignore = tuple(sorted(ignore)) if getattr(fn, "uses_ignore", True) else ()
    key = (id(spec), str(element), raw_ignore)
    if cache is not None and key in cache:
        positions = list(cache[key])
    else:
        positions = fn(ctx, spec, element, raw_ignore, ctx.labels)
        if cache is not None:
            cache[key] = list(positions)
    for key, inside in (("near", True), ("far", False)):
        if key not in spec:
            continue
        windows = spec[key] if isinstance(spec[key], list) else [spec[key]]
        for win in windows:
            ref = ctx.indices(win["atom"] if str(win["atom"]).startswith("@") or isinstance(win["atom"], dict)
                              else "@" + win["atom"])
            if len(ref) == 0 or not positions:
                return []
            lo, hi = win.get("min", 0.0) or 0.0, win.get("max", np.inf)
            d = np.array([np.linalg.norm(mic_vectors(ctx.atoms, p, ctx.atoms.positions[ref]), axis=1).min()
                          for p in positions])
            positions = [p for p, dd in zip(positions, d) if (lo <= dd <= hi) == inside]
    min_d = float(spec.get("min_distance", 0.0))
    ce = float(spec.get("contact_error", contact_error))
    return [p for p in positions if clearance_ok(ctx, p, element, ignore, ce, min_d)]


def random_unit_vectors(rng: np.random.Generator, n: int, axis=None, cone: float = 180.0) -> np.ndarray:
    """``n`` random unit vectors, uniform on the sphere cap of half-angle ``cone`` around ``axis``."""
    cos_min = np.cos(np.radians(cone))
    z = rng.uniform(cos_min, 1.0, n)
    phi = rng.uniform(0, 2 * np.pi, n)
    s = np.sqrt(1 - z ** 2)
    v = np.stack([s * np.cos(phi), s * np.sin(phi), z], axis=1)
    if axis is None:
        return v
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    # rotation taking +z to a
    zv = np.array([0.0, 0.0, 1.0])
    c = zv @ a
    if c > 1 - 1e-12:
        return v
    if c < -1 + 1e-12:
        return -v
    k = np.cross(zv, a)
    k /= np.linalg.norm(k)
    sa = np.sqrt(1 - c ** 2)
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    rot = np.eye(3) + sa * kx + (1 - c) * kx @ kx
    return v @ rot.T


def bonded_positions(ctx: Context, target: int, element, rng: np.random.Generator, length=None,
                     direction="free", ignore=(), contact_error: float = 0.3, cone: float = 75.0,
                     n_trials: int = 48, bond_scale: float = 1.0) -> list:
    """Clear positions at bonding distance from atom ``target`` for an atom ``element``.

    ``direction``: ``free`` (around the direction away from the target's other neighbours),
    ``any`` (whole sphere), ``toward:@X`` / ``away:@X`` (around the direction to/from atom X) or an
    explicit vector. Directions are drawn from ``rng`` inside a cone of ``cone`` degrees; the axis
    itself is tried first. Returns the valid positions in trial order.
    """
    atoms = ctx.atoms
    if length is None:
        length = bond_scale * (radius(element) + covalent_radii[atoms.numbers[target]])
    origin = atoms.positions[target]
    if isinstance(direction, str) and direction == "any":
        axis, cone = None, 180.0
    elif isinstance(direction, str) and direction == "free":
        axis = free_direction(ctx, [target], ignore)
    elif isinstance(direction, str) and (direction.startswith("toward:") or direction.startswith("away:")):
        sign = 1.0 if direction.startswith("toward:") else -1.0
        ref = ctx.indices(direction.split(":", 1)[1])
        vec = mic_vectors(atoms, origin, atoms.positions[ref]).mean(axis=0)
        axis = sign * vec / np.linalg.norm(vec)
    else:
        axis = np.asarray(direction, float)
        axis = axis / np.linalg.norm(axis)
    dirs = random_unit_vectors(rng, n_trials, axis, cone)
    if axis is not None:
        dirs = np.vstack([axis, dirs])
    ign = set(ignore)
    out = []
    for u in dirs:
        p = origin + length * u
        if clearance_ok(ctx, p, element, ign, contact_error):
            out.append(p)
    return out
