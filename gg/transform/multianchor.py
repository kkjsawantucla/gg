"""Generalised multi-anchor placement of rigid molecular fragments on periodic structures.

Problem. A fragment has anchor atoms ``(a_1..a_n)``; the structure offers surface *sites* (cliques of
surface atoms: top, bridge, hollow, four-fold; periodic images included). A placement is an injective
assignment ``a_k -> (site s_k, lattice image L_k)`` plus a rigid pose of the fragment. The target
position of anchor ``k`` is ``T_k = center(s_k) + L_k + h_k * normal(s_k)`` (``h_k`` from the bond-length
rule of :func:`gg.transform.placement.adsorption_sites` or a fixed ``distance``).

Algorithm (see ``docs/source/molecular_placement.rst`` for the full description):

1. **Cached site geometry.** :class:`SiteSet` enumerates the sites once per structure/selection and
   stores centres, normals and sizes in arrays (cached on the geometry).
2. **Pairwise compatibility.** For each anchor pair the molecular distance ``d_kl`` must match the
   distance between the target positions within ``|d_site - d_kl| <= pair_tolerance * d_kl`` (relative;
   the legacy ``add_ads_error``). Candidate nodes ``(site, image)`` for anchor ``l`` given an assigned
   node of anchor ``k`` are found with a KD-tree over the image-expanded target cloud (annulus query), so
   no Cartesian product over sites is formed.
3. **Consistent periodic images.** Images are *part of the node*: anchor ``l`` is placed at a specific
   lattice image relative to the root, and *every* other pair is tested with those images. Minimum image
   is never applied pairwise (that can give a globally inconsistent assignment). The root anchor is
   fixed to image 0, which removes translational duplicates exactly.
4. **Incremental constraint satisfaction.** Anchors are ordered root-first by domain size; a node must
   satisfy the window of every already assigned anchor (forward checking); budgets bound the search.
5. **Pose.** 1 anchor: orient the fragment (``up``/``sampled``/``random``); 2 anchors (or collinear):
   align the anchor axis with the target axis, midpoint-matched, free roll about the axis (``up`` /
   sampled grid); >= 3 non-collinear: Kabsch least-squares rigid alignment (proper rotation).
   Placements are rejected for anchor RMS residual > ``max_residual``, for pointing into the surface,
   and for atomic contacts (same criterion as the legacy ``AppendedContactChecker``).

Modes: :meth:`FragmentPlacer.sample_one`, :meth:`~FragmentPlacer.iter_placements` (lazy),
:meth:`~FragmentPlacer.enumerate` (all / unique), :meth:`~FragmentPlacer.batch`.

Proposal distributions (documented, not claimed uniform unless stated):

* ``sampling="uniform"`` (default for <= 2 anchors): the valid assignments are enumerated first (cheap,
  no geometry), one is drawn uniformly among those that survive pose/contact checks (draw without
  replacement), then one valid pose uniformly. Same distribution as the retired lazy ``Add``/``AddBi``
  over (anchor variant, site/site-pair).
* ``sampling="dfs"`` (default for >= 3 anchors): randomised depth-first search; root uniform, each
  subsequent anchor uniform among the compatible nodes. **Not uniform** over assignments (it weights
  an assignment by the inverse branching along its path, and by restarts after dead ends); it is
  cheap and always bounded by the budget.
"""

import time
from dataclasses import dataclass, field
from itertools import product
from typing import Iterator, Optional, Sequence
import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.geometry import get_distances, minkowski_reduce
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from gg.selection import Context, ensure_ids
from gg.transform.fragments import Fragment, FragmentError, anchor_rank
from gg.transform.placement import (free_direction, periodic_surface_cliques, radius)


class PlacementError(RuntimeError):
    """No valid placement exists / the request is geometrically impossible."""


@dataclass
class SearchBudget:
    """Explicit computational budget of a placement search."""

    max_nodes: Optional[int] = 200_000   # candidate (site, image) nodes examined
    max_candidates: Optional[int] = None  # valid placements produced
    max_seconds: Optional[float] = None


@dataclass
class Placement:
    """One valid rigid placement of a fragment (all indices refer to the *input* structure)."""

    positions: np.ndarray            # (n_fragment_atoms, 3) Cartesian
    anchor_atoms: tuple              # fragment atom indices
    sites: tuple                     # site ids in the SiteSet
    site_members: tuple              # tuple of tuples of atom indices of the host atoms
    site_sizes: tuple
    shifts: tuple                    # lattice image of each site's target relative to the root (int triples)
    targets: np.ndarray              # (n_anchor, 3) target anchor positions
    residual_rms: float
    residual_max: float
    method: str                      # "mono" | "axis" | "kabsch"
    pose: int = 0                    # pose index within the assignment (roll / orientation sample)
    key: tuple = ()                  # periodic- and symmetry-reduced assignment key
    strain: Optional[dict] = None    # flexible placement: max relative bond / bond-angle (1-3) change

    @property
    def denticity(self) -> int:
        return len(self.anchor_atoms)

    def record(self, fragment: Fragment, ids: Optional[np.ndarray] = None,
               symbols: Optional[Sequence[str]] = None) -> dict:
        """JSON-serialisable provenance (atom indices -> persistent ids when ``ids`` is given; ``symbols``
        of the input structure give the host elements of every site)."""
        def pid(i):
            return int(ids[i]) if ids is not None else int(i)
        return {
            "fragment": fragment.name, "denticity": self.denticity, "method": self.method, "pose": self.pose,
            "assignment_key": _jsonable(self.key),
            "anchors": [{"atom": fragment.labels[a], "site_atoms": [pid(i) for i in m], "site_size": int(s),
                         "site_elements": sorted({symbols[i] for i in m}) if symbols is not None else None,
                         "site": int(sid), "image": [int(x) for x in sh]}
                        for a, m, s, sid, sh in zip(self.anchor_atoms, self.site_members, self.site_sizes,
                                                    self.sites, self.shifts)],
            "residual_rms": float(self.residual_rms), "residual_max": float(self.residual_max),
            "strain": None if self.strain is None else {k: float(v) for k, v in self.strain.items()},
        }


def _jsonable(x):
    if isinstance(x, (tuple, list)):
        return [_jsonable(i) for i in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


# ----------------------------------------------------------------------------- rigid-body maths
def rotation_between(u, v) -> np.ndarray:
    """Proper rotation taking direction ``u`` onto ``v``."""
    u = np.asarray(u, float) / np.linalg.norm(u)
    v = np.asarray(v, float) / np.linalg.norm(v)
    c = float(u @ v)
    if c > 1 - 1e-12:
        return np.eye(3)
    if c < -1 + 1e-12:
        perp = np.cross(u, [1.0, 0, 0] if abs(u[0]) < 0.9 else [0, 1.0, 0])
        perp /= np.linalg.norm(perp)
        return 2 * np.outer(perp, perp) - np.eye(3)
    k = np.cross(u, v)
    s = np.linalg.norm(k)
    k /= s
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + s * kx + (1 - c) * kx @ kx


def rotation_about(axis, angle: float) -> np.ndarray:
    u = np.asarray(axis, float) / np.linalg.norm(axis)
    kx = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(angle) * kx + (1 - np.cos(angle)) * kx @ kx


def kabsch(mobile: np.ndarray, target: np.ndarray):
    """Least-squares proper rotation ``R`` and translation ``t`` with ``mobile @ R.T + t ~ target``;
    returns ``(R, t, rms, max_dev)``. Requires >= 3 non-collinear points for a unique ``R``."""
    cm, ct = mobile.mean(axis=0), target.mean(axis=0)
    h = (mobile - cm).T @ (target - ct)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T)) or 1.0
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    t = ct - r @ cm
    dev = np.linalg.norm(mobile @ r.T + t - target, axis=1)
    return r, t, float(np.sqrt(np.mean(dev ** 2))), float(dev.max())


# ----------------------------------------------------------------------------- site geometry
class SiteSet:
    """Cached array form of the adsorption sites of one structure and selection."""

    def __init__(self, ctx: Context, surface: np.ndarray, sizes: Sequence[int], ignore=()):
        self.ctx = ctx
        cl = periodic_surface_cliques(ctx, np.flatnonzero(surface), list(sizes))
        self.members = [m for m, _ in cl]
        n = len(cl)
        self.center = np.zeros((n, 3))
        self.normal = np.zeros((n, 3))
        self.size = np.zeros(n, int)
        self.rho = np.zeros(n)
        self.mean_radius = np.zeros(n)
        self.elements = []
        self.sig = []   # site identity: member atoms + their unwrapped offsets (distinguishes images)
        num = ctx.atoms.numbers
        for k, (m, pts) in enumerate(cl):
            c = pts.mean(axis=0)
            self.center[k] = c
            self.normal[k] = free_direction(ctx, m, ignore)
            self.size[k] = len(m)
            self.rho[k] = np.mean(np.linalg.norm(pts - c, axis=1))
            self.sig.append((tuple(int(i) for i in m), tuple(float(x) + 0.0 for x in np.round((pts - pts[0]).ravel(), 2))))
            self.mean_radius[k] = np.mean(covalent_radii[num[list(m)]])
            self.elements.append(frozenset(ctx.atoms.get_chemical_symbols()[i] for i in m))

    def __len__(self):
        return len(self.members)

    def targets(self, element: str, scale: float = 1.0, height: Optional[float] = None) -> np.ndarray:
        """Anchor target positions above every site."""
        if height is not None:
            h = np.full(len(self), float(height))
        else:
            bond = scale * (radius(element) + self.mean_radius)
            h = np.sqrt(np.maximum(bond ** 2 - self.rho ** 2, (0.5 * bond) ** 2))
        return self.center + h[:, None] * self.normal


_SITE_CACHE: dict = {}


def site_set(atoms: Atoms, ctx: Context, surface_spec, sizes, ignore=(), cache: Optional[dict] = None) -> SiteSet:
    """Cached :class:`SiteSet` (keyed on geometry, cell, selection and sizes)."""
    store = _SITE_CACHE if cache is None else cache
    key = (atoms.positions.tobytes(), atoms.numbers.tobytes(), atoms.cell.array.tobytes(),
           tuple(atoms.pbc), repr(surface_spec), tuple(sizes), tuple(ignore))
    if key not in store:
        if len(store) > 32:
            store.clear()
        if surface_spec is None:
            surf = ctx.mask("surface") if "surface" in ctx.named else ctx.mask({"depth": 1})
        else:
            surf = ctx.mask(surface_spec)
        store[key] = SiteSet(ctx, surf, sizes, ignore)
    return store[key]


class _Cloud:
    """Image-expanded target cloud of one anchor kind, with a KD-tree."""

    def __init__(self, targets: np.ndarray, cell: np.ndarray, pbc, rmax: float, domain: np.ndarray):
        self.targets = targets
        self.domain = domain
        pbc = np.asarray(pbc, bool)
        ranges = [range(0, 1)] * 3
        if pbc.any():
            frac = targets @ np.linalg.inv(cell)
            spread = frac.max(axis=0) - frac.min(axis=0) if len(targets) else np.zeros(3)
            ranges = []
            for k in range(3):
                if not pbc[k]:
                    ranges.append(range(0, 1))
                    continue
                other = [j for j in range(3) if j != k]
                cross = np.linalg.norm(np.cross(cell[other[0]], cell[other[1]]))
                height = abs(np.linalg.det(cell)) / cross if cross > 1e-9 else np.inf
                nk = int(np.ceil(rmax / height + spread[k])) + 1
                ranges.append(range(-nk, nk + 1))
        self.shifts = np.array(list(product(*ranges)), int)
        self.shift_vec = self.shifts @ cell
        self.n_sites = len(targets)
        pts = (targets[:, None, :] + self.shift_vec[None, :, :]).reshape(-1, 3)
        self.tree = cKDTree(pts) if len(pts) else None
        zero = np.flatnonzero((self.shifts == 0).all(axis=1))
        self.zero = int(zero[0])
        self._lookup = {tuple(int(x) for x in sh): i for i, sh in enumerate(self.shifts)}

    def shift_index(self, triple) -> Optional[int]:
        return self._lookup.get(tuple(int(x) for x in triple))

    def position(self, site: int, shift_index: int) -> np.ndarray:
        return self.targets[site] + self.shift_vec[shift_index]

    def node_of(self, flat: int):
        return flat // len(self.shifts), flat % len(self.shifts)

    def near(self, point, lo: float, hi: float):
        """Flat node ids with ``lo <= |position - point| <= hi`` (in-domain only)."""
        if self.tree is None:
            return np.zeros(0, int), np.zeros(0)
        idx = np.asarray(self.tree.query_ball_point(point, hi), int)
        if len(idx) == 0:
            return idx, np.zeros(0)
        sites = idx // len(self.shifts)
        idx = idx[self.domain[sites]]
        if len(idx) == 0:
            return idx, np.zeros(0)
        sites = idx // len(self.shifts)
        sh = idx % len(self.shifts)
        pos = self.targets[sites] + self.shift_vec[sh]
        d = np.linalg.norm(pos - point, axis=1)
        keep = d >= lo
        return idx[keep], d[keep]


# ----------------------------------------------------------------------------- the placer
@dataclass
class AnchorRequest:
    """One anchor: which fragment atom, which sites."""

    atom: int
    coordination: tuple = (1, 2, 3)
    surface: object = None          # selection spec (default: exposed atoms)
    height: Optional[float] = None  # fixed height above the site centre
    scale: float = 1.0


def _stats() -> dict:
    return {"nodes": 0, "pruned_pair": 0, "assignments": 0, "rejected_residual": 0, "rejected_inward": 0,
            "rejected_contact": 0, "valid": 0, "truncated": False, "truncated_reason": None, "variants": 0,
            "degenerate": [], "time_first": None, "time_total": None}


class FragmentPlacer:
    """Enumerate / sample rigid placements of ``fragment`` on ``atoms`` (see module docstring).

    Args:
        atoms: structure (not modified).
        fragment: :class:`Fragment` or anything :meth:`Fragment.coerce` accepts.
        anchors: list of anchor specs, each ``{atom: label|index|element, site: {coordination, surface,
            height, scale}}``; ``None``: use the fragment's declared anchor sets filtered by ``denticity``
            with the common site spec ``site``.
        denticity: int or list of ints (with ``anchors=None``).
        site: common site spec for anchors without their own (``coordination``, ``surface``, ``height``
            or ``distance``, ``bond_scale``).
        named: named selections for site/surface specs.
        ignore: atom indices of ``atoms`` that are not part of the substrate (the fragment itself when it
            is relocated); they are neither sites nor contact partners.
        orientation: ``"up"`` | ``"sampled"`` | ``"random"`` (mono); roll for bi/collinear: ``"up"`` |
            ``"sampled"``. ``n_orient``: samples (azimuth for mono, roll for bi). ``cone``: tilt (deg).
        pair_metric: ``"center"`` (default, legacy-compatible: pairwise window on the distances between
            site centres, the final rms residual then reports the real mismatch of the anchor targets) or
            ``"target"`` (window on the anchor target positions including their heights).
        pair_tolerance: relative tolerance of pairwise anchor distances (legacy ``add_ads_error``).
        max_residual: RMS anchor residual (A) after the rigid fit. ``None``: no limit for <= 2 anchors
            (the pair window governs), 0.75 for >= 3.
        contact_error: overlap tolerance, ``d >= (1 - contact_error) (r_i + r_j)``.
        allow_inward: accept poses whose bulk points into the surface (default False).
        fixed: ``{anchor position k: (site atoms tuple, image)}`` anchors held on a given site.
        geometry: ``"rigid"`` (default) or ``"flexible"``: the rigid pose is refined by minimising the anchor
            residual against distance restraints of the template (bonds, bond angles, all other pairs); a placement
            is kept only if every bond changes by at most ``flex['max_bond_strain']`` (relative), every bond angle's
            1-3 distance by ``flex['max_angle_strain']`` and the final anchor RMS is ``<= flex['max_residual']``.
        flex: options of the flexible refinement (defaults ``max_bond_strain`` 0.08, ``max_angle_strain`` 0.12,
            ``max_residual`` 0.15 A, ``anchor_weight`` 25, ``refine_above`` 0.02 A, ``pre_cap`` 1.5 A).
        budget: :class:`SearchBudget`.
    """

    def __init__(self, atoms: Atoms, fragment, anchors: Optional[Sequence[dict]] = None,
                 denticity=None, site: Optional[dict] = None, named: Optional[dict] = None,
                 ignore: Sequence[int] = (), orientation: str = "up", n_orient: int = 6, cone: float = 60.0,
                 pair_tolerance: float = 0.5, max_residual: Optional[float] = None,
                 contact_error: float = 0.3, allow_inward: bool = False, geometry: str = "rigid", flex: Optional[dict] = None,
                 budget: Optional[SearchBudget] = None, max_bond_ratio: float = 1.2, max_bond: float = 0.0,
                 sampling: Optional[str] = None, cache: Optional[dict] = None,
                 exclude_keys: Sequence = (), min_extent: float = 0.0, pair_metric: str = "center"):
        if geometry not in ("rigid", "flexible"):
            raise ValueError("geometry must be 'rigid' or 'flexible'")
        self.geometry = geometry
        self.flex = {"max_bond_strain": 0.08, "max_angle_strain": 0.12, "max_residual": 0.15, "anchor_weight": 25.0,
                     "refine_above": 0.02, "pre_cap": 1.5}
        bad = set(flex or {}) - set(self.flex)
        if bad:
            raise ValueError(f"Unknown flex keys {sorted(bad)}; known: {sorted(self.flex)}")
        self.flex.update(flex or {})
        self.fragment = Fragment.coerce(fragment)
        self.full = atoms
        self.ignore = tuple(sorted(int(i) for i in ignore))
        keep = np.ones(len(atoms), bool)
        keep[list(self.ignore)] = False
        self.keep_index = np.flatnonzero(keep)          # substrate index -> input index
        self.sub = atoms if keep.all() else atoms[keep]
        self.named = named or {}
        self.ctx = Context(self.sub, named=self.named, max_bond_ratio=max_bond_ratio, max_bond=max_bond)
        self.orientation, self.n_orient, self.cone = orientation, int(n_orient), float(cone)
        self.pair_tolerance = float(pair_tolerance)
        self.max_residual = max_residual
        self.contact_error = float(contact_error)
        self.allow_inward = allow_inward
        self.budget = budget or SearchBudget()
        self.sampling = sampling
        self.cache = cache
        self.exclude_keys = set(exclude_keys)
        self.min_extent = min_extent
        if pair_metric not in ("center", "target"):
            raise ValueError("pair_metric must be 'center' or 'target'")
        self.pair_metric = pair_metric
        self.fixed_atoms = {}   # {fragment atom index: absolute position}: anchors kept on their current site
        self.stats = _stats()
        self._tracked_cell = self.sub.cell.array
        self.variants = self._variants(anchors, denticity, site or {})
        if not self.variants:
            raise PlacementError(f"fragment {self.fragment.name} has no anchor set for denticity {denticity}")
        pbc = np.asarray(self.sub.pbc, bool)
        self._lattice_min = np.inf
        if pbc.any():
            red, _ = minkowski_reduce(self.sub.cell, pbc)
            self._lattice_min = min(np.linalg.norm(red[i]) for i in range(3) if pbc[i])
        self._radii = (1.0 - self.contact_error) * covalent_radii[self.sub.numbers]

    # ------------------------------------------------------------------ variants
    def _site_args(self, spec: dict) -> AnchorRequest:
        coord = spec.get("coordination", [1, 2, 3])
        coord = (coord,) if isinstance(coord, int) else tuple(coord)
        height = spec.get("height", spec.get("distance"))
        if isinstance(height, str):
            height = None
        return AnchorRequest(atom=-1, coordination=coord, surface=spec.get("surface"),
                             height=None if height is None else float(height),
                             scale=float(spec.get("bond_scale", 1.0)))

    def _variants(self, anchors, denticity, site) -> list:
        frag = self.fragment
        out = []
        if anchors is None:
            for tup in frag.anchor_alternatives(denticity):
                out.append([AnchorRequest(**{**self._site_args(site).__dict__, "atom": a}) for a in tup])
        else:
            per = [(a["atom"], {**site, **a.get("site", {})}) for a in anchors]
            pools = []
            for atom, spec in per:
                if isinstance(atom, str) and atom not in frag.labels:
                    idxs = [i for i, s in enumerate(frag.atoms.get_chemical_symbols()) if s == atom]
                else:
                    idxs = [frag.index(atom)]
                pools.append((idxs, spec))
            seen = set()
            for combo in product(*[p[0] for p in pools]):
                if len(set(combo)) != len(combo):
                    continue
                # symmetry reduction: relabelings of the anchor tuple that are automorphic AND carry the
                # same site specs are the same assignment problem
                specs = tuple(repr(p[1]) for p in pools)
                key = min((tuple(m[i] for i in combo), specs) for m in frag.automorphisms)
                if key in seen:
                    continue
                seen.add(key)
                out.append([AnchorRequest(**{**self._site_args(p[1]).__dict__, "atom": a})
                            for a, p in zip(combo, pools)])
        for v in out:
            geo = frag.anchor_geometry([r.atom for r in v])
            if geo["coincident"]:
                raise FragmentError(f"anchors of {frag.name} coincide: {[frag.labels[r.atom] for r in v]}")
            if geo["collinear"]:
                self.stats["degenerate"].append(f"collinear anchors {[frag.labels[r.atom] for r in v]}")
        return out

    # ------------------------------------------------------------------ search
    def _sampling(self, n_anchor: int) -> str:
        return self.sampling or ("uniform" if n_anchor <= 2 else "dfs")

    def _prepare(self, variant: Sequence[AnchorRequest]) -> dict:
        frag = self.fragment
        n = len(variant)
        pos = frag.atoms.positions
        a_idx = [r.atom for r in variant]
        d = np.linalg.norm(pos[a_idx][:, None] - pos[a_idx][None], axis=2)
        sets, domains, targets = [], [], []
        for r in variant:
            sizes = tuple(sorted(set(r.coordination)))
            ss = site_set(self.sub, self.ctx, r.surface, sizes, (), self.cache)
            sets.append(ss)
            dom = np.isin(ss.size, r.coordination)
            domains.append(dom)
            targets.append(ss.targets(frag.atoms.get_chemical_symbols()[r.atom], r.scale, r.height))
        err = self.pair_tolerance
        lo, hi = d * (1 - err), d * (1 + err)
        rmax = float(hi.max()) if n > 1 else 0.0
        refs = [ss.center for ss in sets] if self.pair_metric == "center" else targets
        clouds = [_Cloud(t, self.sub.cell.array, self.sub.pbc, rmax, dom) for t, dom in zip(refs, domains)]
        sizes = [int(dm.sum()) for dm in domains]
        fixed, offset, feasible = {}, np.zeros(3, int), True
        located = {}
        for k, r in enumerate(variant):
            if r.atom in self.fixed_atoms:
                pt, hosts = self.fixed_atoms[r.atom]
                node = self._locate(clouds[k], sets[k], pt, hosts)
                if node is None:
                    feasible = False
                else:
                    located[k] = node
        if located:
            ordered = sorted(located.items())
            offset = np.asarray(clouds[ordered[0][0]].shifts[ordered[0][1][1]], int)
            for k, (site, sh) in ordered:
                triple = np.asarray(clouds[k].shifts[sh], int)
                fixed[k] = (int(site), clouds[k].shift_index(tuple(triple - offset)))
                sizes[k] = 0
        # root: fixed anchors first, else smallest domain (all anchors are mutually constrained)
        order = sorted(range(n), key=lambda k: (sizes[k], k))
        return {"perms": self._symmetry_perms(variant) if not self.fixed_atoms else [],
                "fixed": fixed, "offset": offset, "feasible": feasible and len(located) == len(self.fixed_atoms), "variant": variant, "n": n, "a_idx": a_idx, "d": d, "lo": lo, "hi": hi, "sets": sets,
                "domains": domains, "targets": targets, "clouds": clouds, "order": order, "tgt_arrays": targets}

    def _symmetry_perms(self, variant: Sequence[AnchorRequest]) -> list:
        """Permutations of the anchor positions induced by (geometric) fragment automorphisms that map the
        anchor set onto itself and keep every anchor's site request: assignments related by them are the
        same placement problem, so only the canonical representative is generated."""
        a_idx = [r.atom for r in variant]
        out = []
        for m in self.fragment.automorphisms:
            image = [m[a] for a in a_idx]
            if set(image) != set(a_idx) or image == a_idx:
                continue
            perm = [a_idx.index(i) for i in image]
            if all(variant[k].coordination == variant[perm[k]].coordination and
                   variant[k].surface == variant[perm[k]].surface and variant[k].height == variant[perm[k]].height
                   and variant[k].scale == variant[perm[k]].scale for k in range(len(variant))):
                out.append(perm)
        return out

    @staticmethod
    def _canonical(prep: dict, assign: tuple) -> bool:
        """True if ``assign`` is the lexicographically smallest of its symmetry-related assignments."""
        perms = prep["perms"]
        if not perms:
            return True

        def raw(order):
            ref = prep["clouds"][order[0]].shifts[assign[order[0]][1]]
            return tuple((prep["sets"][k].sig[assign[k][0]],
                          tuple(int(x - y) for x, y in zip(prep["clouds"][k].shifts[assign[k][1]], ref))) for k in order)
        ident = raw(list(range(prep["n"])))
        return all(ident <= raw(p) for p in perms)

    def _assignments(self, prep: dict, rng: Optional[np.random.Generator]) -> Iterator[tuple]:
        """Yield complete assignments as tuples of ``(site, shift_index)`` per anchor position."""
        n, order, clouds = prep["n"], prep["order"], prep["clouds"]
        lo, hi, targets = prep["lo"], prep["hi"], prep["targets"]
        st = self.stats
        bud = self.budget
        t0 = self._t0
        root = order[0]
        roots = np.flatnonzero(prep["domains"][root])
        if rng is not None:
            roots = rng.permutation(roots)
        zero = clouds[root].zero

        def over_budget() -> bool:
            if bud.max_nodes is not None and st["nodes"] >= bud.max_nodes:
                st["truncated"], st["truncated_reason"] = True, "max_nodes"
                return True
            if bud.max_seconds is not None and time.perf_counter() - t0 > bud.max_seconds:
                st["truncated"], st["truncated_reason"] = True, "max_seconds"
                return True
            return False

        fixed = prep["fixed"]
        if not prep["feasible"] or any(v[1] is None for v in fixed.values()):
            return  # a fixed anchor lies outside the image range: no consistent assignment

        def recurse(level: int, chosen: dict, pos: dict):
            if level == n:
                full = tuple(chosen[k] for k in range(n))
                if self._canonical(prep, full):
                    yield full
                return
            k = order[level]
            anchor_root = order[0]
            cloud = clouds[k]
            cand_flat, _ = cloud.near(pos[anchor_root], lo[anchor_root, k], hi[anchor_root, k])
            if k in fixed:
                s, sh = fixed[k]
                cand_flat = np.array([s * len(cloud.shifts) + sh], int) if cloud.domain[s] else np.zeros(0, int)
            if rng is not None and len(cand_flat) > 1:
                cand_flat = rng.permutation(cand_flat)
            for flat in cand_flat:
                if over_budget():
                    return
                st["nodes"] += 1
                s, sh = cloud.node_of(int(flat))
                p = cloud.position(s, sh)
                ok = True
                for j in order[1:level]:
                    dj = np.linalg.norm(p - pos[j])
                    if not lo[j, k] <= dj <= hi[j, k]:
                        ok = False
                        break
                if ok:  # the root pair too (needed when the node came from a fixed anchor)
                    dr = np.linalg.norm(p - pos[anchor_root])
                    ok = lo[anchor_root, k] <= dr <= hi[anchor_root, k]
                if ok and any(chosen[j][0] == s and chosen[j][1] == sh for j in chosen):
                    ok = False  # two anchors on the same node
                if not ok:
                    st["pruned_pair"] += 1
                    continue
                chosen[k], pos[k] = (s, sh), p
                yield from recurse(level + 1, chosen, pos)
                del chosen[k], pos[k]
                if st["truncated"]:
                    return

        for s in roots:
            if over_budget():
                return
            st["nodes"] += 1
            if root in fixed:
                fs, fsh = fixed[root]
                if int(s) != fs:
                    continue
                shift = fsh
            else:
                shift = zero
            p = clouds[root].position(int(s), shift)
            chosen, pos = {root: (int(s), shift)}, {root: p}
            if n == 1:
                yield (chosen[root],)
                continue
            yield from recurse(1, chosen, pos)
            if st["truncated"]:
                return

    # ------------------------------------------------------------------ poses
    def _poses(self, prep: dict, assign: tuple, rng) -> Iterator[tuple]:
        """``(R, t, rms, max, method, pose_index)`` for an assignment."""
        frag = self.fragment
        a_idx = prep["a_idx"]
        mol = frag.atoms.positions[a_idx]
        tgt = self._abs_targets(prep, assign)
        normals = np.array([prep["sets"][k].normal[assign[k][0]] for k in range(prep["n"])])
        nbar = normals.mean(axis=0)
        nbar = nbar / np.linalg.norm(nbar) if np.linalg.norm(nbar) > 1e-9 else np.array([0, 0, 1.0])
        rank = anchor_rank(mol)
        ori = frag.orientation_for(a_idx)
        if rank == 2:
            r, t, rms, mx = kabsch(mol, tgt)
            yield r, t, rms, mx, "kabsch", 0
            return
        if rank == 0:  # one anchor: orient the fragment relative to the site normal
            n0 = normals[0] / np.linalg.norm(normals[0])
            r_up = rotation_between(ori, n0)
            for pi, rot in enumerate(self._mono_rotations(r_up, n0, rng)):
                t = tgt[0] - rot @ mol[0]
                yield rot, t, 0.0, 0.0, "mono", pi
            return
        # rank 1: align the anchor axis, residual from the distance mismatch, roll about the axis
        u = mol[-1] - mol[0] if len(mol) == 2 else _principal_axis(mol)
        v_t = tgt[-1] - tgt[0] if len(tgt) == 2 else _principal_axis(tgt, like=u)
        if len(mol) > 2 and np.dot(_principal_axis(mol), tgt[-1] - tgt[0]) < 0:
            u = -u
        r0 = rotation_between(u, v_t)
        axis = v_t / np.linalg.norm(v_t)
        up_perp = nbar - (nbar @ axis) * axis
        mid_m, mid_t = mol.mean(axis=0), tgt.mean(axis=0)
        ori0 = r0 @ ori
        ori_perp = ori0 - (ori0 @ axis) * axis
        if np.linalg.norm(up_perp) > 1e-6 and np.linalg.norm(ori_perp) > 1e-6:
            ang = np.arctan2(axis @ np.cross(ori_perp, up_perp), ori_perp @ up_perp)
        else:
            ang = 0.0
        if self.orientation == "up":
            angles = [ang]
        else:
            off = float(rng.uniform(0, 2 * np.pi / self.n_orient)) if rng is not None else 0.0
            angles = [ang + off + 2 * np.pi * k / self.n_orient for k in range(self.n_orient)]
        for pi, a in enumerate(angles):
            rot = rotation_about(axis, a) @ r0
            t = mid_t - rot @ mid_m
            dev = np.linalg.norm(mol @ rot.T + t - tgt, axis=1)
            yield rot, t, float(np.sqrt(np.mean(dev ** 2))), float(dev.max()), "axis", pi

    def _mono_rotations(self, r_up: np.ndarray, normal: np.ndarray, rng) -> list:
        if self.orientation == "up" or self.n_orient <= 1:
            return [r_up]
        out = [r_up]
        if self.orientation == "random":
            if rng is None:
                raise ValueError("orientation='random' needs an rng")
            for _ in range(self.n_orient):
                c = rng.uniform(np.cos(np.radians(self.cone)), 1.0)
                phi = rng.uniform(0, 2 * np.pi)
                s = np.sqrt(1 - c * c)
                tilt_axis = np.cross(normal, [1.0, 0, 0] if abs(normal[0]) < 0.9 else [0, 1.0, 0])
                tilt_axis /= np.linalg.norm(tilt_axis)
                rot = rotation_about(normal, phi) @ rotation_about(tilt_axis, np.arccos(c)) @ r_up
                out.append(rot)
            return out[1:]
        off = float(rng.uniform(0, 2 * np.pi / self.n_orient)) if rng is not None else 0.0
        tilt_axis = np.cross(normal, [1.0, 0, 0] if abs(normal[0]) < 0.9 else [0, 1.0, 0])
        tilt_axis /= np.linalg.norm(tilt_axis)
        for k in range(self.n_orient):
            phi = off + 2 * np.pi * k / self.n_orient
            out.append(rotation_about(normal, phi) @ rotation_about(tilt_axis, np.radians(self.cone / 2)) @ r_up)
        return out

    # ------------------------------------------------------------------ validation of a pose
    def _contact_free(self, new_pos: np.ndarray, numbers: np.ndarray) -> bool:
        r_new = (1.0 - self.contact_error) * covalent_radii[numbers]
        if len(self.sub):
            _, dist = get_distances(new_pos, self.sub.positions, cell=self.sub.cell, pbc=self.sub.pbc)
            if np.any(dist < r_new[:, None] + self._radii[None, :]):
                return False
        if np.isfinite(self._lattice_min) and np.any(self._lattice_min < 2.0 * r_new):
            return False
        return True

    @staticmethod
    def _abs_targets(prep: dict, assign: tuple) -> np.ndarray:
        return np.array([prep["tgt_arrays"][k][s] + prep["clouds"][k].shift_vec[sh]
                         for k, (s, sh) in enumerate(assign)])

    def _key(self, prep: dict, assign: tuple) -> tuple:
        orb = self.fragment.orbits()
        items = []
        for k, a in enumerate(prep["a_idx"]):
            s, sh = assign[k]
            items.append((orb[a], prep["sets"][k].sig[s], tuple(int(x) for x in prep["clouds"][k].shifts[sh])))
        best = None
        for _, _, ref in items:
            cand = tuple(sorted((o, m, tuple(int(x - y) for x, y in zip(sh, ref))) for o, m, sh in items))
            if best is None or cand < best:
                best = cand
        return best

    def _build(self, prep: dict, assign: tuple, rng, first_only: bool = False) -> Iterator[Placement]:
        frag = self.fragment
        st = self.stats
        n = prep["n"]
        max_res = self.max_residual if self.max_residual is not None else (0.75 if n >= 3 else np.inf)
        key = self._key(prep, assign)
        if key in self.exclude_keys:
            return
        mol_all = frag.atoms.positions
        numbers = frag.atoms.numbers
        a_idx = prep["a_idx"]
        rest = [i for i in range(len(frag)) if i not in a_idx]
        normals = np.array([prep["sets"][k].normal[assign[k][0]] for k in range(n)])
        nbar = normals.mean(axis=0)
        nbar /= np.linalg.norm(nbar)
        flexible = self.geometry == "flexible" and n >= 2
        tgt_abs = self._abs_targets(prep, assign) if flexible else None
        for rot, t, rms, mx, method, pose in self._poses(prep, assign, rng):
            if rms > (self.flex["pre_cap"] if flexible else max_res):
                st["rejected_residual"] += 1
                continue
            new = mol_all @ rot.T + t
            strain = None
            if flexible:
                new, rms, mx, strain = self._refine(new, a_idx, tgt_abs, rms, mx)
                if strain is None:
                    st["rejected_residual"] += 1
                    continue
                method = "flex" if strain["refined"] else method
            if not self.allow_inward and rest:
                if (new[rest].mean(axis=0) - new[a_idx].mean(axis=0)) @ nbar < -0.1:
                    st["rejected_inward"] += 1
                    continue
            if not self._contact_free(new, numbers):
                st["rejected_contact"] += 1
                continue
            sites = tuple(a[0] for a in assign)
            members = tuple(tuple(int(self.keep_index[i]) for i in prep["sets"][k].members[assign[k][0]])
                            for k in range(n))
            shifts = tuple(tuple(int(x) for x in prep["clouds"][k].shifts[assign[k][1]]) for k in range(n))
            tg = self._abs_targets(prep, assign) + prep["offset"] @ self.sub.cell.array
            st["valid"] += 1
            yield Placement(new + prep["offset"] @ self.sub.cell.array, tuple(a_idx), sites, members, tuple(prep["sets"][k].size[assign[k][0]] for k in range(n)),
                            shifts, tg, rms, mx, method, pose, key, strain)
            if first_only:
                return

    def _refine(self, pos: np.ndarray, a_idx: list, tgt: np.ndarray, rms: float, mx: float):
        """Flexible refinement of a rigid pose (see ``geometry`` in the class docstring). Returns
        ``(positions, rms, max, strain)``; ``strain`` is ``None`` if the strain limits or the residual limit cannot
        be met. Poses whose residual is already below ``refine_above`` stay rigid (``strain['refined']`` False)."""
        fx = self.flex
        res = self.fragment.restraints()
        if rms <= fx["refine_above"]:
            return pos, rms, mx, {"bond": 0.0, "angle": 0.0, "refined": False}
        (bi, bj, bd), (ai, aj, ad), (oi, oj, od) = res["bonds"], res["angles"], res["others"]
        I = np.concatenate([bi, ai, oi])
        J = np.concatenate([bj, aj, oj])
        D = np.concatenate([bd, ad, od])
        W = np.concatenate([np.full(len(bi), 1.0), np.full(len(ai), 0.5), np.full(len(oi), 0.05)])
        w_anchor = float(fx["anchor_weight"])
        anchors = np.asarray(a_idx)
        n = len(pos)

        def fun(x):
            p = x.reshape(n, 3)
            v = p[I] - p[J]
            d = np.linalg.norm(v, axis=1)
            d = np.maximum(d, 1e-9)
            diff = d - D
            e = float(np.sum(W * diff ** 2))
            g = np.zeros((n, 3))
            coef = (2 * W * diff / d)[:, None] * v
            np.add.at(g, I, coef)
            np.add.at(g, J, -coef)
            dv = p[anchors] - tgt
            e += w_anchor * float(np.sum(dv ** 2))
            g[anchors] += 2 * w_anchor * dv
            return e, g.ravel()

        out = minimize(fun, pos.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 200})
        new = out.x.reshape(n, 3)
        dev = np.linalg.norm(new[anchors] - tgt, axis=1)
        rms_new, mx_new = float(np.sqrt(np.mean(dev ** 2))), float(dev.max())

        def strain_of(i, j, d0):
            if len(i) == 0:
                return 0.0
            return float(np.max(np.abs(np.linalg.norm(new[i] - new[j], axis=1) - d0) / d0))
        strain = {"bond": strain_of(bi, bj, bd), "angle": strain_of(ai, aj, ad), "refined": True}
        if (rms_new > fx["max_residual"] or strain["bond"] > fx["max_bond_strain"]
                or strain["angle"] > fx["max_angle_strain"]):
            return new, rms_new, mx_new, None
        return new, rms_new, mx_new, strain

    # ------------------------------------------------------------------ public modes
    def _begin(self):
        self.stats = {**_stats(), "degenerate": list(self.stats["degenerate"])}
        self._t0 = time.perf_counter()

    def _note(self, placement_count: int):
        if self.stats["time_first"] is None and placement_count:
            self.stats["time_first"] = time.perf_counter() - self._t0

    def _locate(self, cloud, ss, point, hosts=None, tol: float = 1.3):
        """``(site, shift index)`` of the site an anchor atom at ``point`` currently occupies: the site whose
        member atoms equal the atom's host atoms (largest subset otherwise), at the lattice image nearest
        to the atom; without hosts the nearest site target within ``tol``."""
        if hosts:
            hs = {int(np.searchsorted(self.keep_index, h)) for h in hosts}
            cands = [s for s in range(len(ss)) if cloud.domain[s] and set(ss.members[s]) == hs]
            if not cands:
                sub = [(len(ss.members[s]), s) for s in range(len(ss)) if cloud.domain[s] and set(ss.members[s]) <= hs]
                if sub:
                    top = max(n for n, _ in sub)
                    cands = [s for n, s in sub if n == top]
            if cands:
                pos = cloud.targets[cands][:, None, :] + cloud.shift_vec[None, :, :]
                d = np.linalg.norm(pos - point, axis=2)
                c, sh = np.unravel_index(int(np.argmin(d)), d.shape)
                return int(cands[c]), int(sh)
            return None
        flat, d = cloud.near(point, 0.0, tol)
        if len(flat) == 0:
            return None
        return cloud.node_of(int(flat[int(np.argmin(d))]))

    def key_of_positions(self, variant: Sequence[AnchorRequest], positions: np.ndarray, hosts: Sequence = None,
                         tol: float = 1.3):
        """Assignment key of the binding in which the anchors of ``variant`` currently sit at ``positions``
        (host atoms per anchor optional); ``None`` if some anchor cannot be located on a site."""
        prep = self._prepare(variant)
        nodes = []
        for k in range(prep["n"]):
            node = self._locate(prep["clouds"][k], prep["sets"][k], positions[k],
                                None if hosts is None else hosts[k], tol)
            if node is None:
                return None
            nodes.append(node)
        return self._key(prep, tuple(nodes))

    def _preps(self):
        preps = []
        for v in self.variants:
            p = self._prepare(v)
            self.stats["variants"] += 1
            preps.append(p)
        return preps

    def iter_placements(self, rng: Optional[np.random.Generator] = None, unique: bool = False,
                        sampling: Optional[str] = None) -> Iterator[Placement]:
        """Lazy generator. ``rng=None`` is deterministic exhaustive order; with an ``rng`` the order is
        random (see the module docstring for the distribution). ``unique`` deduplicates assignments
        that differ only by lattice translation or a fragment symmetry."""
        self._begin()
        preps = self._preps()
        seen = set()
        count = 0
        mode = sampling or self._sampling(max(p["n"] for p in preps))
        bud = self.budget

        def done():
            return bud.max_candidates is not None and count >= bud.max_candidates

        if rng is not None and mode == "uniform":
            pool = []
            for pi, prep in enumerate(preps):
                for a in self._assignments(prep, None):
                    pool.append((pi, a))
                    if self.stats["truncated"]:
                        break
            self.stats["assignments"] = len(pool)
            order = list(rng.permutation(len(pool)))
            for k in order:
                pi, a = pool[k]
                for pl in self._build(preps[pi], a, rng):
                    if unique:
                        if pl.key in seen:
                            continue
                        seen.add(pl.key)
                    count += 1
                    self._note(count)
                    yield pl
                    break  # one pose per assignment in the uniform stream (poses are not enumerated)
                if done():
                    break
            self.stats["time_total"] = time.perf_counter() - self._t0
            return
        starts = list(range(len(preps)))
        if rng is not None:
            starts = list(rng.permutation(len(preps)))
        for pi in starts:
            prep = preps[pi]
            for a in self._assignments(prep, rng):
                self.stats["assignments"] += 1
                for pl in self._build(prep, a, rng):
                    if unique:
                        if pl.key in seen:
                            continue
                        seen.add(pl.key)
                    count += 1
                    self._note(count)
                    yield pl
                    if rng is not None:
                        break  # random streams: one pose per assignment
                if done():
                    break
            if done() or self.stats["truncated"]:
                break
        self.stats["time_total"] = time.perf_counter() - self._t0

    def sample_one(self, rng: np.random.Generator, sampling: Optional[str] = None) -> Optional[Placement]:
        """One valid placement (``None`` if none exists within the budget)."""
        for pl in self.iter_placements(rng, sampling=sampling):
            return pl
        return None

    def enumerate(self, unique: bool = False) -> list:
        """All valid placements, deterministic order (``unique``: one per distinct assignment key)."""
        return list(self.iter_placements(None, unique=unique))

    def batch(self, k: int, rng: Optional[np.random.Generator] = None, unique: bool = False) -> list:
        """At most ``k`` valid placements, lazily generated."""
        out = []
        for pl in self.iter_placements(rng, unique=unique):
            out.append(pl)
            if len(out) >= k:
                break
        return out

    # ------------------------------------------------------------------ recovery of a current assignment
    def locate_anchors(self, anchor_atoms: Sequence[int], positions: np.ndarray, prep_variant: Sequence[AnchorRequest],
                       tol: float = 1.2) -> list:
        """Nearest ``(site, shift)`` node for anchor atoms at ``positions`` (image-consistent with the
        first anchor); ``None`` entries mean no site within ``tol`` Angstrom."""
        prep = self._prepare(prep_variant)
        out = []
        for k, p in enumerate(positions):
            cloud = prep["clouds"][k]
            flat, d = cloud.near(p, 0.0, tol)
            out.append(None if len(flat) == 0 else cloud.node_of(int(flat[int(np.argmin(d))])))
        return out


def _principal_axis(points: np.ndarray, like: Optional[np.ndarray] = None) -> np.ndarray:
    q = points - points.mean(axis=0)
    _, _, vt = np.linalg.svd(q)
    ax = vt[0]
    if like is not None and ax @ like < 0:
        ax = -ax
    return ax


def append_fragment(atoms: Atoms, fragment: Fragment, positions: np.ndarray, tag: int = -1) -> list:
    """Append the fragment atoms (with persistent ids) to ``atoms``; returns the new indices."""
    ensure_ids(atoms)
    n0 = len(atoms)
    atoms.extend(Atoms(fragment.atoms.numbers, positions=positions, tags=[tag] * len(fragment)))
    ensure_ids(atoms)
    return list(range(n0, len(atoms)))
