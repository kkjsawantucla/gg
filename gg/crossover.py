"""Graph-fragment cut-and-splice crossover for adsorbate-covered slabs (and clusters on a substrate).

Concept (re-implemented from the idea of cut-and-splice, Deaven & Ho, PRL 75, 288 (1995), adapted to
periodic slabs as in the slab crossovers of GA codes; no code of GPL/LGPL packages is used):

1. Parents ``A`` (the walker's current structure) and ``B`` (an elite structure) share the same substrate
   (elements in ``substrate_elements``). ``B`` is mapped onto ``A``'s frame by a random substrate symmetry
   *translation* found from the atoms (tolerance ``align_tol``), so the child inherits ``A``'s substrate
   unchanged.
2. Adsorbates are grouped into **fragments**: connected components of the adsorbate-adsorbate bond
   graph (covalent radii x ``bond_ratio``). A molecule is never cut.
3. A random periodic window along one in-plane cell vector (width drawn from ``width``) selects the
   fragments of ``A`` that are kept; the fragments of ``B`` *outside* the window are added in random order,
   each only if it does not touch an atom already present (``contact_error``).
4. The offspring is validated: composition representable by the reservoirs (``get_ref_coeff``), no
   contacts, differs from both parents, substrate and constraints identical to ``A``'s. Failing draws are
   retried ``max_tries`` times, then ``NoReasonableStructureFound`` is raised (``Gcbh`` then tries another
   modifier).

Because the window is periodic, every offspring has the cell of ``A``. The offspring composition is
whatever the two halves add up to; it is *not* fixed (grand-canonical use). The operator proposes; the
walker's Metropolis step, visited-structure filter, relaxation and accounting decide.
"""

import os
from typing import Callable, Optional, Union
import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.geometry import get_distances
from ase.neighborlist import neighbor_list
from gg.selection import ensure_ids
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from gg.modifiers.modifiers import ParentModifier
from gg.reference import ReferenceError, get_ref_coeff  # pylint: disable=redefined-builtin
from gg.utils import NoReasonableStructureFound, check_contact


def split_substrate(atoms: Atoms, substrate_elements) -> tuple:
    """``(substrate indices, adsorbate indices)``.

    ``substrate_elements`` is a list of element symbols (historical: substrate = atoms of these
    elements) or any selection of :mod:`gg.selection` (dict, ``Selection``, ``Sites``, callable),
    which allows the same element in the substrate and in the mobile species (e.g. tags)."""
    if isinstance(substrate_elements, (list, tuple, set)) and all(isinstance(e, str) for e in substrate_elements):
        sub = set(substrate_elements)
        s = [i for i, sym in enumerate(atoms.get_chemical_symbols()) if sym in sub]
    else:
        from gg.selection import select  # pylint: disable=import-outside-toplevel
        s = select(atoms, substrate_elements)
    a = [i for i in range(len(atoms)) if i not in set(s)]
    return s, a


def fragments(atoms: Atoms, ads: list, bond_ratio: float = 1.2) -> list:
    """Connected components of the adsorbate bond graph: ``[(indices, unwrapped positions)]``."""
    if not ads:
        return []
    sub = atoms[ads]
    radii = bond_ratio * covalent_radii[sub.numbers]
    i, j = neighbor_list("ij", sub, radii)
    n = len(sub)
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    ncomp, label = connected_components(graph, directed=False)
    out = []
    for c in range(ncomp):
        members = np.flatnonzero(label == c)
        ref = members[0]
        vec = sub.get_distances(ref, members, mic=True, vector=True)
        out.append(([ads[m] for m in members], sub.positions[ref] + vec))
    return out


def substrate_shifts(a: Atoms, b: Atoms, sub_a: list, sub_b: list, tol: float) -> list:
    """Translations ``t`` such that ``b`` substrate + ``t`` coincides with ``a`` substrate within ``tol`` (A,
    periodic minimum image), one per distinct match of the first substrate atom of ``a``."""
    if not sub_a or sorted(a.numbers[sub_a]) != sorted(b.numbers[sub_b]):
        return []
    pa, pb = a.positions[sub_a], b.positions[sub_b]
    na, nb = a.numbers[sub_a], b.numbers[sub_b]
    shifts = []
    for j in np.flatnonzero(nb == na[0]):
        t = pa[0] - pb[j]
        _, d = get_distances(pb + t, pa, cell=a.cell, pbc=a.pbc)
        d = np.where(nb[:, None] == na[None, :], d, np.inf)
        if np.all(d.min(axis=1) <= tol) and np.all(d.min(axis=0) <= tol):
            shifts.append(t)
    return shifts


def _conflict(positions, numbers, child: Atoms, error: float) -> bool:
    """True if any new atom is closer than ``(1-error)(r_i+r_j)`` to an atom of ``child``."""
    _, d = get_distances(positions, child.positions, cell=child.cell, pbc=child.pbc)
    lim = (1.0 - error) * (covalent_radii[numbers][:, None] + covalent_radii[child.numbers][None, :])
    return bool(np.any(d < lim))


def cut_splice(a: Atoms, b: Atoms, substrate_elements, rng: np.random.Generator, bond_ratio: float = 1.2,
               width=(0.25, 0.75), contact_error: float = 0.3, align_tol: float = 0.6) -> tuple:
    """One offspring of ``a`` and ``b`` (see module docstring); returns ``(child, info)``.

    Raises ``NoReasonableStructureFound`` if the parents do not share a substrate or no periodic axis
    exists; ``ValueError`` if a constraint acts on an adsorbate atom (not supported: indices of
    exchanged atoms cannot be preserved)."""
    sub_a, ads_a = split_substrate(a, substrate_elements)
    sub_b, ads_b = split_substrate(b, substrate_elements)
    ads_set = set(ads_a)
    for con in a.constraints:
        if ads_set & set(int(i) for i in con.get_indices()):
            raise ValueError("A constraint acts on adsorbate atoms; crossover cannot preserve it")
    if not np.allclose(a.cell, b.cell, atol=1e-6) or not np.array_equal(a.pbc, b.pbc):
        raise NoReasonableStructureFound("parents have different cells")
    shifts = substrate_shifts(a, b, sub_a, sub_b, align_tol)
    if not shifts:
        raise NoReasonableStructureFound("parents do not share a substrate")
    axes = [k for k in range(3) if a.pbc[k]]
    if not axes:
        raise NoReasonableStructureFound("crossover needs a periodic direction")
    t = shifts[int(rng.integers(len(shifts)))]
    axis = axes[int(rng.integers(len(axes)))]
    w = float(rng.uniform(*width))
    s0 = float(rng.uniform())

    def inside(centers):
        s = (a.cell.scaled_positions(centers)[:, axis] - s0) % 1.0
        return s < w

    frag_a, frag_b = fragments(a, ads_a, bond_ratio), fragments(b, ads_b, bond_ratio)
    mask_a = inside(np.array([p.mean(0) for _, p in frag_a]).reshape(-1, 3)) if frag_a else np.zeros(0, bool)
    keep_a = [f for f, m in zip(frag_a, mask_a) if m]
    drop = sorted(i for (idx, _), m in zip(frag_a, mask_a) if not m for i in idx)
    child = a.copy()
    if drop:
        del child[drop]
    cand_b = []
    if frag_b:
        centers = np.array([p.mean(0) + t for _, p in frag_b])
        cand_b = [f for f, m in zip(frag_b, inside(centers)) if not m]
    order = rng.permutation(len(cand_b))
    added, rejected = [], 0
    for k in order:
        idx, pos = cand_b[k]
        pos = pos + t
        nums = b.numbers[idx]
        if _conflict(pos, nums, child, contact_error):
            rejected += 1
            continue
        piece = b[list(idx)]  # slice of B: tags, magmoms, charges and custom arrays travel along
        piece.positions = pos
        piece.set_constraint()
        child += piece
        added.append(idx)
    ensure_ids(child)  # B's identifiers that collide with A's are replaced by fresh ones
    info = {"axis": axis, "window": (s0, w), "n_from_a": len(keep_a), "n_dropped_a": len(frag_a) - len(keep_a),
            "n_from_b": len(added), "n_rejected_b": rejected, "shift": t}
    return child, info


def read_partners(path: str) -> list:
    from gg.population import read_elite  # local import: population imports gcbh, not this module
    return read_elite(path)


class CutSplice(ParentModifier):
    """Crossover as a ``Gcbh`` modifier: the walker's current structure is parent A, an elite structure is B.

    Args:
        partners: path to an elite file written by :class:`gg.population.EliteSet` (re-read when it changes)
            or a callable returning ``[(atoms, omega), ...]``.
        substrate_elements (list): elements of the (never exchanged) substrate; must not occur among the
            adsorbate elements unless ``substrate`` is given.
        substrate (selection, optional): selection (see :mod:`gg.selection`) defining the substrate
            atoms instead of ``substrate_elements``, e.g. ``{"tag": {"min": 1}}``; needed when the same
            element occurs in the substrate and in the adsorbates.
        chemical_potential (dict, optional): reservoirs; offspring whose composition is not representable
            (``get_ref_coeff``) are rejected here, not by the walker.
        weight, seed: as :class:`~gg.modifiers.modifiers.ParentModifier`.
        bond_ratio, width, contact_error, align_tol: see :func:`cut_splice`.
        max_tries (int): draws before giving up.
        min_distance (float): partners whose sorted-distance descriptor is within this distance (A) of A are
            skipped (crossover of a structure with itself is a no-op); 0 disables.
    """

    graph_filter = True

    def __init__(self, partners: Union[str, Callable], substrate_elements, chemical_potential: Optional[dict] = None,
                 weight: float = 1.0, seed: Optional[int] = None, bond_ratio: float = 1.2, width=(0.25, 0.75),
                 contact_error: float = 0.3, align_tol: float = 0.6, max_tries: int = 20, min_distance: float = 0.3,
                 substrate=None):
        super().__init__(weight, seed)
        self.substrate = substrate
        self.partners, self.substrate_elements, self.mu = partners, list(substrate_elements), chemical_potential
        self.kw = dict(bond_ratio=bond_ratio, width=width, contact_error=contact_error, align_tol=align_tol)
        self.max_tries, self.min_distance = max_tries, min_distance
        self._cache = (None, [])
        self.last_info = None
        self.counts = {"calls": 0, "offspring": 0, "failed": 0}

    def _partner_list(self) -> list:
        if callable(self.partners):
            return list(self.partners())
        try:
            stamp = (os.path.getmtime(self.partners + ".json"), os.path.getsize(self.partners))
        except OSError:
            return []
        if self._cache[0] != stamp:
            self._cache = (stamp, read_partners(self.partners))
        return self._cache[1]

    def get_modified_atoms(self, atoms: Atoms) -> Atoms:
        from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric
        self.counts["calls"] += 1
        partners = self._partner_list()
        if self.min_distance > 0 and partners:
            da = sorted_distance_descriptor(atoms, 4.0)
            partners = [(p, o) for p, o in partners
                        if sorted_distance_metric(da, sorted_distance_descriptor(p, 4.0), 4.0) > self.min_distance]
        if not partners:
            self.counts["failed"] += 1
            raise NoReasonableStructureFound("no elite partner different from the current structure")
        for _ in range(self.max_tries):
            partner = partners[int(self.rng.integers(len(partners)))][0]
            try:
                child, info = cut_splice(atoms, partner, self.substrate if self.substrate is not None
                                         else self.substrate_elements, self.rng, **self.kw)
            except NoReasonableStructureFound:
                continue
            if info["n_from_b"] == 0 and info["n_dropped_a"] == 0:  # identical to A
                continue
            if info["n_from_a"] == 0 and info["n_dropped_a"] > 0 and info["n_rejected_b"] == 0 and \
                    len(child) == len(partner):  # a translated copy of B
                continue
            if self.mu is not None:
                try:
                    get_ref_coeff(self.mu, child.get_chemical_formula(), fixed_elements=self.substrate_elements)
                except ReferenceError:
                    continue
            if check_contact(child, error=self.kw["contact_error"]):
                continue
            self.last_info = info
            self.counts["offspring"] += 1
            return child
        self.counts["failed"] += 1
        raise NoReasonableStructureFound("no valid offspring after %d draws" % self.max_tries)
