"""Cheap, permutation- and rotation-invariant geometry descriptors for structure uniqueness.

The graph fingerprint (:mod:`gg.utils_graph`) is a *topological* criterion: it cannot tell an
fcc-hollow adsorbate from an hcp-hollow one (same neighbours, different second layer), a tilted
molecule from an upright one with the same bonds, or a slightly different relaxed minimum with the
same bonding. This module adds a geometric signature that is compared with a tolerance
(:func:`descriptor_distance`) *in addition to* the graph.

The descriptor is a species-resolved, Gaussian-smoothed pair-distance histogram (a radial
distribution function, RDF) computed with the minimum-image convention, so it is

* invariant to translation, rotation, atom order and periodic wrapping,
* O(N^2) in a single vectorised NumPy call (about a millisecond for 100 atoms),
* a *distance-based* comparison (no hash-bin boundaries), so a tolerance is meaningful.

It is blind to mirror images (same energy, fine) and, in principle, to homometric structures
(vanishingly rare for relaxed minima of different energy). It is a screening/dedup tool, not a
replacement for energies: a duplicate verdict by geometry alone never overrides a large
energy difference when energies are available (see :func:`is_same_minimum`).
"""

from typing import Optional
import numpy as np
from ase import Atoms


def rdf_descriptor(
    atoms: Atoms,
    rcut: float = 5.0,
    dr: float = 0.1,
    sigma: float = 0.1,
    pairs: Optional[list] = None,
    normalize: str = "per_atom",
) -> np.ndarray:
    """Species-resolved smoothed pair-distance histogram.

    Args:
        atoms: structure (PBC handled with the minimum-image convention; the cell must be
            larger than ``2 * rcut`` for MIC to be exact, otherwise only the nearest image of
            each pair is counted, consistently for all structures of the same cell).
        rcut: largest distance (A).
        dr: bin width (A).
        sigma: Gaussian smoothing width (A); makes the distance between descriptors a
            continuous function of atomic displacements (about ``displacement / sigma``).
        pairs: ordered list of ``(symbol_a, symbol_b)`` with ``a <= b`` defining the layout;
            default: all pairs of the species present, sorted. Structures that are compared
            must use the same layout (equal composition guarantees it).

        normalize: ``"per_atom"`` (counts per atom) or ``"total"`` (raw pair counts). A local
            change (one adsorbate moved) contributes a fixed amount to the total but ``1/N`` to the
            per-atom value, while relaxation noise grows with N in both: which is better is an
            empirical question, see ``benchmarks/uniqueness.py``.

    Returns:
        1D array: concatenated histograms; bins hold pair counts (per atom or total).
    """
    n = len(atoms)
    symbols = np.array(atoms.get_chemical_symbols())
    species = sorted(set(symbols))
    if pairs is None:
        pairs = [(a, b) for i, a in enumerate(species) for b in species[i:]]
    grid = np.arange(dr / 2, rcut, dr)
    out = np.zeros((len(pairs), len(grid)))
    if n < 2:
        return out.ravel()
    d = atoms.get_all_distances(mic=bool(atoms.pbc.any()))
    iu, ju = np.triu_indices(n, k=1)
    dist = d[iu, ju]
    keep = dist < rcut + 4 * sigma
    iu, ju, dist = iu[keep], ju[keep], dist[keep]
    si, sj = symbols[iu], symbols[ju]
    for k, (a, b) in enumerate(pairs):
        sel = ((si == a) & (sj == b)) | ((si == b) & (sj == a))
        if sel.any():
            out[k] = np.exp(-0.5 * ((grid[None, :] - dist[sel][:, None]) / sigma) ** 2).sum(0)
    out *= dr / (sigma * np.sqrt(2 * np.pi))  # mass per bin; the bins sum to the pair count
    if normalize == "per_atom":
        out /= n
    return out.ravel()


def sorted_distance_descriptor(atoms: Atoms, rcut: float = 4.0) -> tuple:
    """``(species, block, block, ...)``: the sorted pair distances shorter than ``rcut``, one array
    per species pair (species sorted alphabetically): the comparator used by GOCIA, after the sorted-interatomic-distance
    fingerprints of the structure-prediction literature. Compare with
    :func:`sorted_distance_metric` (largest difference in A). Cost O(N^2) time, O(N) memory
    (about 10 pair distances per atom for ``rcut=4`` in a metal)."""
    n = len(atoms)
    symbols = np.array(atoms.get_chemical_symbols())
    species = sorted(set(symbols))
    if n < 2:
        return (tuple(species),) + tuple(np.zeros(0) for _ in range(len(species) * (len(species) + 1) // 2))
    d = atoms.get_all_distances(mic=bool(atoms.pbc.any()))
    iu, ju = np.triu_indices(n, k=1)
    dist, si, sj = d[iu, ju], symbols[iu], symbols[ju]
    near = dist < rcut
    dist, si, sj = dist[near], si[near], sj[near]
    blocks = [tuple(species)]
    for i, a in enumerate(species):
        for b in species[i:]:
            sel = ((si == a) & (sj == b)) | ((si == b) & (sj == a))
            blocks.append(np.sort(dist[sel]).astype(np.float32))
    return tuple(blocks)


def sorted_distance_metric(d1: tuple, d2: tuple, rcut: float = 4.0) -> float:
    """Largest difference (A) between two sorted-distance descriptors (the shorter list of a
    species pair is padded with ``rcut``: a pair that leaves the cutoff counts as a pair at
    ``rcut``); ``inf`` if the layouts (species) differ."""
    if d1[0] != d2[0]:  # different species
        return float("inf")
    worst = 0.0
    for x, y in zip(d1[1:], d2[1:]):
        if x.size != y.size:
            m = max(x.size, y.size)
            x = np.concatenate([x, np.full(m - x.size, rcut, dtype=x.dtype)])
            y = np.concatenate([y, np.full(m - y.size, rcut, dtype=y.dtype)])
        if x.size:
            worst = max(worst, float(np.abs(x - y).max()))
    return worst


def descriptor_distance(d1: np.ndarray, d2: np.ndarray) -> float:
    """Dissimilarity of two descriptors with the same layout: L1 distance (counts per atom).

    The bins hold per-atom pair counts, so the L1 distance is (up to smoothing) the number of
    pair distances per atom that do not overlap: ``tol`` means "at most ``tol`` pairs per atom
    differ". Returns ``inf`` for
    incompatible layouts (different composition)."""
    if d1.shape != d2.shape:
        return float("inf")
    return float(np.abs(d1 - d2).sum())


def is_same_minimum(
    d1: np.ndarray, d2: np.ndarray, tol: float, e1: Optional[float] = None,
    e2: Optional[float] = None, e_tol: Optional[float] = None,
) -> bool:
    """Geometry says equal (distance <= ``tol``) and, if energies and ``e_tol`` are given,
    the energies agree within ``e_tol`` (eV)."""
    if descriptor_distance(d1, d2) > tol:
        return False
    if e_tol is not None and e1 is not None and e2 is not None:
        return abs(e1 - e2) <= e_tol
    return True
