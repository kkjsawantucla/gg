"""Scientific metrics: grand potential, minimum deduplication, fragment analysis, distribution distances, statistics.

Deduplication criteria (explicit, used everywhere):

* **Unique relaxed minimum**: two converged structures with the same composition are the same minimum if
  ``|E1 - E2| <= energy_tol`` (default 0.01 eV) **and** the sorted-distance descriptor distance
  (:func:`gg.descriptors.sorted_distance_metric`, rcut 4 A) is ``<= geometry_tol`` (default 0.3 A).
  Both are required: equal energies with different geometry are distinct minima and vice versa.
* **Unique graph**: equal connectivity graph (covalent radii x 1.2, minimum image) labelled by element.
* **Unique anchor assignment** (placement only): the placer's symmetry/translation-reduced ``Placement.key``.
  An assignment is a *proposal* identity, never a minimum identity: several assignments routinely relax to the
  same minimum, and one assignment can relax to different minima with different orientations.
"""
from __future__ import annotations

import math
from collections import Counter
from typing import Optional, Sequence

import networkx as nx
import numpy as np
from ase import Atoms
from ase.neighborlist import natural_cutoffs, NeighborList

from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric

ENERGY_TOL = 0.01
GEOMETRY_TOL = 0.3


def grand_potential(energy: float, atoms_or_counts, mu: Optional[dict]) -> float:
    """Omega = E - sum_i mu_i N_i over the elements in ``mu`` (all other elements are fixed substrate)."""
    if not mu:
        return float(energy)
    counts = Counter(atoms_or_counts.get_chemical_symbols()) if isinstance(atoms_or_counts, Atoms) else atoms_or_counts
    return float(energy - sum(m * counts.get(el, 0) for el, m in mu.items()))


def bond_graph(atoms: Atoms, scale: float = 1.2) -> nx.Graph:
    nl = NeighborList([c * scale / 1.0 for c in natural_cutoffs(atoms, mult=1.0)], self_interaction=False,
                      bothways=False, skin=0.0)
    nl.update(atoms)
    g = nx.Graph()
    for i, s in enumerate(atoms.get_chemical_symbols()):
        g.add_node(i, symbol=s)
    for i in range(len(atoms)):
        for j in nl.get_neighbors(i)[0]:
            g.add_edge(i, int(j))
    return g


def fragment_analysis(atoms: Atoms, frag_idx: Sequence[int], anchor_idx: Sequence[int], substrate_elements,
                      template: Optional[nx.Graph] = None) -> dict:
    """Connectivity of the placed fragment after relaxation.

    ``connectivity_preserved``: internal bond graph equals ``template`` (the fragment's bonds before relaxation).
    ``dissociated``: the fragment graph is disconnected (a *physical* outcome, not an algorithmic failure).
    ``bound_anchors``: fragment atoms bonded to substrate; ``mode``: denticity after relaxation (0 = desorbed).
    """
    g = bond_graph(atoms)
    frag = list(frag_idx)
    sub = g.subgraph(frag)
    sym = atoms.get_chemical_symbols()
    bound = sorted(i for i in frag if any(sym[j] in substrate_elements and j not in frag for j in g.neighbors(i)))
    out = {"dissociated": not nx.is_connected(sub) if len(frag) > 1 else False,
           "bound_atoms": [sym[i] for i in bound], "mode": len(bound),
           "anchors_bound": int(sum(a in bound for a in anchor_idx)),
           "anchor_coordination": [int(sum(1 for j in g.neighbors(a) if j not in frag)) for a in anchor_idx]}
    if template is not None:
        mapping = {i: k for k, i in enumerate(frag)}
        edges = {tuple(sorted((mapping[u], mapping[v]))) for u, v in sub.edges}
        out["connectivity_preserved"] = edges == {tuple(sorted(e)) for e in template.edges}
    return out


class MinimaSet:
    """Incremental deduplication of relaxed minima (criteria in the module docstring)."""

    def __init__(self, energy_tol: float = ENERGY_TOL, geometry_tol: float = GEOMETRY_TOL, rcut: float = 4.0):
        self.energy_tol, self.geometry_tol, self.rcut = energy_tol, geometry_tol, rcut
        self.items = []  # (formula, energy, descriptor)

    def add(self, atoms: Atoms, energy: float) -> tuple:
        """``(index, is_new)``."""
        f = atoms.get_chemical_formula()
        d = sorted_distance_descriptor(atoms, self.rcut)
        for k, (f2, e2, d2) in enumerate(self.items):
            if f2 == f and abs(e2 - energy) <= self.energy_tol and \
                    sorted_distance_metric(d, d2, self.rcut) <= self.geometry_tol:
                return k, False
        self.items.append((f, float(energy), d))
        return len(self.items) - 1, True

    def __len__(self):
        return len(self.items)


# ------------------------------------------------------------------ distributions (sampling bias)
def distribution_stats(counts: dict, support: Sequence, target: Optional[dict] = None) -> dict:
    """Empirical distribution over ``support`` vs ``target`` (default uniform).

    Returns coverage (fraction of support observed), Shannon entropy (nats) and its maximum log|S|,
    total variation distance TV = 1/2 sum |p - q|, KL(p || q) (finite because q > 0 on the support) and
    chi-square p-value against q (scipy) when every expected count >= 5.
    """
    support = list(support)
    n = sum(counts.get(s, 0) for s in support)
    outside = sum(v for k, v in counts.items() if k not in set(support))
    q = np.array([target[s] for s in support], float) if target else np.full(len(support), 1.0 / len(support))
    q = q / q.sum()
    c = np.array([counts.get(s, 0) for s in support], float)
    p = c / n if n else np.zeros_like(c)
    nz = p > 0
    out = {"n_samples": int(n), "support": len(support), "outside_support": int(outside),
           "coverage": float(nz.mean()) if len(support) else 0.0,
           "entropy": float(-(p[nz] * np.log(p[nz])).sum()), "entropy_max": float(np.log(len(support))) if support else 0.0,
           "tv": float(0.5 * np.abs(p - q).sum()), "kl": float((p[nz] * np.log(p[nz] / q[nz])).sum()),
           "max_ratio": float((p / q).max()) if n else None, "min_ratio": float((p / q).min()) if n else None}
    if n and (q * n).min() >= 5:
        from scipy.stats import chisquare  # pylint: disable=import-outside-toplevel
        out["chi2_p"] = float(chisquare(c, q * n).pvalue)
    # TV expected from finite sampling alone for an exactly-q sampler (Monte Carlo, 200 draws): the noise floor
    rng = np.random.default_rng(0)
    if n:
        floor = [0.5 * np.abs(rng.multinomial(n, q) / n - q).sum() for _ in range(200)]
        out["tv_noise_floor_95"] = float(np.quantile(floor, 0.95))
    return out


# ------------------------------------------------------------------ statistics across seeds
def bootstrap_median_ci(x: Sequence[float], n_boot: int = 2000, alpha: float = 0.05, seed: int = 0) -> dict:
    x = np.asarray([v for v in x if v is not None and np.isfinite(v)], float)
    if len(x) == 0:
        return {"n": 0, "median": None, "lo": None, "hi": None, "iqr": None}
    rng = np.random.default_rng(seed)
    meds = np.median(rng.choice(x, (n_boot, len(x))), axis=1)
    q1, q3 = np.percentile(x, [25, 75])
    return {"n": int(len(x)), "median": float(np.median(x)), "lo": float(np.quantile(meds, alpha / 2)),
            "hi": float(np.quantile(meds, 1 - alpha / 2)), "iqr": float(q3 - q1)}


def best_curve(history: Sequence[tuple], grid: Sequence[int]) -> list:
    """Best-so-far value at each budget in ``grid`` from ``[(force_evals, value), ...]`` (None before the first)."""
    out, best, k = [], math.inf, 0
    hist = sorted(history)
    for g in grid:
        while k < len(hist) and hist[k][0] <= g:
            if hist[k][1] is not None:
                best = min(best, hist[k][1])
            k += 1
        out.append(None if best == math.inf else best)
    return out


def success_rate(n_hits: int, n: int) -> dict:
    """Wilson 95 % interval of a proportion."""
    if n == 0:
        return {"rate": None, "lo": None, "hi": None, "n": 0}
    z, p = 1.96, n_hits / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return {"rate": p, "lo": max(0.0, c - h), "hi": min(1.0, c + h), "n": n}
