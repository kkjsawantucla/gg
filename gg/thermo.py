"""Thermodynamic analysis of network states (grand potential, re-ranking, phase diagrams).

Energies are stored per state and calculator (:meth:`gg.network.Network.add_evaluation`); chemical
potentials are applied only here, with GG's reservoir convention (:mod:`gg.reference`) ::

    Omega(S; mu) = E(S) - sum_s n_s(S) mu_s

so the same network can be re-ranked at any chemical potentials without recomputation.

Compatibility: energies are only compared within one ``(calculator, reference)`` pair. Functions
take ``calculator`` (and ``reference``) explicitly or infer it when the network holds exactly one
pair; mixing is refused with :class:`IncompatibleEnergies` rather than done silently.

Ranking is independent of network connectivity: events are observed proposals, not reaction
paths, so nothing here implies kinetic accessibility.
"""

from collections import defaultdict
from typing import Optional
import numpy as np
from gg.reference import ReferenceError, get_ref_coeff  # pylint: disable=redefined-builtin

__all__ = ["IncompatibleEnergies", "energy_sources", "grand_potential", "rank", "families", "phase_diagram",
           "best_states"]


class IncompatibleEnergies(ValueError):
    """Energies from different calculators / references would be compared."""


def energy_sources(network) -> list:
    """Distinct ``(calculator, reference)`` pairs with converged energies."""
    rows = network.db.execute("SELECT DISTINCT calculator, reference FROM evaluations "
                              "WHERE status='converged' AND energy IS NOT NULL").fetchall()
    return [(r[0], r[1]) for r in rows]


def _source(network, calculator, reference):
    if calculator is not None:
        return calculator, reference
    src = energy_sources(network)
    if len(src) > 1:
        raise IncompatibleEnergies(f"the network holds energies from {src}; choose calculator= (and reference=)")
    return src[0] if src else (None, None)


def grand_potential(energy: float, formula: str, mu: dict, fixed_elements=None) -> float:
    """``E - sum n_s mu_s`` with :func:`gg.reference.get_ref_coeff` (raises ``ReferenceError``)."""
    coeff = get_ref_coeff(mu, formula, fixed_elements=fixed_elements)
    return float(energy - sum(n * mu[s] for s, n in coeff.items()))


def rank(network, mu: Optional[dict] = None, calculator: Optional[str] = None, reference: Optional[str] = None,
         minima_only: bool = True, fixed_elements=None, formula: Optional[str] = None) -> list:
    """States with an energy, sorted by Omega (or E without ``mu``). Each row: ``id, formula,
    energy, omega``. States whose composition cannot be built from the reservoirs are skipped."""
    calculator, reference = _source(network, calculator, reference)
    where = "WHERE is_minimum=1" if minima_only else ""
    rows = []
    for r in network.db.execute(f"SELECT id, formula FROM structures {where}"):
        if formula is not None and r["formula"] != formula:
            continue
        e = network.energy(r["id"], calculator, reference)
        if e is None:
            continue
        try:
            om = grand_potential(e, r["formula"], mu, fixed_elements) if mu else e
        except ReferenceError:
            continue
        rows.append({"id": r["id"], "formula": r["formula"], "energy": e, "omega": om})
    rows.sort(key=lambda x: (x["omega"], x["id"]))
    return rows


def best_states(network, n: int = 5, **kw) -> list:
    """Anytime query: the ``n`` lowest-Omega states found so far."""
    return rank(network, **kw)[:n]


def families(network, mu: Optional[dict] = None, window: float = 0.1, **kw) -> list:
    """Structural families: states grouped by composition and periodic-graph fingerprint (same
    labelled connectivity up to the equivalence gauge), with their lowest Omega and members.
    ``window``: also report members within this many eV of the family minimum."""
    ranked = {r["id"]: r for r in rank(network, mu, **kw)}
    groups = defaultdict(list)
    for r in network.db.execute("SELECT id, formula, fingerprint FROM structures"):
        if r["id"] in ranked:
            groups[(r["formula"], r["fingerprint"])].append(ranked[r["id"]])
    out = []
    for (formula, fp), members in groups.items():
        members.sort(key=lambda x: x["omega"])
        low = members[0]["omega"]
        out.append({"formula": formula, "fingerprint": fp, "omega": low, "n": len(members),
                    "members": [m["id"] for m in members],
                    "near_degenerate": [m["id"] for m in members if m["omega"] - low <= window]})
    out.sort(key=lambda f: f["omega"])
    return out


def phase_diagram(network, mu_grid: dict, base_mu: Optional[dict] = None, calculator: Optional[str] = None,
                  reference: Optional[str] = None, fixed_elements=None) -> dict:
    """Lowest-Omega state on a grid of chemical potentials.

    ``mu_grid``: one or two ``{species: array}`` axes; ``base_mu`` fixes the remaining species.
    Returns ``{"axes": {...}, "state": ndarray of state ids, "omega": ndarray, "stable": [ids]}``.
    Only discovered states compete: the diagram is a statement about the explored set.
    """
    calculator, reference = _source(network, calculator, reference)
    axes = list(mu_grid)
    if not 1 <= len(axes) <= 2:
        raise ValueError("mu_grid needs one or two axes")
    grids = [np.asarray(mu_grid[a], float) for a in axes]
    entries = []
    for r in network.db.execute("SELECT id, formula FROM structures WHERE is_minimum=1"):
        e = network.energy(r["id"], calculator, reference)
        if e is not None:
            entries.append((r["id"], r["formula"], e))
    shape = tuple(len(g) for g in grids)
    best_id = np.full(shape, -1, int)
    best_om = np.full(shape, np.inf)
    for idx in np.ndindex(*shape):
        mu = dict(base_mu or {})
        mu.update({a: float(g[i]) for a, g, i in zip(axes, grids, idx)})
        for sid, formula, e in entries:
            try:
                om = grand_potential(e, formula, mu, fixed_elements)
            except ReferenceError:
                continue
            if om < best_om[idx] - 1e-12:
                best_om[idx], best_id[idx] = om, sid
    stable = sorted({int(x) for x in best_id.ravel() if x >= 0})
    return {"axes": {a: g.tolist() for a, g in zip(axes, grids)}, "state": best_id, "omega": best_om,
            "stable": stable, "calculator": calculator, "reference": reference}
