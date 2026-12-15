"""Configurable, system-specific physical diagnostics of relaxed structures.

The earlier rule "valid = one connected bond graph" is replaced by explicit, separately reported classes. A structure
can carry several flags; only the classes listed in the system's ``invalid`` policy exclude it from
``best_omega_valid``. Chemically meaningful outcomes (dissociation of an adsorbate, desorption, substrate
reconstruction) are *flags*, never automatically invalid, unless a system's policy says so for a stated reason.

Classes
-------
``converged``                 optimizer reached fmax (and the final fmax re-computed by the caller is <= fmax)
``unconverged``               step limit reached with finite values
``numerical_instability``     non-finite energy/forces, calculator error, or atoms closer than ``min_contact``
                              x (sum of covalent radii)
``fragment_dissociation``     an adsorbate component is not a whole fragment (``fragment_formulas``), or, at fixed
                              composition, the adsorbate graph has more components than at the start
``desorption``                an adsorbate component has no bond to the substrate and lies above
                              ``desorption_height`` A over the top substrate layer
``substrate_reconstruction``  RMS distance of free substrate atoms to the nearest reference substrate site >
                              ``reconstruction_rms`` A, or >= ``reconstruction_cn_changes`` substrate atoms with a
                              changed coordination number (permutation-invariant histogram)
``questionable``              contact ratio between ``min_contact`` and ``questionable_contact``, or an isolated
                              substrate atom (no substrate neighbour) in a cluster/slab

Thresholds are defaults; systems override them via ``System.diagnostics``.
"""
from __future__ import annotations

import networkx as nx
import numpy as np

from benchmarks.mlip.relaxation import min_contact_ratio

DEFAULTS = {"min_contact": 0.5, "questionable_contact": 0.7, "desorption_height": 3.0, "reconstruction_rms": 0.5,
            "reconstruction_cn_changes": 2,
            "bond_ratio": 1.2, "invalid": ["numerical_instability"]}


def _graph(atoms, ratio):
    from benchmarks.mlip.metrics import bond_graph  # pylint: disable=import-outside-toplevel
    return bond_graph(atoms, ratio) if ratio is not None else bond_graph(atoms)


def config(system) -> dict:
    return {**DEFAULTS, **(getattr(system, "diagnostics", None) or {})}


def classify(atoms, status: str, substrate_elements, reference=None, cfg=None) -> dict:
    """Diagnostics of one relaxed structure. ``substrate_elements``: elements of the clean substrate; ``reference``:
    the starting structure (for reconstruction; atoms 0..len(reference)-1 must correspond)."""
    cfg = {**DEFAULTS, **(cfg or {})}
    flags = []
    if status == "converged":
        flags.append("converged")
    elif status == "unconverged":
        flags.append("unconverged")
    else:
        flags.append("numerical_instability")
    contact = min_contact_ratio(atoms) if len(atoms) > 1 else np.inf
    if contact < cfg["min_contact"] and "numerical_instability" not in flags:
        flags.append("numerical_instability")
    elif contact < cfg["questionable_contact"]:
        flags.append("questionable")
    g = _graph(atoms, cfg.get("bond_ratio"))
    sym = np.array(atoms.get_chemical_symbols())
    sub = [i for i in range(len(atoms)) if sym[i] in substrate_elements]
    ads = [i for i in range(len(atoms)) if sym[i] not in substrate_elements]
    out = {"contact_ratio": float(contact), "n_adsorbate_components": 0, "substrate_rms": None}
    if ads:
        comps = list(nx.connected_components(g.subgraph(ads)))
        out["n_adsorbate_components"] = len(comps)
        allowed = cfg.get("fragment_formulas")
        if allowed:  # variable composition: every adsorbate component must be a whole fragment
            if any(atoms[sorted(c)].get_chemical_formula() not in allowed for c in comps):
                flags.append("fragment_dissociation")
        elif reference is not None and len(reference) == len(atoms):  # fixed composition: component count
            rsym = np.array(reference.get_chemical_symbols())
            rads = [i for i in range(len(reference)) if rsym[i] not in substrate_elements]
            n0 = nx.number_connected_components(_graph(reference, cfg.get("bond_ratio")).subgraph(rads)) if rads else 0
            if len(comps) > n0:
                flags.append("fragment_dissociation")
        ztop = atoms.positions[sub, 2].max() if sub else 0.0
        for c in comps:
            bonded = any(j in sub for i in c for j in g.neighbors(i))
            if not bonded and min(atoms.positions[i, 2] for i in c) - ztop > cfg["desorption_height"]:
                flags.append("desorption")
                break
    if sub and reference is not None:
        # permutation-invariant (search codes re-sort atoms): displacement of each free substrate atom to the nearest
        # reference substrate site, and the substrate coordination-number histogram
        from ase.geometry import get_distances  # pylint: disable=import-outside-toplevel
        rsym = np.array(reference.get_chemical_symbols())
        rsub = [i for i in range(len(reference)) if rsym[i] in substrate_elements]
        fixed_pos = [reference.positions[int(i)] for c in reference.constraints for i in getattr(c, "index", [])]
        pos = atoms.positions[sub].copy()
        ref = reference.positions[rsub]
        # remove the rigid translation first (search codes re-centre the cell after composition changes):
        # clusters by the substrate centroid, slabs by the bottom substrate layer (fixed in every slab system here)
        if not atoms.pbc.any() and len(sub) == len(rsub):
            pos += ref.mean(axis=0) - pos.mean(axis=0)
        elif atoms.pbc.any():
            pos[:, 2] += ref[:, 2].min() - pos[:, 2].min()
            bot, rbot = pos[pos[:, 2] < pos[:, 2].min() + 0.5], ref[ref[:, 2] < ref[:, 2].min() + 0.5]
            vec, dist = get_distances(bot, rbot, cell=atoms.cell, pbc=atoms.pbc)
            shift = np.median(vec[np.arange(len(bot)), dist.argmin(axis=1)], axis=0)
            pos[:, :2] += shift[:2]
        _, dist = get_distances(pos, reference.positions[rsub], cell=atoms.cell, pbc=atoms.pbc)
        dmin = dist.min(axis=1)
        if fixed_pos:  # exclude atoms sitting on fixed reference sites (they cannot move)
            _, dfix = get_distances(pos, np.array(fixed_pos), cell=atoms.cell, pbc=atoms.pbc)
            dmin = dmin[dfix.min(axis=1) > 0.05]
        if len(dmin):
            rms = float(np.sqrt((dmin ** 2).mean()))
            out["substrate_rms"] = rms
            g0 = _graph(reference, cfg.get("bond_ratio"))
            cn0 = sorted(d for _, d in g0.subgraph(rsub).degree())
            cn1 = sorted(d for _, d in g.subgraph(sub).degree())
            cn_changes = int(np.abs(np.bincount(cn0, minlength=16)[:16] - np.bincount(cn1, minlength=16)[:16]).sum() // 2) \
                if len(sub) == len(rsub) else 0
            out["substrate_cn_changes"] = cn_changes
            if rms > cfg["reconstruction_rms"] or cn_changes >= cfg["reconstruction_cn_changes"]:
                flags.append("substrate_reconstruction")
    if sub and len(sub) > 1:
        gs = g.subgraph(sub)
        if any(gs.degree(i) == 0 for i in sub):
            flags.append("questionable")
    flags = list(dict.fromkeys(flags))
    out["flags"] = flags
    out["valid"] = not any(f in cfg["invalid"] for f in flags) and "converged" in flags
    return out
