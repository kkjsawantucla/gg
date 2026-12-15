"""Descriptor-guided exploration ablations (existing gg functionality only).

Arms separate three effects; every arm is a Gcbh run with the system's transformation set, same budget/seeds:

=========================  ==================  ===================  ==============================================
arm                        adaptive policy     descriptor info      notes
=========================  ==================  ===================  ==============================================
random                     no (uniform)        no                   baseline move selection
bandit                     yes (UCB)           no                   existing adaptive policy
novelty                    eps-greedy novelty  yes (sorted dist.)   structure-descriptor novelty (``novelty_eps``)
bandit+descriptor          yes (UCB)           yes (sorted dist.)   descriptor-based uniqueness feeding the reward
=========================  ==================  ===================  ==============================================

Persistent memory: each replicate gets a fresh working directory and network database, and the calculator carries no
state between structures, so no information leaks between independent replicates. A *cross-replicate* persistent
memory arm (warm-starting from earlier trajectories' networks) is deliberately not run in the paired comparison
because it would break replicate independence; gg 0.9.0 has no activation-memory component to test either.

MLIP local-environment descriptors: :func:`benchmarks.mlip.calculators.mlip_descriptor` extracts frozen MACE
invariant features; :func:`descriptor_overhead` measures their cost next to the geometric descriptors. gg 0.9.0 has
no move-proposal mechanism that consumes local descriptors, so "local-environment descriptor-guided proposals" are
reported as unavailable rather than approximated.
"""
from __future__ import annotations

import time

from gg.descriptors import rdf_descriptor, sorted_distance_descriptor
from benchmarks.mlip import global_search as G

GEOM = {"descriptor": "sorted", "rcut": 4.0, "tol_pre": 0.2, "tol_post": 0.3}
ARMS = {
    "random": {"modifier_policy": "uniform"},
    "bandit": {"modifier_policy": "ucb"},
    "novelty": {"modifier_policy": "novelty_eps", "geometry": GEOM},
    "bandit+descriptor": {"modifier_policy": "ucb", "geometry": GEOM},
}
UNAVAILABLE = {"local_descriptor_proposals": "no local-descriptor move proposals in gg 0.9.0",
               "activation_memory": "no activation-memory component in gg 0.9.0"}


def run(system, arm, calc, mu, relax_cfg, seed, budget, workdir) -> dict:
    import os  # pylint: disable=import-outside-toplevel
    os.makedirs(workdir, exist_ok=True)
    home = os.getcwd()
    os.chdir(workdir)
    calc.reset(limit=int(budget))  # strict budget, as in global_search
    try:
        start = G.start_structure(system, seed, G.GC)
        tr, extra = G.run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, ARMS[arm], G.modifiers(system, G.GC))
    finally:
        os.chdir(home)
        calc.limit = None
    out = {"arm": arm, "ensemble": G.GC, "seed": seed, "budget": budget, "force_evals": calc.n_calls,
           "overshoot": max(calc.n_calls - budget, 0), "model_calls_by_category": dict(calc.by_category),
           "diagnostic_flags": tr.flags, "history": tr.history,
           "best_omega": tr.best_all, "best_omega_valid": tr.best_valid, "unique_minima": len(tr.minima), **extra}
    pol = extra.get("policy") or {}
    out["move_stats"] = pol
    return out


def descriptor_overhead(atoms, calc_spec=None, repeat: int = 20) -> dict:
    out = {}
    for name, fn in (("sorted_distance", lambda a: sorted_distance_descriptor(a, 4.0)), ("rdf", rdf_descriptor)):
        t0 = time.perf_counter()
        for _ in range(repeat):
            fn(atoms)
        out[name] = (time.perf_counter() - t0) / repeat
    if calc_spec is not None:
        from benchmarks.mlip.calculators import is_mlip, mlip_descriptor  # pylint: disable=import-outside-toplevel
        if is_mlip(calc_spec):
            mlip_descriptor(atoms, calc_spec)  # load + warm-up
            t0 = time.perf_counter()
            for _ in range(repeat):
                mlip_descriptor(atoms, calc_spec)
            out["mlip_features"] = (time.perf_counter() - t0) / repeat
    return out
