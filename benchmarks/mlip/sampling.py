"""Sampling bias of randomized DFS vs uniform anchor-assignment sampling (systems small enough to enumerate).

Reference set: ``FragmentPlacer.enumerate(unique=True)`` -- every valid assignment, reduced by lattice translation
and fragment automorphism (``Placement.key``). Both samplers are then called ``n_samples`` times with independent
seeded generators (``sample_one``) and each sample is mapped to its reduced key, so the two empirical distributions
are over exactly the same symmetry-reduced support.

Target distribution: uniform over reduced keys. Note that ``sampling="uniform"`` is uniform over the *unreduced*
assignment pool (every root site / image); it is uniform over reduced keys only if every key has the same number of
unreduced representatives. Both the reduced and the representative-weighted target are reported.

This measures a proposal distribution for a global optimization heuristic. Neither sampler, nor GCBH, is claimed to
satisfy detailed balance; no equilibrium (Boltzmann) statement follows from these numbers.
"""
from __future__ import annotations

import time
from collections import Counter

import numpy as np

from gg.transform import FragmentPlacer
from benchmarks.mlip.metrics import distribution_stats

CASES = {  # name -> (system builder name, fragment, placer kwargs)
    "hcoo-bidentate-cu111-3x3": ("formate-cu111", None, {}),
    "co3-tridentate-cu111-3x3": ("oh-cu111", "CO3", {"denticity": 3, "max_residual": 1.0, "pair_tolerance": 0.3,
                                                     "site": {"coordination": [1], "surface": {"element": "Cu", "depth": 1}}}),
}


def _placer_kwargs(system, frag, extra):
    if frag is None:
        return system.fragment, {"denticity": system.denticity, "site": system.site, **extra}
    return frag, extra


def run_case(system, frag, extra, n_samples: int, seed: int, slab=None) -> dict:
    slab = slab if slab is not None else system.build(seed)
    frag, kw = _placer_kwargs(system, frag, extra)
    t0 = time.perf_counter()
    ref = FragmentPlacer(slab, frag, **kw)
    full = ref.enumerate()
    t_enum = time.perf_counter() - t0
    reps = Counter(repr(p.key) for p in full)
    support = sorted(reps)
    out = {"n_valid_unreduced": len(full), "n_reduced": len(support), "enumerate_s": t_enum,
           "representatives": {"min": min(reps.values()) if reps else 0, "max": max(reps.values()) if reps else 0}}
    rep_target = {k: reps[k] for k in support}
    for mode in ("uniform", "dfs"):
        counts, nodes, secs, misses = Counter(), 0, 0.0, 0
        for i in range(n_samples):
            pl = FragmentPlacer(slab, frag, sampling=mode, **kw)
            t0 = time.perf_counter()
            p = pl.sample_one(np.random.default_rng([seed, i, 0 if mode == "uniform" else 1]))
            secs += time.perf_counter() - t0
            nodes += pl.stats["nodes"]
            if p is None:
                misses += 1
                continue
            counts[repr(p.key)] += 1
        stats = distribution_stats(counts, support)
        stats["vs_representative_weighted"] = {k: v for k, v in distribution_stats(counts, support, rep_target).items()
                                               if k in ("tv", "kl", "tv_noise_floor_95")}
        stats.update({"seconds_per_sample": secs / n_samples, "nodes_per_sample": nodes / n_samples, "misses": misses,
                      "counts": {k: counts.get(k, 0) for k in support}})
        out[mode] = stats
    return out


def run(systems: dict, n_samples: int, seed: int, cases=None) -> dict:
    res = {}
    for name in cases or CASES:
        sysname, frag, extra = CASES[name]
        res[name] = run_case(systems[sysname], frag, extra, n_samples, seed)
    return res
