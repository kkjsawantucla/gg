"""Benchmark of the multi-anchor fragment placement engine (CPU only).

The legacy ``Add``/``AddBi`` rows of ``results/molecular_placement.json`` were measured with gg 0.8.0 before those
modifiers were retired (same slabs, fragments and site definitions); this script reproduces the engine rows.

    python benchmarks/molecular_placement.py [--sizes 3 4 5 6] [--out benchmarks/molecular_placement.json]

For every surface size and denticity the same Cu(111) slab, fragment and site definition are used by both
implementations (legacy only exists for 1 and 2 anchors). Reported per case: wall time of the exhaustive
enumeration, peak traced memory, time to the first valid candidate (lazy), time for a bounded batch (10),
candidate assignments examined, assignments rejected by pairwise geometric pruning, and the number of unique
valid configurations. Legacy has no pruning counters (it enumerates site pairs then filters), so those columns
are reported as the number of site pairs it considers.
"""
import argparse
import json
import time
import tracemalloc
import numpy as np
from ase.build import fcc111
from ase.constraints import FixAtoms
from gg.data import adsorbates
from gg.transform import Fragment, FragmentPlacer

SITE = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}


def slab(n):
    a = fcc111("Cu", (n, n, 3), vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 1]))
    return a


def timed(fn):
    tracemalloc.start()
    t0 = time.perf_counter()
    out = fn()
    dt = time.perf_counter() - t0
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    return out, dt, peak / 2 ** 20


def new_case(a, denticity):
    # the same formate geometry as the legacy run (gg.data), anchors = its two O atoms
    name = {1: "OH", 2: Fragment(adsorbates["HCOO"], anchors=[[0, 3]], labels=["O1", "C", "H", "O2"]),
            3: "CO3"}[denticity]
    site = SITE if denticity < 3 else {"coordination": [1], "surface": {"element": "Cu", "depth": 1}}
    kw = dict(denticity=denticity, site=site, max_residual=1.0 if denticity == 3 else None,
              pair_tolerance=0.3 if denticity == 3 else 0.5)
    pl = FragmentPlacer(a, name, **kw)
    res, t_all, mem = timed(pl.enumerate)
    stats = dict(pl.stats)
    pl2 = FragmentPlacer(a, name, **kw)
    t0 = time.perf_counter()
    pl2.sample_one(np.random.default_rng(0))
    t_first = time.perf_counter() - t0
    pl3 = FragmentPlacer(a, name, **kw)
    t0 = time.perf_counter()
    pl3.batch(10, np.random.default_rng(1))
    t_batch = time.perf_counter() - t0
    uniq = len(FragmentPlacer(a, name, **kw).enumerate(unique=True))
    return {"impl": "engine", "enumerate_s": t_all, "peak_MiB": mem, "first_s": t_first, "batch10_s": t_batch,
            "candidates": len(res), "unique_assignments": uniq, "nodes_examined": stats["nodes"],
            "pruned_pair": stats["pruned_pair"], "rejected_residual": stats["rejected_residual"],
            "rejected_contact": stats["rejected_contact"], "rejected_inward": stats["rejected_inward"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[3, 4, 5, 6])
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    rows = []
    for n in args.sizes:
        a = slab(n)
        for d in (1, 2, 3):
            for fn in (new_case,):
                row = {"n": n, "atoms": len(a), "denticity": d, **fn(a, d)}
                rows.append(row)
                print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}), flush=True)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
