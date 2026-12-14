"""Population-based exploration vs conventional GCBH at identical force-evaluation budgets.

Systems (``--system``):
* ``lattice``: analytic O/Cu(100) lattice gas (``lattice_gas.py``), 4x4 cell, 16 hollow sites; reference minimum from
  rigid enumeration + relaxation (``lattice_reference.py``).
* ``emt``: Cu(111) 3x3x2 + O/H, EMT (as ``policies.py``). EMT is a software-test model, not validated for O/H on Cu.

Arms: ``gcbh`` (one walker = conventional GCBH), ``walkers`` (N independent walkers), ``walkers+shared`` (shared
visited filter), ``shared+cross`` (+ elite set and CutSplice crossover, no restarts), ``+elite`` (shared + elite
restarts, no crossover), ``+crossover`` (shared + elite restarts + crossover).
Every arm: same initial structure, calculator, constraints, chemical potentials, relaxation settings and seeds
(arm-independent seed per index); the budget counts ALL force evaluations of ALL walkers, initial relaxations
included.

    python benchmarks/population.py --system lattice --seeds 20 --budget 3000 --out benchmarks/results/pop_lattice_raw.jsonl
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse
import json
import shutil
import tempfile
import time
from multiprocessing import Pool
import numpy as np
import yaml
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from gg.crossover import CutSplice
from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric
from gg.archive import MinimaArchive
from gg.modifiers import Add, Remove, Replace, Rattle
from gg.population import Population, PopulationConfig, PopulationWalker
from gg.predefined_sites import FlexibleSites

N_WALKERS = 4
EPOCH_EVALS = 50
COMMON = {"temp": 800, "fmax": 0.05, "stop_opt": 150, "stop_steps": 10**9, "max_bond_ratio": 1.2,
          "substrate_elements": ["Cu"]}
SYSTEMS = {
    "lattice": {"mu": {"O": -1.0132}, "cross_mu": {"O": -1.0132}},
    "emt": {"mu": {"O": 0.05, "H": 0.06}, "cross_mu": {"O": 0.05, "H": 0.06}},
}
GEOM = {"descriptor": "sorted", "rcut": 4.0, "tol_pre": 0.2, "tol_post": 0.3}
ARMS = {  # name: dict(n walkers, share_visited, elite_size, stagnation_steps (pool restarts), crossover, gcbh config extras)
    "gcbh": dict(n=1),  # conventional GCBH: default policy, graph-only uniqueness
    "gcbh+geometry": dict(n=1, extra={"geometry": GEOM}),
    "gcbh+ucb+geometry": dict(n=1, extra={"geometry": GEOM, "modifier_policy": "ucb"}),  # Phase B's best experimental setting
    "walkers": dict(n=N_WALKERS),
    "walkers+shared": dict(n=N_WALKERS, share=True),
    "+elite": dict(n=N_WALKERS, share=True, elite=8, stag=6),
    "shared+cross": dict(n=N_WALKERS, share=True, elite=8, cross=True),
    "+crossover": dict(n=N_WALKERS, share=True, elite=8, stag=6, cross=True),
}


def make_factory(system):
    return {"lattice": factory_lattice, "emt": factory_emt}[system]


def _build(system, ctx, crossover, extra):
    if system == "lattice":
        import lattice_gas as L
        s = L.slab()
        kw = dict(surf_coord=[3], surf_sym=["Cu"])  # threefold hollows only (the enumerated lattice)
    else:
        s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
        s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
        s.calc = EMT()
        kw = dict(surf_coord=[1, 2, 3], surf_sym=["Cu"])
    mu = SYSTEMS[system]["mu"]
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**COMMON, "chemical_potential": mu, "seed": ctx.seed, **extra}, f)
    bh = PopulationWalker(s, logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
    sites = FlexibleSites(constraints=True)
    for sp in mu:
        bh.add_modifier(Add(sites, sp, ads_id=[sp], **kw), f"add {sp}")
        bh.add_modifier(Remove(sites, sp), f"remove {sp}")
    if system == "emt":
        bh.add_modifier(Replace(sites, "O", "H"), "replace O->H")
    bh.add_modifier(Rattle(sites, stdev=0.1), "rattle")
    if crossover and ctx.elite_file:
        bh.add_modifier(CutSplice(ctx.elite_file, ["Cu"], mu), "crossover")
    return bh


class _Factory:
    """Picklable factory (arm options are stored on the instance)."""

    def __init__(self, system, crossover, extra):
        self.system, self.crossover, self.extra = system, crossover, extra

    def __call__(self, ctx):
        return _build(self.system, ctx, self.crossover, self.extra)


def factory_lattice(ctx):
    return _build("lattice", ctx, False, {})


def factory_emt(ctx):
    return _build("emt", ctx, False, {})


def one(job):
    system, arm, seed, budget = job
    o = ARMS[arm]
    n, share, elite, stag, cross, extra = o["n"], o.get("share", False), o.get("elite", 0), o.get("stag", 0), \
        o.get("cross", False), o.get("extra", {})
    home = os.getcwd()
    tmp = tempfile.mkdtemp(prefix="gg_pop_")
    try:
        cfg = PopulationConfig(n_walkers=n, epoch_evals=EPOCH_EVALS, seed=seed, share_visited=share,
                               elite_size=elite, stagnation_steps=stag)
        pool = Population(_Factory(system, cross, extra), os.path.join(tmp, "pool"), cfg)
        t0 = time.perf_counter()
        pool.run(budget)
        wall = time.perf_counter() - t0
        ev = pool.events()
        # post-hoc clustering of every relaxed minimum of every walker (sorted distances, 0.3 A, per composition)
        reps, cluster_of = [], []
        omegas = []
        for i in range(n):
            arch = MinimaArchive.open_readonly(os.path.join(pool.pool_dir, f"walker_{i}", "minima"))
            for r in arch.records:
                if r.get("omega") is None:
                    continue
                d = sorted_distance_descriptor(arch.read_structure(r["structure"]), 4.0)
                hit = next((k for k, (f, dd) in enumerate(reps) if f == r["formula"] and sorted_distance_metric(d, dd, 4.0) <= 0.3), None)
                if hit is None:
                    reps.append((r["formula"], d)); hit = len(reps) - 1
                cluster_of.append(hit); omegas.append(r["omega"])
        s = pool.summary()
        return {"system": system, "arm": arm, "seed": seed, "budget": budget, "wall": wall,
                "events": [[e["g"], e["omega"], e["formula"], e["modifier"], bool(e["accepted"]), e["walker"]] for e in ev],
                "summary": s, "n_relaxed_minima": len(omegas), "n_unique": len(reps),
                "minima": [[o, c] for o, c in zip(omegas, cluster_of)], "restarts": pool.stats["restarts"]}
    finally:
        os.chdir(home)
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", choices=list(SYSTEMS), default="lattice")
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--seed-start", type=int, default=0, help="first seed index (to resume a partial run into another file)")
    ap.add_argument("--budget", type=int, default=3000)
    ap.add_argument("--arms", default=",".join(ARMS))
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    jobs = [(a.system, arm, s, a.budget) for s in range(a.seed_start, a.seeds) for arm in a.arms.split(",")]
    with Pool(a.procs) as pool, open(a.out, "w") as f:
        for i, r in enumerate(pool.imap_unordered(one, jobs)):
            f.write(json.dumps(r) + "\n"); f.flush()
            best = min(e[1] for e in r["events"])
            print(f"{i + 1}/{len(jobs)} {r['arm']} seed {r['seed']} best {best:.3f} wall {r['wall']:.0f}s "
                  f"evals {r['summary']['total_evals']} uniq {r['n_unique']}/{r['n_relaxed_minima']}", flush=True)
