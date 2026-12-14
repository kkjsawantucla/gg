"""Modifier-selection policies on an inexpensive Gcbh system, at equal force-evaluation budget.

System: Cu(111) 3x3 slab, 2 layers (bottom fixed), O and H adsorbates, EMT, six modifiers
(Add O, Add H, Remove O, Remove H, Replace O->H, Rattle). EMT is NOT a validated model of O/H on
Cu; the chemical potentials are chosen so that adsorption is favourable and the composition
and the arrangement both matter (a rugged, variable-composition landscape), not to represent
a real reservoir. The benchmark measures the *search*, with the calculator as a given.

Every configuration uses the same initial structure, constraints, calculator, chemical
potentials, temperature, relaxation settings and seeds, and stops when the relaxations have used
``--budget`` force evaluations (``Gcbh.c["n_evals"]``, steps + 1 per relaxation).

Second system (``--system lattice``, Phase B validation): the analytic O/Cu(111) lattice-gas calculator of
``lattice_gas.py`` (Cu(111) 3x3x2, 18 hollow sites, frustrated pair interactions) whose rigid-lattice ground
state is known by exact enumeration of all 2^18 occupations (``lattice_reference.py``). Modifiers: Add O,
Remove O, hop of one O (Translate), small and large Rattle.

Usage:  python benchmarks/policies.py run --seeds 20 --budget 3000 --out benchmarks/results/policies_raw.jsonl
        python benchmarks/policies.py run --system lattice4 ...   # 4x4 variant, 32 hollows, reference by lattice_reference_large.py
        python benchmarks/policies.py run --system lattice --seeds 20 --out benchmarks/results/lattice_raw.jsonl
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse
import json
import resource
import shutil
import tempfile
import time
from multiprocessing import Pool
import numpy as np
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from gg.gcbh import Gcbh
from gg.modifiers import Add, Remove, Replace, Rattle, Translate
from gg.predefined_sites import FlexibleSites

BASE = {"temp": 800, "fmax": 0.05, "stop_opt": 150, "stop_steps": 10**9, "max_bond_ratio": 1.2,
        "substrate_elements": ["Cu"], "chemical_potential": {"O": 0.05, "H": 0.06}}
STAG = {"steps": 12, "pool": 8, "min_distance": 0.3}
STAG5 = {"steps": 5, "pool": 8, "min_distance": 0.3}
GEOM = {"descriptor": "sorted", "rcut": 4.0, "tol_pre": 0.2, "tol_post": 0.3}
CONFIGS = {
    "heuristic": {},  # the historical algorithm: baseline
    "heuristic+geometry": {"geometry": GEOM},
    "uniform": {"modifier_policy": "uniform"},
    "static": {"modifier_policy": "static"},
    "ucb": {"modifier_policy": "ucb"},
    "thompson": {"modifier_policy": "thompson"},
    "ucb+geometry": {"modifier_policy": "ucb", "geometry": GEOM},
    "thompson+geometry": {"modifier_policy": "thompson", "geometry": GEOM},
    "ctx_thompson": {"modifier_policy": "ctx_thompson"},
    "ctx_thompson+geometry": {"modifier_policy": "ctx_thompson", "geometry": GEOM},
    # Phase B: reward ablations (UCB + geometry) and stagnation restarts
    "ucb+geometry:reward=new_minimum": {"modifier_policy": "ucb", "geometry": GEOM,
                                        "modifier_policy_params": {"reward_weights": {"new_minimum": 1.0}}},
    "ucb+geometry:reward=downhill": {"modifier_policy": "ucb", "geometry": GEOM,
                                     "modifier_policy_params": {"reward_weights": {"downhill": 1.0}}},
    "ucb+geometry:reward=+novelty": {"modifier_policy": "ucb", "geometry": GEOM,
                                     "modifier_policy_params": {"reward_weights": {
                                         "new_minimum": 0.25, "downhill": 0.25, "best": 0.25, "novelty": 0.25}}},
    # Phase B (continued): remaining reward terms
    "ucb+geometry:reward=best": {"modifier_policy": "ucb", "geometry": GEOM,
                                 "modifier_policy_params": {"reward_weights": {"best": 1.0}}},
    "ucb+geometry:reward=novelty": {"modifier_policy": "ucb", "geometry": GEOM,
                                    "modifier_policy_params": {"reward_weights": {"novelty": 1.0}}},
    "ucb+geometry:reward=nm+best": {"modifier_policy": "ucb", "geometry": GEOM,
                                    "modifier_policy_params": {"reward_weights": {"new_minimum": 0.5, "best": 0.5}}},
    # stagnation handling with a trigger that fires (steps 5)
    "heuristic+restart5": {"stagnation": STAG5},
    "heuristic+rattle3": {"stagnation": {"steps": 5, "restart": False, "rattle_scale": 3.0}},
    "heuristic+boost": {"stagnation": {"steps": 5, "restart": False, "temp_boost": 1.5}},
    "heuristic+restart5+rattle3+boost": {"stagnation": {**STAG5, "rattle_scale": 3.0, "temp_boost": 1.5}},
    "ucb+geometry+restart5": {"modifier_policy": "ucb", "geometry": GEOM, "stagnation": STAG5},
    "ucb+geometry+rattle3": {"modifier_policy": "ucb", "geometry": GEOM,
                             "stagnation": {"steps": 5, "restart": False, "rattle_scale": 3.0}},
    # novelty-driven selectors (need geometry) and EXP3
    "novelty_eps+geometry": {"modifier_policy": "novelty_eps", "geometry": GEOM},
    "thompson+geometry:reward=novelty": {"modifier_policy": "thompson", "geometry": GEOM,
                                         "modifier_policy_params": {"reward_weights": {"novelty": 1.0}}},
    "exp3": {"modifier_policy": "exp3"},
    "exp3+geometry": {"modifier_policy": "exp3", "geometry": GEOM},
    "heuristic+restart": {"stagnation": STAG},
    "heuristic+geometry+restart": {"geometry": GEOM, "stagnation": STAG},
    "ucb+geometry+restart": {"modifier_policy": "ucb", "geometry": GEOM, "stagnation": STAG},
    "thompson+geometry+cost": {"modifier_policy": "thompson", "modifier_policy_params": {"cost_aware": True},
                               "geometry": GEOM},
}


LATTICE_MU = -1.0132  # eV, as in lattice_reference.py (single-O hollow adsorption -1.1332 + 0.12)
LATTICE_BASE = {"temp": 500, "fmax": 0.05, "stop_opt": 150, "stop_steps": 10**9, "max_bond_ratio": 1.2,
                "substrate_elements": ["Cu"], "chemical_potential": {"O": LATTICE_MU}}


def build_lattice(config, seed, n=3):
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import lattice_gas as L
    import yaml
    s = L.slab(n)
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**LATTICE_BASE, **config, "seed": seed}, f)
    bh = Gcbh(s, logfile=None, config_file="input.yaml")
    sites = FlexibleSites(constraints=True)
    bh.add_modifier(Add(sites, "O", ads_id=["O"], surf_coord=[1, 2, 3], surf_sym=["Cu"]), "add O")
    bh.add_modifier(Remove(sites, "O"), "remove O")
    bh.add_modifier(Translate(sites, translate=(True, True, False), max_translate=(1.5, 1.5, 0.0), surf_sym=["O"],
                              pick_random=True), "hop O")
    bh.add_modifier(Rattle(sites, stdev=0.1), "rattle 0.1")
    bh.add_modifier(Rattle(sites, stdev=0.3), "rattle 0.3")
    return bh


def build(config, seed, system="emt"):
    if system in ("lattice", "lattice4"):
        return build_lattice(config, seed, 4 if system == "lattice4" else 3)
    s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    s.calc = EMT()
    import yaml
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**BASE, **config, "seed": seed}, f)
    bh = Gcbh(s, logfile=None, config_file="input.yaml")
    sites = FlexibleSites(constraints=True)
    kw = dict(surf_coord=[1, 2, 3], surf_sym=["Cu"])
    bh.add_modifier(Add(sites, "O", ads_id=["O"], **kw), "add O")
    bh.add_modifier(Add(sites, "H", ads_id=["H"], **kw), "add H")
    bh.add_modifier(Remove(sites, "O"), "remove O")
    bh.add_modifier(Remove(sites, "H"), "remove H")
    bh.add_modifier(Replace(sites, "O", "H"), "replace O->H")
    bh.add_modifier(Rattle(sites, stdev=0.1), "rattle")
    return bh


def one(job):
    name, seed, budget, system = job
    home = os.getcwd()
    tmp = tempfile.mkdtemp(prefix="gg_bench_")
    os.chdir(tmp)
    try:
        bh = build(CONFIGS[name], seed, system)
        curve = [(bh.c["n_evals"], bh.c["fe_min"])]  # (force evaluations, best omega so far)
        t0 = time.perf_counter()
        while bh.c["n_evals"] < budget:
            bh.run(steps=1)
            curve.append((bh.c["n_evals"], bh.c["fe_min"]))
        wall = time.perf_counter() - t0
        stats = bh.policy.state_dict()["stats"]
        calc_time = sum(v["time"] for v in stats.values())
        minima = [(r["omega"], r["formula"], r.get("modifier")) for r in bh.archive.records
                  if r.get("omega") is not None]
        # structures (relaxed minima) for post-hoc unique counting
        structs = [bh.archive.read_structure(r["structure"]) for r in bh.archive.records if r.get("omega") is not None]
        from gg.descriptors import sorted_distance_descriptor
        descs = [sorted_distance_descriptor(a, 4.0) for a in structs]
        res = {"config": name, "system": system, "seed": seed, "curve": curve, "wall": wall, "relax_wall": calc_time,
               "n_relax": bh.c["n_relax"], "n_failed": bh.c["n_failed"], "n_prefiltered": bh.c["n_prefiltered"],
               "n_steps": bh.c["nsteps"], "n_restarts": bh.c["n_restarts"], "n_boosted": bh.c["n_boosted"],
               "n_perturbed": bh.c["n_perturbed"], "fe_min": bh.c["fe_min"], "minima": minima,
               "best_formula": bh.atoms.get_chemical_formula(), "usage": {k: v["n"] for k, v in stats.items()},
               "maxrss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
               "descs": [[d[0]] + [b.tolist() for b in d[1:]] for d in descs]}
        return res
    finally:
        os.chdir(home)
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run"])
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--seed-start", type=int, default=0)
    ap.add_argument("--budget", type=int, default=3000)
    ap.add_argument("--configs", default=",".join(CONFIGS))
    ap.add_argument("--system", choices=["emt", "lattice", "lattice4"], default="emt")
    ap.add_argument("--out", default="benchmarks/results/policies_raw.jsonl")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    jobs = [(c, s, a.budget, a.system) for s in range(a.seed_start, a.seeds) for c in a.configs.split(",")]
    with Pool(a.procs) as pool, open(a.out, "w") as f:
        for i, r in enumerate(pool.imap_unordered(one, jobs)):
            r["budget"] = a.budget
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"{i + 1}/{len(jobs)} {r['config']} seed {r['seed']} best {r['fe_min']:.3f} wall {r['wall']:.0f}s", flush=True)
