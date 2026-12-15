"""Population layer: walker equivalence with Gcbh, pool determinism (in-process vs processes, resume),
shared archive, elite diversity, restarts."""
import os
import numpy as np
import yaml
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from gg.gcbh import Gcbh
from gg.modifiers import Add, Remove, Rattle
from gg.population import Population, PopulationConfig, PopulationWalker, EliteSet, working_directory
from gg.predefined_sites import FlexibleSites

CFG = {"temp": 800, "fmax": 0.1, "stop_opt": 60, "stop_steps": 10**9, "max_bond_ratio": 1.2,
       "substrate_elements": ["Cu"], "chemical_potential": {"O": -4.5}}


def slab():
    s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    s.calc = EMT()
    return s


def factory(ctx):
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**CFG, "seed": ctx.seed}, f)
    bh = PopulationWalker(slab(), logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
    sites = FlexibleSites(constraints=True)
    bh.add_modifier(Add(sites, "O", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["O"]), "add")
    bh.add_modifier(Remove(sites, "O"), "remove")
    bh.add_modifier(Rattle(sites, stdev=0.05), "rattle")
    return bh


def events(pool):
    return [(round(e["g"], 6), e["walker"], round(e["omega"], 8), e["formula"]) for e in pool.events()]


def test_walker_without_sharing_is_bit_identical_to_gcbh(tmp_path):
    out = []
    for cls, sub in ((Gcbh, "a"), (PopulationWalker, "b")):
        with working_directory(str(tmp_path / sub)):
            with open("input.yaml", "w") as f:
                yaml.safe_dump({**CFG, "seed": 3}, f)
            bh = cls(slab(), logfile=None, config_file="input.yaml")
            sites = FlexibleSites(constraints=True)
            bh.add_modifier(Add(sites, "O", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["O"]), "add")
            bh.add_modifier(Remove(sites, "O"), "remove")
            bh.add_modifier(Rattle(sites, stdev=0.05), "rattle")
            bh.run(steps=6)
            out.append((bh.c["fe"], bh.c["fe_min"], bh.c["n_evals"], np.round(bh.atoms.positions, 8).tolist()))
    assert out[0] == out[1]


def test_pool_inprocess_equals_processes_and_resume(tmp_path):
    cfg = PopulationConfig(n_walkers=2, epoch_evals=40, seed=5, share_visited=True, elite_size=4,
                           stagnation_steps=3)
    a = Population(factory, str(tmp_path / "a"), cfg)
    a.run(400)
    cfg_mp = PopulationConfig(**{**cfg.__dict__, "processes": 2})
    b = Population(factory, str(tmp_path / "b"), cfg_mp)
    b.run(400)
    assert events(a) == events(b) and a.summary()["total_evals"] == b.summary()["total_evals"] >= 400
    # resume: stop after a few epochs, reopen, finish
    c = Population(factory, str(tmp_path / "c"), cfg)
    c.step(); c.step()
    c2 = Population(factory, str(tmp_path / "c"), cfg)
    c2.run(400)
    assert events(c2) == events(a)


def test_shared_network_prefilters_other_walkers_minima(tmp_path):
    cfg = PopulationConfig(n_walkers=3, epoch_evals=40, seed=1, share_visited=True)
    pool = Population(factory, str(tmp_path / "p"), cfg)
    pool.run(500)
    s = pool.summary()
    assert s["n_prefiltered"] > 0 and pool.shared_upto is not None
    assert os.path.exists(str(tmp_path / "p" / "network.sqlite"))
    assert s["total_evals"] == s["n_evals"] + s["init_evals"]
    best = pool.best()
    assert best is not None and np.isfinite(best[0])


def test_elite_diversity_constraint():
    base = slab()
    el = EliteSet(size=3, tol=0.3)
    a = base.copy(); a.set_chemical_symbols(a.get_chemical_symbols())
    twin = base.copy(); twin.positions += 0.01  # same geometry
    assert el.add(a, -1.0) == "added"
    assert el.add(twin, -0.5) == "duplicate"
    assert el.add(twin, -2.0) == "replaced" and len(el) == 1 and el.best()["omega"] == -2.0
    other = base.copy(); other.positions[-1] += [0.8, 0, 0]
    assert el.add(other, -0.1) == "added" and len(el) == 2
    for k in range(3):
        o = base.copy(); o.positions[-1 - k] += [0.9 + k, 0.5, 0]
        el.add(o, 1.0 + k)
    assert len(el) <= 3 and [e["omega"] for e in el.entries] == sorted(e["omega"] for e in el.entries)


def test_elite_save_load_roundtrip(tmp_path):
    el = EliteSet(size=3, tol=0.3)
    for k in range(3):
        s = slab(); s.positions[-1] += [0.7 * (k + 1), 0, 0]; el.add(s, float(-k))
    p = str(tmp_path / "e.traj"); el.save(p)
    el2 = EliteSet.load(p, size=3, tol=0.3)
    assert [e["omega"] for e in el2.entries] == [e["omega"] for e in el.entries]


def test_restart_moves_a_stagnated_walker(tmp_path):
    cfg = PopulationConfig(n_walkers=2, epoch_evals=30, seed=2, elite_size=5, stagnation_steps=1)
    pool = Population(factory, str(tmp_path / "p"), cfg)
    pool.run(600)
    assert pool.stats["restarts"] > 0


def transform_factory(ctx):
    """Walkers whose modifiers come from a declarative configuration (gg.config)."""
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**CFG, "seed": ctx.seed}, f)
    bh = PopulationWalker(slab(), logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
    bh.add_modifiers_from_config({
        "selections": {"substrate": {"element": "Cu"}, "adsorbate": {"not": "substrate"}},
        "modifiers": {
            "add": {"type": "Add", "sites": {"surface": "substrate"}, "ads": "O", "surf_coord": [3],
                    "surf_sym": ["Cu"], "ads_id": ["O"]},
            "hop": {"preset": "atom_hop", "element": "O", "select": "adsorbate"},
            "remove": {"preset": "vacancy", "element": "O"},
        }})
    return bh


def test_population_with_declarative_modifiers_is_deterministic_and_resumable(tmp_path):
    cfg = PopulationConfig(n_walkers=2, epoch_evals=30, seed=2, share_visited=True, elite_size=3)
    a = Population(transform_factory, str(tmp_path / "a"), cfg)
    a.run(150)
    c = Population(transform_factory, str(tmp_path / "c"), cfg)
    c.step()
    c2 = Population(transform_factory, str(tmp_path / "c"), cfg)
    c2.run(150)
    assert events(c2) == events(a) and len(events(a)) > 0
