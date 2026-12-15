"""GCBH and population walkers record into the shared network without changing their decisions."""
import os
import numpy as np
import yaml
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from gg.gcbh import Gcbh
from gg.modifiers import Add, Remove, Rattle
from gg.network import Network
from gg.population import Population, PopulationConfig, PopulationWalker, working_directory
from gg.predefined_sites import FlexibleSites

CFG = {"temp": 800, "fmax": 0.1, "stop_opt": 60, "stop_steps": 10 ** 9, "max_bond_ratio": 1.2, "max_bond": 0,
       "substrate_elements": ["Cu"], "chemical_potential": {"O": -4.5}, "seed": 3}


def slab():
    s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    s.calc = EMT()
    return s


def _mods(bh):
    sites = FlexibleSites(constraints=True)
    bh.add_modifier(Add(sites, "O", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["O"]), "add")
    bh.add_modifier(Remove(sites, "O"), "remove")
    bh.add_modifier(Rattle(sites, stdev=0.05), "rattle")


def _run(directory, network, steps=6, restart=False):
    with working_directory(str(directory)):
        with open("input.yaml", "w") as f:
            yaml.safe_dump({**CFG, "network": network}, f)
        bh = Gcbh(slab(), logfile=None, config_file="input.yaml", restart=restart)
        _mods(bh)
        bh.run(steps=steps)
        out = (bh.c["fe"], bh.c["fe_min"], bh.c["n_evals"], np.round(bh.atoms.positions, 8).tolist())
        if bh.network is not None:
            bh.network.close()
        return out, bh


def test_recording_does_not_change_gcbh(tmp_path):
    plain, _ = _run(tmp_path / "a", None)
    db = str(tmp_path / "net.sqlite")
    recorded, bh = _run(tmp_path / "b", db)
    assert plain == recorded
    net = Network(db)
    trans = net.events("WHERE kind='transformation' AND product IS NOT NULL")
    assert len(trans) == bh.c["nsteps"] - 1 - bh.c["n_failed"]  # every relaxed step, initial excluded
    assert all(e["rule"] in ("add", "remove", "rattle") for e in trans)
    assert net.events("WHERE kind='discovery'") and net.check() == []
    accepted = [e for e in trans if e["accepted"]]
    if accepted:  # parents follow the walker: an accepted product is the next parent
        later = [e for e in trans if e["id"] > accepted[0]["id"]]
        assert not later or later[0]["parent"] == accepted[0]["product"]


def test_gcbh_restart_replays_idempotently(tmp_path):
    db = str(tmp_path / "net.sqlite")
    _run(tmp_path / "a", db, steps=3)
    n = Network(db).n_events()
    _run(tmp_path / "a", db, steps=3, restart=True)
    net = Network(db)
    keys = [r[0] for r in net.db.execute("SELECT key FROM events")]
    assert len(keys) == len(set(keys)) and net.n_events() > n


def factory(ctx):
    with open("input.yaml", "w") as f:
        yaml.safe_dump({**CFG, "seed": ctx.seed}, f)
    bh = PopulationWalker(slab(), logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
    _mods(bh)
    return bh


def test_population_walkers_share_one_network(tmp_path):
    cfg = PopulationConfig(n_walkers=2, epoch_evals=40, seed=5, network="configurations.sqlite")
    pool = Population(factory, str(tmp_path / "pool"), cfg)
    pool.run(200)
    net = Network(str(tmp_path / "pool" / "configurations.sqlite"))
    walkers = {e["walker"] for e in net.events()}
    assert walkers == {"0", "1"} and net.check() == []
    assert {r["id"] for r in net.runs()} == {"population-5"}
