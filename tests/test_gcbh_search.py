"""Search-level regression tests on a tiny EMT Cu(111)+O system (a few seconds in total)."""
import json
import os
import pickle
import numpy as np
import pytest
from ase.build import fcc111
from ase.calculators.calculator import Calculator, all_changes
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.io import read
from ase.optimize import BFGS
from gg.gcbh import Gcbh, GcbhFlexOpt, STATE_KEYS, metropolis_probability
from gg.utils import get_area
from gg.modifiers import Add, Remove, Rattle
from gg.predefined_sites import FlexibleSites

CONFIG = """
temp: 800
seed: 11
fmax: 0.1
stop_opt: 60
stop_steps: 1000
max_bond_ratio: 1.2
substrate_elements: [Cu]
chemical_potential:
  O: -4.5
  H: -3.0
"""


def slab():
    s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 2]))
    s.calc = EMT()
    return s


def make(config=CONFIG, restart=False, optimizer=BFGS, modifiers=("add", "remove")):
    with open("input.yaml", "w") as f:
        f.write(config)
    bh = Gcbh(slab(), config_file="input.yaml", restart=restart, optimizer=optimizer)
    sites = FlexibleSites(constraints=True)
    if "add" in modifiers:
        bh.add_modifier(Add(sites, "O", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["O"]), "add")
        bh.add_modifier(Add(sites, "H", surf_coord=[1, 2, 3], surf_sym=["Cu"], ads_id=["H"]), "add H")
    if "remove" in modifiers:
        bh.add_modifier(Remove(sites, "O"), "remove")
        bh.add_modifier(Remove(sites, "H"), "remove H")
    if "rattle" in modifiers:
        bh.add_modifier(Rattle(sites, stdev=0.05), "rattle")
    return bh


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def fingerprint(bh):
    return (bh.c["nsteps"], round(bh.c["fe"], 10), round(bh.c["fe_min"], 10), round(bh.c["temp"], 10),
            tuple(np.round(bh.atoms.positions, 8).ravel()), len(bh.c["graphs"]), bh.c["no_impr_step"],
            tuple(sorted((k, round(v, 10)) for k, v in bh.c["mod_weights"].items())),
            bh.rng.bit_generator.state["state"]["state"])


# ---------------------------------------------------------------- Metropolis & units
def test_metropolis_probability_units():
    kt = 0.025852  # eV at 300 K
    assert metropolis_probability(-1.0, 300) == 1.0
    assert metropolis_probability(kt, 300) == pytest.approx(np.exp(-1), rel=1e-3)
    assert metropolis_probability(0.2, 300) < 1e-3


def test_area_normalization_does_not_change_acceptance(workdir):
    """With area: true the old code divided dF by the cell area (~65 A^2 here), accepting a
    +0.2 eV move at 300 K with p~0.9 instead of p~4e-4."""
    cfg = CONFIG.replace("temp: 800", "temp: 300") + "area: true\ninitialize: false\n"
    bh = make(cfg)
    bh.c["fe"], bh.c["fe_min"] = 0.0, 0.0
    bh.rng = type("Rng", (), {"uniform": staticmethod(lambda: 0.5)})()  # p must exceed 0.5
    a = slab()
    bh.accepting_new_structures(a, "add", 0.2)  # no O in 'a' => reference 0, dF = +0.2 eV total
    assert bh.c["fe"] == 0.0  # rejected
    bh.accepting_new_structures(a, "add", -0.2)
    assert bh.c["fe"] == pytest.approx(-0.2)  # downhill is always accepted and stored as a TOTAL value


# ---------------------------------------------------------------- failed optimizations
class NanCalc(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {"energy": float("nan"), "forces": np.zeros((len(atoms), 3))}


def test_unconverged_relaxation_is_reported_not_converged(workdir):
    bh = make(CONFIG + "initialize: false\nstop_opt: 2\nfmax: 0.0001\n")
    a = slab()
    a.rattle(0.2, seed=1)
    res = bh.optimize(a)
    assert res.status == "not_converged" and res.energy is None and not res.ok
    folder = workdir / "opt_folder" / "opt_1"
    assert json.load(open(folder / "gg_status.json"))["status"] == "not_converged"
    assert not (folder / "CONTCAR").exists() and (folder / "CONTCAR_failed").exists()


def test_converging_exactly_at_the_step_limit_is_still_converged(workdir):
    """Old criterion: nsteps == stop_opt meant failure even if the optimizer had converged."""
    a = slab(); a.rattle(0.05, seed=2)
    probe = make(CONFIG + "initialize: false\n")
    n = probe.optimize(a.copy()).nsteps
    assert n and n > 1
    bh = make(CONFIG.replace("stop_opt: 60", f"stop_opt: {n}") + "initialize: false\n")
    assert bh.optimize(a.copy()).ok


def test_non_finite_energy_is_invalid_and_never_enters_the_archive(workdir):
    bh = make(CONFIG + "initialize: false\n")
    a = slab(); a.calc = NanCalc()
    res = bh.optimize(a)
    assert res.status == "invalid" and res.energy is None
    with pytest.raises(RuntimeError, match="initial optimization failed"):
        make(CONFIG.replace("seed: 11", "seed: 12")).__class__  # sanity: class constructible
        bad = slab(); bad.calc = NanCalc()
        with open("input.yaml", "w") as f:
            f.write(CONFIG)
        Gcbh(bad, config_file="input.yaml")


def test_failed_candidates_do_not_touch_archives_or_graph_set(workdir):
    bh = make(CONFIG, modifiers=("add",))
    n_graphs, n_lm, n_traj = len(bh.c["graphs"]), bh.c["n_lm"], bh.c["n_traj"]
    bh.optimizer = type("Never", (BFGS,), {"run": lambda self, fmax=None, steps=None: False})
    with pytest.raises(RuntimeError, match="does not find a good structure"):
        bh.run(steps=1, maximum_trial=3)
    assert bh.c["n_failed"] == 3 and len(bh.c["failures"]) == 3
    assert (len(bh.c["graphs"]), bh.c["n_lm"], bh.c["n_traj"]) == (n_graphs, n_lm, n_traj)
    assert len(read("local_minima.traj", ":")) == n_lm
    # the structural class that "failed" is still proposable: nothing was marked visited
    bh.optimizer = BFGS
    bh.run(steps=1)
    assert bh.c["n_traj"] == n_traj + 1


def test_legacy_tuple_return_and_sentinels(workdir):
    bh = make(CONFIG + "initialize: false\n")
    bh.optimize = lambda atoms: (atoms, -1e6)  # old-style subclass returning a sentinel
    assert bh._relax(slab()).status == "failed"
    bh.optimize = lambda atoms: (atoms, -3.0)
    assert bh._relax(slab()).ok


# ---------------------------------------------------------------- graph filter vs geometric moves
def test_rattle_is_not_blocked_by_the_graph_prefilter(workdir):
    bh = make(modifiers=("rattle",))
    proposal = bh.move("rattle")
    # a rattled slab has the graph of an already visited structure -> the filter would reject it
    assert not bh._is_new(bh._make_graph(proposal))
    bh.run(steps=3)  # old code: RuntimeError "does not find a good structure"
    assert bh.c["n_traj"] == 1 + 3


# ---------------------------------------------------------------- reproducibility / restart
def run_n(bh, n):
    bh.run(steps=n)
    return bh


def test_same_seed_same_trajectory(workdir):
    a = fingerprint(run_n(make(), 5))
    os.makedirs("second"); os.chdir("second")
    assert fingerprint(run_n(make(), 5)) == a


def test_restart_is_equivalent_to_uninterrupted_run(workdir):
    ref = fingerprint(run_n(make(), 6))
    ref_lm = [round(a.get_potential_energy(), 8) for a in read("local_minima.traj", ":")]
    os.makedirs("restarted"); os.chdir("restarted")
    run_n(make(), 3)
    again = run_n(make(restart=True), 3)
    assert fingerprint(again) == ref
    assert [round(a.get_potential_energy(), 8) for a in read("local_minima.traj", ":")] == ref_lm


@pytest.mark.parametrize("crash_after_trajectory_write", [False, True])
def test_interrupted_run_recovers_exactly(workdir, crash_after_trajectory_write):
    ref_bh = run_n(make(), 6)
    ref, n_traj, n_lm = fingerprint(ref_bh), len(read("gcbh.traj", ":")), len(read("local_minima.traj", ":"))
    os.makedirs("crashed"); os.chdir("crashed")
    bh = make()
    bh.run(steps=3)
    calls = {"n": 0}
    if crash_after_trajectory_write:  # dies between the trajectory writes and the checkpoint
        real_dump = bh.dump
        def dump(*args, **kw):
            calls["n"] += 1
            if calls["n"] == 2:
                raise KeyboardInterrupt
            return real_dump(*args, **kw)
        bh.dump = dump
    else:                              # dies in the middle of a relaxation
        class Dying(BFGS):
            def run(self, *a, **kw):
                raise KeyboardInterrupt
        bh.optimizer = Dying
    with pytest.raises(KeyboardInterrupt):
        bh.run(steps=3)
    resumed = make(restart=True)
    assert resumed.c["n_traj"] == len(read("gcbh.traj", ":"))  # stale trajectory images were cut
    resumed.run(steps=3 - (resumed.c["nsteps"] - 4))
    assert fingerprint(resumed) == ref
    assert (len(read("gcbh.traj", ":")), len(read("local_minima.traj", ":"))) == (n_traj, n_lm)


def test_checkpoint_write_is_atomic(workdir, monkeypatch):
    bh = make()
    before = open("current_status.pkl", "rb").read()
    def boom(*a, **k):
        raise OSError("disk full")
    real = os.replace
    monkeypatch.setattr(os, "replace", boom)
    with pytest.raises(OSError):
        bh.dump()
    monkeypatch.setattr(os, "replace", real)
    assert open("current_status.pkl", "rb").read() == before  # old checkpoint intact


# ---------------------------------------------------------------- external optimizer
def _flex(script):
    with open("input.yaml", "w") as f:
        f.write(CONFIG + "initialize: false\n")
    open("optimize.sh", "w").write(script)
    s = slab()
    return GcbhFlexOpt(s, config_file="input.yaml", optimizer_file="optimize.sh", copied_files=[]), s


@pytest.mark.parametrize("code", [1, 3, 255])
def test_external_optimizer_positive_exit_codes_are_failures(workdir, code):
    bh, s = _flex(f"exit {code}\n")
    res = bh.optimize(s)
    assert res.status == "failed" and str(code) in res.message


def test_stale_output_is_not_mistaken_for_success(workdir):
    bh, s = _flex("exit 0\n")  # job 'succeeds' but writes no opt.traj
    stale = workdir / "opt_folder" / "opt_1"
    stale.mkdir(parents=True)
    (stale / "opt.traj").write_text("stale")
    (stale / "CONTCAR").write_text("stale")
    res = bh.optimize(s)
    assert res.status == "failed" and "opt.traj" in res.message
    assert not (workdir / "opt_folder" / "opt_1" / "CONTCAR").exists()
    assert (workdir / "opt_folder" / "opt_1.prev1" / "CONTCAR").exists()  # kept aside, not overwritten


def test_external_optimizer_success_and_reuse(workdir):
    script = "python - <<'EOF'\nfrom ase.io import read\nfrom ase.calculators.emt import EMT\nfrom ase.optimize import BFGS\n" \
             "a = read('input.traj'); a.calc = EMT(); BFGS(a, logfile=None).run(fmax=0.02)\n" \
             "from ase.io import write; write('opt.traj', a)\nEOF\n"
    bh, s = _flex(script)
    res = bh.optimize(s)
    assert res.ok and res.energy == pytest.approx(EMT().get_potential_energy(res.atoms))
    again = bh.optimize(s)  # same input in the same step folder: completed work is not redone
    assert again.message == "reused" and again.energy == res.energy


def test_legacy_checkpoint_is_loaded_without_touching_trajectories(workdir):
    """Pre-0.2 checkpoints: flat dict, area-normalised fe, no image counters."""
    bh = make(CONFIG + "area: true\n")
    bh.run(steps=2)
    total, n_traj = bh.c["fe"], len(read("gcbh.traj", ":"))
    legacy = {k: bh.c[k] for k in STATE_KEYS if k not in ("seed", "n_traj", "n_lm", "failures", "n_failed")}
    area = get_area(bh.atoms)
    legacy["fe"], legacy["fe_min"] = bh.c["fe"] / area, bh.c["fe_min"] / area
    pickle.dump(legacy, open("current_status.pkl", "wb"))
    again = make(CONFIG + "area: true\n", restart=True)
    assert again.c["fe"] == pytest.approx(total) and again.c["nsteps"] == bh.c["nsteps"]
    assert len(read("gcbh.traj", ":")) == n_traj and again.c["n_traj"] == n_traj  # nothing was cut
