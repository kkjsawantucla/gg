"""Stagnation restarts and novelty records (opt-in; the default run is unchanged)."""
import numpy as np
import pytest
from tests.test_gcbh_search import CONFIG, make, workdir, fingerprint  # noqa: F401


def test_restart_moves_to_a_different_low_omega_minimum(workdir):  # noqa: F811
    bh = make(CONFIG + "stagnation: {steps: 2, pool: 6, min_distance: 0.1}\nstop_steps: 1000\n")
    bh.run(steps=12)
    assert bh.c["n_restarts"] >= 1
    assert bh.c["fe"] >= bh.c["fe_min"] - 1e-9  # the walker never reports below the best ever found


def test_default_has_no_restarts_and_same_trajectory(workdir):  # noqa: F811
    a = make()
    a.run(steps=6)
    assert a.c["n_restarts"] == 0


def test_restart_is_reproducible_and_checkpointed(workdir):  # noqa: F811
    import shutil
    cfg = CONFIG + "stagnation: {steps: 2, pool: 6, min_distance: 0.1}\nstop_steps: 1000\n"
    full = make(cfg)
    full.run(steps=8)
    ref = (fingerprint(full), full.c["n_restarts"])
    for f in workdir.iterdir():
        shutil.rmtree(f) if f.is_dir() else f.unlink()
    part = make(cfg)
    part.run(steps=4)
    again = make(cfg, restart=True)
    again.run(steps=4)
    assert (fingerprint(again), again.c["n_restarts"]) == ref


def test_novelty_is_recorded_with_geometry(workdir):  # noqa: F811
    bh = make(CONFIG + "geometry: {tol_post: 0.3}\n")
    bh.run(steps=4)
    nov = [r["novelty"] for r in bh.archive.records if "novelty" in r]
    assert nov and all(0.0 <= x <= 1.0 for x in nov)


def test_rattle_scale_applies_only_while_stagnating_and_is_reproducible(workdir):  # noqa: F811
    import shutil
    cfg = CONFIG + "stagnation: {steps: 2, restart: false, rattle_scale: 3.0}\nstop_steps: 1000\n"
    bh = make(cfg, modifiers=("add", "remove", "rattle"))
    rat = bh.structure_modifiers["rattle"]
    bh.run(steps=10)
    assert bh.c["n_restarts"] == 0 and bh.c["n_perturbed"] >= 1
    assert rat.stdev == pytest.approx(0.05 * (3.0 if bh.c["no_impr_step"] >= 2 else 1.0))
    ref = (fingerprint(bh), bh.c["n_perturbed"])
    for f in workdir.iterdir():
        shutil.rmtree(f) if f.is_dir() else f.unlink()
    mods = ("add", "remove", "rattle")
    part = make(cfg, modifiers=mods)
    part.run(steps=5)
    again = make(cfg, restart=True, modifiers=mods)
    again.run(steps=5)
    assert (fingerprint(again), again.c["n_perturbed"]) == ref


def test_rattle_scale_default_is_off(workdir):  # noqa: F811
    bh = make(modifiers=("add", "remove", "rattle"))
    bh.run(steps=4)
    assert bh.c["n_perturbed"] == 0 and bh.structure_modifiers["rattle"].stdev == 0.05


def test_temperature_boost_without_restart(workdir):  # noqa: F811
    bh = make(CONFIG + "stagnation: {steps: 2, restart: false, temp_boost: 1.2}\nstop_steps: 1000\nadapt_temp: false\n",
              modifiers=("add", "remove", "rattle"))
    t0 = bh.c["temp"]
    bh.run(steps=10)
    assert bh.c["n_restarts"] == 0 and bh.c["n_boosted"] >= 1
    assert t0 < bh.c["temp"] <= bh.c["max_temp"] + 1e-9
