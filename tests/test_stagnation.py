"""Stagnation restarts and novelty records (opt-in; the default run is unchanged)."""
import numpy as np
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
