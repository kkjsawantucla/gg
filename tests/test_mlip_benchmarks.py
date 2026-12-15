"""Offline tests of the MLIP benchmark framework (benchmarks/mlip, benchmarks/cloud): no GPU, no network, no cost."""
import json
import os

import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111
from ase.calculators.calculator import Calculator

from benchmarks.mlip import calculators as C
from benchmarks.mlip import metrics as Mt
from benchmarks.mlip.relaxation import relax
from benchmarks.mlip.systems import SYSTEMS, chemical_potentials
from benchmarks.mlip.run import execute, expand, job_id, load_campaign, state
from benchmarks.cloud.budget import BudgetError, Ledger, Limits, Resources, estimate_batch
from benchmarks.cloud import manifest as Mf
from benchmarks.cloud import modal_runner as R


# ------------------------------------------------------------------ calculators
def test_calculator_spec_validation():
    assert C.normalize("emt") == {"model": "emt", "device": "cpu", "dtype": "float64", "threads": 1}
    with pytest.raises(ValueError):
        C.normalize({"model": "mace-mh-1"})  # multi-head needs an explicit head
    with pytest.raises(ValueError):
        C.normalize({"model": "nope"})
    with pytest.raises(ValueError):
        C.normalize({"model": "emt", "dtype": "float16"})
    with pytest.raises(ValueError):
        C.normalize({"model": "emt", "colour": 1})
    assert C.normalize({"model": "mace-omat-0-small", "device": "cuda", "dtype": "float32"})["device"] == "cuda"
    assert C.MACE_MODELS["mace-mp-0-small"]["mace_name"] == "small"
    assert C.is_mlip({"model": "mace-mp-0-small"}) and not C.is_mlip("emt")


def test_generic_calculator_and_single_load():
    c1, _ = C.build({"model": "generic", "factory": "ase.calculators.lj:LennardJones", "kwargs": {"sigma": 2.0}})
    c2, _ = C.build({"model": "generic", "factory": "ase.calculators.lj:LennardJones", "kwargs": {"sigma": 2.0}})
    assert c1.inner is c2.inner  # one model per worker process


def test_force_evaluation_accounting():
    calc, _ = C.build("emt")
    calc.n_calls = 0
    s = fcc111("Cu", (2, 2, 2), vacuum=5.0)
    s.rattle(0.05, seed=1)
    r = relax(s, calc, fmax=0.05, steps=50)
    assert r.ok and r.n_force_evals == calc.n_calls and r.n_force_evals >= r.n_steps + 1
    r2 = relax(s, calc, fmax=1e-6, steps=2)
    assert r2.status == "unconverged" and r2.n_force_evals == 3


class Broken(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=()):
        raise RuntimeError("model blew up")


def test_numerical_failure_is_classified():
    calc = C.CountingCalculator(Broken())
    r = relax(fcc111("Cu", (2, 2, 2), vacuum=5.0), calc)
    assert r.status == "numerical_failure" and "blew up" in r.message


# ------------------------------------------------------------------ systems / chemistry bookkeeping
@pytest.mark.parametrize("name", sorted(SYSTEMS))
def test_systems_build_and_document(name):
    s = SYSTEMS[name]
    a, b = s.build(0), s.build(0)
    assert np.allclose(a.positions, b.positions)  # deterministic
    d = s.document()
    assert 10 <= d["n_atoms"] <= 100 and d["mlip_status"] in ("supported", "limited", "unsupported")


def test_grand_potential():
    a = Atoms("Cu4O2H")
    assert Mt.grand_potential(-10.0, a, {"O": -2.0, "H": -1.0}) == pytest.approx(-10.0 + 4.0 + 1.0)
    assert Mt.grand_potential(-10.0, a, None) == -10.0
    assert chemical_potentials({"O": -4.9}, {"O": -1.0}) == {"O": pytest.approx(-5.9)}


# ------------------------------------------------------------------ deduplication / metrics
def test_minimum_deduplication():
    ms = Mt.MinimaSet()
    a = fcc111("Cu", (2, 2, 2), vacuum=5.0)
    assert ms.add(a, -1.0) == (0, True)
    b = a.copy()
    b.rattle(0.001, seed=0)
    assert ms.add(b, -1.001)[1] is False          # same minimum (tiny displacement, |dE| < 0.01)
    assert ms.add(a, -1.5)[1] is True             # same geometry, different energy: distinct
    c = a.copy()
    c.positions[-1] += [0, 0, 1.5]
    assert ms.add(c, -1.0)[1] is True              # different geometry, same energy: distinct


def test_distribution_stats():
    sup = ["a", "b", "c", "d"]
    u = Mt.distribution_stats({k: 250 for k in sup}, sup)
    assert u["tv"] == pytest.approx(0) and u["coverage"] == 1 and u["kl"] == pytest.approx(0)
    skew = Mt.distribution_stats({"a": 1000}, sup)
    assert skew["tv"] == pytest.approx(0.75) and skew["coverage"] == 0.25 and skew["kl"] == pytest.approx(np.log(4))
    assert Mt.success_rate(5, 10)["lo"] < 0.5 < Mt.success_rate(5, 10)["hi"]
    assert Mt.bootstrap_median_ci([1, 2, 3])["median"] == 2
    assert Mt.best_curve([(10, 5.0), (20, 3.0), (30, 4.0)], [0, 15, 30]) == [None, 5.0, 3.0]


def test_fragment_analysis_dissociation():
    a = Atoms("OH", positions=[[0, 0, 0], [0, 0, 0.97]])
    t = Mt.bond_graph(a)
    assert not Mt.fragment_analysis(a, [0, 1], [0], {"Cu"}, t)["dissociated"]
    a.positions[1] = [0, 0, 3.0]
    out = Mt.fragment_analysis(a, [0, 1], [0], {"Cu"}, t)
    assert out["dissociated"] and not out["connectivity_preserved"] and out["mode"] == 0


# ------------------------------------------------------------------ seeds / sampling
def test_deterministic_jobs_and_sampling():
    c = load_campaign("smoke")
    j1, j2 = expand(c), expand(c)
    assert [j["id"] for j in j1] == [j["id"] for j in j2] and len({j["id"] for j in j1}) == len(j1)
    assert job_id({"a": 1, "b": 2}) == job_id({"b": 2, "a": 1})
    from benchmarks.mlip.sampling import run_case
    s = SYSTEMS["oh-cu111"]
    kw = {"denticity": 3, "max_residual": 1.0, "pair_tolerance": 0.3,
          "site": {"coordination": [1], "surface": {"element": "Cu", "depth": 1}}}
    r1 = run_case(s, "CO3", kw, 30, 0)
    r2 = run_case(s, "CO3", kw, 30, 0)
    assert r1["dfs"]["counts"] == r2["dfs"]["counts"] and r1["n_reduced"] == 18
    assert r1["uniform"]["outside_support"] == 0 and r1["dfs"]["outside_support"] == 0


def test_placement_candidates_seeded():
    from benchmarks.mlip.placement import candidates
    s = SYSTEMS["formate-cu111"]
    slab = s.build()
    for m in ("rigid", "dfs", "random_geometric"):
        a, _ = candidates(s, slab, m, 3, np.random.default_rng(7))
        b, _ = candidates(s, slab, m, 3, np.random.default_rng(7))
        assert len(a) == 3 and all(np.allclose(x["atoms"].positions, y["atoms"].positions) for x, y in zip(a, b))


# ------------------------------------------------------------------ budget
def _est(usd=1.0, runtime=100.0):
    return {"force_evals": 10, "runtime_s": runtime, "usd": usd, "reserve_usd": usd * 2, "exceeds_runtime_limit": False}


def test_budget_default_zero_refuses(tmp_path):
    led = Ledger(str(tmp_path / "l.json"))
    assert led.limits.max_budget_usd == 0
    with pytest.raises(BudgetError):
        led.admit("b1", _est(0.01), ["j"])


def test_budget_reservation_and_duplicates(tmp_path):
    led = Ledger(str(tmp_path / "l.json"), Limits(max_budget_usd=5.0))
    led.admit("b1", _est(1.0), ["j1"])                     # reserves $2
    with pytest.raises(BudgetError):
        led.admit("b1", _est(1.0), ["j1"])                 # duplicate
    led.admit("b2", _est(1.4), ["j2"])                     # $4.8 committed
    with pytest.raises(BudgetError):
        led.admit("b3", _est(0.2), ["j3"])                 # would exceed $5
    led.submitted("b1", "fc-1")
    led.settle("b1", "completed", 100.0, 0.001)            # settled at measured runtime
    assert led.committed_usd() == pytest.approx(2.8 + (100 + led.limits.startup_s) * 0.001)
    led.settle("b2", "failed", None, 0.001)                # unknown runtime: full reservation charged
    assert led.summary()["batches"] == {"completed": 1, "failed": 1}
    assert Ledger(str(tmp_path / "l.json")).committed_usd() == pytest.approx(led.committed_usd())  # persisted


def test_estimate_and_plan_offline():
    e = estimate_batch(1000, 0.1, Resources("L4"), Limits())
    assert e["runtime_s"] == pytest.approx(90 + 60 + 100) and e["reserve_usd"] == pytest.approx(2 * e["usd"])
    c = load_campaign("pilot")
    m = Mf.plan(c, "gpu", "L4", 5.0, "calibration")
    assert m["n_jobs"] == 4 and m["total_reserve_usd"] > 0 and all(b["throughput_source"] == "assumed" for b in m["batches"])
    m2 = Mf.plan(c, "gpu", "L4", 5.0, "main", measured={"formate-cu111/cuda": {"seconds_per_force_eval": 0.01}})
    assert m2["total_reserve_usd"] < Mf.plan(c, "gpu", "L4", 5.0, "main")["total_reserve_usd"]
    small = Mf.fit_budget(Mf.plan(c, "gpu", "L4", 0.5, "main"))
    assert small["total_reserve_usd"] <= 0.5


# ------------------------------------------------------------------ worker failure, mocked Modal, cancellation, restart
def test_worker_failure_is_recorded_and_retryable(tmp_path):
    bad = {"campaign": "t", "kind": "search", "system": "does-not-exist", "method": "grammar_gcbh", "budget": 10,
           "seed": 0, "calculator": {"model": "emt"}, "relax": {"fmax": 0.1, "steps": 10}}
    bad["id"] = job_id(bad)
    r = execute(bad, str(tmp_path))
    assert r["status"] == "failed" and state(bad, str(tmp_path)) == "failed"


class Handle:
    def __init__(self, fn, batch, fail=None):
        self.object_id, self._fn, self._b, self._fail = f"fc-{batch['batch']}", fn, batch, fail

    def get(self):
        if self._fail:
            raise self._fail
        return self._fn(self._b)


def _manifest(tmp_path):
    c = load_campaign("smoke")
    c["seeds"] = [0]
    for k in ("placement", "search", "descriptor", "throughput"):
        c.pop(k)
    c["sampling"]["n_samples"] = 20
    m = Mf.plan(c, "cpu", "L4", 5.0, "all", limits=Limits(max_budget_usd=5.0))
    m["rates"] = m["rates"]
    return m


def test_mocked_modal_submit_resume_and_cancel(tmp_path):
    out = str(tmp_path / "out")
    m = _manifest(tmp_path)
    led = Ledger(str(tmp_path / "ledger.json"), Limits(max_budget_usd=5.0))
    calls = []

    def spawn(b):
        calls.append(b["batch"])
        return Handle(lambda bb: R.run_batch(bb["job_specs"], str(tmp_path / "remote"), str(tmp_path / "models")), b)
    res = R.submit(m, led, spawn, out)
    assert all(x["status"] == "completed" for x in res["batches"]) and len(calls) == m["n_batches"]
    assert all(state(j, out) == "done" for b in m["batches"] for j in b["job_specs"])
    # restart: nothing is re-submitted
    R.submit(m, led, spawn, out)
    assert len(calls) == m["n_batches"]
    # cancellation of in-flight batches
    led2 = Ledger(str(tmp_path / "ledger2.json"), Limits(max_budget_usd=5.0))
    R.submit(m, led2, lambda b: Handle(None, b), str(tmp_path / "out2"), wait=False)
    cancelled = []
    assert R.cancel_all(led2, cancelled.append) and cancelled
    assert led2.summary()["batches"] == {"cancelled": len(cancelled)}
    # a crashed worker is settled as failed and charged conservatively
    led3 = Ledger(str(tmp_path / "ledger3.json"), Limits(max_budget_usd=5.0))
    r3 = R.submit(m, led3, lambda b: Handle(None, b, fail=TimeoutError("worker timeout")), str(tmp_path / "out3"))
    assert r3["batches"][0]["status"] == "failed" and led3.committed_usd() > 0


def test_plan_hash_changes_with_plan(tmp_path):
    m = _manifest(tmp_path)
    h = R.plan_hash(m)
    m["batches"][0]["estimate"]["reserve_usd"] += 0.01
    assert R.plan_hash(m) != h


def test_paid_execution_refused_without_authorization(capsys):
    assert R.cli("pilot", "calibration", execute=True, max_budget_usd=0.0) == 2
    assert "refused" in capsys.readouterr().out
    assert R.cli("pilot", "calibration", execute=True, max_budget_usd=5.0, confirm="wrong") == 2


def test_aggregation(tmp_path):
    out = str(tmp_path)
    c = load_campaign("smoke")
    c["seeds"] = [0]
    c["placement"] = {"systems": ["oh-cu111"], "methods": ["rigid", "random_geometric"], "n_candidates": 2}
    c["search"] = {"systems": ["o-cu111"], "methods": ["grammar_gcbh", "stochastic_walk"], "budget": 40}
    c["sampling"]["n_samples"] = 20
    for k in ("descriptor", "throughput"):
        c.pop(k)
    jobs = expand(c)
    for j in jobs:
        assert execute(j, out)["status"] == "ok"
    from benchmarks.cloud.aggregate import aggregate
    from benchmarks.mlip.reporting import report
    s = aggregate(out, jobs, c)
    report(out, s, c)
    for f in ("results.csv", "metrics.json", "failed_jobs.json", "provenance.json", "report.md"):
        assert os.path.exists(os.path.join(out, f))
    met = json.load(open(os.path.join(out, "metrics.json")))
    assert "oh-cu111/rigid" in met["placement"] and "o-cu111/grammar_gcbh" in met["search"]
    assert "o-cu111/stochastic_walk" in met["search_unavailable"]
    assert met["search"]["o-cu111/grammar_gcbh"]["force_evals"]["median"] >= 40
