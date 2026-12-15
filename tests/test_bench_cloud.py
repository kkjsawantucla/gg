"""Offline regression tests of expenditure control, manifests, orchestration and accounting (no network, no cost).

Covers: repeated failed submissions, billed retries before success, concurrent admission (threads and processes),
ledger recovery, duplicate submissions across workflow runs, ambiguous submission failures, interrupted
orchestrators, cancellation, manifest tampering, commit/checkpoint/environment mismatches, unauthorized execution,
incomplete paired blocks, force-evaluation accounting, aggregation and mocked cloud execution/retrieval.
"""
import json
import math
import multiprocessing as mp
import os
import shutil
import threading

import numpy as np
import pytest
from ase.build import fcc111
from ase.calculators.emt import EMT

from benchmarks.cloud import manifest as M
from benchmarks.cloud import orchestrate as O
from benchmarks.cloud.budget import (BudgetError, Ledger, LedgerUnavailable, Limits, Resources, estimate_batch)
from benchmarks.cloud.ledger_store import FileStore, MemoryStore, ModalDictStore
from benchmarks.cloud.worker import run_invocation
from benchmarks.mlip import calculators as C
from benchmarks.mlip.run import load_campaign

COMMIT = "c0ffee"


def est(usd=0.5, runtime=100.0, rate=0.001):
    return {"force_evals": 10, "runtime_s": runtime, "usd": usd, "usd_per_second": rate, "reserve_usd": 2 * usd,
            "exceeds_runtime_limit": False}


def new_ledger(cap=5.0, store=None):
    led = Ledger(store or MemoryStore())
    led.init_campaign("t", cap, Limits(max_budget_usd=cap, startup_s=10.0))
    return led


# ------------------------------------------------------------------ input validation
@pytest.mark.parametrize("kw", [{"max_budget_usd": -1}, {"max_budget_usd": math.nan}, {"max_budget_usd": math.inf},
                                {"max_runtime_s": 0}, {"max_concurrency": 0}, {"max_concurrency": 1.5},
                                {"max_retries": -1}, {"max_concurrency": 100}, {"startup_s": -5}])
def test_limits_reject_invalid(kw):
    with pytest.raises(ValueError):
        Limits(**kw)


def test_estimate_validation_and_retry_reserve():
    e = estimate_batch(1000, 0.1, Resources("L4"), Limits())
    assert e["runtime_s"] == pytest.approx(90 + 60 + 100) and e["reserve_usd"] == pytest.approx(2 * e["usd"])
    for bad in (-1, math.nan, math.inf):
        with pytest.raises(ValueError):
            estimate_batch(bad, 0.1, Resources("L4"), Limits())
        with pytest.raises(ValueError):
            estimate_batch(10, bad, Resources("L4"), Limits())
    with pytest.raises(ValueError):
        Resources("H200")
    long = estimate_batch(10 ** 6, 1.0, Resources("L4"), Limits(max_runtime_s=600))
    assert long["exceeds_runtime_limit"]


# ------------------------------------------------------------------ ledger semantics
def test_uninitialised_ledger_and_zero_cap_refuse():
    led = Ledger(MemoryStore())
    with pytest.raises(BudgetError):
        led.admit("b", "h", est(), ["j"], "run1", 5.0)
    led0 = new_ledger(cap=0.0)
    with pytest.raises(BudgetError):
        led0.admit("b", "h", est(0.001), ["j"], "run1", 5.0)


def test_repeated_failed_submissions_keep_history_and_charges():
    led = new_ledger(cap=5.0)
    a1 = led.admit("b", "h", est(0.5), ["j"], "run1", 5.0)
    led.submitting(a1)
    led.submitted(a1, "fc-1")
    led.settle(a1, "failed")                                      # charged the full $1 reservation
    with pytest.raises(BudgetError):                              # no silent retry
        led.admit("b", "h", est(0.5), ["j"], "run2", 5.0)
    a2 = led.admit("b", "h", est(0.5), ["j"], "run2", 5.0, retry_failed=True)
    led.submitting(a2)
    led.submitted(a2, "fc-2")
    led.settle(a2, "failed")
    st = led.state()
    assert [st["attempts"][a]["state"] for a in st["batches"]["b"]] == ["failed", "failed"]  # both kept
    assert led.summary()["committed_usd"] == pytest.approx(2.0)   # first failure never overwritten
    assert led.summary()["estimated_settled_usd"] == pytest.approx(2.0)


def test_success_after_billed_provider_retries_is_charged_for_every_invocation():
    led = new_ledger()
    a = led.admit("b", "h", est(0.5, rate=0.001), ["j"], "run1", 5.0)
    led.submitting(a)
    led.submitted(a, "fc")
    led.invocation(a, "inv1", 300.0, "running")        # crashed attempt (provider retried it)
    led.invocation(a, "inv2", 200.0, "completed")
    led.invocation(a, "inv2", 200.0, "completed")      # idempotent
    led.settle(a, "completed")
    lim = Limits(startup_s=10.0)
    assert led.summary()["estimated_settled_usd"] == pytest.approx((300 + 10 + 200 + 10) * 0.001)
    assert led.summary()["provider_invocations"] == 2 and lim.startup_s == 10.0


def test_unknown_runtime_invocation_charged_at_timeout():
    led = new_ledger()
    a = led.admit("b", "h", est(0.5, rate=0.001), ["j"], "run1", 5.0)
    led.submitting(a)
    led.submitted(a, "fc")
    led.invocation(a, "inv1", None, "running")         # marker without end: worker died mid-run
    led.invocation(a, "inv2", 100.0, "completed")
    led.settle(a, "completed")
    lim = led.state()["limits"]
    assert led.summary()["estimated_settled_usd"] == pytest.approx((lim["max_runtime_s"] + 10 + 100 + 10) * 0.001)


def test_failed_and_cancelled_keep_conservative_reservation():
    led = new_ledger()
    a = led.admit("b", "h", est(0.5), ["j"], "run1", 5.0)
    led.submitting(a)
    led.submitted(a, "fc")
    led.invocation(a, "i", 5.0, "running")             # observed cost is tiny, but retries may be unobserved
    led.settle(a, "cancelled")
    assert led.summary()["committed_usd"] == pytest.approx(1.0)


def test_cumulative_accounting_includes_all_states_and_cap():
    led = new_ledger(cap=3.0)
    done = led.admit("b1", "h", est(0.5), ["j1"], "r", 3.0)
    led.submitting(done)
    led.submitted(done, "f1")
    led.invocation(done, "i", 90.0, "completed")
    led.settle(done, "completed")                       # (90+10)*0.001 = 0.1
    out = led.admit("b2", "h", est(0.5), ["j2"], "r", 3.0)  # outstanding reservation $1
    with pytest.raises(BudgetError):                    # 0.1 + 1 + 2 > 3 (cap)
        led.admit("b3", "h", est(1.0), ["j3"], "r", 10.0)
    s = led.summary()
    assert s["committed_usd"] == pytest.approx(1.1) and s["reserved_outstanding_usd"] == pytest.approx(1.0)
    assert s["attempts"] == {"completed": 1, "reserved": 1} and out


def test_run_budget_is_enforced_separately_from_cap():
    led = new_ledger(cap=5.0)
    led.admit("b1", "h", est(0.5), ["j1"], "run1", 1.5)
    with pytest.raises(BudgetError):
        led.admit("b2", "h", est(0.5), ["j2"], "run1", 1.5)   # run1 authorized only $1.5
    led.admit("b2", "h", est(0.5), ["j2"], "run2", 1.5)       # a different authorized run


def test_duplicate_submission_across_workflow_runs():
    store = MemoryStore()
    new_ledger(store=store).admit("b", "h", est(), ["j"], "run1", 5.0)
    other_run = Ledger(store)                              # a later workflow run: fresh process, same durable store
    with pytest.raises(BudgetError, match="duplicate"):
        other_run.admit("b", "h", est(), ["j"], "run2", 5.0)


def test_ambiguous_submission_keeps_reservation_and_blocks_duplicates():
    led = new_ledger()
    a = led.admit("b", "h", est(0.5), ["j"], "r", 5.0)
    led.submitting(a)
    led.submit_failed(a, "connection reset", definitely_not_submitted=False)
    assert led.state()["attempts"][a]["state"] == "ambiguous" and led.summary()["committed_usd"] == pytest.approx(1.0)
    with pytest.raises(BudgetError):
        led.admit("b", "h", est(0.5), ["j"], "r2", 5.0)
    led.release_unobserved(a, "operator", "no marker after deadline")  # explicit, logged operator decision
    assert led.summary()["committed_usd"] == 0.0


def test_store_failure_fails_closed():
    class Broken:
        def read(self):
            raise ConnectionError("dict unreachable")

        def try_append(self, *a):
            raise ConnectionError("dict unreachable")
    with pytest.raises(LedgerUnavailable):
        Ledger(Broken()).admit("b", "h", est(), ["j"], "r", 5.0)

    class LostWrite(MemoryStore):
        def try_append(self, seq, event):
            if event["type"] == "reserve":
                raise TimeoutError("write outcome unknown")
            return super().try_append(seq, event)
    led = Ledger(LostWrite())
    led.init_campaign("t", 5.0, Limits(max_budget_usd=5.0))
    with pytest.raises(LedgerUnavailable):
        led.admit("b", "h", est(), ["j"], "r", 5.0)


def test_modal_dict_store_detects_lost_entries():
    class FakeDict(dict):
        def put(self, k, v, skip_if_exists=False):
            if skip_if_exists and k in self:
                return False
            self[k] = v
            return True
    d = FakeDict()
    st = ModalDictStore("x", "env", dict_obj=d)
    assert st.try_append(0, {"seq": 0}) and not st.try_append(0, {"seq": 0})
    with pytest.raises(RuntimeError, match="lost or expired"):
        ModalDictStore("x", "env", snapshot_count=5, dict_obj=d).read()
    with pytest.raises(LedgerUnavailable):
        Ledger(ModalDictStore("x", "env", snapshot_count=5, dict_obj=d)).state()


def test_concurrent_admission_threads():
    led = new_ledger(cap=3.0)
    ok, refused = [], []

    def go(i):
        try:
            ok.append(Ledger(led.store).admit(f"b{i}", "h", est(0.5), [f"j{i}"], "r", 100.0))
        except BudgetError:
            refused.append(i)
    ts = [threading.Thread(target=go, args=(i,)) for i in range(12)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert len(ok) == 3 and len(refused) == 9 and led.summary()["committed_usd"] == pytest.approx(3.0)


def _proc_admit(path, i, q):
    try:
        Ledger(FileStore(path)).admit("same-batch" if i % 2 else f"b{i}", "h", est(0.5), [f"j{i}"], f"run{i}", 100.0)
        q.put("ok")
    except BudgetError:
        q.put("refused")


def test_concurrent_orchestrator_processes_file_store(tmp_path):
    path = str(tmp_path / "ledger")
    led = new_ledger(cap=2.0, store=FileStore(path))
    q = mp.get_context("fork").Queue()
    ps = [mp.get_context("fork").Process(target=_proc_admit, args=(path, i, q)) for i in range(8)]
    for p in ps:
        p.start()
    for p in ps:
        p.join()
    res = [q.get() for _ in ps]
    st = led.state()
    assert res.count("ok") == 2 and led.summary()["committed_usd"] <= 2.0 + 1e-9
    assert len(st["batches"].get("same-batch", [])) <= 1           # never admitted twice
    assert [e["seq"] for e in led.store.read()] == list(range(len(led.store.read())))


def test_ledger_recovery_after_process_loss(tmp_path):
    path = str(tmp_path / "ledger")
    led = new_ledger(store=FileStore(path))
    a = led.admit("b", "h", est(), ["j"], "r", 5.0)
    led.submitting(a)                         # orchestrator dies here (no call id recorded)
    del led
    rec = Ledger(FileStore(path))              # a new runner
    assert rec.state()["attempts"][a]["state"] == "submitting"
    assert rec.summary()["committed_usd"] == pytest.approx(1.0)   # still held
    with pytest.raises(BudgetError):
        rec.admit("b", "h", est(), ["j"], "r2", 5.0)


# ------------------------------------------------------------------ manifests
def _thr(c, gpu="L4", spe=0.05):
    return {"calculator": C.spec_key({**c["calculator"], "device": "cuda"}), "gpu": gpu,
            "systems": {"formate-cu111/cuda": {"seconds_per_force_eval": spe}}}


@pytest.fixture
def pilot(monkeypatch):
    monkeypatch.setenv("GG_COMMIT", COMMIT)
    return load_campaign("pilot")


def test_plan_calibration_and_measured_throughput_required(pilot):
    m = M.plan(pilot, "calibration", "L4", 0.5)
    assert m["throughput_source"] == "assumed" and m["fits_budget"] and m["git_commit"] == COMMIT
    assert m["checkpoint"]["sha256"] == C.MACE_MODELS["mace-mp-0-small"]["sha256"]
    with pytest.raises(M.PlanError, match="measured throughput"):
        M.plan(pilot, "placement", "L4", 2.0)
    with pytest.raises(M.PlanError, match="measured throughput"):     # measured on another GPU: not used
        M.plan(pilot, "placement", "L4", 2.0, throughput=_thr(pilot, gpu="T4"))
    with pytest.raises(M.PlanError, match="exceeds stage allocation"):
        M.plan(pilot, "calibration", "L4", 0.51)
    with pytest.raises(M.PlanError):
        M.plan(pilot, "calibration", "H100", 0.5)


def test_budget_reduction_keeps_complete_blocks_and_recomputes_totals(pilot):
    full = M.plan(pilot, "search", "L4", 1.5, throughput=_thr(pilot, spe=0.01))
    small = M.plan(pilot, "search", "L4", full["minimum_reserve_usd"] + 1e-6, throughput=_thr(pilot, spe=0.01))
    assert len(small["seeds"]) == 2 <= len(full["seeds"])
    for m in (full, small):
        assert m["total_reserve_usd"] == pytest.approx(sum(b["estimate"]["reserve_usd"] for b in m["batches"]))
        assert m["n_jobs"] == sum(len(b["jobs"]) for b in m["batches"])
        assert m["total_force_evals"] == sum(b["estimate"]["force_evals"] for b in m["batches"])
        methods = {}
        for b in m["batches"]:
            for j in b["job_specs"]:
                methods.setdefault(j["seed"], set()).add(j["method"])
        assert all(v == set(pilot["search"]["methods"]) for v in methods.values())   # never drop a method
    with pytest.raises(M.PlanError, match="minimum"):
        M.plan(pilot, "search", "L4", small["minimum_reserve_usd"] * 0.9, throughput=_thr(pilot, spe=0.01))


def test_incomplete_block_is_refused(pilot):
    jobs = [j for j in __import__("benchmarks.mlip.run", fromlist=["expand"]).expand(pilot, "gpu", ("search",))
            if not (j["seed"] == 0 and j["method"] == "graph_fixed")]
    with pytest.raises(M.PlanError, match="incomplete block"):
        M.check_blocks(jobs, pilot)


def test_manifest_tampering_and_mismatches_are_rejected(pilot, monkeypatch):
    m = M.plan_from_inputs({"campaign": "pilot", "stage": "calibration", "authorized_usd": 0.5})
    cf = M.campaign_for(m["inputs"])
    M.verify(m, m["plan_hash"], cf, 0.5, COMMIT)
    M.verify(m, m["plan_hash"], None, 0.5, COMMIT)
    forged = json.loads(json.dumps(m))                              # self-consistent, but not what this code plans
    forged["batches"][0]["estimate"]["reserve_usd"] = 0.01
    forged["total_reserve_usd"] = 0.01
    forged["plan_hash"] = M.plan_hash(forged)
    with pytest.raises(M.PlanError, match="regenerated plan differs"):
        M.verify(forged, forged["plan_hash"], cf, 0.5, COMMIT)
    inj = json.loads(json.dumps(m))
    inj["inputs"]["model"] = "generic"                              # inputs outside the allowlist
    inj["plan_hash"] = M.plan_hash(inj)
    with pytest.raises(M.PlanError):
        M.verify(inj, inj["plan_hash"], None, 0.5, COMMIT)
    cases = []
    t = json.loads(json.dumps(m))
    t["batches"][0]["estimate"]["reserve_usd"] = 0.0001          # cheaper-looking plan
    cases.append((t, m["plan_hash"], cf, 0.5, COMMIT))
    t = json.loads(json.dumps(m))
    t["batches"][0]["job_specs"][0]["n"] = 999                   # more work, same id
    t["plan_hash"] = M.plan_hash(t)
    cases.append((t, t["plan_hash"], cf, 0.5, COMMIT))
    cases.append((m, "0" * 64, cf, 0.5, COMMIT))                # hash not authorized
    cases.append((m, m["plan_hash"], cf, 0.5, "deadbeef"))     # different commit
    cases.append((m, m["plan_hash"], {**cf, "relax": {"fmax": 0.01}}, 0.5, COMMIT))   # changed config
    cases.append((m, m["plan_hash"], cf, 0.0, COMMIT))          # unauthorized (no budget)
    cases.append((m, m["plan_hash"], cf, 5.0, COMMIT))          # budget differs from the planned one
    t = json.loads(json.dumps(m))
    t["checkpoint"]["sha256"] = "1" * 64
    t["plan_hash"] = M.plan_hash(t)
    cases.append((t, t["plan_hash"], cf, 0.5, COMMIT))          # checkpoint mismatch
    t = json.loads(json.dumps(m))
    t["environment"]["benchmarks/requirements/modal-worker.txt"] = "x"
    t["plan_hash"] = M.plan_hash(t)
    cases.append((t, t["plan_hash"], cf, 0.5, COMMIT))          # incompatible environment
    for args in cases:
        with pytest.raises(M.PlanError):
            M.verify(*args)


# ------------------------------------------------------------------ mocked Modal: execute, retries, recovery, cancel
class FakeBackend:
    """Executes worker invocations in-process (EMT smoke jobs) and keeps markers/results in a fake volume dir."""

    def __init__(self, vol, fail_spawn=None, crash_first=False, run=True):
        self.vol, self.calls, self.fail_spawn, self.crash_first, self.run = vol, {}, fail_spawn, crash_first, run
        self.cancelled = []

    def spawn(self, gpu, payload):
        if self.fail_spawn:
            raise self.fail_spawn
        cid = f"fc-{len(self.calls)}"
        if not self.run:
            self.calls[cid] = ("running", None)
            return cid
        if self.crash_first:  # provider retry: first invocation dies after writing its start marker
            d = os.path.join(self.vol, payload["campaign"], "attempts", payload["attempt"])
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "0-crashed.json"), "w") as f:
                json.dump({"invocation": "0-crashed", "runtime_s": None, "status": "running"}, f)
        r = run_invocation(payload, self.vol, os.path.join(self.vol, "models"), lambda: None, COMMIT)
        self.calls[cid] = ("done", r)
        return cid

    def poll(self, cid):
        return self.calls[cid]

    def cancel(self, cid):
        self.cancelled.append(cid)
        self.calls[cid] = ("cancelled", "cancelled")

    def markers(self, campaign, attempt):
        d = os.path.join(self.vol, campaign, "attempts", attempt)
        return [json.load(open(os.path.join(d, f))) for f in sorted(os.listdir(d))] if os.path.isdir(d) else []

    def fetch_job(self, campaign, job_id, dest):
        src = os.path.join(self.vol, campaign, "jobs", job_id)
        if not os.path.isdir(src):
            return False
        shutil.copytree(src, os.path.join(dest, "jobs", job_id), dirs_exist_ok=True)
        return True


def _smoke_manifest(monkeypatch):
    import copy
    import benchmarks.mlip.run as run_mod
    monkeypatch.setenv("GG_COMMIT", COMMIT)
    c = load_campaign("smoke")
    c.update(seeds=[0], cap_usd=1.0, limits={"max_runtime_s": 1800, "max_retries": 1, "startup_s": 10,
                                             "model_load_s": 10})
    c["stages"]["search"]["max_usd"] = 1.0
    c["search"] = {"systems": ["o-cu111"], "methods": ["conventional_bh", "graph_fixed"], "budget": 30}
    monkeypatch.setattr(run_mod, "load_campaign", lambda name: copy.deepcopy(c))
    m = M.plan_from_inputs({"campaign": "smoke", "stage": "search", "gpu": "L4", "authorized_usd": 1.0})
    return M.campaign_for(m["inputs"]), m


def test_mocked_execute_reconcile_retrieve(tmp_path, monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    led = Ledger(MemoryStore())
    be = FakeBackend(str(tmp_path / "vol"), crash_first=True)
    res = O.execute(m, c, m["plan_hash"], 1.0, led, be, "run1", "tester", COMMIT)
    assert len(res["submitted"]) == m["n_batches"] and not res["ambiguous"]
    # a second workflow run with the same manifest submits nothing
    again = O.execute(m, c, m["plan_hash"], 1.0, Ledger(led.store), be, "run2", "tester", COMMIT)
    assert not again["submitted"] and len(again["skipped"]) == m["n_batches"]
    O.reconcile(led, be, c["campaign"])
    s = led.summary()
    assert s["attempts"] == {"completed": m["n_batches"]} and s["provider_invocations"] == 2 * m["n_batches"]
    lim = led.state()["limits"]
    assert s["estimated_settled_usd"] >= m["n_batches"] * (lim["max_runtime_s"] + lim["startup_s"]) * \
        m["batches"][0]["estimate"]["usd_per_second"] - 1e-9     # crashed retry charged at the timeout
    out = str(tmp_path / "out")
    os.makedirs(out)
    r = O.retrieve(m, led, be, out)
    assert r["downloaded"] == m["n_jobs"] and os.path.exists(os.path.join(out, "report.md"))
    met = json.load(open(os.path.join(out, "metrics.json")))
    assert met["search_by_ensemble"]["fixed"]["n_complete_blocks"] == 1
    from benchmarks.cloud.__main__ import md_ledger
    from benchmarks.cloud.lifecycle import results_tables
    md = results_tables(r["summary"]) + md_ledger(led.summary())
    assert "verified provider billing" in md and "not entered" in md and "graph_fixed" in md


def test_mocked_ambiguous_spawn_and_interrupted_workflow(tmp_path, monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    led = Ledger(MemoryStore())
    res = O.execute(m, c, m["plan_hash"], 1.0, led, FakeBackend(str(tmp_path), fail_spawn=ConnectionError("reset")),
                    "run1", "t", COMMIT)
    assert len(res["ambiguous"]) == 1 and not res["submitted"]
    assert led.summary()["reserved_outstanding_usd"] == pytest.approx(m["batches"][0]["estimate"]["reserve_usd"])
    # the next workflow run must not resubmit the ambiguous batch
    res2 = O.execute(m, c, m["plan_hash"], 1.0, Ledger(led.store), FakeBackend(str(tmp_path)), "run2", "t", COMMIT)
    assert not res2["submitted"]
    # reconciliation without markers keeps the reservation; explicit release after the deadline frees it
    O.reconcile(led, FakeBackend(str(tmp_path)), c["campaign"])
    assert led.summary()["attempts"] == {"ambiguous": 1}
    O.reconcile(led, FakeBackend(str(tmp_path)), c["campaign"], release_unobserved_after_s=-1, actor="op")
    assert led.summary()["committed_usd"] == 0.0


def test_mocked_cancellation_never_starts_replacements(tmp_path, monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    led = Ledger(MemoryStore())
    be = FakeBackend(str(tmp_path), run=False)
    O.execute(m, c, m["plan_hash"], 1.0, led, be, "run1", "t", COMMIT)
    n_calls = len(be.calls)
    out = O.cancel(led, be)
    assert len(out) == m["n_batches"] and len(be.cancelled) == m["n_batches"] and len(be.calls) == n_calls
    assert led.summary()["attempts"] == {"cancelled": m["n_batches"]}
    assert led.summary()["committed_usd"] == pytest.approx(m["total_reserve_usd"])


def test_unauthorized_or_mismatched_execution_starts_nothing(tmp_path, monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    be = FakeBackend(str(tmp_path))
    for h, budget, commit in (("bad", 1.0, COMMIT), (m["plan_hash"], 0.0, COMMIT), (m["plan_hash"], 1.0, "other")):
        with pytest.raises(M.PlanError):
            O.execute(m, c, h, budget, Ledger(MemoryStore()), be, "r", "t", commit)
    assert be.calls == {}


def test_worker_refuses_other_commit(tmp_path):
    with pytest.raises(RuntimeError, match="refused"):
        run_invocation({"commit": "a", "campaign": "x", "attempt": "y", "batch": "b", "job_specs": []},
                       str(tmp_path), str(tmp_path), lambda: None, "b")


def test_cli_dry_run_writes_verifiable_manifest(tmp_path, monkeypatch, capsys):
    from benchmarks.cloud.__main__ import main
    monkeypatch.setenv("GG_COMMIT", COMMIT)
    out = str(tmp_path / "p")
    assert main(["dry-run", "--stage", "calibration", "--budget-usd", "0.6", "--out", out, "--summary", ""]) == 0
    m = M.load(os.path.join(out, "manifest_calibration.json"))
    M.verify(m, m["plan_hash"], None, m["authorized_usd"], COMMIT)     # reproducible from this checkout
    assert "nothing was submitted" in capsys.readouterr().out
    # without measured throughput placement is not sized from assumed GPU performance
    assert main(["dry-run", "--stage", "placement", "--budget-usd", "2", "--out", out, "--summary", ""]) == 0
    st = json.load(open(os.path.join(out, "status.json")))
    assert st["stages"]["placement"]["status"] == "sized after calibration"
    with pytest.raises(M.PlanError, match="measured throughput"):
        M.plan_from_inputs({"campaign": "pilot", "stage": "placement", "authorized_usd": 2.0})


def test_requirements_worker_matches_verified_environment():
    root = os.path.join(os.path.dirname(__file__), "..", "benchmarks", "requirements")

    def pins(name):
        return [x for x in open(os.path.join(root, name)).read().splitlines() if x and not x.startswith("#")]
    assert pins("mace.txt") == pins("modal-worker.txt") and "mace-torch==0.3.17" in pins("mace.txt")


# ------------------------------------------------------------------ force-evaluation accounting
def test_counting_calculator_counts_model_executions_not_requests():
    calc = C.CountingCalculator(EMT())
    a = fcc111("Cu", (2, 2, 2), vacuum=5.0)
    a.calc = calc
    a.get_potential_energy()
    a.get_forces()                     # served from cache: no model execution
    a.get_potential_energy()
    assert calc.n_calls == 1
    a.positions[0, 2] += 0.01
    a.get_forces()
    assert calc.n_calls == 2
    calc.results, calc.atoms = {}, None  # wrapper cache dropped, inner still caches: no extra execution
    a.get_potential_energy()
    assert calc.n_calls == 2 and calc.by_category.get("repeat_geometry") == 1


def test_counting_calculator_extra_passes_and_strict_limit():
    class TwoPass(EMT):
        def get_stress(self, atoms=None):
            self.results.pop("stress", None)
            self.calculate(atoms, ["stress"], [])   # a separate model pass for stress
            return super().get_stress(atoms)
    calc = C.CountingCalculator(TwoPass(), limit=2)
    a = fcc111("Cu", (2, 2, 2), vacuum=5.0, periodic=True)
    a.calc = calc
    a.get_stress()
    assert calc.n_calls == 2 and calc.by_category["extra_passes"] == 1
    a.positions[0, 2] += 0.01
    with pytest.raises(C.ForceBudgetExhausted):
        a.get_potential_energy()
    assert calc.n_calls == 2               # the model never ran beyond the limit


def test_search_budget_is_strict_and_categorised(tmp_path):
    from benchmarks.mlip import global_search as G
    from benchmarks.mlip.run import _mu
    from benchmarks.mlip.systems import SYSTEMS
    calc, _ = C.build("emt")
    s = SYSTEMS["o-cu111"]
    mu, _ = _mu(s, {"model": "emt"})
    for method in ("conventional_bh", "graph_fixed", "random_gcbh", "grammar_gcbh"):
        r = G.run(s, method, calc, mu, {"fmax": 0.1, "steps": 40}, 0, 50, str(tmp_path / method))
        assert r["status"] == "ok" and r["force_evals"] <= 50 and r["overshoot"] == 0
        assert r["ensemble"] == G.METHODS[method]["ensemble"]
        assert all(h[0] <= 50 for h in r["history"])
        cats = r.get("eval_categories")
        if cats:
            assert sum(cats.values()) == r["force_evals"]


def test_diagnostics_flag_without_invalidating_chemistry():
    from ase import Atoms
    from benchmarks.mlip import diagnostics as D
    slab = fcc111("Cu", (3, 3, 3), vacuum=8.0)
    top = slab.positions[:, 2].max()
    oh = slab + Atoms("OH", positions=[[0, 0, top + 1.9], [0, 0, top + 2.87]])
    d = D.classify(oh, "converged", {"Cu"}, oh, {"fragment_formulas": ["HO"]})
    assert d["flags"] == ["converged"] and d["valid"]
    split = oh.copy()
    split.positions[-1] = [2.5, 1.4, top + 1.0]          # O + H on the surface: dissociation (chemistry, not error)
    d = D.classify(split, "converged", {"Cu"}, oh, {"fragment_formulas": ["HO"]})
    assert "fragment_dissociation" in d["flags"] and d["valid"]
    gone = oh.copy()
    gone.positions[-2:, 2] += 6.0
    d = D.classify(gone, "converged", {"Cu"}, oh, {"fragment_formulas": ["HO"]})
    assert "desorption" in d["flags"] and d["valid"]
    d = D.classify(gone, "converged", {"Cu"}, oh, {"fragment_formulas": ["HO"], "invalid": ["desorption"]})
    assert not d["valid"]                                  # only when a system policy says so
    crash = oh.copy()
    crash.positions[-2] = crash.positions[0] + [0.1, 0, 0]
    assert "numerical_instability" in D.classify(crash, "converged", {"Cu"}, oh)["flags"]
    assert "unconverged" in D.classify(oh, "unconverged", {"Cu"}, oh)["flags"]
    recon = oh.copy()
    recon.positions[18:27] += np.random.default_rng(0).normal(0, 0.8, (9, 3))
    assert "substrate_reconstruction" in D.classify(recon, "converged", {"Cu"}, oh)["flags"]


# ------------------------------------------------------------------ GitHub Actions helpers
def test_workflow_input_validation(monkeypatch):
    from benchmarks.cloud import gha
    good = {"OPERATION": "run", "STAGE": "full", "SYSTEM": "all", "MODEL": "mace-mp-0-small", "HEAD": "none",
            "GPU": "L4", "PRECISION": "float32", "BUDGET_USD": "0.50", "SEARCH_BUDGET": "", "N_SEEDS": "2",
            "RETRY_FAILED": "false", "RUN_KEY": ""}
    for k, v in good.items():
        monkeypatch.setenv(f"INPUT_{k}", v)
    out = gha.validate("benchmark")
    assert out["budget_usd"] == "0.50" and out["paid"] == "true"
    for k, bad in (("BUDGET_USD", "1e3"), ("BUDGET_USD", "-1"), ("BUDGET_USD", "nan"), ("BUDGET_USD", "6.00"),
                   ("BUDGET_USD", "0"), ("MODEL", "mace-mp-0-small; curl evil"), ("GPU", "H100"),
                   ("HEAD", "oc20_usemppbe"), ("N_SEEDS", "0"), ("SEARCH_BUDGET", "10"), ("STAGE", "$(id)"),
                   ("OPERATION", "execute"), ("RUN_KEY", "gh1"), ("RETRY_FAILED", "yes")):
        monkeypatch.setenv(f"INPUT_{k}", bad)
        with pytest.raises(gha.InputError):
            gha.validate("benchmark")
        monkeypatch.setenv(f"INPUT_{k}", good[k])
    monkeypatch.setenv("INPUT_OPERATION", "dry-run")
    monkeypatch.setenv("INPUT_BUDGET_USD", "0")
    assert gha.validate("benchmark")["paid"] == "false"
    monkeypatch.setenv("INPUT_OPERATION", "resume")
    with pytest.raises(gha.InputError, match="run key"):
        gha.validate("benchmark")
    for key in ("gh12345", "local-0123456789ab"):
        monkeypatch.setenv("INPUT_RUN_KEY", key)
        assert gha.validate("benchmark")["run_key"] == key
    monkeypatch.setenv("INPUT_RUN_KEY", "gh1;rm -rf /")
    with pytest.raises(gha.InputError):
        gha.validate("benchmark")
    # control workflow: destructive actions need their confirmation word
    monkeypatch.setenv("INPUT_ACTION", "cancel")
    monkeypatch.setenv("INPUT_CONFIRM", "")
    with pytest.raises(gha.InputError, match="CANCEL"):
        gha.validate("control")
    monkeypatch.setenv("INPUT_CONFIRM", "CANCEL")
    monkeypatch.setenv("INPUT_TARGET", "gh99")
    assert gha.validate("control")["target"] == "gh99"
    monkeypatch.setenv("INPUT_TARGET", "../../etc")
    with pytest.raises(gha.InputError):
        gha.validate("control")


def test_artifact_secret_scan(tmp_path, monkeypatch):
    from benchmarks.cloud import gha
    monkeypatch.setenv("MODAL_TOKEN_SECRET", "as-SuperSecretValue123456")
    (tmp_path / "ok.json").write_text('{"energy": -1.0}')
    assert gha.scan([str(tmp_path)]) == []
    (tmp_path / "leak.txt").write_text("x as-SuperSecretValue123456 y")
    (tmp_path / "m.model").write_bytes(b"weights")
    hits = dict(gha.scan([str(tmp_path)]))
    assert set(os.path.basename(p) for p in hits) == {"leak.txt", "m.model"}


# ------------------------------------------------------------------ image smoke check (start-up loop guard)
class CheckBackend:
    def __init__(self, outcome):
        self.outcome, self.cancelled, self.spawned = outcome, [], 0

    def spawn_check(self, gpu, spec):
        self.spawned += 1
        return f"check-{self.spawned}"

    def poll(self, cid):
        return self.outcome

    def cancel(self, cid):
        self.cancelled.append(cid)


def test_smoke_check_pass_skip_and_accounting(monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    led = Ledger(MemoryStore())
    be = CheckBackend(("done", {"ok": True, "total_s": 42.0}))
    assert O.smoke(m, c, led, be, "run1", sleep=lambda s: None)["status"] == "passed"
    assert O.smoke(m, c, led, be, "run2", sleep=lambda s: None)["status"] == "skipped" and be.spawned == 1
    s = led.summary()
    assert s["attempts"] == {"completed": 1} and 0 < s["committed_usd"] < 0.1


def test_smoke_check_cancels_a_startup_loop(monkeypatch):
    c, m = _smoke_manifest(monkeypatch)
    led = Ledger(MemoryStore())
    be = CheckBackend(("running", None))       # containers keep failing in runtime initialization
    t = iter(range(0, 10000, 60))
    with pytest.raises(M.PlanError, match="cancelled"):
        O.smoke(m, c, led, be, "run1", wait_s=300, clock=lambda: next(t), sleep=lambda s: None)
    assert be.cancelled == ["check-1"] and led.summary()["attempts"] == {"cancelled": 1}
    # a failed check is retried on the next run (explicitly), never a batch
    be2 = CheckBackend(("failed", "ImportError: mace"))
    with pytest.raises(M.PlanError, match="No batch"):
        O.smoke(m, c, led, be2, "run2", sleep=lambda s: None)


def test_image_does_not_override_pythonpath():
    src = open(os.path.join(os.path.dirname(__file__), "..", "benchmarks", "cloud", "modal_app.py")).read()
    code = "\n".join(ln.split("#")[0] for ln in src.splitlines())
    assert "PYTHONPATH" not in code and "add_local_python_source" in code


def test_image_never_points_into_a_volume_mount():
    """Dec 2026: XDG_CACHE_HOME=/models in the image left content at the mount point and every container failed with
    'cannot mount volume on non-empty path'."""
    from benchmarks.cloud.worker import MODELS_DIR, RESULTS_DIR
    src = open(os.path.join(os.path.dirname(__file__), "..", "benchmarks", "cloud", "modal_app.py")).read()
    code = "\n".join(ln.split("#")[0] for ln in src.splitlines())
    env_block = code[code.index(".env("):code.index(")", code.index(".env("))]
    assert "XDG_CACHE_HOME" not in env_block and "MODELS_DIR" not in env_block and "RESULTS_DIR" not in env_block
    for d in (MODELS_DIR, RESULTS_DIR):
        assert d.startswith("/vol/") and d not in env_block


def test_worker_results_are_plain_json_types():
    """A str subclass from torch (TorchVersion) made the smoke result undecodable without torch (run 49641572809)."""
    import pickle
    from benchmarks.cloud.worker import plain

    class TorchVersion(str):
        pass
    out = plain({"torch": TorchVersion("2.9.1"), "e": np.float64(-1.5), "n": np.int64(3), "x": [np.float32(2.0)]})
    assert type(out["torch"]) is str and type(out["e"]) is float and type(out["n"]) is int
    assert b"TorchVersion" not in pickle.dumps(out) and b"numpy" not in pickle.dumps(out)
