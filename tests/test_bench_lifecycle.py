"""Unified benchmark lifecycle, artifact evidence and workflow security (offline; no network, no cost).

Modal is replaced by :class:`FakeModal`: resources and the ledger Dict live in memory (``MemoryResources``), worker
invocations run the real EMT benchmark jobs in-process on a temporary "volume". GitHub's artifact download is
replaced by a fake transport that behaves like GitHub + Azure Blob Storage (302 to a signed URL; Azure answers 401
if a GitHub ``Authorization`` header arrives with the signed request).
"""
import copy
import http.server
import io
import json
import os
import re
import threading
import zipfile

import pytest
import yaml

from benchmarks.cloud import gha
from benchmarks.cloud import lifecycle as LC
from benchmarks.cloud import orchestrate as O
from benchmarks.cloud import resources as R
from benchmarks.cloud.budget import Ledger, checkpoint
from benchmarks.cloud.ledger_store import ModalDictStore
from benchmarks.cloud.worker import VOL_RESULTS, run_invocation

COMMIT = "c0ffee"
CAMP = "pilot"
LEDGER = R.LEDGER_DICT.format(campaign=CAMP)
ROOT = os.path.join(os.path.dirname(__file__), "..")


# ------------------------------------------------------------------ test campaign (EMT, tiny, three stages)
@pytest.fixture
def campaign(monkeypatch):
    import benchmarks.mlip.run as run_mod
    c = run_mod.load_campaign("pilot")
    c.update(calculator={"model": "emt"}, relax={"fmax": 0.2, "steps": 30, "optimizer": "bfgs"}, seeds=[0, 1])
    c.pop("alt_calculators", None)
    c["calibration"] = {"systems": ["oh-cu111"], "n_structures": 2, "devices": ["gpu"]}
    c["placement"] = {"systems": ["oh-cu111"], "methods": ["rigid", "random_geometric"], "n_candidates": 2}
    c["search"] = {"systems": ["o-cu111"], "methods": ["conventional_bh", "graph_fixed"], "budget": 30}
    for s in ("placement", "search"):
        c["stages"][s]["min_seeds"] = 1
    monkeypatch.setattr(run_mod, "load_campaign", lambda name: copy.deepcopy(c))
    monkeypatch.setenv("GG_COMMIT", COMMIT)
    return c


class FakeDict:
    def __init__(self, api, name):
        self.api, self.name = api, name

    def items(self):
        with self.api.lock:
            return list(self.api.objs[("dict", self.name)].items())

    def put(self, k, v, skip_if_exists=False):
        assert skip_if_exists
        return self.api.dict_put_if_absent(self.name, k, json.loads(json.dumps(v)))


class FakeModal:
    """``hold=True``: spawned calls stay running until :meth:`release`."""

    def __init__(self, vol, hold=False, check=("done", {"ok": True, "total_s": 20.0}), fail_spawn=None):
        self.res, self.vol, self.hold, self.check, self.fail_spawn = R.MemoryResources(), vol, hold, check, fail_spawn
        self.calls, self.payloads, self.cancelled, self.checks = {}, {}, [], 0

    def ledger_store(self, campaign):
        R.require_ready(self.res, campaign)
        return ModalDictStore(LEDGER, "env", dict_obj=FakeDict(self.res, LEDGER),
                              checkpoint=R.snapshot_checkpoint(self.res, campaign))

    def write_snapshot(self, campaign, events):
        R.write_snapshot(self.res, campaign, events)

    def spawn(self, gpu, payload):
        if self.fail_spawn:
            raise self.fail_spawn
        cid = f"fc-{len(self.calls)}"
        self.payloads[cid] = payload
        self.calls[cid] = ("running", None)
        if not self.hold:
            self._run(cid)
        return cid

    def _run(self, cid):
        p = self.payloads[cid]
        self.calls[cid] = ("done", run_invocation(p, self.vol, os.path.join(self.vol, "models"), lambda: None,
                                                  p["commit"]))

    def release(self):
        for cid, (state, _) in list(self.calls.items()):
            if state == "running" and cid in self.payloads:
                self._run(cid)

    def spawn_check(self, gpu, spec):
        self.checks += 1
        cid = f"check-{self.checks}"
        self.calls[cid] = self.check
        return cid

    def poll(self, cid):
        return self.calls[cid]

    def cancel(self, cid):
        self.cancelled.append(cid)
        self.calls[cid] = ("cancelled", "cancelled")

    def markers(self, campaign, attempt):
        d = os.path.join(self.vol, campaign, "attempts", attempt)
        return [json.load(open(os.path.join(d, f))) for f in sorted(os.listdir(d))
                if f.endswith(".json")] if os.path.isdir(d) else []

    def fetch_job(self, campaign, job_id, dest):
        import shutil
        src = os.path.join(self.vol, campaign, "jobs", job_id)
        if not os.path.isdir(src):
            return False
        shutil.copytree(src, os.path.join(dest, "jobs", job_id), dirs_exist_ok=True)
        return True


def ok_evidence():
    return {"status": "ok", "events": [], "checkpoint": None, "sources": [], "problems": []}


class Clock:
    def __init__(self, t=None):
        import time
        self.t = time.time() if t is None else t

    def __call__(self):
        return self.t

    def sleep(self, s):
        self.t += s


def services(fm, clock=None, deploys=None, evidence=ok_evidence, invocation="1-1"):
    clock = clock or Clock()
    deploys = deploys if deploys is not None else []
    return LC.Services(backend=fm, evidence=evidence, deploy=deploys.append, commit=COMMIT, actor="tester",
                       invocation=invocation, clock=clock, sleep=clock.sleep)


def cfg(**kw):
    base = dict(operation="run", stage="full", budget_usd=3.0, run_key="gh1", poll_s=30.0, wait_s=3600.0)
    return LC.Config(**{**base, **kw})


def run(fm, out, **kw):
    svc_kw = {k: kw.pop(k) for k in ("clock", "deploys", "evidence", "invocation") if k in kw}
    return LC.Lifecycle(cfg(**kw), services(fm, **svc_kw), str(out)).run()


def run_committed(fm, run_key):
    return Ledger(fm.ledger_store(CAMP)).summary(run_key)["run_committed_usd"]


# ------------------------------------------------------------------ full lifecycle
def test_full_lifecycle_fresh_campaign(campaign, tmp_path):
    fm, deploys = FakeModal(str(tmp_path / "vol")), []
    rep = run(fm, tmp_path / "out", deploys=deploys)
    assert rep.outcome == "completed", rep.message
    assert [rep.stages[s]["status"] for s in LC.STAGE_ORDER] == ["completed"] * 3
    assert rep.resources["state"] == "ready" and set(rep.resources["created"]) >= {VOL_RESULTS, LEDGER}
    # calibration ran first on assumed throughput; later stages were sized from the measured one
    assert rep.stages["calibration"]["throughput_source"] == "assumed"
    assert rep.stages["placement"]["throughput_source"] == "measured"
    assert rep.stages["search"]["throughput_source"] == "measured"
    assert fm.res.read_file(VOL_RESULTS, LC.throughput_path(CAMP, LC.throughput_key(LC.Config()))) is not None
    assert deploys == [COMMIT] and fm.checks == 1                  # one deployment, one smoke check
    s = Ledger(fm.ledger_store(CAMP)).summary("gh1")
    assert 0 < s["run_committed_usd"] <= 3.0 and s["run_reserved_outstanding_usd"] == 0
    assert set(s["attempts"]) == {"completed"}
    out = tmp_path / "out"
    for f in ("summary.md", "status.json", "ledger/ledger_events.json", "ledger/ledger_checkpoint.json",
              "calibration/throughput.json", "placement/report.md", "search/metrics.json"):
        assert (out / f).exists(), f
    md = (out / "summary.md").read_text()
    assert "Benchmark completed" in md and COMMIT in md and "verified provider billing" in md
    assert "Results: placement" in md and "safely resumable | no" in md
    rec = json.loads(fm.res.read_file(VOL_RESULTS, LC.run_record_path(CAMP, "gh1")))
    assert set(rec["stages"]) == set(LC.STAGE_ORDER) and rec["last"]["outcome"] == "completed"
    assert LC.exit_code(rep) == 0


def test_existing_campaign_reuse_and_duplicate_workflow_runs(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"))
    assert run(fm, tmp_path / "a").outcome == "completed"
    n_calls = len(fm.calls)
    # GitHub "re-run job": same run key -> nothing is submitted again, nothing deployed
    deploys = []
    rep = run(fm, tmp_path / "b", deploys=deploys, invocation="1-2")
    assert rep.outcome == "completed" and len(fm.calls) == n_calls and deploys == []
    # a new run with the same scientific configuration reuses calibration and cached results
    rep = run(fm, tmp_path / "c", run_key="gh2", deploys=deploys, invocation="2-1")
    assert rep.stages["calibration"]["status"] == "reused"
    assert rep.outcome == "completed" and len(fm.calls) == n_calls and deploys == []
    assert run_committed(fm, "gh2") == 0.0
    # the same run key with another configuration is refused
    rep = run(fm, tmp_path / "d", run_key="gh2", gpu="T4")
    assert rep.outcome == "refused" and "another configuration" in rep.message


def test_dry_run_contacts_nothing(campaign, tmp_path):
    rep = LC.Lifecycle(cfg(operation="dry-run", run_key=""), LC.Services(commit=COMMIT), str(tmp_path)).run()
    assert rep.outcome == "dry-run" and rep.stages["calibration"]["status"] == "planned"
    assert rep.stages["placement"]["status"] == "sized after calibration"
    assert rep.estimate["upper_bound_total_usd"] <= 3.0 + 1e-9
    assert (tmp_path / "manifest_calibration.json").exists() and not (tmp_path / "ledger").exists()


def test_budget_reservation_and_exhaustion(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"))
    small = LC.smoke_reserve(LC.Config()) + LC.deploy_reserve() + 0.02
    rep = run(fm, tmp_path / "o", budget_usd=round(small, 2) + 0.01)
    assert rep.outcome == "partial"
    assert run_committed(fm, "gh1") <= round(small, 2) + 0.01 + 1e-9    # never above the authorization
    assert rep.stages["calibration"]["status"] == "not plannable" and not fm.payloads
    # whatever the budget, the run's committed expenditure never exceeds it
    for budget in (0.6, 1.0):
        fm2 = FakeModal(str(tmp_path / f"vol{budget}"))
        rep = run(fm2, tmp_path / f"o{budget}", budget_usd=budget)
        assert rep.stages["calibration"]["status"] == "completed"
        assert run_committed(fm2, "gh1") <= budget + 1e-9


def test_campaign_cap_is_enforced_across_runs(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"))
    run(fm, tmp_path / "a", budget_usd=1.0, stage="calibration")
    led = Ledger(fm.ledger_store(CAMP))
    led.set_cap(led.summary()["committed_usd"] + 0.01, "test", "nearly exhausted")
    rep = run(fm, tmp_path / "b", run_key="gh2", budget_usd=3.0, stage="placement")
    assert rep.outcome != "completed"
    s = Ledger(fm.ledger_store(CAMP)).summary()
    assert s["committed_usd"] <= s["cap_usd"] + 1e-9


def test_interrupted_run_is_resumed_without_duplicate_submissions(campaign, tmp_path):
    fm, clock = FakeModal(str(tmp_path / "vol"), hold=True), Clock()
    rep = run(fm, tmp_path / "a", clock=clock, wait_s=120.0)      # the GitHub window ends while work runs
    assert rep.outcome == "incomplete" and rep.resumable and rep.stages["calibration"]["status"] == "running"
    assert "resume" in (tmp_path / "a" / "summary.md").read_text() and LC.exit_code(rep) == 0
    spawned = len(fm.payloads)
    # resume with budget 0 while still running: collects only, submits nothing
    rep = run(fm, tmp_path / "b", operation="resume", budget_usd=0.0, wait_s=0.0, clock=clock)
    assert rep.outcome == "incomplete" and len(fm.payloads) == spawned
    fm.release()
    fm.hold = False
    rep = run(fm, tmp_path / "c", operation="resume", clock=clock, invocation="1-3")
    assert rep.outcome == "completed", rep.message
    batches = [p["batch"] for p in fm.payloads.values()]
    assert len(batches) == len(set(batches))                      # every batch submitted exactly once
    assert run_committed(fm, "gh1") <= 3.0
    rep = run(fm, tmp_path / "d", operation="resume", run_key="gh404", clock=clock)
    assert rep.outcome == "refused" and "no run record" in rep.message


def test_cancellation_during_active_computation(campaign, tmp_path):
    fm, clock = FakeModal(str(tmp_path / "vol"), hold=True), Clock()

    def interrupted(s):
        raise KeyboardInterrupt  # GitHub cancels the job (SIGINT) while the lifecycle waits

    svc = services(fm, clock)
    svc.sleep = interrupted
    rep = LC.Lifecycle(cfg(), svc, str(tmp_path / "o")).run()
    assert rep.outcome == "cancelled" and LC.exit_code(rep) == 130
    led = Ledger(fm.ledger_store(CAMP))
    assert led.outstanding() == {} and fm.cancelled
    assert "cancelled" in led.summary()["attempts"]
    n = len(fm.payloads)
    fm.release()
    assert len(fm.payloads) == n                                  # cancellation never starts replacements


def test_overdue_attempt_from_an_old_commit_is_cancelled_then_work_proceeds(campaign, tmp_path):
    """The Dec 2026 calibration call (submitted at the commit before the start-up-loop fix, never producing a worker
    marker) blocks redeployment. Reconciliation cancels it once it is overdue -- a non-compute operation -- keeps its
    reservation, and the new run proceeds."""
    fm, clock = FakeModal(str(tmp_path / "vol")), Clock()
    R.initialize(fm.res, CAMP)
    led = Ledger(fm.ledger_store(CAMP))
    from benchmarks.cloud.budget import Limits
    led.init_campaign(CAMP, 5.0, Limits(max_budget_usd=5.0, max_runtime_s=1800, max_concurrency=2, max_jobs=100))
    est = {"force_evals": 1, "runtime_s": 100, "usd": 0.17, "usd_per_second": 0.0003, "reserve_usd": 0.336,
           "exceeds_runtime_limit": False}
    old = led.admit("2c1980deea9bfd1f", "e0cc", est, ["j"], "49581880516", 0.5, commit="45fa859")
    led.submitting(old)
    led.submitted(old, "fc-stuck")
    fm.calls["fc-stuck"] = ("running", None)                     # queued forever
    rep = run(fm, tmp_path / "a", clock=clock, stage="calibration", budget_usd=1.0)
    assert rep.stages["calibration"]["status"] == "waiting"       # too early to judge: refuses to redeploy
    clock.t += O.OVERDUE_S + 1
    rep = run(fm, tmp_path / "b", clock=clock, stage="calibration", budget_usd=1.0, invocation="1-2")
    assert rep.outcome == "completed" and "fc-stuck" in fm.cancelled, (rep.message, rep.stages)
    a = Ledger(fm.ledger_store(CAMP)).state()["attempts"][old]
    assert a["state"] == "cancelled" and a["settled_usd"] == pytest.approx(0.336)   # reservation retained


def test_missing_or_corrupted_ledger_refuses_paid_work(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"))
    run(fm, tmp_path / "a", stage="calibration", budget_usd=1.0)
    n = len(fm.calls)
    fm.res.delete("dict", LEDGER)
    rep = run(fm, tmp_path / "b", run_key="gh2")
    assert rep.outcome == "refused" and "lost" in rep.message and len(fm.calls) == n
    assert not fm.res.exists("dict", LEDGER)                      # never silently re-created
    fm2 = FakeModal(str(tmp_path / "vol2"))
    run(fm2, tmp_path / "c", stage="calibration", budget_usd=1.0)
    with fm2.res.lock:                                            # truncated history
        d = fm2.res.objs[("dict", LEDGER)]
        d.pop(max(k for k in d if k.startswith("ev:")))
    rep = run(fm2, tmp_path / "d", run_key="gh2")
    assert rep.outcome == "refused" and len(fm2.calls) == 1 + 1   # smoke + calibration batch only


def test_unavailable_or_divergent_evidence(campaign, tmp_path):
    def unavailable():
        raise gha.EvidenceError("auth", "GitHub API refused the token (401)")
    fm = FakeModal(str(tmp_path / "vol"))
    rep = run(fm, tmp_path / "a", evidence=unavailable)            # fresh storage + no evidence: refuse
    assert rep.outcome == "refused" and "cannot confirm" in rep.message and not fm.calls
    assert R.assess(fm.res, CAMP)["state"] == "fresh"
    run(fm, tmp_path / "b", stage="calibration", budget_usd=1.0)   # storage now holds the authoritative ledger
    rep = run(fm, tmp_path / "c", run_key="gh2", stage="calibration", budget_usd=1.0, evidence=unavailable)
    assert rep.outcome == "completed" and any("evidence unavailable" in w for w in rep.warnings)
    rep = run(fm, tmp_path / "d", run_key="gh3", evidence=lambda: {**ok_evidence(), "status": "divergent"})
    assert rep.outcome == "refused" and "disagree" in rep.message
    events = Ledger(fm.ledger_store(CAMP)).store.read()
    longer = events + [{"seq": len(events), "type": "reserve"}]
    rep = run(fm, tmp_path / "e", run_key="gh4",
              evidence=lambda: {**ok_evidence(), "events": longer, "checkpoint": checkpoint(longer)})
    assert rep.outcome == "refused" and "lost" in rep.message      # GitHub holds more history than Modal


def test_failed_smoke_check_stops_before_any_batch(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"), check=("failed", "ImportError: mace"))
    rep = run(fm, tmp_path / "o")
    assert rep.outcome == "refused" and "No batch was submitted" in rep.message and not fm.payloads
    s = Ledger(fm.ledger_store(CAMP)).summary("gh1")
    assert s["attempts"].get("failed") == 1 and s["run_committed_usd"] > 0    # the check itself is charged
    assert "no scientific results" in (tmp_path / "o" / "summary.md").read_text()
    assert (tmp_path / "o" / "diagnostics.md").exists()


def test_ambiguous_submission_is_reported_honestly(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"), fail_spawn=ConnectionError("reset"))
    rep = run(fm, tmp_path / "o")
    assert rep.outcome == "incomplete" and rep.stages["calibration"]["status"] == "running"
    md = (tmp_path / "o" / "summary.md").read_text()
    assert "completed" not in md.split("\n")[0] and "unknown outcome" in md
    assert Ledger(fm.ledger_store(CAMP)).summary()["reserved_outstanding_usd"] > 0


def test_secrets_never_reach_reports(campaign, tmp_path, monkeypatch):
    monkeypatch.setenv("MODAL_TOKEN_SECRET", "as-TopSecretValue1234567890")
    fm = FakeModal(str(tmp_path / "vol"))

    def leaky(commit):
        raise RuntimeError("deploy failed: token as-TopSecretValue1234567890 "
                           "https://x.blob.core.windows.net/a.zip?sv=1&sig=SIGNATURE")
    svc = services(fm)
    svc.deploy = leaky
    rep = LC.Lifecycle(cfg(), svc, str(tmp_path / "o")).run()
    assert rep.outcome == "error"
    for f in os.listdir(tmp_path / "o"):
        p = tmp_path / "o" / f
        if p.is_file():
            text = p.read_text()
            assert "TopSecret" not in text and "SIGNATURE" not in text, f
    assert gha.scan([str(tmp_path / "o")]) == []
    (tmp_path / "o" / "leak.txt").write_text("as-TopSecretValue1234567890")
    assert gha.scan([str(tmp_path / "o")])                         # the upload gate would refuse


def test_cli_end_to_end(campaign, tmp_path, monkeypatch, capsys):
    from benchmarks.cloud import __main__ as CLI
    fm, deploys = FakeModal(str(tmp_path / "vol")), []
    monkeypatch.setattr(CLI, "make_backend", lambda env=None: fm)
    monkeypatch.setattr(CLI, "make_evidence", lambda campaign: ok_evidence)
    monkeypatch.setattr(CLI, "deploy", deploys.append)
    monkeypatch.setattr(CLI, "git_commit", lambda: COMMIT)
    monkeypatch.setenv("GITHUB_RUN_ID", "777")
    monkeypatch.delenv("GITHUB_OUTPUT", raising=False)
    out = str(tmp_path / "out")
    assert CLI.main(["run", "--budget-usd", "3", "--poll-seconds", "0", "--out", out, "--summary", ""]) == 0
    assert "Benchmark completed" in capsys.readouterr().out and deploys == [COMMIT]
    assert CLI.main(["status", "--out", out, "--summary", ""]) == 0
    assert "No outstanding" in capsys.readouterr().out
    assert CLI.main(["recover", "--target", "gh777", "--out", str(tmp_path / "r"), "--summary", ""]) == 0
    assert len([c for c in fm.calls if c.startswith("fc-")]) == 3   # recovery started nothing
    stops = []
    monkeypatch.setattr(CLI, "stop_app", lambda: (stops.append(1), (True, "stopped"))[1])
    assert CLI.main(["cancel", "--out", out, "--summary", ""]) == 0 and stops == [1]
    assert CLI.main(["record-billing", "--usd", "0.42", "--period", "2026-12", "--out", out, "--summary", ""]) == 0
    assert Ledger(fm.ledger_store(CAMP)).summary()["verified_provider_usd"] == pytest.approx(0.42)
    # emergency cancel still stops the app when the ledger is unusable
    fm.res.delete("dict", LEDGER)
    assert CLI.main(["cancel", "--out", out, "--summary", ""]) == 0 and stops == [1, 1]
    assert "ledger_lost" in capsys.readouterr().out


# ------------------------------------------------------------------ GitHub artifact download (run 49630728868)
API = "https://api.github.com/repos/o/r"
SIGNED = "https://pipelines.blob.core.windows.net/actions-results/abc/art.zip?sv=2025&se=2026&sig=SECRETSIG"


def _zip(files):
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w") as z:
        for n, d in files.items():
            z.writestr(n, d)
    return b.getvalue()


class GitHubAzure:
    """GitHub API + Azure Blob Storage as seen on the wire."""

    def __init__(self, blob=b"PK-data", artifacts=None, runs=None, blobs=None):
        self.requests, self.blob, self.artifacts, self.runs = [], blob, artifacts or [], runs or {}
        self.blobs = blobs or {}

    def __call__(self, url, headers):
        self.requests.append((url, dict(headers)))
        host = url.split("/")[2]
        if host == "api.github.com":
            if headers.get("Authorization") != "Bearer TOKEN":
                return 401, {}, b""
            if "/artifacts/" in url and url.endswith("/zip"):
                aid = url.split("/")[-2]
                return 302, {"location": SIGNED.replace("abc", aid)}, b""
            if "/actions/artifacts?" in url:
                return 200, {}, json.dumps({"artifacts": self.artifacts}).encode()
            if "/actions/runs/" in url:
                return 200, {}, json.dumps(self.runs[int(url.rsplit("/", 1)[1])]).encode()
            return 404, {}, b""
        if "Authorization" in headers:   # what Azure answered in run 49630728868
            return 401, {"www-authenticate": "Bearer"}, b""
        aid = url.split("/")[4]
        return 200, {}, self.blobs.get(aid, self.blob)


def test_redirect_to_signed_storage_drops_github_credentials():
    net = GitHubAzure()
    data = gha.GitHubClient("TOKEN", send=net).get(f"{API}/actions/artifacts/1/zip")
    assert data == b"PK-data"
    (u1, h1), (u2, h2) = net.requests
    assert u1.startswith("https://api.github.com/") and h1["Authorization"] == "Bearer TOKEN"
    assert u2.startswith("https://pipelines.blob.core.windows.net/") and "Authorization" not in h2
    assert not any("TOKEN" in v for v in h2.values())


def test_old_behaviour_reproduces_the_401():
    """Forwarding the GitHub header to the signed URL (what urllib did) yields Azure's 401."""
    net = GitHubAzure()
    status, hdrs, _ = net(f"{API}/actions/artifacts/1/zip", {"Authorization": "Bearer TOKEN"})
    assert status == 302
    assert net(hdrs["location"], {"Authorization": "Bearer TOKEN"})[0] == 401


@pytest.mark.parametrize("location,kind", [
    ("http://pipelines.blob.core.windows.net/x.zip?sig=S", "redirect"),     # protocol downgrade
    ("https://evil.example.com/x.zip", "redirect"),                         # unexpected host
    ("https://api.github.com.evil.com/x", "redirect"),
    ("https://user@pipelines.blob.core.windows.net/x", "redirect")])
def test_redirect_destinations_are_validated(location, kind):
    def send(url, headers):
        if "api.github.com" == url.split("/")[2]:
            return 302, {"location": location}, b""
        raise AssertionError(f"fetched {url}")
    with pytest.raises(gha.EvidenceError) as e:
        gha.GitHubClient("TOKEN", send=send).get(f"{API}/actions/artifacts/1/zip")
    assert e.value.kind == kind and "sig=S" not in str(e.value)


def test_error_classification_and_bounded_retries():
    sleeps = []

    def client(responses):
        it = iter(responses)

        def send(url, headers):
            r = next(it)
            if isinstance(r, Exception):
                raise r
            return r
        return gha.GitHubClient("TOKEN", send=send, sleep=sleeps.append, retries=3)

    assert client([ConnectionError("x"), (503, {}, b""), (200, {}, b"ok")]).get(f"{API}/x") == b"ok"
    assert sleeps == [2.0, 4.0]
    for responses, kind in (([(401, {}, b"")], "auth"), ([(403, {}, b"")], "auth"), ([(404, {}, b"")], "missing"),
                            ([(410, {}, b"")], "expired"), ([ConnectionError("x")] * 4, "network"),
                            ([(502, {}, b"")] * 4, "network"),
                            ([(302, {"location": SIGNED}, b""), (403, {}, b"")], "expired")):
        with pytest.raises(gha.EvidenceError) as e:
            client(responses).get(f"{API}/x")
        assert e.value.kind == kind
        assert "SECRETSIG" not in str(e.value)
    with pytest.raises(gha.EvidenceError, match="too many"):
        client([(302, {"location": f"{API}/y"}, b"")] * 5).get(f"{API}/x")


def test_urllib_transport_does_not_follow_redirects():
    """The real transport surfaces the 302 instead of re-sending the request (and its headers) to the target."""
    seen = []

    class H(http.server.BaseHTTPRequestHandler):
        def do_GET(self):  # noqa: N802
            seen.append((self.path, self.headers.get("Authorization")))
            self.send_response(302)
            self.send_header("Location", f"http://127.0.0.1:{self.server.server_port}/signed?sig=S")
            self.end_headers()

        def log_message(self, *a):
            pass
    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    t = threading.Thread(target=srv.handle_request)
    t.start()
    try:
        import urllib.request
        opener_proxy = urllib.request.getproxies()
        if opener_proxy.get("http") and "127.0.0.1" not in os.environ.get("NO_PROXY", ""):
            os.environ["NO_PROXY"] = os.environ.get("NO_PROXY", "") + ",127.0.0.1"
        status, hdrs, _ = gha.urllib_send(f"http://127.0.0.1:{srv.server_port}/zip", {"Authorization": "Bearer T"},
                                          timeout=10)
    finally:
        t.join(5)
        srv.server_close()
    assert status == 302 and "/signed" in hdrs["location"] and seen == [("/zip", "Bearer T")]


def _art(i, name, run, expired=False):
    return {"id": i, "name": name, "workflow_run": {"id": run}, "expired": expired, "created_at": f"2026-12-{i:02d}",
            "archive_download_url": f"{API}/actions/artifacts/{i}/zip"}


def _run(path="benchmark.yml", event="workflow_dispatch", branch="main", repo="o/r"):
    return {"path": f".github/workflows/{path}", "event": event, "head_branch": branch,
            "head_repository": {"full_name": repo}, "repository": {"full_name": repo}}


def _events(n):
    return [{"seq": 0, "type": "campaign", "campaign": CAMP}] + [{"seq": i, "type": "reserve", "x": i}
                                                                  for i in range(1, n)]


def test_collect_evidence_end_to_end_through_the_redirect():
    ev = _events(5)
    net = GitHubAzure(
        artifacts=[_art(1, "bench-execute-11", 11), _art(2, "bench-ledger-pilot-12-1", 12), _art(3, "other", 12),
                   _art(4, "bench-ledger-pilot-13-1", 13), _art(5, "bench-ledger-pilot-14-1", 14, expired=True)],
        runs={11: _run("bench-execute.yml"), 12: _run(), 13: _run(event="pull_request", repo="fork/r"),
              14: _run()},
        blobs={"1": _zip({"ledger_events.json": json.dumps(ev[:3])}),
               "2": _zip({"ledger/ledger_events.json": json.dumps(ev)}),
               "4": _zip({"ledger_events.json": json.dumps(_events(50))})})   # fork PR: ignored
    out = gha.collect_evidence("o/r", CAMP, gha.GitHubClient("TOKEN", send=net))
    assert out["status"] == "ok" and out["events"] == ev and out["checkpoint"] == checkpoint(ev)
    assert {s["artifact"] for s in out["sources"]} == {"bench-execute-11", "bench-ledger-pilot-12-1"}
    assert any("expired" in p for p in out["problems"])
    assert not any("Authorization" in h for u, h in net.requests if "blob.core" in u)


def test_collect_evidence_detects_divergence_and_corruption():
    ev = _events(4)
    forged = [dict(e) for e in ev] + [{"seq": 4, "type": "reserve"}]
    forged[2]["x"] = 999                                            # longer, but rewrites history
    base = dict(artifacts=[_art(1, "bench-ledger-pilot-1-1", 1), _art(2, "bench-ledger-pilot-2-1", 2)],
                runs={1: _run(), 2: _run("bench-control.yml")})
    net = GitHubAzure(**base, blobs={"1": _zip({"ledger_events.json": json.dumps(ev)}),
                                     "2": _zip({"ledger_events.json": json.dumps(forged)})})
    assert gha.collect_evidence("o/r", CAMP, gha.GitHubClient("TOKEN", send=net))["status"] == "divergent"
    net = GitHubAzure(**base, blobs={"1": _zip({"ledger_events.json": json.dumps(ev)}), "2": b"not a zip"})
    out = gha.collect_evidence("o/r", CAMP, gha.GitHubClient("TOKEN", send=net))
    assert out["status"] == "incomplete" and out["events"] == ev
    gapped = [ev[0], ev[2]]
    net = GitHubAzure(**base, blobs={"1": _zip({"ledger_events.json": json.dumps(gapped)}),
                                     "2": _zip({"ledger_events.json": json.dumps(ev)})})
    assert gha.collect_evidence("o/r", CAMP, gha.GitHubClient("TOKEN", send=net))["status"] == "incomplete"


def test_collect_evidence_listing_failure_is_unavailable_not_empty():
    with pytest.raises(gha.EvidenceError) as e:
        gha.collect_evidence("o/r", CAMP, gha.GitHubClient("WRONG", send=GitHubAzure()))
    assert e.value.kind == "auth"


# ------------------------------------------------------------------ workflow security
def _workflows():
    d = os.path.join(ROOT, ".github", "workflows")
    return {f: (open(os.path.join(d, f)).read(), yaml.safe_load(open(os.path.join(d, f)))) for f in sorted(os.listdir(d))}


def test_obsolete_workflows_are_retired():
    names = set(_workflows())
    assert {"benchmark.yml", "bench-control.yml", "ci.yml", "mlip-cpu-smoke.yml"} == names


def test_workflows_follow_the_security_rules():
    for name, (text, wf) in _workflows().items():
        on = wf.get(True) or wf.get("on")
        assert "pull_request_target" not in on and "workflow_run" not in on, name
        assert wf["permissions"] == {"contents": "read"} or set(wf["permissions"].values()) <= {"read"}, name
        for jname, job in wf["jobs"].items():
            for k, v in (job.get("permissions") or {}).items():
                assert v == "read", (name, jname, k)
            uses_secrets = "secrets." in json.dumps(job)
            if uses_secrets:   # Modal credentials only in protected, main-only, dispatch-only jobs
                assert job.get("environment") == "modal-research", (name, jname)
                assert "refs/heads/main" in job.get("if", ""), (name, jname)
                assert set(on) == {"workflow_dispatch"}, name
            scan_seen = False
            for step in job["steps"]:
                if "uses" in step:
                    assert re.search(r"@[0-9a-f]{40}$", step["uses"]), (name, step["uses"])
                if step.get("id") == "scan":
                    scan_seen = True
                if "upload-artifact" in step.get("uses", ""):
                    assert scan_seen and "steps.scan.outcome == 'success'" in step.get("if", ""), (name, step)
                run_ = step.get("run", "")
                assert "${{" not in run_, (name, step.get("name"))      # inputs only through env
                if "actions/checkout" in step.get("uses", ""):
                    assert step["with"]["persist-credentials"] is False, name


def test_benchmark_workflow_inputs_match_the_validator():
    _, wf = _workflows()["benchmark.yml"]
    inputs = (wf.get(True) or wf["on"])["workflow_dispatch"]["inputs"]
    assert tuple(inputs["operation"]["options"]) == gha.OPERATIONS
    assert tuple(inputs["stage"]["options"]) == gha.STAGES
    assert tuple(inputs["model"]["options"]) == gha.MODELS and tuple(inputs["gpu"]["options"]) == gha.GPUS
    assert tuple(inputs["head"]["options"]) == gha.HEADS and tuple(inputs["system"]["options"]) == gha.SYSTEMS
    assert len(inputs) <= 12
    _, ctl = _workflows()["bench-control.yml"]
    assert tuple((ctl.get(True) or ctl["on"])["workflow_dispatch"]["inputs"]["action"]["options"]) == \
        gha.CONTROL_ACTIONS
    assert "concurrency" in ctl and ctl["concurrency"]["group"] != wf["jobs"]["benchmark"]["concurrency"]["group"]
    steps = wf["jobs"]["benchmark"]["steps"]
    assert any(s.get("if") == "cancelled()" and "cancel" in s.get("run", "") for s in steps)


# ------------------------------------------------------------------ run 49736646735: retrieval of finished work
class _FileEntryType(__import__("enum").IntEnum):  # same values as modal.volume.FileEntryType (modal 1.7)
    UNSPECIFIED = 0
    FILE = 1
    DIRECTORY = 2
    SYMLINK = 3


def test_modal_file_entry_type_matches_the_stand_in():
    modal = pytest.importorskip("modal")
    real = modal.volume.FileEntryType
    assert all(real[m.name] == m.value for m in _FileEntryType)
    assert "DIRECTORY" not in str(real.DIRECTORY)        # why the old name match never skipped directories


def test_fetch_job_reads_only_regular_files(tmp_path):
    from types import SimpleNamespace as NS
    root = "/pilot/jobs/j1"
    entries = [NS(path=f"{root}/result.json", type=_FileEntryType.FILE),
               NS(path=f"{root}/work", type=_FileEntryType.DIRECTORY),
               NS(path=f"{root}/work/opt_folder/opt_2", type=_FileEntryType.DIRECTORY),
               NS(path=f"{root}/work/opt_folder/opt_2/log.txt", type=_FileEntryType.FILE),
               NS(path=f"{root}/link", type=_FileEntryType.SYMLINK),
               NS(path="/pilot/jobs/other/escape.json", type=_FileEntryType.FILE)]
    files = {e.path: f"data:{e.path}".encode() for e in entries if e.type == _FileEntryType.FILE}

    class Vol:
        def listdir(self, path, recursive=False):
            assert path == root and recursive
            return entries

        def read_file(self, path):
            if path not in files:
                raise RuntimeError(f'path "{path}" is not a regular file')   # what Modal raised
            yield files[path]
    be = object.__new__(O.ModalBackend)
    be.modal, be.vol = NS(volume=NS(FileEntryType=_FileEntryType)), Vol()
    assert be.fetch_job("pilot", "j1", str(tmp_path)) is True
    got = sorted(str(p.relative_to(tmp_path)) for p in tmp_path.rglob("*") if p.is_file())
    assert got == ["jobs/j1/result.json", "jobs/j1/work/opt_folder/opt_2/log.txt"]


def test_retrieval_failure_after_compute_is_resumable_and_recover_starts_nothing(campaign, tmp_path):
    fm = FakeModal(str(tmp_path / "vol"))
    real_fetch = fm.fetch_job

    def broken(campaign_, job_id, dest):
        if "search" in dest:
            raise RuntimeError('path "/pilot/jobs/x/work/opt_folder/opt_2" is not a regular file')
        return real_fetch(campaign_, job_id, dest)
    fm.fetch_job = broken
    rep = run(fm, tmp_path / "a")
    assert rep.outcome == "error" and rep.resumable and "resume with run key `gh1`" in rep.message
    assert "safely resumable | yes" in (tmp_path / "a" / "summary.md").read_text()
    n_spawned, n_checks = len(fm.payloads), fm.checks
    fm.fetch_job = real_fetch
    rep = run(fm, tmp_path / "b", operation="resume", budget_usd=0.0, wait_s=0.0)    # = control `recover`
    assert rep.outcome == "completed", rep.message
    assert rep.stages["search"]["status"] == "completed" and rep.stages["search"].get("results")
    assert len(fm.payloads) == n_spawned and fm.checks == n_checks                  # no new compute at all
    assert (tmp_path / "b" / "search" / "metrics.json").exists()
