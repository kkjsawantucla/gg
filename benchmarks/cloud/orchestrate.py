"""Cloud benchmark orchestration: plan -> verify -> admit -> submit (detached) -> reconcile -> retrieve -> report.

Commands (all print a Markdown summary to stdout and, with ``--summary FILE``, append it to that file, e.g.
``$GITHUB_STEP_SUMMARY``)::

    plan       offline: campaign stage -> immutable manifest + estimate + plan hash (no provider, no credentials)
    verify     offline: check a manifest against the current checkout and an authorized hash/budget
    execute    verify, initialise the durable ledger, admit and spawn each batch; returns without waiting
    reconcile  poll outstanding calls, record provider invocations from worker markers, settle finished attempts
    retrieve   reconcile, download results of the manifest's jobs, aggregate, report (starts no compute)
    cancel     cancel outstanding calls of the campaign (all, or one attempt); never starts replacements
    billing    append a verified provider-billing entry (from the Modal usage page) to the ledger
    ledger     print the ledger summary / write a snapshot

The backend is injected: :class:`ModalBackend` in production, a mock in tests. Paid work is only ever started by
``execute``, and only after :func:`benchmarks.cloud.manifest.verify` and ledger admission succeed.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from benchmarks.cloud import manifest as M  # noqa: E402
from benchmarks.cloud.budget import BudgetError, Ledger, Limits, LedgerUnavailable  # noqa: E402
from benchmarks.cloud import resources as R  # noqa: E402
from benchmarks.cloud.ledger_store import FileStore, ModalDictStore  # noqa: E402
from benchmarks.cloud.worker import (APP_NAME, CHECK_FUNCTIONS, CHECK_TIMEOUT_S, GPU_FUNCTIONS,  # noqa: E402
                                     VOL_RESULTS, WORKER_RETRIES, WORKER_TIMEOUT_S)
from benchmarks.mlip.run import load_campaign  # noqa: E402

MODAL_ENV = "gg-research"
LEDGER_DICT = R.LEDGER_DICT


# ------------------------------------------------------------------ backends
class ModalBackend:
    """Thin adapter over the Modal SDK. Only this app's functions, volume and ledger Dict are touched."""

    def __init__(self, environment: str = MODAL_ENV, resources=None):
        R.check_environment(environment)  # environment isolation: only gg-research
        import modal  # pylint: disable=import-outside-toplevel
        self.modal, self.env = modal, environment
        self.res = resources or R.ModalResources(environment)
        self.vol = modal.Volume.from_name(VOL_RESULTS, environment_name=environment)  # lazy; never creates

    def spawn(self, gpu: str, payload: dict) -> str:
        fn = self.modal.Function.from_name(APP_NAME, GPU_FUNCTIONS[gpu], environment_name=self.env)
        return fn.spawn(payload).object_id

    def spawn_check(self, gpu: str, spec: dict) -> str:
        fn = self.modal.Function.from_name(APP_NAME, CHECK_FUNCTIONS[gpu], environment_name=self.env)
        return fn.spawn(spec).object_id

    def poll(self, call_id: str) -> tuple:
        """``(state, detail)`` with state in running | done | failed | cancelled | expired."""
        exc_mod = self.modal.exception
        try:
            r = self.modal.FunctionCall.from_id(call_id).get(timeout=0)
            return "done", r
        except exc_mod.InputCancellation as e:  # a BaseException in the Modal SDK
            return "cancelled", str(e)[:300]
        except exc_mod.OutputExpiredError as e:
            return "expired", str(e)[:300]
        except exc_mod.FunctionTimeoutError as e:  # the function itself hit its timeout (after retries)
            return "failed", f"FunctionTimeoutError: {e}"[:300]
        except (TimeoutError, exc_mod.TimeoutError):  # result not ready yet
            return "running", None
        except Exception as e:  # pylint: disable=broad-except  (remote exception after retries, ...)
            return "failed", f"{type(e).__name__}: {e}"[:300]

    def cancel(self, call_id: str):
        self.modal.FunctionCall.from_id(call_id).cancel()

    def _read(self, path) -> bytes:
        return b"".join(self.vol.read_file(path))

    def markers(self, campaign: str, attempt: str) -> list:
        try:
            entries = self.vol.listdir(f"/{campaign}/attempts/{attempt}")
        except Exception:  # pylint: disable=broad-except  (no marker directory yet)
            return []
        return [json.loads(self._read(e.path)) for e in entries if e.path.endswith(".json")]

    def fetch_job(self, campaign: str, job_id: str, dest: str) -> bool:
        try:
            entries = self.vol.listdir(f"/{campaign}/jobs/{job_id}", recursive=True)
        except Exception:  # pylint: disable=broad-except
            return False
        for e in entries:
            if getattr(e, "type", None) is not None and "DIRECTORY" in str(e.type).upper():
                continue
            rel = os.path.relpath(e.path, f"{campaign}/jobs/{job_id}") if not e.path.startswith("/") else \
                os.path.relpath(e.path, f"/{campaign}/jobs/{job_id}")
            if rel.startswith(".."):
                continue  # never write outside dest
            out = os.path.join(dest, "jobs", job_id, rel)
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with open(out, "wb") as f:
                f.write(self._read(e.path))
        return True

    def snapshot_count(self, campaign: str) -> int:
        """Events in the newest snapshot; 0 only if no snapshot file exists. Any other error propagates (a missing
        Volume or a permission problem must not be mistaken for 'no history')."""
        data = self.res.read_file(VOL_RESULTS, R.snapshot_path(campaign))
        return int(json.loads(data).get("n_events", 0)) if data else 0

    def write_snapshot(self, campaign: str, events: list):
        if len(events) < self.snapshot_count(campaign):
            return  # never replace a longer snapshot with a shorter one
        data = json.dumps({"n_events": len(events), "events": events, "t": time.time()}).encode()
        self.res.write_file(VOL_RESULTS, R.snapshot_path(campaign), data)

    def ledger_store(self, campaign: str):
        R.require_ready(self.res, campaign)  # read-only gate: never creates or re-creates anything
        return ModalDictStore(LEDGER_DICT.format(campaign=campaign), self.env, self.snapshot_count(campaign))


# ------------------------------------------------------------------ core operations (backend-agnostic)
def _payload(man, b, attempt):
    return {"campaign": man["campaign"], "attempt": attempt, "batch": b["batch"], "plan_hash": man["plan_hash"],
            "commit": man["git_commit"], "gpu": man["gpu"], "job_specs": b["job_specs"],
            "soft_deadline_s": min(man["limits"]["max_runtime_s"], WORKER_TIMEOUT_S) - 120}


def smoke(man: dict, campaign: dict, ledger: Ledger, backend, run_id: str, actor: str = "", wait_s: float = 480,
          poll_s: float = 10, clock=time.time, sleep=time.sleep) -> dict:
    """Run the image smoke check once per (commit, GPU, calculator) before any batch is submitted.

    The call has no retries and a 600 s timeout. If it has not returned within ``wait_s`` (e.g. containers failing
    in runtime initialization, which Modal keeps restarting while the input is queued) it is **cancelled**, so a
    broken image costs one short attempt instead of a loop. Accounted in the ledger against the campaign cap under
    its own run budget (``<run>-smoke``), so it never reduces the stage's authorized budget."""
    from benchmarks.cloud.budget import Resources  # pylint: disable=import-outside-toplevel
    init_ledger(ledger, campaign, man, actor)
    spec = {k: v for k, v in man["calculator"].items() if k != "cache_dir"}
    batch = "smoke-" + M.sha256_text(M.canonical([man["git_commit"], man["gpu"], spec]))[:16]
    st = ledger.state()
    if any(st["attempts"][a]["state"] == "completed" for a in st["batches"].get(batch, [])):
        return {"status": "skipped", "reason": "smoke check already passed for this commit, GPU and model"}
    rate = Resources(gpu=man["gpu"]).usd_per_second(man["rates"])
    lim = Limits(**st["limits"])
    reserve = (CHECK_TIMEOUT_S + lim.startup_s) * rate
    est = {"force_evals": 1, "runtime_s": CHECK_TIMEOUT_S, "usd": reserve, "usd_per_second": rate,
           "reserve_usd": reserve, "exceeds_runtime_limit": False}
    attempt = ledger.admit(batch, man["plan_hash"], est, ["smoke"], f"{run_id}-smoke", reserve, retry_failed=True,
                           actor=actor, commit=man["git_commit"])
    ledger.submitting(attempt)
    try:
        call_id = backend.spawn_check(man["gpu"], spec)
    except Exception as exc:  # pylint: disable=broad-except
        ledger.submit_failed(attempt, f"{type(exc).__name__}: {exc}", definitely_not_submitted=False)
        raise M.PlanError(f"smoke check could not be submitted: {exc}") from exc
    ledger.submitted(attempt, call_id)
    t0 = clock()
    while True:
        state, detail = backend.poll(call_id)
        if state != "running":
            break
        if clock() - t0 > wait_s:
            backend.cancel(call_id)
            ledger.settle(attempt, "cancelled", f"no result within {wait_s:.0f}s: cancelled to stop a start-up loop")
            raise M.PlanError(f"smoke check produced no result within {wait_s:.0f}s and was cancelled. The worker "
                              "image probably fails during container start-up (Modal: 'Failed (runtime "
                              "initialization)'). No batch was submitted.")
        sleep(poll_s)
    if state == "done" and (detail or {}).get("ok"):
        ledger.invocation(attempt, "check", float(detail.get("total_s") or CHECK_TIMEOUT_S), "completed")
        ledger.settle(attempt, "completed")
        return {"status": "passed", **detail}
    ledger.settle(attempt, "failed" if state != "cancelled" else "cancelled", str(detail)[:300])
    raise M.PlanError(f"smoke check {state}: {str(detail)[:500]}. No batch was submitted.")


def preflight(ledger: Ledger, commit: str) -> list:
    """Attempts that would be broken by (re)deploying the worker at ``commit``: outstanding work planned for another
    commit. The execution workflow refuses to deploy while this is non-empty."""
    return [(aid, a["commit"]) for aid, a in ledger.outstanding().items() if a.get("commit") != commit]


def init_ledger(ledger: Ledger, campaign: dict, man: dict, actor: str):
    lim = Limits(**{**man["limits"], "max_budget_usd": campaign["cap_usd"]})
    ledger.init_campaign(campaign["campaign"], float(campaign["cap_usd"]), lim, actor)


def execute(man: dict, campaign: dict, plan_hash: str, authorized_usd: float, ledger: Ledger, backend, run_id: str,
            actor: str = "", commit: str | None = None, retry_failed: bool = False) -> dict:
    """Verify, admit and spawn every batch not already active/completed. Never waits for results."""
    M.verify(man, plan_hash, None, authorized_usd, commit)
    if M.campaign_for(man["inputs"]) != campaign:
        raise M.PlanError("campaign passed to execute differs from the manifest's")
    if man["limits"]["max_runtime_s"] > WORKER_TIMEOUT_S or man["limits"]["max_retries"] != WORKER_RETRIES:
        raise M.PlanError("manifest limits do not match the deployed worker (timeout/retries)")
    init_ledger(ledger, campaign, man, actor)
    out = {"submitted": [], "skipped": [], "refused": [], "ambiguous": []}
    st = ledger.state()
    for b in man["batches"]:
        prev = [st["attempts"][a]["state"] for a in st["batches"].get(b["batch"], [])]
        if "completed" in prev or any(p in ("reserved", "submitting", "submitted", "ambiguous", "cancel_requested")
                                      for p in prev):
            out["skipped"].append({"batch": b["batch"], "states": prev})
            continue
        try:
            attempt = ledger.admit(b["batch"], man["plan_hash"], b["estimate"], b["jobs"], run_id, authorized_usd,
                                   retry_failed=retry_failed, actor=actor, commit=man["git_commit"])
        except LedgerUnavailable:
            raise  # fail closed: stop submitting anything
        except BudgetError as exc:
            out["refused"].append({"batch": b["batch"], "reason": str(exc)})
            continue
        ledger.submitting(attempt)  # from here on, a crash leaves the reservation held (ambiguous)
        try:
            call_id = backend.spawn(man["gpu"], _payload(man, b, attempt))
        except Exception as exc:  # pylint: disable=broad-except
            # we cannot know whether the provider accepted the call: keep the full reservation
            ledger.submit_failed(attempt, f"{type(exc).__name__}: {exc}", definitely_not_submitted=False)
            out["ambiguous"].append({"batch": b["batch"], "attempt": attempt, "error": str(exc)[:200]})
            break  # stop: the provider is in an unknown state
        ledger.submitted(attempt, call_id)
        out["submitted"].append({"batch": b["batch"], "attempt": attempt, "call_id": call_id,
                                 "reserve_usd": b["estimate"]["reserve_usd"]})
    return out


def reconcile(ledger: Ledger, backend, campaign: str, release_unobserved_after_s: float | None = None,
              actor: str = "", clock=time.time) -> list:
    """Bring the ledger up to date with the provider. Starts no compute."""
    events = []
    for aid, a in ledger.outstanding().items():
        for mk in backend.markers(campaign, aid):
            ledger.invocation(aid, mk["invocation"], mk.get("runtime_s"), mk.get("status", ""))
        if a["state"] == "ambiguous":
            mks = backend.markers(campaign, aid)
            if mks:
                events.append((aid, "ambiguous_observed", len(mks)))
                if all(m.get("status") in ("completed", "partial") for m in mks) and \
                        any(m.get("status") == "completed" for m in mks):
                    ledger.settle(aid, "completed", "ambiguous submission; completion observed from markers")
                    events.append((aid, "completed", None))
            elif release_unobserved_after_s is not None and clock() - (a["t_submit"] or a["t_reserve"]) > \
                    release_unobserved_after_s:
                ledger.release_unobserved(aid, actor, f"no worker marker after {release_unobserved_after_s:.0f}s")
                events.append((aid, "released_unobserved", None))
            continue
        if not a.get("call_id"):
            continue
        state, detail = backend.poll(a["call_id"])
        if state == "running":
            events.append((aid, "running", None))
            continue
        if state == "done":
            ok = all(x.get("status") == "ok" for x in (detail or {}).get("results", []))
            ledger.settle(aid, "completed" if ok else "failed", "" if ok else "some jobs failed or were skipped")
            events.append((aid, "completed" if ok else "failed", None))
        elif state == "cancelled":
            ledger.settle(aid, "cancelled", str(detail))
            events.append((aid, "cancelled", None))
        elif state == "expired":  # output no longer retrievable: decide from markers (results are on the volume)
            mks = backend.markers(campaign, aid)
            done = any(m.get("status") == "completed" for m in mks)
            ledger.settle(aid, "completed" if done else "failed", "call output expired; settled from markers")
            events.append((aid, "completed" if done else "failed", "expired"))
        else:
            ledger.settle(aid, "failed", str(detail))
            events.append((aid, "failed", detail))
    return events


def cancel(ledger: Ledger, backend, attempt: str | None = None) -> list:
    out = []
    for aid, a in ledger.outstanding().items():
        if attempt and aid != attempt:
            continue
        if a["state"] in ("submitted", "ambiguous"):
            ledger.cancel_requested(aid)
        if a.get("call_id"):
            try:
                backend.cancel(a["call_id"])
            except Exception as exc:  # pylint: disable=broad-except
                out.append((aid, f"cancel failed: {exc}"[:200]))
                continue
        if a["state"] == "reserved":
            ledger.submit_failed(aid, "cancelled before submission", definitely_not_submitted=True)
            out.append((aid, "released (never submitted)"))
            continue
        ledger.settle(aid, "cancelled", "operator cancellation; reservation retained until verified billing")
        out.append((aid, "cancelled"))
    return out


def retrieve(man: dict, ledger: Ledger, backend, out_dir: str) -> dict:
    """Download results of the manifest's jobs (whatever has finished) and aggregate. Starts no compute."""
    from benchmarks.cloud.aggregate import aggregate  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.reporting import report  # pylint: disable=import-outside-toplevel
    jobs = [j for b in man["batches"] for j in b["job_specs"]]
    got = sum(bool(backend.fetch_job(man["campaign"], j["id"], out_dir)) for j in jobs)
    with open(os.path.join(out_dir, "ledger_summary.json"), "w", encoding="utf-8") as f:
        json.dump(ledger.summary(), f, indent=1)
    camp = M.campaign_for(man["inputs"]) if man.get("inputs") else load_campaign(man["campaign"])
    summary = aggregate(out_dir, jobs, camp)
    summary["cost"] = ledger.summary()
    report(out_dir, summary, camp)
    thr = throughput_file(summary, man)
    if thr:
        with open(os.path.join(out_dir, "throughput.json"), "w", encoding="utf-8") as f:
            json.dump(thr, f, indent=1)
    return {"downloaded": got, "n_jobs": len(jobs), "summary": summary}


def throughput_file(summary: dict, man: dict) -> dict | None:
    """Measured throughput in the form :func:`benchmarks.cloud.manifest.measured_spe` accepts."""
    from benchmarks.mlip.calculators import spec_key  # pylint: disable=import-outside-toplevel
    sysd = {k: v for k, v in (summary.get("throughput") or {}).items() if k.endswith("/cuda")}
    if not sysd:
        return None
    return {"calculator": spec_key(man["calculator"]), "gpu": man["gpu"], "systems": sysd,
            "source_plan_hash": man["plan_hash"], "source_commit": man["git_commit"]}


# ------------------------------------------------------------------ Markdown summaries
def md_plan(man: dict) -> str:
    rows = "\n".join(f"| `{b['batch']}` | {len(b['jobs'])} | {b['estimate']['force_evals']} | "
                     f"{b['estimate']['runtime_s']:.0f} | ${b['estimate']['usd']:.4f} | ${b['estimate']['reserve_usd']:.4f} |"
                     for b in man["batches"])
    return (f"### Plan: {man['campaign']} / {man['stage']}\n\n"
            f"- model `{man['calculator']['model']}` head `{man['calculator'].get('head')}` dtype "
            f"`{man['calculator']['dtype']}`, GPU `{man['gpu']}`, checkpoint sha256 `{man['checkpoint']['sha256']}`\n"
            f"- seeds {man['seeds']} (requested {man['n_seeds_requested']}; dropped as whole blocks: "
            f"{man['seeds_dropped']}), {man['n_blocks']} complete blocks, {man['n_jobs']} jobs, {man['n_batches']} batches\n"
            f"- throughput: **{man['throughput_source']}** ({man['seconds_per_force_eval']:.4f} s/eval)\n"
            f"- estimated **${man['total_estimated_usd']:.4f}**, reserved (with {man['limits']['max_retries']} retry, "
            f"timeouts) **${man['total_reserve_usd']:.4f}**, minimum complete plan ${man['minimum_reserve_usd']:.4f}; "
            f"authorized ${man['authorized_usd']:.2f} (stage max ${man['stage_max_usd']:.2f}, campaign cap "
            f"${man['campaign_cap_usd']:.2f})\n- commit `{man['git_commit']}`\n\n"
            f"**plan hash:** `{man['plan_hash']}`\n\n| batch | jobs | force evals (max) | runtime s | estimate | reserve |\n"
            f"|---|---|---|---|---|---|\n{rows}\n")


def md_ledger(s: dict) -> str:
    v = "not entered" if s["verified_provider_usd"] is None else f"${s['verified_provider_usd']:.4f}"
    return (f"### Expenditure: campaign `{s['campaign']}`\n\n| | USD |\n|---|---|\n| campaign cap | {s['cap_usd']:.2f} |\n"
            f"| reserved (outstanding) | {s['reserved_outstanding_usd']:.4f} |\n"
            f"| estimated settled | {s['estimated_settled_usd']:.4f} |\n| committed (sum) | {s['committed_usd']:.4f} |\n"
            f"| remaining under cap | {s['remaining_usd']:.4f} |\n| **verified provider billing** | {v} |\n\n"
            f"Attempts: {s['attempts']}; provider invocations observed: {s['provider_invocations']}. {s['note']}\n")


# ------------------------------------------------------------------ CLI
def _backend(args):
    if args.local_ledger:  # local/offline use and tests: file ledger, no provider
        return None
    return ModalBackend(args.modal_env)


RESOURCE_COMMANDS = ("resources", "init", "restore-ledger", "acknowledge-results-loss")


def _resources(args):
    """Resource API for the resource commands (patched in tests)."""
    return R.ModalResources(args.modal_env)


def md_resources(st: dict) -> str:
    rows = "\n".join(f"| {r['kind']} | `{r['name']}` | {r['role']} | "
                     f"{'yes' if st[{VOL_RESULTS: 'results_volume', R.VOL_MODELS: 'models_volume'}.get(r['name'], 'ledger_dict')] else 'no'} |"
                     for r in R.inventory(st["campaign"]))
    return (f"### Modal resources: campaign `{st['campaign']}`\n\n**state: `{st['state']}`** ({st['reason']})"
            + (f"; created: {st['created']}" if st.get("created") else "") +
            f"\n\n| kind | name | role | present |\n|---|---|---|---|\n{rows}\n\nledger events: {st['ledger_events']}, "
            f"snapshot events: {st['snapshot_events']}, init id: "
            f"`{(st.get('ledger_meta') or {}).get('init_id')}` / marker `{(st.get('marker') or {}).get('init_id')}`\n")


def resource_command(a, campaign: str) -> int:
    api = _resources(a)
    evidence = []
    if a.github_evidence:
        with open(a.github_evidence, encoding="utf-8") as f:
            evidence = json.load(f)
    prior = len(evidence)
    if a.command == "resources":
        st = R.assess(api, campaign, prior)
    elif a.command == "init":
        st = R.initialize(api, campaign, a.actor, prior_events=prior)
    elif a.command == "restore-ledger":
        st = R.restore_ledger(api, campaign, a.actor, evidence)
    else:
        st = R.initialize(api, campaign, a.actor, acknowledge_results_loss=True, prior_events=prior)
    _emit(a, md_resources(st))
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"resources_{a.command}.json"), "w", encoding="utf-8") as f:
        json.dump(st, f, indent=1, default=str)
    return 0 if st["state"] == "ready" or a.command == "resources" else 5


def _ledger(args, backend, campaign):
    if args.local_ledger:
        return Ledger(FileStore(args.local_ledger))
    try:
        return Ledger(backend.ledger_store(campaign))
    except Exception as exc:  # pylint: disable=broad-except
        raise LedgerUnavailable(f"cannot open ledger: {exc}") from exc


def _emit(args, text):
    print(text)
    if getattr(args, "summary", None):
        with open(args.summary, "a", encoding="utf-8") as f:
            f.write(text + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["plan", "verify", "resources", "init", "restore-ledger",
                                        "acknowledge-results-loss", "preflight", "smoke", "execute", "reconcile", "retrieve",
                                        "cancel", "billing", "ledger"])
    ap.add_argument("--campaign", default="pilot")
    ap.add_argument("--stage", default="calibration")
    ap.add_argument("--model", default="")
    ap.add_argument("--head", default="")
    ap.add_argument("--dtype", default="")
    ap.add_argument("--gpu", default="L4")
    ap.add_argument("--budget-usd", type=float, default=0.0)
    ap.add_argument("--n-seeds", type=int, default=None)
    ap.add_argument("--systems", default="")
    ap.add_argument("--search-budget", type=int, default=None)
    ap.add_argument("--throughput", default=None, help="throughput.json from a calibration retrieval")
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--plan-hash", default="")
    ap.add_argument("--out", default="bench-out")
    ap.add_argument("--run-id", default=os.environ.get("GITHUB_RUN_ID", "local"))
    ap.add_argument("--actor", default=os.environ.get("GITHUB_ACTOR", "local"))
    ap.add_argument("--attempt", default=None)
    ap.add_argument("--retry-failed", action="store_true")
    ap.add_argument("--release-unobserved-after-s", type=float, default=None)
    ap.add_argument("--usd", type=float, default=None)
    ap.add_argument("--period", default="")
    ap.add_argument("--modal-env", default=MODAL_ENV)
    ap.add_argument("--github-evidence", default=None,
                    help="ledger_events.json recovered from trusted GitHub artifacts (gha.py ledger-evidence)")
    ap.add_argument("--local-ledger", default=None, help="file ledger directory (offline use only)")
    ap.add_argument("--summary", default=os.environ.get("GITHUB_STEP_SUMMARY"))
    a = ap.parse_args(argv)
    try:
        if a.command == "plan":
            thr = None
            if a.throughput:
                with open(a.throughput, encoding="utf-8") as f:
                    thr = json.load(f)
            inputs = {"campaign": a.campaign, "stage": a.stage, "model": a.model or None, "head": a.head or None,
                      "dtype": a.dtype or None, "gpu": a.gpu, "authorized_usd": a.budget_usd, "n_seeds": a.n_seeds,
                      "systems": [x for x in a.systems.split(",") if x] or None,
                      "search_budget": a.search_budget, "throughput": thr}
            man = M.plan_from_inputs(inputs)
            c = M.campaign_for(inputs)
            os.makedirs(a.out, exist_ok=True)
            M.write(man, os.path.join(a.out, "manifest.json"))
            with open(os.path.join(a.out, "campaign.json"), "w", encoding="utf-8") as f:
                json.dump(c, f, indent=1, sort_keys=True)
            with open(os.path.join(a.out, "plan_hash.txt"), "w", encoding="utf-8") as f:
                f.write(man["plan_hash"] + "\n")
            _emit(a, md_plan(man) + "\nNothing was submitted. To execute exactly this plan, run the *Bench execute* "
                  "workflow with this run's id and the plan hash above.\n")
            return 0
        man = M.load(a.manifest) if a.manifest else None
        if a.command == "verify":
            M.verify(man, a.plan_hash, None, a.budget_usd)
            _emit(a, f"manifest verified: `{man['plan_hash']}`")
            return 0
        campaign = man["campaign"] if man else a.campaign
        if a.command in RESOURCE_COMMANDS:
            return resource_command(a, campaign)
        backend = _backend(a)
        ledger = _ledger(a, backend, campaign)
        if a.command == "execute":
            c = M.campaign_for(man.get("inputs") or {})
            if backend is None:
                raise M.PlanError("execute needs the Modal backend (no local paid execution)")
            res = execute(man, c, a.plan_hash, a.budget_usd, ledger, backend, a.run_id, a.actor,
                          retry_failed=a.retry_failed)
            _emit(a, f"### Execution: {man['campaign']} / {man['stage']} `{man['plan_hash'][:16]}`\n\n"
                     f"submitted {len(res['submitted'])}, skipped (already active/completed) {len(res['skipped'])}, "
                     f"refused {len(res['refused'])}, ambiguous {len(res['ambiguous'])}\n\n"
                     f"```json\n{json.dumps(res, indent=1)[:6000]}\n```\n")
            _emit(a, md_ledger(ledger.summary()))
            code = 0 if not res["ambiguous"] and not res["refused"] else 3
        elif a.command == "smoke":
            c = M.campaign_for(man.get("inputs") or {})
            res = smoke(man, c, ledger, backend, a.run_id, a.actor)
            _emit(a, "### Image smoke check\n\n```json\n" + json.dumps(res, indent=1, default=str) + "\n```\n")
            code = 0
        elif a.command == "preflight":
            ev = reconcile(ledger, backend, campaign, None, a.actor)
            bad = preflight(ledger, man["git_commit"])
            _emit(a, "### Preflight\n\n" + ("\n".join(f"- outstanding `{x}` planned at `{y}`" for x, y in bad)
                                              or "no outstanding work from another commit") + "\n")
            code = 4 if bad else 0
            if ev:
                _emit(a, md_ledger(ledger.summary()))
        elif a.command == "reconcile":
            ev = reconcile(ledger, backend, campaign, a.release_unobserved_after_s, a.actor)
            _emit(a, "### Reconciliation\n\n" + "\n".join(f"- `{x[0]}` {x[1]} {x[2] or ''}" for x in ev) + "\n")
            _emit(a, md_ledger(ledger.summary()))
            code = 0
        elif a.command == "retrieve":
            reconcile(ledger, backend, campaign, None, a.actor)
            os.makedirs(a.out, exist_ok=True)
            r = retrieve(man, ledger, backend, a.out)
            _emit(a, results_markdown(r["summary"], r["downloaded"], r["n_jobs"]))
            _emit(a, md_ledger(ledger.summary()))
            code = 0
        elif a.command == "cancel":
            out = cancel(ledger, backend, a.attempt)
            _emit(a, "### Cancellation\n\n" + ("\n".join(f"- `{x}`: {y}" for x, y in out) or "nothing outstanding"))
            _emit(a, md_ledger(ledger.summary()))
            code = 0
        elif a.command == "billing":
            if a.usd is None or not a.period:
                raise M.PlanError("billing needs --usd and --period")
            ledger.provider_billing(a.usd, a.period, "Modal usage page (entered manually)", a.actor)
            _emit(a, md_ledger(ledger.summary()))
            code = 0
        else:
            _emit(a, md_ledger(ledger.summary()))
            code = 0
        if backend is not None:
            backend.write_snapshot(campaign, ledger.store.read())
        os.makedirs(a.out, exist_ok=True)
        with open(os.path.join(a.out, "ledger_events.json"), "w", encoding="utf-8") as f:
            json.dump(ledger.store.read(), f, indent=1)
        return code
    except R.ResourceError as exc:
        _emit(a, f"**REFUSED** (Modal resources): {exc}")
        return 5
    except (M.PlanError, BudgetError, ValueError) as exc:
        _emit(a, f"**REFUSED** ({type(exc).__name__}): {exc}")
        return 2


def results_markdown(s: dict, downloaded: int, n_jobs: int) -> str:
    lines = [f"### Results: {s['campaign']}", "",
             f"Jobs: {n_jobs} planned, {downloaded} with results on the volume, {s['n_completed']} completed, "
             f"{s['n_failed']} failed. Force evaluations are actual model executions.", ""]
    if s.get("placement"):
        lines += ["| placement | candidates | converged | unique minima | force evals | best Omega |", "|---|---|---|---|---|---|"]
        for k, v in s["placement"].items():
            conv = v["converged"]["rate"]
            lines.append(f"| {k} | {v['n_candidates']} | {conv if conv is None else f'{conv:.2f}'} | "
                         f"{v['unique_minima']} | {v['force_evals_total']} | {v['omega_best']} |")
    for ens, block in (s.get("search_by_ensemble") or {}).items():
        lines += ["", f"**{ens}** (complete paired blocks only: {block.get('n_complete_blocks')})", "",
                  "| system/method | seeds | best Omega (median) | unique converged minima | force evals |", "|---|---|---|---|---|"]
        for k, v in block.get("methods", {}).items():
            lines.append(f"| {k} | {v['n_seeds']} | {v['best_omega']['median']} | {v['unique_minima']['median']} | "
                         f"{v['force_evals']['median']} |")
    lines += ["", "Artifacts: `report.md`, `metrics.json`, `results.csv`, `curves.json`, `plots/`, relaxed structures "
                  "(`jobs/*/relaxed_*.extxyz`), `failed_jobs.json`, `provenance.json`, `ledger_summary.json`, "
                  "`throughput.json` (calibration)."]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    sys.exit(main())
