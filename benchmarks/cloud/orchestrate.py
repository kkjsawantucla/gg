"""Execution orchestration: the provider adapter and the backend-agnostic paid-work operations.

``execute``    admit (durable ledger) and spawn each batch of a verified manifest; returns without waiting
``smoke``      one short GPU image check per (commit, GPU, calculator), reserved like any paid work
``reconcile``  poll outstanding calls, record invocations from worker markers, settle; cancel overdue calls
``cancel``     cancel outstanding calls (all, one attempt, or one benchmark run); never starts replacements
``retrieve``   download finished results of a manifest's jobs and aggregate them (starts no compute)

The sequencing of these operations is :mod:`benchmarks.cloud.lifecycle`; the command line is
``python -m benchmarks.cloud``. The backend is injected: :class:`ModalBackend` in production, a fake in tests.
"""
from __future__ import annotations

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
from benchmarks.cloud.ledger_store import ModalDictStore  # noqa: E402
from benchmarks.cloud.worker import (APP_NAME, CHECK_FUNCTIONS, CHECK_TIMEOUT_S, GPU_FUNCTIONS,  # noqa: E402
                                     VOL_RESULTS, WORKER_RETRIES, WORKER_TIMEOUT_S)
from benchmarks.mlip.run import load_campaign  # noqa: E402

MODAL_ENV = "gg-research"
LEDGER_DICT = R.LEDGER_DICT
# A submitted call older than this cannot still be doing legitimate work: every invocation is killed by Modal at
# WORKER_TIMEOUT_S and retried at most WORKER_RETRIES times. Older calls are queued forever (e.g. containers failing
# in start-up) and are cancelled by reconciliation; the reservation is kept.
OVERDUE_S = (WORKER_TIMEOUT_S + 300) * (1 + WORKER_RETRIES) + 1800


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
        file_type = self.modal.volume.FileEntryType.FILE
        for e in entries:
            # Only regular files. FileEntryType is an IntEnum: str(DIRECTORY) is "2" on Python 3.13, so matching the
            # name in str(e.type) never skipped directories (run 49736646735: "... is not a regular file").
            if e.type != file_type:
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

    def write_snapshot(self, campaign: str, events: list):
        R.write_snapshot(self.res, campaign, events)

    def ledger_store(self, campaign: str):
        R.require_ready(self.res, campaign)  # read-only gate: never creates or re-creates anything
        return ModalDictStore(LEDGER_DICT.format(campaign=campaign), self.env,
                              checkpoint=R.snapshot_checkpoint(self.res, campaign))


# ------------------------------------------------------------------ core operations (backend-agnostic)
def _payload(man, b, attempt):
    return {"campaign": man["campaign"], "attempt": attempt, "batch": b["batch"], "plan_hash": man["plan_hash"],
            "commit": man["git_commit"], "gpu": man["gpu"], "job_specs": b["job_specs"],
            "soft_deadline_s": min(man["limits"]["max_runtime_s"], WORKER_TIMEOUT_S) - 120}


def smoke_batch(commit: str, gpu: str, calculator: dict) -> str:
    """Ledger batch id of the image smoke check: one per (commit, GPU, calculator)."""
    spec = {k: v for k, v in calculator.items() if k != "cache_dir"}
    return "smoke-" + M.sha256_text(M.canonical([commit, gpu, spec]))[:16]


def smoke(man: dict, campaign: dict, ledger: Ledger, backend, run_id: str, actor: str = "", wait_s: float = 480,
          poll_s: float = 10, clock=time.time, sleep=time.sleep, run_budget_usd: float | None = None) -> dict:
    """Run the image smoke check once per (commit, GPU, calculator) before any batch is submitted.

    The call has no retries and a 600 s timeout. If it has not returned within ``wait_s`` (e.g. containers failing
    in runtime initialization, which Modal keeps restarting while the input is queued) it is **cancelled**, so a
    broken image costs one short attempt instead of a loop. Accounted in the ledger against the campaign cap under
    the benchmark run's own authorization (``run_budget_usd``) and the campaign cap, like every paid operation."""
    from benchmarks.cloud.budget import Resources  # pylint: disable=import-outside-toplevel
    init_ledger(ledger, campaign, man, actor)
    spec = {k: v for k, v in man["calculator"].items() if k != "cache_dir"}
    batch = smoke_batch(man["git_commit"], man["gpu"], man["calculator"])
    st = ledger.state()
    if any(st["attempts"][a]["state"] == "completed" for a in st["batches"].get(batch, [])):
        return {"status": "skipped", "reason": "smoke check already passed for this commit, GPU and model"}
    rate = Resources(gpu=man["gpu"]).usd_per_second(man["rates"])
    lim = Limits(**st["limits"])
    reserve = (CHECK_TIMEOUT_S + lim.startup_s) * rate
    est = {"force_evals": 1, "runtime_s": CHECK_TIMEOUT_S, "usd": reserve, "usd_per_second": rate,
           "reserve_usd": reserve, "exceeds_runtime_limit": False}
    attempt = ledger.admit(batch, man["plan_hash"], est, ["smoke"], run_id,
                           reserve if run_budget_usd is None else run_budget_usd, retry_failed=True,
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
            actor: str = "", commit: str | None = None, retry_failed: bool = False,
            run_budget_usd: float | None = None) -> dict:
    """Verify, admit and spawn every batch not already active/completed. Never waits for results.

    ``authorized_usd`` is the stage budget the manifest was planned for; ``run_budget_usd`` (default: the same) is
    the benchmark run's total authorization, enforced by the ledger across all of the run's attempts. A batch that
    already failed or was cancelled within this run is not resubmitted unless ``retry_failed``."""
    M.verify(man, plan_hash, None, authorized_usd, commit)
    if M.campaign_for(man["inputs"]) != campaign:
        raise M.PlanError("campaign passed to execute differs from the manifest's")
    if man["limits"]["max_runtime_s"] > WORKER_TIMEOUT_S or man["limits"]["max_retries"] != WORKER_RETRIES:
        raise M.PlanError("manifest limits do not match the deployed worker (timeout/retries)")
    init_ledger(ledger, campaign, man, actor)
    out = {"submitted": [], "skipped": [], "refused": [], "ambiguous": []}
    st = ledger.state()
    for b in man["batches"]:
        prev_a = [st["attempts"][a] for a in st["batches"].get(b["batch"], [])]
        prev = [a["state"] for a in prev_a]
        if "completed" in prev or any(p in ("reserved", "submitting", "submitted", "ambiguous", "cancel_requested")
                                      for p in prev):
            out["skipped"].append({"batch": b["batch"], "states": prev})
            continue
        if not retry_failed and any(a["run_id"] == run_id and a["state"] in ("failed", "cancelled") for a in prev_a):
            out["refused"].append({"batch": b["batch"], "reason": "already failed or cancelled in this run; "
                                   "resubmission needs explicit retry_failed"})
            continue
        try:
            attempt = ledger.admit(b["batch"], man["plan_hash"], b["estimate"], b["jobs"], run_id,
                                   authorized_usd if run_budget_usd is None else run_budget_usd,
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
              actor: str = "", clock=time.time, overdue_s: float | None = OVERDUE_S) -> list:
    """Bring the ledger up to date with the provider. Starts no compute.

    A call still reported as running ``overdue_s`` after submission is cancelled (it can no longer be doing
    legitimate work, see :data:`OVERDUE_S`) and settled as cancelled with its full reservation retained."""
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
        if state == "running" and overdue_s is not None and clock() - (a["t_submit"] or a["t_reserve"]) > overdue_s:
            try:
                backend.cancel(a["call_id"])
            except Exception as exc:  # pylint: disable=broad-except
                events.append((aid, "overdue_cancel_failed", f"{type(exc).__name__}"))
                continue
            ledger.settle(aid, "cancelled", f"overdue: still queued/running {overdue_s:.0f}s after submission; "
                                            "cancelled by reconciliation, reservation retained")
            events.append((aid, "cancelled_overdue", None))
            continue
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


def cancel(ledger: Ledger, backend, attempt: str | None = None, run_id: str | None = None) -> list:
    """Cancel outstanding attempts (optionally one attempt, or one benchmark run's). Never starts anything."""
    out = []
    for aid, a in ledger.outstanding().items():
        if (attempt and aid != attempt) or (run_id and a["run_id"] != run_id):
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
