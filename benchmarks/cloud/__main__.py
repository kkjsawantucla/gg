"""Command line of the cloud benchmarks.

Lifecycle (see :mod:`benchmarks.cloud.lifecycle`)::

    python -m benchmarks.cloud dry-run [--stage full] [--budget-usd 3]   # offline: plan + estimate, no credentials
    python -m benchmarks.cloud run --budget-usd 3 [--stage full] ...       # paid; GitHub workflow "gg — Run Benchmark"
    python -m benchmarks.cloud resume --run-key gh123 --budget-usd 3       # continue a run (budget 0: collect only)

Emergency control (never starts paid work; never needs GitHub artifacts)::

    status | cancel [--target RUN_KEY|ATTEMPT] | reconcile | recover --target RUN_KEY | record-billing --usd --period
    initialize | release-ambiguous | restore-ledger | acknowledge-results-loss

Exit codes: 0 done / dry run / still running (resumable), 2 refused, 4 partially completed, 5 storage problem,
130 cancelled, 1 unexpected error.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import uuid

from benchmarks.cloud import gha
from benchmarks.cloud import lifecycle as LC
from benchmarks.cloud import orchestrate as O
from benchmarks.cloud import resources as R
from benchmarks.cloud.budget import BudgetError, Ledger, checkpoint

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LIFECYCLE = ("dry-run", "run", "resume")
CONTROL = ("status", "cancel", "reconcile", "recover", "record-billing", "initialize", "release-ambiguous",
           "restore-ledger", "acknowledge-results-loss")


# ------------------------------------------------------------------ production services (patched in tests)
def make_backend(env=O.MODAL_ENV):
    return O.ModalBackend(env)


def make_evidence(campaign):
    def evidence():
        token, repo = os.environ.get("GH_TOKEN", ""), os.environ.get("GITHUB_REPOSITORY", "")
        if not token or not repo:
            raise gha.EvidenceError("auth", "GH_TOKEN / GITHUB_REPOSITORY not set")
        return gha.collect_evidence(repo, campaign, gha.GitHubClient(token))
    return evidence


def deploy(commit):
    """``modal deploy`` of the worker app at ``commit`` (scale-to-zero: starts no containers)."""
    r = subprocess.run(["modal", "deploy", "--env", O.MODAL_ENV, os.path.join("benchmarks", "cloud", "modal_app.py")],
                       cwd=REPO, env={**{k: v for k, v in os.environ.items() if k not in ("GH_TOKEN", "GITHUB_TOKEN")},
                                      "GG_COMMIT": commit}, capture_output=True, text=True,
                       timeout=1500, check=False)
    print(gha.redact((r.stdout + r.stderr)[-4000:]))
    if r.returncode:
        raise RuntimeError(f"modal deploy failed with exit code {r.returncode}")


def stop_app():
    """Ledger-independent emergency stop: stops every running call of the benchmark app (redeployed by next run)."""
    r = subprocess.run(["modal", "app", "stop", O.APP_NAME, "--env", O.MODAL_ENV], capture_output=True, text=True,
                       timeout=300, check=False)
    return r.returncode == 0, gha.redact((r.stdout + r.stderr)[-500:])


def git_commit():
    from benchmarks.cloud.manifest import git_commit as gc  # pylint: disable=import-outside-toplevel
    return gc() or ""


# ------------------------------------------------------------------ helpers
def _emit(a, text):
    text = gha.redact(text)
    print(text)
    if a.summary:
        with open(a.summary, "a", encoding="utf-8") as f:
            f.write(text + "\n")


def _config(a) -> LC.Config:
    thr = None
    if a.throughput:
        with open(a.throughput, encoding="utf-8") as f:
            thr = json.load(f)
    run_key = a.run_key
    if a.command == "run" and not run_key:
        gid = os.environ.get("GITHUB_RUN_ID", "")
        run_key = f"gh{gid}" if gid.isdigit() else f"local-{uuid.uuid4().hex[:12]}"
    return LC.Config(operation="resume" if a.command == "recover" else a.command, stage=a.stage,
                     campaign=a.campaign, systems=None if a.system in ("", "all") else [a.system],
                     model=a.model or None, head=None if a.head in ("", "none") else a.head,
                     dtype=a.precision or None, gpu=a.gpu, budget_usd=a.budget_usd, n_seeds=a.n_seeds,
                     search_budget=a.search_budget, run_key=run_key, retry_failed=a.retry_failed,
                     wait_s=60.0 * a.wait_minutes, poll_s=a.poll_seconds, throughput=thr, preview=a.preview)


def _write_ledger(a, ledger):
    d = os.path.join(a.out, "ledger")
    os.makedirs(d, exist_ok=True)
    ev = ledger.store.read()
    with open(os.path.join(d, "ledger_events.json"), "w", encoding="utf-8") as f:
        json.dump(ev, f, indent=1)
    with open(os.path.join(d, "ledger_checkpoint.json"), "w", encoding="utf-8") as f:
        json.dump(checkpoint(ev), f)
    return ev


def md_ledger(s: dict) -> str:
    v = "not entered" if s["verified_provider_usd"] is None else f"${s['verified_provider_usd']:.4f}"
    return (f"### Expenditure: campaign `{s['campaign']}`\n\n| | USD |\n|---|---|\n| campaign cap | {s['cap_usd']:.2f} |\n"
            f"| outstanding reservations | {s['reserved_outstanding_usd']:.4f} |\n"
            f"| estimated settled | {s['estimated_settled_usd']:.4f} |\n| committed (sum) | {s['committed_usd']:.4f} |\n"
            f"| remaining under cap | {s['remaining_usd']:.4f} |\n| **verified provider billing** | {v} |\n\n"
            f"Attempts: {s['attempts']}; provider invocations observed: {s['provider_invocations']}. {s['note']}\n")


def md_outstanding(ledger, backend, live: bool) -> str:
    out = ledger.outstanding()
    if not out:
        return "No outstanding (reserved or running) attempts.\n"
    rows = []
    for aid, x in out.items():
        state = backend.poll(x["call_id"])[0] if live and x.get("call_id") else "—"
        rows.append(f"| `{aid}` | `{x['run_id']}` | `{x['batch']}` | {x['state']} | {state} | ${x['reserve_usd']:.4f} |"
                    f" `{(x.get('commit') or '')[:12]}` |")
    return ("| attempt | run key | batch | ledger state | provider state | reserved | commit |\n"
            "|---|---|---|---|---|---|---|\n" + "\n".join(rows) + "\n")


# ------------------------------------------------------------------ control commands
def control(a) -> int:
    camp = a.campaign
    if a.command in ("initialize", "restore-ledger", "acknowledge-results-loss"):
        backend = make_backend()
        ev = None
        if a.command != "acknowledge-results-loss":
            try:
                ev = make_evidence(camp)()
            except gha.EvidenceError as exc:
                _emit(a, f"**REFUSED**: GitHub-side ledger evidence unavailable ({exc}); storage-identity operations "
                         "need it to rule out earlier expenditure.")
                return 5
            if ev["status"] != "ok":
                _emit(a, f"**REFUSED**: GitHub-side ledger evidence is `{ev['status']}`: {ev['problems']}")
                return 5
        if a.command == "initialize":
            st = R.initialize(backend.res, camp, a.actor, evidence=ev["checkpoint"])
        elif a.command == "restore-ledger":
            st = R.restore_ledger(backend.res, camp, a.actor, ev["events"])
        else:
            st = R.initialize(backend.res, camp, a.actor, acknowledge_results_loss=True)
        _emit(a, f"### Modal resources: `{st['state']}` ({st['reason']})\n\ncreated: {st.get('created')}, ledger "
                 f"events {st['ledger_events']}, snapshot events {st['snapshot_events']}\n")
        return 0 if st["state"] == "ready" else 5

    backend = make_backend()
    st = R.assess(backend.res, camp)
    if a.command == "cancel" and not a.target:
        ok, msg = stop_app()   # works even if the ledger cannot be opened
        _emit(a, f"### Emergency stop of app `{O.APP_NAME}`: {'stopped' if ok else 'FAILED'}\n\n```\n{msg}\n```\n")
    if st["state"] not in ("ready", "cache_missing"):
        _emit(a, f"### Modal resources: `{st['state']}` ({st['reason']})\n\n{R.HINTS.get(st['state'], '')}\n")
        return 0 if a.command in ("status", "cancel") else 5
    ledger = Ledger(backend.ledger_store(camp))
    if a.command == "status":
        _emit(a, f"### Benchmark status: campaign `{camp}`\n\nresources `{st['state']}`; ledger events "
                 f"{st['ledger_events']}\n\n" + md_outstanding(ledger, backend, live=True) + "\n"
              + md_ledger(ledger.summary()))
        _write_ledger(a, ledger)
        return 0
    if a.command == "cancel":
        attempt = a.target if a.target and not gha.RE_RUN_KEY.match(a.target) else None
        run_key = a.target if a.target and gha.RE_RUN_KEY.match(a.target) else None
        res = O.cancel(ledger, backend, attempt=attempt, run_id=run_key)
        _emit(a, "### Cancellation\n\n" + ("\n".join(f"- `{x}`: {y}" for x, y in res) or "nothing outstanding")
              + "\n\n" + md_ledger(ledger.summary()))
    elif a.command in ("reconcile", "release-ambiguous"):
        ev = O.reconcile(ledger, backend, camp, 7200 if a.command == "release-ambiguous" else None, a.actor)
        _emit(a, "### Reconciliation\n\n" + ("\n".join(f"- `{x[0]}` {x[1]} {x[2] or ''}" for x in ev) or "nothing to do")
              + "\n\n" + md_ledger(ledger.summary()))
    elif a.command == "record-billing":
        if a.usd is None or not a.period:
            raise BudgetError("record-billing needs --usd and --period")
        ledger.provider_billing(a.usd, a.period, "Modal usage page (entered manually)", a.actor)
        _emit(a, md_ledger(ledger.summary()))
    backend.write_snapshot(camp, _write_ledger(a, ledger))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m benchmarks.cloud", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=LIFECYCLE + CONTROL)
    ap.add_argument("--campaign", default="pilot")
    ap.add_argument("--stage", default="full", choices=("full",) + LC.STAGE_ORDER)
    ap.add_argument("--system", default="all")
    ap.add_argument("--model", default="")
    ap.add_argument("--head", default="none")
    ap.add_argument("--precision", default="")
    ap.add_argument("--gpu", default="L4")
    ap.add_argument("--budget-usd", type=float, default=0.0)
    ap.add_argument("--n-seeds", type=int, default=None)
    ap.add_argument("--search-budget", type=int, default=None)
    ap.add_argument("--run-key", default="")
    ap.add_argument("--retry-failed", action="store_true")
    ap.add_argument("--wait-minutes", type=float, default=300.0)
    ap.add_argument("--poll-seconds", type=float, default=60.0)
    ap.add_argument("--throughput", default=None, help="dry-run only: throughput.json of a calibration")
    ap.add_argument("--preview", action="store_true", help="dry-run: label as the plan preview of a paid run")
    ap.add_argument("--target", default="", help="control: run key or attempt id")
    ap.add_argument("--usd", type=float, default=None)
    ap.add_argument("--period", default="")
    ap.add_argument("--out", default="bench-out")
    ap.add_argument("--actor", default=os.environ.get("GITHUB_ACTOR", "local"))
    ap.add_argument("--summary", default=os.environ.get("GITHUB_STEP_SUMMARY"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    if a.command in LIFECYCLE or a.command == "recover":
        if a.command == "recover":
            a.run_key, a.budget_usd, a.wait_minutes = a.target, 0.0, 0.0
        cfg = _config(a)
        if cfg.operation == "dry-run":
            svc = LC.Services(commit=git_commit(), actor=a.actor)
        else:
            inv = f"{os.environ.get('GITHUB_RUN_ID', 'local')}-{os.environ.get('GITHUB_RUN_ATTEMPT', uuid.uuid4().hex[:6])}"
            try:
                backend = make_backend()
            except R.ResourceError as exc:
                _emit(a, f"**REFUSED** (Modal resources): {exc}")
                return 5
            svc = LC.Services(backend=backend, evidence=make_evidence(cfg.campaign), deploy=deploy,
                              commit=git_commit(), actor=a.actor, invocation=inv)
        rep = LC.Lifecycle(cfg, svc, a.out).run()
        _emit(a, LC.markdown(rep))
        if rep.outcome == "incomplete":
            print(f"::warning::benchmark still running on Modal; resume with run key {rep.run_key}")
        gha.write_outputs({"outcome": rep.outcome, "run_key": rep.run_key or "none"})
        return LC.exit_code(rep)
    try:
        return control(a)
    except R.ResourceError as exc:
        _emit(a, f"**REFUSED** (Modal resources): {exc}")
        return 5
    except (BudgetError, ValueError) as exc:
        _emit(a, f"**REFUSED** ({type(exc).__name__}): {exc}")
        return 2


if __name__ == "__main__":
    sys.exit(main())
