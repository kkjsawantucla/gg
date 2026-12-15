"""Standalone Modal application for the gg MLIP benchmarks (paid execution is OFF by default).

Offline planning (no Modal account, no network, no cost) -- also works without the ``modal`` package::

    python -m benchmarks.cloud.modal_runner --campaign pilot --stage calibration --max-budget-usd 5 --dry-run
    python -m benchmarks.cloud.modal_runner --campaign pilot --list
    python -m benchmarks.cloud.modal_runner --campaign pilot --aggregate        # merge results already downloaded

Through the Modal CLI (same options; ``modal run`` only *plans* unless ``--execute`` and a matching ``--confirm``)::

    modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage calibration --max-budget-usd 5 --dry-run
    modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage calibration --max-budget-usd 5 \
        --execute --confirm <plan hash printed by the dry run>
    modal run benchmarks/cloud/modal_runner.py --campaign pilot --cancel

Safety: ``--execute`` requires ``--max-budget-usd > 0``, a plan that fits it, and ``--confirm`` equal to the hash of
the exact plan (any change to the plan changes the hash). Every batch is reserved in the local ledger before it is
spawned; already completed or in-flight batches are never re-submitted. Workers scale to zero (``min_containers=0``,
short ``scaledown_window``), at most four run concurrently, each with an explicit timeout and bounded retries.
Resources are this app's own: app ``gg-mlip-bench`` and volumes ``gg-mlip-bench-models`` / ``gg-mlip-bench-results``.
No other Modal app, volume, secret or deployment is read or modified; nothing is deployed, scheduled or kept running.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

try:
    import modal
except ImportError:  # planning, listing and aggregation work without Modal
    modal = None

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, REPO)

from benchmarks.cloud import manifest as M  # noqa: E402
from benchmarks.cloud.budget import BudgetError, Ledger, Limits, Resources  # noqa: E402
from benchmarks.mlip.run import expand, load_campaign, state  # noqa: E402

APP_NAME = "gg-mlip-bench"
VOL_MODELS, VOL_RESULTS = "gg-mlip-bench-models", "gg-mlip-bench-results"
MODELS_DIR, RESULTS_DIR = "/models", "/results"
LIMITS = Limits()  # timeout / retries / concurrency defaults shared by the decorator and the ledger


def plan_hash(manifest: dict) -> str:
    core = [(b["batch"], round(b["estimate"]["reserve_usd"], 6)) for b in manifest["batches"]]
    return hashlib.sha256(json.dumps([manifest["campaign"], manifest["stage"], manifest["gpu"], core]).encode()).hexdigest()[:12]


# ------------------------------------------------------------------ worker body (pure; runs inside the container)
def run_batch(jobs: list, results_root: str, models_dir: str, commit=None) -> dict:
    """Execute a batch sequentially in one process (model loaded once), persisting after every job."""
    from benchmarks.mlip.run import execute  # pylint: disable=import-outside-toplevel
    t0 = time.perf_counter()
    out = []
    for j in jobs:
        if j.get("calculator"):
            j = {**j, "calculator": {**j["calculator"], "cache_dir": models_dir}}
            # the job id was fixed at planning time: cache_dir is a location, not part of the work
        out.append(execute(j, results_root))
        if commit:
            commit()
    return {"runtime_s": time.perf_counter() - t0, "results": out}


# ------------------------------------------------------------------ submission (pure; Modal injected)
def submit(manifest: dict, ledger: Ledger, spawn, out_root: str, wait=True) -> dict:
    """Reserve -> spawn -> (wait -> store results -> settle) for every batch not yet done. ``spawn(batch)`` returns a
    handle with ``object_id`` and ``get()``; it is Modal's ``Function.spawn`` in production and a mock in tests."""
    done, handles = [], {}
    for b in manifest["batches"]:
        if ledger.state(b["batch"]) == "completed" or all(state(j, out_root) == "done" for j in b["job_specs"]):
            continue
        ledger.admit(b["batch"], b["estimate"], b["jobs"])  # raises BudgetError: nothing is spawned
        try:
            h = spawn(b)
        except Exception:
            ledger.release(b["batch"])
            raise
        ledger.submitted(b["batch"], getattr(h, "object_id", None))
        handles[b["batch"]] = (b, h)
    if not wait:
        return {"submitted": list(handles)}
    for bid, (b, h) in handles.items():
        rate = Resources(**b["resources"]).usd_per_second(manifest["rates"])
        try:
            r = h.get()
        except Exception as exc:  # pylint: disable=broad-except  (worker crash / timeout / cancellation)
            status = "cancelled" if "cancel" in type(exc).__name__.lower() else "failed"
            ledger.settle(bid, status, None, rate)  # unknown runtime: charged at the full reservation
            done.append({"batch": bid, "status": status, "error": f"{type(exc).__name__}: {exc}"[:300]})
            continue
        for res in r["results"]:
            store_result(res, out_root)
        ok = all(x.get("status") == "ok" for x in r["results"])
        ledger.settle(bid, "completed" if ok else "failed", r["runtime_s"], rate)
        done.append({"batch": bid, "status": "completed" if ok else "failed", "runtime_s": r["runtime_s"]})
    return {"batches": done}


def store_result(res: dict, out_root: str):
    d = os.path.join(out_root, "jobs", res["id"])
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "result.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, default=str)
    if res.get("status") == "ok":
        with open(os.path.join(d, "DONE"), "w", encoding="utf-8") as f:
            f.write("remote")


def cancel_all(ledger: Ledger, cancel_call) -> list:
    out = []
    for bid, call_id in ledger.pending_calls().items():
        cancel_call(call_id)
        b = ledger.data["batches"][bid]
        ledger.settle(bid, "cancelled", None, b["estimate"]["usd"] / max(b["estimate"]["runtime_s"], 1))
        out.append(bid)
    return out


# ------------------------------------------------------------------ Modal app (only defined when modal is installed)
if modal is not None:
    app = modal.App(APP_NAME)
    _legacy = None
    try:
        from benchmarks.mlip.placement import legacy_export  # pylint: disable=import-outside-toplevel
        _legacy = legacy_export()
    except Exception:  # pylint: disable=broad-except  (legacy rows are then reported as unavailable)
        _legacy = None
    image = (modal.Image.debian_slim(python_version="3.13")
             .pip_install("mace-torch==0.3.17", "torch", "numpy", "scipy", "ase>=3.22", "networkx>=3.0", "pandas",
                          "matplotlib", "PyYAML", "rich")
             .env({"PYTHONPATH": "/root/src", "OMP_NUM_THREADS": "2", "GG_LEGACY_EXPORT": "/root/gg-legacy"})
             .add_local_dir(os.path.join(REPO, "gg"), "/root/src/gg", ignore=["**/__pycache__"])
             .add_local_dir(os.path.join(REPO, "benchmarks"), "/root/src/benchmarks",
                            ignore=["results/**", "**/__pycache__"]))
    if _legacy:
        image = image.add_local_dir(_legacy, "/root/gg-legacy")
    models = modal.Volume.from_name(VOL_MODELS, create_if_missing=True)
    results = modal.Volume.from_name(VOL_RESULTS, create_if_missing=True)
    _common = dict(image=image, cpu=2.0, memory=8192, timeout=LIMITS.max_runtime_s,
                   retries=modal.Retries(max_retries=LIMITS.max_retries, initial_delay=10.0),
                   min_containers=0, max_containers=LIMITS.max_concurrency, scaledown_window=60,
                   volumes={MODELS_DIR: models, RESULTS_DIR: results})

    @app.function(gpu="L4", **_common)
    def worker_gpu(batch: dict) -> dict:
        root = os.path.join(RESULTS_DIR, batch["campaign"])
        return run_batch(batch["job_specs"], root, MODELS_DIR, commit=lambda: (results.commit(), models.commit()))

    @app.function(**_common)
    def worker_cpu(batch: dict) -> dict:
        root = os.path.join(RESULTS_DIR, batch["campaign"])
        return run_batch(batch["job_specs"], root, MODELS_DIR, commit=results.commit)

    @app.local_entrypoint()
    def main(campaign: str = "pilot", stage: str = "calibration", system: str = "", model: str = "", gpu: str = "L4",
             device: str = "gpu", max_budget_usd: float = 0.0, dry_run: bool = False, execute: bool = False,
             confirm: str = "", list_jobs: bool = False, cancel: bool = False, aggregate: bool = False):
        cli(campaign, stage, system, model, gpu, device, max_budget_usd, dry_run, execute, confirm, list_jobs, cancel,
            aggregate, in_modal=True)


def _campaign(campaign, model):
    c = load_campaign(campaign)
    if model:
        alts = [c["calculator"]] + c.get("alt_calculators", [])
        match = [a for a in alts if a["model"] == model]
        c["calculator"] = match[0] if match else {"model": model}
    return c


def cli(campaign="pilot", stage="calibration", system="", model="", gpu="L4", device="gpu", max_budget_usd=0.0,
        dry_run=False, execute=False, confirm="", list_jobs=False, cancel=False, aggregate=False, in_modal=False):
    c = _campaign(campaign, model)
    out_root = os.path.join(REPO, "benchmarks", "results", f"mlip_{c['campaign']}")
    if list_jobs:
        for j in expand(c, device):
            print(f"{j['id']}  {state(j, out_root):8s} {j['kind']:12s} {j.get('system', j.get('case'))}")
        return 0
    ledger_path = os.path.join(out_root, "ledger.json")
    if aggregate:
        from benchmarks.cloud.aggregate import aggregate as agg  # pylint: disable=import-outside-toplevel
        from benchmarks.mlip.reporting import report  # pylint: disable=import-outside-toplevel
        jobs = expand(c, device)
        report(out_root, agg(out_root, jobs, c), c)
        print(f"aggregated {out_root} (no compute started)")
        return 0
    if cancel:
        if modal is None or not in_modal:
            print("cancel needs `modal run`")
            return 2
        ids = cancel_all(Ledger(ledger_path), lambda cid: modal.FunctionCall.from_id(cid).cancel())
        print(f"cancelled {len(ids)} batches")
        return 0
    measured = None
    mpath = os.path.join(out_root, "metrics.json")
    if stage == "main" and os.path.exists(mpath):
        with open(mpath, encoding="utf-8") as f:
            measured = json.load(f).get("throughput") or None
    lim = Limits(max_budget_usd=max_budget_usd)
    spent = Ledger(ledger_path).committed_usd() if os.path.exists(ledger_path) else 0.0
    remaining = max(max_budget_usd - spent, 0.0)  # the budget covers every stage of the campaign together
    if spent:
        print(f"ledger: ${spent:.4f} already committed; ${remaining:.4f} of ${max_budget_usd:.2f} remains for this stage")
    man = M.plan(c, device, gpu, remaining, stage, measured, limits=Limits(max_budget_usd=remaining),
                 systems=[s for s in system.split(",") if s] or None)
    if stage == "main" and not man["fits_budget"]:
        man = M.fit_budget(man)
    h = plan_hash(man)
    man["plan_hash"] = h
    M.write(man, os.path.join(out_root, f"manifest_{stage}.json"))
    print(f"campaign {c['campaign']} stage {stage}: {man['n_batches']} batches, {man['n_jobs']} jobs, "
          f"~{man['total_force_evals']} force evals; estimated ${man['total_estimated_usd']:.3f}, "
          f"reserved (with retries) ${man['total_reserve_usd']:.3f}; budget ${max_budget_usd:.2f}; "
          f"throughput {set(b['throughput_source'] for b in man['batches'])}")
    for b in man["batches"]:
        e = b["estimate"]
        print(f"  batch {b['batch']}  {len(b['jobs']):3d} jobs  gpu={b['resources']['gpu']}  {e['runtime_s']:7.0f}s  "
              f"${e['usd']:.4f} (reserve ${e['reserve_usd']:.4f})")
    print(f"plan hash: {h}")
    if not execute or dry_run:
        print("dry run: nothing submitted")
        return 0
    if max_budget_usd <= 0:
        print("refused: --max-budget-usd is 0 (default). Paid execution needs an explicit budget.")
        return 2
    if not man["fits_budget"]:
        print("refused: plan exceeds the budget")
        return 2
    if confirm != h:
        print(f"refused: pass --confirm {h} to authorize exactly this plan")
        return 2
    if modal is None or not in_modal:
        print("refused: paid execution runs only through `modal run`")
        return 2
    ledger = Ledger(ledger_path, lim)

    def spawn(batch):
        payload = {"campaign": c["campaign"], "job_specs": batch["job_specs"]}
        if batch["resources"]["gpu"]:
            fn = worker_gpu if batch["resources"]["gpu"] == "L4" else worker_gpu.with_options(gpu=batch["resources"]["gpu"])
            return fn.spawn(payload)
        return worker_cpu.spawn(payload)
    try:
        res = submit(man, ledger, spawn, out_root)
    except BudgetError as exc:
        print(f"refused by ledger: {exc}")
        return 2
    print(json.dumps(res, indent=1))
    print(json.dumps(ledger.summary(), indent=1))
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--campaign", default="pilot")
    ap.add_argument("--stage", choices=["calibration", "main", "all"], default="calibration")
    ap.add_argument("--system", default="")
    ap.add_argument("--model", default="")
    ap.add_argument("--gpu", default="L4")
    ap.add_argument("--device", choices=["gpu", "cpu"], default="gpu")
    ap.add_argument("--max-budget-usd", type=float, default=0.0)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--execute", action="store_true")
    ap.add_argument("--confirm", default="")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--cancel", action="store_true")
    ap.add_argument("--aggregate", action="store_true")
    a = ap.parse_args()
    sys.exit(cli(a.campaign, a.stage, a.system, a.model, a.gpu, a.device, a.max_budget_usd, a.dry_run, a.execute,
                 a.confirm, a.list, a.cancel, a.aggregate))
