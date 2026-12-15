"""Pure body of one Modal worker invocation (no Modal import: tested offline)."""
from __future__ import annotations

import json
import os
import time
import uuid

WORKER_TIMEOUT_S = 1800          # hard per-invocation limit; manifests with a larger max_runtime_s are refused
WORKER_RETRIES = 1               # provider-side retries; reserved for in every estimate
MAX_CONTAINERS = 2               # per function: at most 2 concurrent GPU containers per type
GPU_FUNCTIONS = {"L4": "worker_l4", "T4": "worker_t4", "A10G": "worker_a10g"}
APP_NAME = "gg-mlip-bench"
VOL_MODELS, VOL_RESULTS = "gg-mlip-bench-models", "gg-mlip-bench-results"
MODELS_DIR, RESULTS_DIR = "/models", "/results"


def run_invocation(payload: dict, results_root: str, models_dir: str, commit_fn, expected_commit: str,
                   clock=time.time) -> dict:
    """Body of one worker invocation (pure apart from the filesystem; tested without Modal)."""
    if payload.get("commit") != expected_commit:
        raise RuntimeError(f"batch planned for commit {payload.get('commit')} but image is {expected_commit}: refused")
    from benchmarks.mlip.run import execute  # pylint: disable=import-outside-toplevel
    camp = os.path.join(results_root, payload["campaign"])
    mdir = os.path.join(camp, "attempts", payload["attempt"])
    os.makedirs(mdir, exist_ok=True)
    inv = f"{int(clock())}-{uuid.uuid4().hex[:8]}"
    marker = os.path.join(mdir, f"{inv}.json")
    t0 = clock()
    rec = {"invocation": inv, "attempt": payload["attempt"], "batch": payload["batch"], "start": t0, "end": None,
           "runtime_s": None, "status": "running", "commit": expected_commit, "gpu": payload.get("gpu")}

    def write_marker():
        with open(marker + ".tmp", "w", encoding="utf-8") as f:
            json.dump(rec, f)
        os.replace(marker + ".tmp", marker)
        commit_fn()
    write_marker()
    out, deadline = [], t0 + float(payload.get("soft_deadline_s", WORKER_TIMEOUT_S - 120))
    for j in payload["job_specs"]:
        if clock() > deadline:  # stop starting new jobs; unfinished ones stay pending (no partial results)
            out.append({"id": j["id"], "status": "skipped_deadline"})
            continue
        if j.get("calculator"):
            j = {**j, "calculator": {**j["calculator"], "cache_dir": models_dir}}
        r = execute(j, camp)
        out.append({"id": r["id"], "status": r["status"], "force_evals": r.get("force_evals")})
        commit_fn()
    rec.update(end=clock(), runtime_s=clock() - t0,
               status="completed" if all(x["status"] == "ok" for x in out) else "partial")
    write_marker()
    return {"invocation": inv, "runtime_s": rec["runtime_s"], "results": out}
