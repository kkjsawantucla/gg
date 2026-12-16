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
CHECK_FUNCTIONS = {"L4": "check_l4", "T4": "check_t4", "A10G": "check_a10g"}
CHECK_TIMEOUT_S = 600            # smoke-check function timeout (no retries)
APP_NAME = "gg-mlip-bench"
VOL_MODELS, VOL_RESULTS = "gg-mlip-bench-models", "gg-mlip-bench-results"
# Volume mount points. They must not exist in the image: Modal refuses to mount a Volume on a non-empty path
# ("cannot mount volume on non-empty path"), so no image-level setting may point into them (see modal_app.py).
MODELS_DIR, RESULTS_DIR = "/vol/models", "/vol/results"


def plain(obj):
    """Return values as plain JSON types. Results are unpickled by the orchestrator, which has no torch/numpy-heavy
    stack: a ``torch.TorchVersion`` (a ``str`` subclass) in the smoke result made the call undecodable there
    (Dec 2026, run 49641572809)."""
    def conv(o):  # numpy scalars keep their numeric type; anything else becomes its string form
        item = getattr(o, "item", None)
        return item() if callable(item) and getattr(o, "shape", None) == () else str(o)
    return json.loads(json.dumps(obj, default=conv))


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
    return plain({"invocation": inv, "runtime_s": rec["runtime_s"], "results": out})


def smoke_check(spec: dict, models_dir: str, commit: str) -> dict:
    """Imports gg + MACE, reports torch/CUDA, loads the checkpoint (pinned SHA-256) and computes one energy on the
    formate/Cu(111) start structure. Raises on any failure."""
    import platform  # pylint: disable=import-outside-toplevel
    t0 = time.time()
    import gg  # noqa: F401  pylint: disable=import-outside-toplevel,unused-import
    _ = gg.__name__
    import torch  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip import calculators as C  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.systems import SYSTEMS  # pylint: disable=import-outside-toplevel
    calc, prov = C.build({**spec, "cache_dir": models_dir})
    atoms = SYSTEMS["o-cu111"].build(0)
    atoms.calc = calc
    t1 = time.time()
    e = float(atoms.get_potential_energy())
    return plain({"ok": True, "commit": commit, "python": platform.python_version(), "torch": str(torch.__version__),
            "cuda": torch.cuda.is_available(), "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
            "checkpoint_sha256": prov.get("checkpoint_sha256"), "energy": e, "first_energy_s": time.time() - t1,
            "total_s": time.time() - t0})
