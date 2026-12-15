"""Modal application of the gg MLIP benchmarks (deployed into the dedicated ``gg-research`` Modal environment).

Deployed only by the benchmark lifecycle in the protected workflow, at the commit being run::

    GG_COMMIT=<sha> modal deploy --env gg-research benchmarks/cloud/modal_app.py

Deploying creates *no* running containers (``min_containers=0``, no schedule): an idle deployment costs nothing.
Work is started only by the benchmark lifecycle (:mod:`benchmarks.cloud.lifecycle`) after durable ledger admission.

Resources (this app's own; nothing else in the workspace is read or modified):

* app ``gg-mlip-bench``; functions ``worker_l4``, ``worker_t4``, ``worker_a10g`` (one per allowed GPU type)
* volumes ``gg-mlip-bench-models`` (checkpoint cache) and ``gg-mlip-bench-results`` (results, worker markers,
  ledger snapshots)
* no Modal secrets are attached: workers hold no credentials

Every invocation, including each provider-side retry, writes an invocation marker (see
:func:`benchmarks.cloud.worker.run_invocation`). The worker refuses a batch planned for another commit.
"""
from __future__ import annotations

import os
import sys

import modal

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from benchmarks.cloud.worker import (APP_NAME, MAX_CONTAINERS, MODELS_DIR, RESULTS_DIR, VOL_MODELS,  # noqa: E402
                                     VOL_RESULTS, WORKER_RETRIES, WORKER_TIMEOUT_S, run_invocation)

COMMIT = os.environ.get("GG_COMMIT", "")
if modal.is_local() and not COMMIT:
    raise RuntimeError("set GG_COMMIT to the commit being deployed")

image = (modal.Image.debian_slim(python_version="3.13")
         .pip_install_from_requirements(os.path.join(REPO, "benchmarks", "requirements", "modal-worker.txt"))
         # NOTE: never set PYTHONPATH here. Overriding it replaced the Modal runtime's own import path and every
         # container failed in "runtime initialization" before any user code ran (no logs), Dec 2026.
         # NOTE: never point an image-level variable into a Volume mount point. XDG_CACHE_HOME=/models made tools
         # write caches there, and every container then failed with "cannot mount volume on non-empty path:
         # /models" (Dec 2026, the real cause of the start-up loop). The cache location is set at run time below.
         .env({"OMP_NUM_THREADS": "2", "GG_COMMIT": COMMIT, "GG_LEGACY_EXPORT": "/root/gg-legacy"})
         # Modal's supported way to ship local packages (placed on the runtime's path); data files included
         .add_local_python_source("gg", "benchmarks", ignore=["**/__pycache__/**", "results/**"]))
if modal.is_local():
    from benchmarks.mlip.placement import legacy_export  # pylint: disable=wrong-import-position
    image = image.add_local_dir(legacy_export(), "/root/gg-legacy")  # fails loudly without git history

app = modal.App(APP_NAME, image=image)
# Never create_if_missing: resources are provisioned only by resources.initialize() (run by the lifecycle);
# deploying against an uninitialized or damaged environment must fail instead of silently creating empty storage.
models = modal.Volume.from_name(VOL_MODELS)
results = modal.Volume.from_name(VOL_RESULTS)
COMMON = dict(cpu=2.0, memory=8192, timeout=WORKER_TIMEOUT_S, min_containers=0, max_containers=MAX_CONTAINERS,
              retries=modal.Retries(max_retries=WORKER_RETRIES, initial_delay=10.0), scaledown_window=60,
              volumes={MODELS_DIR: models, RESULTS_DIR: results})


def _runtime_env():
    os.environ["XDG_CACHE_HOME"] = MODELS_DIR  # only after the Volume is mounted


def _commit():
    results.commit()
    models.commit()


def _work(payload):
    _runtime_env()
    return run_invocation(payload, RESULTS_DIR, MODELS_DIR, _commit, os.environ.get("GG_COMMIT", ""))


CHECK = dict(cpu=2.0, memory=8192, timeout=600, retries=0, min_containers=0, max_containers=1, scaledown_window=10,
             volumes={MODELS_DIR: models})


def _check(spec: dict) -> dict:
    """Smoke test of the image before any batch: imports, CUDA, checkpoint (SHA-256 pinned), one energy."""
    from benchmarks.cloud.worker import smoke_check  # pylint: disable=import-outside-toplevel
    _runtime_env()
    out = smoke_check(spec, MODELS_DIR, os.environ.get("GG_COMMIT", ""))
    models.commit()
    return out


@app.function(gpu="L4", **CHECK)
def check_l4(spec: dict) -> dict:
    return _check(spec)


@app.function(gpu="T4", **CHECK)
def check_t4(spec: dict) -> dict:
    return _check(spec)


@app.function(gpu="A10G", **CHECK)
def check_a10g(spec: dict) -> dict:
    return _check(spec)


@app.function(gpu="L4", **COMMON)
def worker_l4(payload: dict) -> dict:
    return _work(payload)


@app.function(gpu="T4", **COMMON)
def worker_t4(payload: dict) -> dict:
    return _work(payload)


@app.function(gpu="A10G", **COMMON)
def worker_a10g(payload: dict) -> dict:
    return _work(payload)
