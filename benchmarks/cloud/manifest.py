"""Planning: campaign -> batches -> cost estimate -> ``manifest.json``. Pure, offline, no provider calls.

A *batch* is the unit of remote work: jobs that share one calculator spec and device, executed sequentially in one
container (the model is loaded once). Batches are packed up to ``target_batch_s`` estimated seconds so that no remote
call is a single force evaluation or a single small relaxation.

Throughput: before calibration the estimate uses the campaign's pessimistic ``cost.seconds_per_force_eval``; once
calibration results exist (``metrics.json`` -> ``throughput``) the *measured* value (median, x1.5 safety factor) is
used, and ``fit_budget`` drops trailing jobs (whole seeds last-first) until the plan fits the authorized budget.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import time
from dataclasses import asdict

from benchmarks.cloud.budget import DEFAULT_RATES, Limits, Resources, estimate_batch
from benchmarks.mlip.run import estimated_force_evals, expand

SAMPLING_CPU_S = 120.0  # per sampling job (geometry only), from the smoke run scaled conservatively
SAFETY = 1.5


def seconds_per_eval(campaign: dict, device: str, measured: dict | None = None) -> tuple:
    key = "gpu" if device in ("gpu", "cuda") else "cpu"
    if measured:
        vals = [v["seconds_per_force_eval"] for k, v in measured.items() if k.endswith("/" + ("cuda" if key == "gpu" else "cpu"))]
        if vals:
            return max(vals) * SAFETY, "measured"
    return campaign["cost"]["seconds_per_force_eval"][key], "assumed"


def batch_id(jobs) -> str:
    return hashlib.sha256(",".join(sorted(j["id"] for j in jobs)).encode()).hexdigest()[:16]


def make_batches(jobs, spe, target_batch_s: float):
    groups = {}
    for j in jobs:
        groups.setdefault(json.dumps(j.get("calculator"), sort_keys=True), []).append(j)
    batches = []
    for _, js in groups.items():
        cur, t = [], 0.0
        for j in js:
            dt = estimated_force_evals(j) * spe + (SAMPLING_CPU_S if j["kind"] == "sampling" else 0.0)
            if cur and t + dt > target_batch_s:
                batches.append(cur)
                cur, t = [], 0.0
            cur.append(j)
            t += dt
        if cur:
            batches.append(cur)
    return batches


def plan(campaign: dict, device: str = "gpu", gpu: str = "L4", max_budget_usd: float = 0.0, stage: str = "all",
         measured: dict | None = None, rates=DEFAULT_RATES, limits: Limits | None = None,
         target_batch_s: float = 1200.0, systems=None) -> dict:
    lim = limits or Limits(max_budget_usd=max_budget_usd)
    kinds = {"calibration": ("calibration",), "main": ("throughput", "placement", "sampling", "search", "descriptor"),
             "all": ("calibration", "throughput", "placement", "sampling", "search", "descriptor")}[stage]
    jobs = expand(campaign, device, kinds)
    if systems:
        jobs = [j for j in jobs if j.get("system") in systems or j["kind"] == "sampling"]
    out_batches = []
    for b in make_batches(jobs, seconds_per_eval(campaign, device, measured)[0], target_batch_s):
        dev = (b[0].get("calculator") or {}).get("device", "cpu")
        res = Resources(gpu=gpu if dev == "cuda" else None)
        spe, src = seconds_per_eval(campaign, dev, measured)
        fe = sum(estimated_force_evals(j) for j in b)
        cpu_s = SAMPLING_CPU_S * sum(j["kind"] == "sampling" for j in b)
        est = estimate_batch(fe, spe, res, lim, rates, cpu_s)
        out_batches.append({"batch": batch_id(b), "resources": asdict(res), "throughput_source": src,
                            "seconds_per_force_eval": spe, "jobs": [j["id"] for j in b],
                            "job_specs": b, "estimate": est})
    total = sum(x["estimate"]["reserve_usd"] for x in out_batches)
    return {"campaign": campaign["campaign"], "stage": stage, "device": device, "gpu": gpu, "created": time.time(),
            "git_commit": _git(), "limits": asdict(lim), "rates": rates, "n_jobs": len(jobs),
            "n_batches": len(out_batches), "batches": out_batches,
            "total_force_evals": sum(x["estimate"]["force_evals"] for x in out_batches),
            "total_estimated_usd": sum(x["estimate"]["usd"] for x in out_batches), "total_reserve_usd": total,
            "fits_budget": total <= lim.max_budget_usd, "paid": total > 0}


def fit_budget(manifest: dict) -> dict:
    """Drop batches from the end (later seeds are expanded last) until the reservation fits the budget."""
    m = dict(manifest)
    keep, tot = [], 0.0
    for b in m["batches"]:
        if tot + b["estimate"]["reserve_usd"] <= m["limits"]["max_budget_usd"]:
            keep.append(b)
            tot += b["estimate"]["reserve_usd"]
    m["dropped_batches"] = len(m["batches"]) - len(keep)
    m["batches"], m["total_reserve_usd"], m["fits_budget"] = keep, tot, True
    m["n_batches"] = len(keep)
    return m


def write(manifest: dict, path: str):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=1)


def _git():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True,
                              cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None
