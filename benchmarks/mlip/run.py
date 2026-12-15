"""Campaign runner: expands a campaign into immutable jobs and executes them (locally, or inside a Modal worker).

    python -m benchmarks.mlip.run --campaign smoke --device cpu               # run (resumes: completed jobs skipped)
    python -m benchmarks.mlip.run --campaign smoke --list                     # list jobs and their state, no compute
    python -m benchmarks.mlip.run --campaign smoke --aggregate                # merge completed results + report only
    python -m benchmarks.mlip.run --list-heads mace-mh-1                      # print checkpoint heads (needs mace-torch)

A job is a canonical JSON mapping; its id is the first 16 hex digits of its SHA-256, so identical work always has the
same id (duplicate prevention, resume). Each job writes into ``<out>/jobs/<id>/``: ``job.json``, ``result.json``,
relaxed structures (EXTXYZ), its own network database, and a ``DONE`` marker written last (atomic rename).
Local execution refuses MACE models on ``--device cuda`` unless CUDA is present; it never touches the cloud.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
import traceback

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
KINDS = ("calibration", "throughput", "placement", "sampling", "search", "descriptor")


def load_campaign(name_or_path: str) -> dict:
    path = name_or_path if name_or_path.endswith(".yaml") else os.path.join(HERE, "configs", f"{name_or_path}.yaml")
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f)


def job_id(job: dict) -> str:
    return hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest()[:16]


def expand(c: dict, device: str = "cpu", kinds=KINDS) -> list:
    """Immutable job specifications of a campaign (deterministic order)."""
    base = {"campaign": c["campaign"], "calculator": {**c["calculator"], "device": "cuda" if device == "gpu" else device},
            "relax": c["relax"]}
    jobs = []
    if "calibration" in kinds and "calibration" in c:
        for dev in c["calibration"]["devices"]:
            for s in c["calibration"]["systems"]:
                jobs.append({**base, "calculator": {**base["calculator"], "device": "cuda" if dev == "gpu" else "cpu"},
                             "kind": "calibration", "system": s, "n": c["calibration"]["n_structures"], "seed": 0})
    if "throughput" in kinds and "throughput" in c:
        for s in c["throughput"]["systems"]:
            jobs.append({**base, "kind": "throughput", "system": s, "n": c["throughput"]["n_structures"], "seed": 0})
    for seed in c["seeds"]:
        if "placement" in kinds and "placement" in c:
            for s in c["placement"]["systems"]:
                jobs.append({**base, "kind": "placement", "system": s, "methods": c["placement"]["methods"],
                             "n": c["placement"]["n_candidates"], "seed": seed})
        if "search" in kinds and "search" in c:
            for s in c["search"]["systems"]:
                for m in c["search"]["methods"]:
                    jobs.append({**base, "kind": "search", "system": s, "method": m, "budget": c["search"]["budget"],
                                 "seed": seed})
        if "descriptor" in kinds and "descriptor" in c:
            for s in c["descriptor"]["systems"]:
                for a in c["descriptor"]["arms"]:
                    jobs.append({**base, "kind": "descriptor", "system": s, "arm": a, "budget": c["descriptor"]["budget"],
                                 "seed": seed})
    if "sampling" in kinds and "sampling" in c:  # geometry only: no calculator, CPU
        for case in c["sampling"]["cases"]:
            jobs.append({"campaign": c["campaign"], "kind": "sampling", "case": case, "n": c["sampling"]["n_samples"],
                         "seed": 0, "calculator": None})
    for j in jobs:
        j["id"] = job_id(j)
    return jobs


def estimated_force_evals(job: dict) -> int:
    """Conservative upper bound used for cost reservation (every relaxation at its step limit, 20 % overshoot)."""
    steps = job.get("relax", {}).get("steps", 0) + 1
    k = job["kind"]
    if k in ("search", "descriptor"):
        return int(job["budget"] * 1.2) + steps
    if k == "placement":
        return job["n"] * len(job["methods"]) * steps
    if k in ("calibration", "throughput"):
        return job["n"] * steps
    return 0


# ------------------------------------------------------------------ execution
def _mu(system, calc_spec, cache={}):  # pylint: disable=dangerous-default-value
    """Chemical potentials mu_i = E_ref,i (same calculator) + dmu_i, cached per (calculator, elements)."""
    from benchmarks.mlip.calculators import build, spec_key  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.systems import chemical_potentials, reference_energies  # pylint: disable=import-outside-toplevel
    if not system.gas_refs:
        return None, None
    key = (spec_key(calc_spec), tuple(sorted(system.gas_refs)))
    if key not in cache:
        refs = reference_energies(lambda: build(calc_spec)[0], sorted(system.gas_refs))
        cache[key] = refs
    refs = cache[key]
    return chemical_potentials(refs, system.dmu), refs


def execute(job: dict, out_root: str) -> dict:
    """Run one job (idempotent: returns the stored result if ``DONE`` exists)."""
    import numpy as np  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.systems import SYSTEMS  # pylint: disable=import-outside-toplevel
    d = os.path.join(out_root, "jobs", job["id"])
    done = os.path.join(d, "DONE")
    if os.path.exists(done):
        with open(os.path.join(d, "result.json"), encoding="utf-8") as f:
            return json.load(f)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "job.json"), "w", encoding="utf-8") as f:
        json.dump(job, f, indent=1, sort_keys=True)
    t0 = time.perf_counter()
    res = {"id": job["id"], "job": job, "host": platform.node(), "started": time.time(),
           "environment": {"gg_commit": os.environ.get("GG_COMMIT"), "python": platform.python_version(),
                           "machine": platform.machine(), "cpu_count": os.cpu_count(), "platform": platform.platform()}}
    try:
        if job["kind"] == "sampling":
            from benchmarks.mlip import sampling  # pylint: disable=import-outside-toplevel
            res["sampling"] = sampling.run(SYSTEMS, job["n"], job["seed"], [job["case"]])[job["case"]]
        else:
            from benchmarks.mlip.calculators import build  # pylint: disable=import-outside-toplevel
            calc, prov = build(job["calculator"])
            res["provenance"] = prov
            system = SYSTEMS[job["system"]]
            mu, refs = _mu(system, job["calculator"])
            res["mu"], res["reference_energies"] = mu, refs
            calc.reset()
            calc.category = "relaxation"  # placement / calibration: single point + relaxation per candidate
            if job["kind"] in ("calibration", "throughput"):
                from benchmarks.mlip import placement  # pylint: disable=import-outside-toplevel
                slab = system.build(job["seed"])
                cands, _ = placement.candidates(system, slab, "rigid", job["n"], np.random.default_rng(job["seed"]))
                rows = placement.evaluate(system, "rigid", cands, calc, job["relax"], mu)
                res["rows"] = rows
                res["throughput"] = {"force_evals": calc.n_calls, "calc_seconds": calc.seconds,
                                     "seconds_per_force_eval": calc.seconds / max(calc.n_calls, 1),
                                     "n_atoms": len(slab) + (len(cands[0]["frag_idx"]) if cands else 0)}
            elif job["kind"] == "placement":
                from benchmarks.mlip import placement  # pylint: disable=import-outside-toplevel
                r = placement.run(system, job["methods"], job["n"], calc, job["relax"], job["seed"], mu, out_dir=d)
                res.update(r)
            elif job["kind"] == "search":
                from benchmarks.mlip import global_search  # pylint: disable=import-outside-toplevel
                res["search"] = global_search.run(system, job["method"], calc, mu, job["relax"], job["seed"],
                                                  job["budget"], os.path.join(d, "work"))
            elif job["kind"] == "descriptor":
                from benchmarks.mlip import descriptor_search  # pylint: disable=import-outside-toplevel
                res["descriptor"] = descriptor_search.run(system, job["arm"], calc, mu, job["relax"], job["seed"],
                                                          job["budget"], os.path.join(d, "work"))
                res["descriptor"]["overhead_s"] = descriptor_search.descriptor_overhead(system.build(0), job["calculator"])
            res["force_evals"], res["calc_seconds"] = calc.n_calls, calc.seconds
            res["model_calls_by_category"] = dict(calc.by_category)
        res["status"] = "ok"
    except Exception as exc:  # pylint: disable=broad-except  (one failed job must not stop a batch)
        res["status"], res["error"] = "failed", f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    res["wall_s"] = time.perf_counter() - t0
    tmp = os.path.join(d, "result.json.tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(res, f, default=_json_default)
    os.replace(tmp, os.path.join(d, "result.json"))
    if res["status"] == "ok":
        with open(done + ".tmp", "w", encoding="utf-8") as f:
            f.write(str(time.time()))
        os.replace(done + ".tmp", done)
    return res


def _json_default(o):
    import numpy as np  # pylint: disable=import-outside-toplevel
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def state(job, out_root) -> str:
    d = os.path.join(out_root, "jobs", job["id"])
    if os.path.exists(os.path.join(d, "DONE")):
        return "done"
    if os.path.exists(os.path.join(d, "result.json")):
        return "failed"
    return "pending"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--campaign", default="smoke")
    ap.add_argument("--device", choices=["cpu", "cuda", "gpu"], default="cpu")
    ap.add_argument("--out", default=None, help="output root (default benchmarks/results/mlip_<campaign>)")
    ap.add_argument("--kinds", default=",".join(KINDS))
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--aggregate", action="store_true", help="merge completed results and write the report only")
    ap.add_argument("--retry-failed", action="store_true")
    ap.add_argument("--list-heads", default=None, metavar="MODEL")
    a = ap.parse_args(argv)
    if a.list_heads:
        from benchmarks.mlip.calculators import build  # pylint: disable=import-outside-toplevel
        spec = {"model": a.list_heads, "head": "__probe__"} if a.list_heads == "mace-mh-1" else {"model": a.list_heads}
        try:
            print(json.dumps(build(spec)[1], indent=1, default=str))
        except ValueError as exc:
            print(exc)
        return 0
    c = load_campaign(a.campaign)
    out = a.out or os.path.join(os.path.dirname(HERE), "results", f"mlip_{c['campaign']}")
    jobs = expand(c, a.device, a.kinds.split(","))
    if a.list:
        for j in jobs:
            what = j.get("method") or j.get("arm") or j.get("case") or ",".join(j.get("methods", []))
            print(f"{j['id']}  {state(j, out):8s} {j['kind']:12s} {j.get('system', '-'):15s} {what:40s} seed={j['seed']}")
        return 0
    if c["campaign"] != "smoke" and not a.aggregate:
        from benchmarks.mlip.calculators import is_mlip  # pylint: disable=import-outside-toplevel
        if is_mlip(c["calculator"]):
            print(f"note: local {c['campaign']} run with {c['calculator']['model']} (no cloud resources are used)")
    if not a.aggregate:
        os.makedirs(out, exist_ok=True)
        for i, j in enumerate(jobs):
            st = state(j, out)
            if st == "done" or (st == "failed" and not a.retry_failed):
                continue
            r = execute(j, out)
            print(f"[{i + 1}/{len(jobs)}] {j['kind']} {j.get('system', j.get('case'))} "
                  f"{j.get('method') or j.get('arm') or ''} seed={j['seed']} -> {r['status']} ({r['wall_s']:.1f}s)",
                  flush=True)
    from benchmarks.cloud.aggregate import aggregate  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.reporting import report  # pylint: disable=import-outside-toplevel
    summary = aggregate(out, jobs, c)
    report(out, summary, c)
    print(f"results: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
