"""Merge per-job results into campaign outputs without starting any compute.

Outputs in the campaign directory: ``results.csv`` (one row per relaxed candidate / trajectory), ``metrics.json``
(aggregated metrics with uncertainty), ``failed_jobs.json``, ``provenance.json`` and ``curves.json``.
Each job wrote its own directory, so merging never needs concurrent database writes.
"""
from __future__ import annotations

import glob
import json
import os
from collections import defaultdict

import numpy as np
import pandas as pd

from benchmarks.mlip.metrics import MinimaSet, bootstrap_median_ci, success_rate


def _load(out_root, jobs):
    res = []
    for j in jobs:
        p = os.path.join(out_root, "jobs", j["id"], "result.json")
        if os.path.exists(p):
            with open(p, encoding="utf-8") as f:
                res.append(json.load(f))
    return res


def _unique_across(out_root, job_ids, method):
    from ase.io import read  # pylint: disable=import-outside-toplevel
    ms = MinimaSet()
    for jid in job_ids:
        p = os.path.join(out_root, "jobs", jid, f"relaxed_{method}.extxyz")
        if os.path.exists(p):
            for a in read(p, ":"):
                ms.add(a, a.info["relaxed_energy"])
    return len(ms)


def placement_metrics(out_root, results):
    rows, groups, gen, jobs_of = [], defaultdict(list), defaultdict(list), defaultdict(set)
    for r in results:
        if r.get("status") != "ok" or r["job"]["kind"] != "placement":
            continue
        sysname = r["job"]["system"]
        for row in r["rows"]:
            row = {**row, "system": sysname, "seed": r["job"]["seed"], "job": r["id"]}
            rows.append(row)
            groups[(sysname, row["method"])].append(row)
            jobs_of[(sysname, row["method"])].add(r["id"])
        for m, st in r["generation"].items():
            gen[(sysname, m)].append(st)
    out = {}
    for (s, m), rs in sorted(groups.items()):
        conv = [x for x in rs if x["status"] == "converged"]
        n_unique = _unique_across(out_root, sorted(jobs_of[(s, m)]), m)
        evals = sum(x["n_force_evals"] for x in rs)
        g = gen[(s, m)]

        def med(key, g=g):
            v = [x.get(key) for x in g if x.get(key) is not None]
            return float(np.median(v)) if v else None
        out[f"{s}/{m}"] = {
            "n_candidates": len(rs), "converged": success_rate(len(conv), len(rs)),
            "status_counts": pd.Series([x["status"] for x in rs]).value_counts().to_dict(),
            "invalid_generated": int(sum(x.get("invalid", False) for x in rs)),
            "force_evals_median": float(np.median([x["n_force_evals"] for x in rs])),
            "e_initial_median": float(np.median([x["e_initial"] for x in rs if x.get("e_initial") is not None])) if rs else None,
            "fmax_initial_median": float(np.median([x["fmax_initial"] for x in rs if x.get("fmax_initial") is not None])) if rs else None,
            "omega_final": bootstrap_median_ci([x.get("omega") for x in conv]),
            "omega_best": min((x["omega"] for x in conv if x.get("omega") is not None), default=None),
            "dissociated": success_rate(sum(bool(x.get("dissociated")) for x in conv), len(conv)),
            "desorbed": success_rate(sum(bool(x.get("desorbed")) for x in conv), len(conv)),
            "mode_changed": success_rate(sum(bool(x.get("mode_changed")) for x in conv), len(conv)),
            "connectivity_preserved": success_rate(sum(bool(x.get("connectivity_preserved")) for x in conv), len(conv)),
            "unique_minima": n_unique, "force_evals_total": int(evals),
            "force_evals_per_unique_minimum": evals / n_unique if n_unique else None,
            "generation": {"cold_first_s": med("cold_first_s"), "cached_first_s": med("cached_first_s"),
                           "throughput_per_s": med("throughput_per_s"), "geometric_rejections": med("geometric_rejections"),
                           "unavailable": next((x["unavailable"] for x in g if x.get("unavailable")), None)},
        }
    return rows, out


def search_metrics(results, kind="search", label="method"):
    rows, groups = [], defaultdict(list)
    unavailable = {}
    for r in results:
        if r.get("status") != "ok" or r["job"]["kind"] != kind:
            continue
        s = r[kind]
        name = s.get(label) or r["job"].get(label)
        if s.get("status") in ("unavailable", "not_configured"):
            unavailable[f"{r['job']['system']}/{name}"] = s.get("reason")
            continue
        row = {k: v for k, v in s.items() if k not in ("history", "policy", "move_stats")}
        row.update({"system": r["job"]["system"], label: name, "job": r["id"], "kind": kind})
        rows.append(row)
        groups[(r["job"]["system"], name)].append(s)
    out, curves = {}, {}
    for (sysname, name), runs in sorted(groups.items()):
        budget = runs[0]["budget"]
        grid = [int(x) for x in np.linspace(0, budget, 31)]
        cur = []
        for s in runs:
            h = sorted(s["history"])
            vals = []
            for g in grid:
                past = [x for x in h if x[0] <= g]
                vals.append(past[-1][1] if past and past[-1][1] is not None else None)
            cur.append(vals)
        arr = np.array([[np.nan if v is None else v for v in c] for c in cur], float)
        ucur = np.array([[next((x[3] for x in reversed(sorted(s["history"])) if x[0] <= g), 0) for g in grid]
                         for s in runs], float)
        with np.errstate(all="ignore"):
            # a budget point is defined only when EVERY seed has a minimum (no median over a subset of seeds)
            curves[f"{sysname}/{name}"] = {"grid": grid, "median": np.median(arr, 0).tolist(),
                                           "q25": np.percentile(arr, 25, 0).tolist(), "q75": np.percentile(arr, 75, 0).tolist(),
                                           "unique_median": np.median(ucur, 0).tolist(),
                                           "wall_median": [float(np.median([next((x[4] for x in reversed(sorted(s["history"]))
                                                                                  if x[0] <= g), 0.0) for s in runs])) for g in grid]}
        out[f"{sysname}/{name}"] = {
            "n_seeds": len(runs), "budget": budget,
            "best_omega": bootstrap_median_ci([s["best_omega"] for s in runs]),
            "best_omega_valid": bootstrap_median_ci([s["best_omega_valid"] for s in runs]),
            "unique_minima": bootstrap_median_ci([s["unique_minima"] for s in runs]),
            "force_evals": bootstrap_median_ci([s["force_evals"] for s in runs]),
            "force_evals_per_unique_minimum": bootstrap_median_ci([s["force_evals"] / max(s["unique_minima"], 1) for s in runs]),
            "stopped": sorted({str(s.get("stopped")) for s in runs}),
        }
    return rows, out, curves, unavailable


def aggregate(out_root: str, jobs: list, campaign: dict) -> dict:
    results = _load(out_root, jobs)
    failed = [{"id": r["id"], "kind": r["job"]["kind"], "system": r["job"].get("system"), "error": r.get("error"),
               "traceback": r.get("traceback")} for r in results if r.get("status") != "ok"]
    prow, pmet = placement_metrics(out_root, results)
    srow, smet, scurves, sun = search_metrics(results, "search", "method")
    drow, dmet, dcurves, dun = search_metrics(results, "descriptor", "arm")
    sampling = {r["job"]["case"]: r["sampling"] for r in results if r.get("status") == "ok" and r["job"]["kind"] == "sampling"}
    thr = defaultdict(list)
    for r in results:
        if r.get("status") == "ok" and r["job"]["kind"] in ("calibration", "throughput"):
            t = r["throughput"]
            thr[f"{r['job']['system']}/{r['job']['calculator']['device']}"].append(t)
    throughput = {k: {"seconds_per_force_eval": float(np.median([x["seconds_per_force_eval"] for x in v])),
                      "force_evals": int(sum(x["force_evals"] for x in v)), "n_atoms": v[0]["n_atoms"]} for k, v in thr.items()}
    overhead = defaultdict(list)
    for r in results:
        if r.get("status") == "ok" and r["job"]["kind"] == "descriptor":
            for k, v in r["descriptor"].get("overhead_s", {}).items():
                overhead[k].append(v)
    prov = {}
    for r in results:
        if r.get("provenance"):
            prov[json.dumps(r["provenance"].get("spec"), sort_keys=True)] = r["provenance"]
    ledger_path = os.path.join(out_root, "ledger.json")
    cost = {"estimated_usd_local": 0.0, "note": "local execution: no cloud expenditure"}
    if os.path.exists(ledger_path):
        from benchmarks.cloud.budget import Ledger  # pylint: disable=import-outside-toplevel
        cost = Ledger(ledger_path).summary()
    summary = {"campaign": campaign["campaign"], "n_jobs": len(jobs), "n_completed": sum(r.get("status") == "ok" for r in results),
               "n_failed": len(failed), "placement": pmet, "search": smet, "search_unavailable": sun,
               "descriptor": dmet, "descriptor_unavailable": dun, "sampling": sampling, "throughput": throughput,
               "descriptor_overhead_s": {k: float(np.median(v)) for k, v in overhead.items()}, "cost": cost,
               "mu": {r["job"]["system"]: {"mu": r.get("mu"), "reference_energies": r.get("reference_energies")}
                      for r in results if r.get("mu")}}
    pd.DataFrame([{"kind": "placement", **{k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in r.items()}}
                  for r in prow] + srow + drow).to_csv(os.path.join(out_root, "results.csv"), index=False)
    for name, obj in (("metrics.json", summary), ("failed_jobs.json", failed), ("provenance.json", list(prov.values())),
                      ("curves.json", {"search": scurves, "descriptor": dcurves})):
        with open(os.path.join(out_root, name), "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=1, default=str)
    summary["_curves"] = {"search": scurves, "descriptor": dcurves}
    summary["_placement_rows"] = prow
    return summary


def find_campaign_dirs(root):
    return sorted(os.path.dirname(p) for p in glob.glob(os.path.join(root, "*", "metrics.json")))
