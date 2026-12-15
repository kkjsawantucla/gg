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
            "diagnostic_flags": pd.Series([f for x in rs for f in (x.get("diagnostic_flags") or [])]).value_counts().to_dict(),
            "numerical_failures": int(sum(x["status"] in ("numerical_failure", "exploded") for x in rs)),
            "cost_per_unique_minimum_s": (sum(x.get("seconds") or 0.0 for x in rs) / n_unique) if n_unique else None,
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
               "search_by_ensemble": search_by_ensemble(results, campaign),
               "placement_sampler_energy_distributions": sampler_energy_distributions(prow),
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


BASELINE = {"fixed": "conventional_bh", "grand_canonical": "random_gcbh"}


def search_by_ensemble(results, campaign) -> dict:
    """Paired comparison per ensemble over **complete blocks only** (same system and seed, every method of the
    ensemble finished). Fixed-composition and grand-canonical results are never compared with each other.
    Paired differences are against the ensemble's baseline (conventional BH / random insertion-deletion GCBH)."""
    from scipy.stats import wilcoxon  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.global_search import METHODS  # pylint: disable=import-outside-toplevel
    wanted = (campaign.get("search") or {}).get("methods", [])
    runs = defaultdict(dict)
    for r in results:
        if r.get("status") != "ok" or r["job"]["kind"] != "search":
            continue
        s = r["search"]
        if s.get("status") != "ok":
            continue
        runs[(r["job"]["system"], s["ensemble"], r["job"]["seed"])][s["method"]] = s
    out = {}
    for ens in ("fixed", "grand_canonical"):
        methods = [m for m in wanted if METHODS.get(m, {}).get("ensemble") == ens and METHODS[m]["available"]]
        if not methods:
            continue
        blocks = {k: v for k, v in runs.items() if k[1] == ens}
        complete = {k: v for k, v in blocks.items() if all(m in v for m in methods)}
        res = {"methods": {}, "n_blocks": len(blocks), "n_complete_blocks": len(complete),
               "incomplete_blocks_excluded": sorted(f"{k[0]}/seed{k[2]}" for k in blocks if k not in complete),
               "baseline": BASELINE[ens] if BASELINE[ens] in methods else None, "paired": {}}
        for m in methods:
            for sysname in sorted({k[0] for k in complete}):
                rs = [v[m] for k, v in sorted(complete.items()) if k[0] == sysname]
                cats = defaultdict(int)
                for x in rs:
                    for c, n in (x.get("model_calls_by_category") or {}).items():
                        cats[c] += n
                res["methods"][f"{sysname}/{m}"] = {
                    "n_seeds": len(rs), "budget": rs[0]["budget"],
                    "best_omega": bootstrap_median_ci([x["best_omega"] for x in rs]),
                    "best_omega_valid": bootstrap_median_ci([x["best_omega_valid"] for x in rs]),
                    "unique_minima": bootstrap_median_ci([x["unique_minima"] for x in rs]),
                    "force_evals": bootstrap_median_ci([x["force_evals"] for x in rs]),
                    "overshoot_max": max(x.get("overshoot", 0) for x in rs),
                    "model_calls_by_category": dict(cats),
                    "diagnostic_flags": {f: sum((x.get("diagnostic_flags") or {}).get(f, 0) for x in rs)
                                         for f in sorted({f for x in rs for f in (x.get("diagnostic_flags") or {})})}}
        base = res["baseline"]
        if base:
            for m in methods:
                if m == base:
                    continue
                for sysname in sorted({k[0] for k in complete}):
                    pairs = [(v[m]["best_omega_valid"], v[base]["best_omega_valid"]) for k, v in sorted(complete.items())
                             if k[0] == sysname and v[m]["best_omega_valid"] is not None
                             and v[base]["best_omega_valid"] is not None]
                    d = [a - b for a, b in pairs]
                    entry = {"n_pairs": len(d), "median_difference": bootstrap_median_ci(d),
                             "note": "negative = lower (better) Omega than the baseline at the same force-evaluation budget"}
                    if len(d) >= 6 and any(x != 0 for x in d):
                        entry["wilcoxon_p"] = float(wilcoxon(d).pvalue)
                    else:
                        entry["wilcoxon_p"] = None
                        entry["test_note"] = "fewer than 6 paired blocks: no significance test reported"
                    res["paired"][f"{sysname}/{m}-vs-{base}"] = entry
        out[ens] = res
    return out


def sampler_energy_distributions(rows) -> dict:
    """Downstream effect of the proposal distribution, separate from sampling efficiency: relaxed-Omega
    distributions of the uniform and DFS placement samplers (two-sample Kolmogorov-Smirnov), per system."""
    from scipy.stats import ks_2samp  # pylint: disable=import-outside-toplevel
    out = {}
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r.get("status") == "converged" and r.get("omega") is not None:
            by[r["system"]][r["method"]].append(r["omega"])
    for sysname, d in by.items():
        if d.get("uniform") and d.get("dfs"):
            t = ks_2samp(d["uniform"], d["dfs"])
            out[sysname] = {"n_uniform": len(d["uniform"]), "n_dfs": len(d["dfs"]), "ks_statistic": float(t.statistic),
                            "ks_p": float(t.pvalue), "median_uniform": float(np.median(d["uniform"])),
                            "median_dfs": float(np.median(d["dfs"])),
                            "interpretation": "a large p-value means no difference was detected at this sample size; "
                                              "it is not evidence that the distributions are identical"}
    return out
