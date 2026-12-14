"""Summarise ``policies_raw.jsonl`` into tables (markdown + JSON) and publication figures.

    python benchmarks/report.py --raw benchmarks/results/policies_raw.jsonl

Definitions (all measured, nothing assumed):
* best-known Omega: the lowest grand potential found by ANY run in the file. It is the best *found*,
  not a proven global minimum; every "probability of finding the known minimum" is relative to it.
* success: final best Omega within ``--delta`` eV of the best-known value.
* evaluations to target: force evaluations when the running best first came within ``--delta`` of
  best-known; runs that never get there are censored at the budget (and counted as failures).
* unique minima: relaxed minima of one run clustered post hoc with the sorted-distance descriptor
  (0.3 A) per composition; duplicate rate = 1 - unique / relaxed.
* paired tests: configurations share seeds, so differences are paired by seed (Wilcoxon signed-rank
  on the final best Omega; bootstrap 95% CI of the mean paired difference).
"""
import argparse
import json
import os
from collections import defaultdict
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TOL_UNIQUE = 0.3


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def boot_ci(x, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    m = [rng.choice(x, len(x)).mean() for _ in range(n)]
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def metric(d1, d2):
    if d1[0] != d2[0]:
        return np.inf
    w = 0.0
    for x, y in zip(d1[1:], d2[1:]):
        x, y = np.asarray(x), np.asarray(y)
        if x.size != y.size:
            m = max(x.size, y.size)
            x = np.concatenate([x, np.full(m - x.size, 4.0)])
            y = np.concatenate([y, np.full(m - y.size, 4.0)])
        if x.size:
            w = max(w, np.abs(x - y).max())
    return w


def unique_count(run, only_below=None):
    """Greedy clustering of relaxed minima (tolerance TOL_UNIQUE), optionally only those whose
    omega < only_below."""
    reps, n = [], 0
    for (om, formula, _), desc in zip(run["minima"], run["descs"]):
        if only_below is not None and om > only_below:
            continue
        n += 1
        if not any(f == formula and metric(desc, d) <= TOL_UNIQUE for f, d in reps):
            reps.append((formula, desc))
    return len(reps), n


def grid_curve(run, grid):
    ev = np.array([c[0] for c in run["curve"]])
    fe = np.array([c[1] for c in run["curve"]])
    idx = np.searchsorted(ev, grid, side="right") - 1
    return fe[np.clip(idx, 0, len(fe) - 1)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="benchmarks/results/policies_raw.jsonl")
    ap.add_argument("--out", default="benchmarks/results/policies_summary")
    ap.add_argument("--figdir", default="benchmarks/figures")
    ap.add_argument("--delta", type=float, default=0.05)
    ap.add_argument("--baseline", default="heuristic")
    ap.add_argument("--best-known", type=float, default=None,
                    help="known global-minimum Omega (e.g. from lattice_reference.json); default: best found by any run")
    ap.add_argument("--configs", default=None, help="comma-separated subset to report (a family for the multiple-comparison correction)")
    ap.add_argument("--figname", default="policies_convergence")
    a = ap.parse_args()
    runs = [json.loads(line) for line in open(a.raw)]
    if a.configs:
        keep = set(a.configs.split(","))
        runs = [r for r in runs if r["config"] in keep]
    by = defaultdict(dict)
    for r in runs:
        by[r["config"]][r["seed"]] = r
    budget = runs[0]["budget"]
    best_known = a.best_known if a.best_known is not None else min(r["fe_min"] for r in runs)
    target = best_known + a.delta
    grid = np.linspace(0, budget, 201)
    rows, curves, tmap = {}, {}, {}
    for cfg, rs in by.items():
        seeds = sorted(rs)
        fin = np.array([rs[s]["fe_min"] for s in seeds])
        curve = np.array([grid_curve(rs[s], grid) for s in seeds])
        curves[cfg] = curve
        reach = []
        for s in seeds:
            ev = [e for e, f in rs[s]["curve"] if f <= target]
            reach.append(ev[0] if ev else None)
        ok = sum(r is not None for r in reach)
        t = np.array([r if r is not None else budget for r in reach], float)
        tmap[cfg] = dict(zip(seeds, t))
        uniq = [unique_count(rs[s]) for s in seeds]
        low = [unique_count(rs[s], only_below=best_known + 0.1)[0] for s in seeds]
        wall = np.array([rs[s]["wall"] for s in seeds])
        relax = np.array([rs[s]["relax_wall"] for s in seeds])
        nrel = np.array([rs[s]["n_relax"] for s in seeds])
        lo, hi = wilson(ok, len(seeds))
        rows[cfg] = {
            "n_seeds": len(seeds), "final_best_mean": float(fin.mean()), "final_best_ci95": boot_ci(fin),
            "final_best_median": float(np.median(fin)), "final_best_iqr": [float(np.percentile(fin, 25)), float(np.percentile(fin, 75))],
            "p_success": ok / len(seeds), "p_success_ci95": [lo, hi],
            "evals_to_target_median_censored": float(np.median(t)), "n_reached": ok,
            "unique_minima_mean": float(np.mean([u for u, _ in uniq])),
            "duplicate_rate": float(1 - sum(u for u, _ in uniq) / max(sum(n for _, n in uniq), 1)),
            "unique_low_minima_mean": float(np.mean(low)),
            "failed_rate": float(sum(rs[s]["n_failed"] for s in seeds) / max(nrel.sum(), 1)),
            "prefiltered_per_relax": float(sum(rs[s]["n_prefiltered"] for s in seeds) / max(nrel.sum(), 1)),
            "wall_s_mean": float(wall.mean()), "overhead_fraction": float(1 - relax.sum() / wall.sum()),
            "ms_overhead_per_relax": float(1e3 * (wall - relax).sum() / max(nrel.sum(), 1)),
            "relaxations_mean": float(nrel.mean()),
            "usage": {k: float(np.mean([rs[s]["usage"].get(k, 0) for s in seeds])) for k in rs[seeds[0]]["usage"]},
        }
        if cfg != a.baseline and a.baseline in by:
            common = sorted(set(rs) & set(by[a.baseline]))
            d = np.array([rs[s]["fe_min"] - by[a.baseline][s]["fe_min"] for s in common])
            try:
                p = float(stats.wilcoxon(d).pvalue) if np.any(d != 0) else 1.0
            except ValueError:
                p = 1.0
            rows[cfg]["vs_baseline"] = {"mean_diff": float(d.mean()), "ci95": boot_ci(d), "wilcoxon_p": p,
                                        "wins": int((d < -1e-9).sum()), "losses": int((d > 1e-9).sum()), "ties": int((abs(d) <= 1e-9).sum())}
    for cfg in rows:  # second endpoint: evaluations to target (censored at the budget), paired by seed
        if "vs_baseline" in rows[cfg]:
            common = sorted(set(tmap[cfg]) & set(tmap[a.baseline]))
            d = np.array([tmap[cfg][s_] - tmap[a.baseline][s_] for s_ in common])
            try:
                p = float(stats.wilcoxon(d).pvalue) if np.any(d != 0) else 1.0
            except ValueError:
                p = 1.0
            rows[cfg]["vs_baseline_evals"] = {"mean_diff": float(d.mean()), "ci95": boot_ci(d), "wilcoxon_p": p,
                                              "wins": int((d < 0).sum()), "losses": int((d > 0).sum())}
    ev_names = [c for c in rows if "vs_baseline_evals" in rows[c]]
    run_max = 0.0
    for k, c in enumerate(sorted(ev_names, key=lambda c: rows[c]["vs_baseline_evals"]["wilcoxon_p"])):
        run_max = max(run_max, min(1.0, (len(ev_names) - k) * rows[c]["vs_baseline_evals"]["wilcoxon_p"]))
        rows[c]["vs_baseline_evals"]["p_holm"] = run_max
    # multiple-comparison correction over all comparisons with the baseline in this file (Holm-Bonferroni)
    names = [c for c in rows if "vs_baseline" in rows[c]]
    order = sorted(names, key=lambda c: rows[c]["vs_baseline"]["wilcoxon_p"])
    run_max = 0.0
    for k, c in enumerate(order):
        adj = min(1.0, (len(order) - k) * rows[c]["vs_baseline"]["wilcoxon_p"])
        run_max = max(run_max, adj)
        rows[c]["vs_baseline"]["p_holm"] = run_max
    meta = {"budget_evals": budget, "best_known": best_known, "delta_eV": a.delta, "n_runs": len(runs)}
    json.dump({"meta": meta, "configs": rows}, open(a.out + ".json", "w"), indent=1)
    lines = [f"Budget {budget} force evaluations; best-known Omega {best_known:.4f} eV (best found by any run, not proven global); "
             f"success = within {a.delta} eV; {len(runs)} runs.\n",
             "| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for cfg, r in rows.items():
        vb = r.get("vs_baseline")
        cmp_ = "-" if not vb else f"{vb['mean_diff']:+.3f} [{vb['ci95'][0]:+.3f}, {vb['ci95'][1]:+.3f}], {vb['wins']}/{vb['losses']}, p={vb['wilcoxon_p']:.3f} ({vb['p_holm']:.3f})"
        lines.append(f"| {cfg} | {r['n_seeds']} | {r['final_best_mean']:.3f} [{r['final_best_ci95'][0]:.3f}, {r['final_best_ci95'][1]:.3f}] | "
                     f"{r['p_success']:.2f} [{r['p_success_ci95'][0]:.2f}, {r['p_success_ci95'][1]:.2f}] | {r['evals_to_target_median_censored']:.0f} ({r['n_reached']}/{r['n_seeds']}) | "
                     f"{r['unique_minima_mean']:.0f} | {r['duplicate_rate']:.2f} | {r['failed_rate']:.2f} | {100*r['overhead_fraction']:.0f}% | {cmp_} |")
    lines += ["", "Evaluations to target (censored at the budget), paired by seed against the baseline:", "",
              "| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |", "|---|---|---|---|"]
    for cfg, r in rows.items():
        v = r.get("vs_baseline_evals")
        if v:
            lines.append(f"| {cfg} | {v['mean_diff']:+.0f} [{v['ci95'][0]:+.0f}, {v['ci95'][1]:+.0f}] | {v['wins']}/{v['losses']} | "
                         f"{v['wilcoxon_p']:.3f} ({v['p_holm']:.3f}) |")
    open(a.out + ".md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    os.makedirs(a.figdir, exist_ok=True)
    plot(curves, grid, best_known, a.figdir, a.baseline, a.figname)


PALETTE = ["#1f77b4", "#d95f02", "#1b9e77", "#7570b3", "#e7298a", "#66a61e", "#a6761d", "#666666", "#e6ab02"]


def plot(curves, grid, best_known, figdir, baseline, figname="policies_convergence"):
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
    for i, (cfg, c) in enumerate(curves.items()):
        med = np.median(c, axis=0)
        q1, q3 = np.percentile(c, 25, axis=0), np.percentile(c, 75, axis=0)
        lw = 2.2 if cfg == baseline else 1.4
        ax.plot(grid, med - best_known, color=PALETTE[i % 9], lw=lw, label=f"{cfg} (n={len(c)})",
                ls="-" if cfg == baseline else "--" if "+" not in cfg else "-.")
        ax.fill_between(grid, q1 - best_known, q3 - best_known, color=PALETTE[i % 9], alpha=0.10, lw=0)
    ax.set_xlabel("force evaluations (relaxation steps + 1 per relaxation)")
    ax.set_ylabel(r"best $\Omega$ $-$ best known (eV), median and IQR")
    ax.set_yscale("symlog", linthresh=0.01)
    ax.legend(frameon=False, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, figname + ".png"))
    fig.savefig(os.path.join(figdir, figname + ".pdf"))


if __name__ == "__main__":
    main()
