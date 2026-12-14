"""Summarise ``population.py`` raw results: tables (markdown + JSON) and figures, all computed from the result file.

    python benchmarks/population_report.py --raw benchmarks/results/pop_lattice_raw.jsonl --tag pop_lattice \
        --reference benchmarks/results/lattice_reference.json

Definitions
* best Omega at budget B: lowest Omega among relaxed minima found by ANY walker with pool clock g <= B
  (g = cumulative force evaluations of all walkers, initial relaxations included; exact at epoch boundaries).
* best known: min(reference, every run): the best *found*, not a proof of global optimality.
* success: best Omega at the full budget within ``--delta`` of best known; Wilson 95% CI.
* evals to target: first g with Omega <= best known + delta; censored at the budget (runs that never get there
  are counted as the budget in the median and listed as failures).
* unique minima: relaxed minima of all walkers of a run clustered with the sorted-distance descriptor (0.3 A,
  per composition); duplicate rate = 1 - unique/relaxed (cross-walker duplicates included). Counted over all
  relaxations of the run (the last epoch can overshoot the budget by < one relaxation per walker).
* paired tests: arms share seed indices; Wilcoxon signed-rank on the final best Omega (exact ties dropped),
  bootstrap 95% CI of the mean paired difference, wins/losses/ties.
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

PALETTE = {"gcbh": "#222222", "gcbh+geometry": "#888888", "gcbh+ucb+geometry": "#a6761d", "walkers": "#1f77b4", "walkers+shared": "#1b9e77", "+elite": "#d95f02",
           "shared+cross": "#7570b3", "+crossover": "#e7298a"}


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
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


def best_at(run, b):
    return min([e[1] for e in run["events"] if e[0] <= b] or [np.inf])


def curve(run, grid):
    ev = sorted((e[0], e[1]) for e in run["events"])
    g = np.array([x[0] for x in ev])
    om = np.minimum.accumulate([x[1] for x in ev])
    idx = np.searchsorted(g, grid, side="right") - 1
    return np.where(idx >= 0, om[np.clip(idx, 0, len(om) - 1)], np.inf)


def paired(a, b, runs_a, runs_b):
    common = sorted(set(runs_a) & set(runs_b))
    d = np.array([runs_a[s]["_final"] - runs_b[s]["_final"] for s in common])
    nz = d[np.abs(d) > 1e-9]
    p = float(stats.wilcoxon(nz).pvalue) if len(nz) >= 1 else 1.0
    return {"n": len(common), "mean_diff": float(d.mean()), "ci95": boot_ci(d), "wilcoxon_p": p,
            "wins": int((d < -1e-9).sum()), "losses": int((d > 1e-9).sum()), "ties": int((np.abs(d) <= 1e-9).sum())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--reference", default=None)
    ap.add_argument("--delta", type=float, default=0.02)
    ap.add_argument("--baseline", default="gcbh")
    ap.add_argument("--results", default="benchmarks/results")
    ap.add_argument("--figdir", default="benchmarks/figures")
    a = ap.parse_args()
    runs = [json.loads(line) for line in open(a.raw)]
    budget = runs[0]["budget"]
    by = defaultdict(dict)
    for r in runs:
        by[r["arm"]][r["seed"]] = r
    best_known = min(e[1] for r in runs for e in r["events"])
    ref = None
    if a.reference and os.path.exists(a.reference):
        ref = json.load(open(a.reference))["best_relaxed_omega"]
        best_known = min(best_known, ref)
    target = best_known + a.delta
    for r in runs:
        r["_final"] = best_at(r, budget)
    grid = np.linspace(0, budget, 121)
    rows, curves, succ_curves = {}, {}, {}
    for arm, rs in by.items():
        seeds = sorted(rs)
        fin = np.array([rs[s]["_final"] for s in seeds])
        reach = []
        for s in seeds:
            hit = [e[0] for e in sorted(rs[s]["events"]) if e[1] <= target and e[0] <= budget]
            reach.append(hit[0] if hit else None)
        ok = sum(x is not None for x in reach)
        t = np.array([x if x is not None else budget for x in reach], float)
        c = np.array([curve(rs[s], grid) for s in seeds])
        curves[arm] = c
        succ_curves[arm] = (c <= target).mean(0)
        lo, hi = wilson(ok, len(seeds))
        low_unique = [len({cl for o, cl in rs[s]["minima"] if o <= best_known + 0.1}) for s in seeds]
        n_relax = sum(rs[s]["summary"]["n_relax"] for s in seeds)
        xo = sum(1 for s in seeds for e in rs[s]["events"] if e[3] == "crossover")
        xo_acc = sum(1 for s in seeds for e in rs[s]["events"] if e[3] == "crossover" and e[4])
        evals = sum(rs[s]["summary"]["total_evals"] for s in seeds)
        rows[arm] = {
            "n_seeds": len(seeds), "final_best_mean": float(fin.mean()), "final_best_ci95": boot_ci(fin),
            "final_best_median": float(np.median(fin)), "final_best_iqr": [float(np.percentile(fin, 25)), float(np.percentile(fin, 75))],
            "p_success": ok / len(seeds), "p_success_ci95": [lo, hi], "n_reached": ok,
            "evals_to_target_median_censored": float(np.median(t)),
            "evals_to_target_mean_of_successes": float(np.mean([x for x in reach if x is not None])) if ok else None,
            "unique_minima_mean": float(np.mean([rs[s]["n_unique"] for s in seeds])),
            "unique_low_minima_mean": float(np.mean(low_unique)),
            "duplicate_rate": float(1 - sum(rs[s]["n_unique"] for s in seeds) / max(sum(rs[s]["n_relaxed_minima"] for s in seeds), 1)),
            "failed_rate": float(sum(rs[s]["summary"]["n_failed"] for s in seeds) / max(n_relax, 1)),
            "prefiltered_per_relax": float(sum(rs[s]["summary"]["n_prefiltered"] for s in seeds) / max(n_relax, 1)),
            "wall_s_per_1000_evals": float(1000 * sum(rs[s]["wall"] for s in seeds) / evals),
            "restarts_mean": float(np.mean([rs[s]["restarts"] for s in seeds])),
            "crossover_share_of_relaxations": float(xo / max(n_relax, 1)), "crossover_accept_rate": float(xo_acc / xo) if xo else None,
            "total_evals_mean": float(np.mean([rs[s]["summary"]["total_evals"] for s in seeds])),
        }
        for other in ("gcbh", "walkers+shared"):
            if other in by and arm != other:
                rows[arm]["vs_" + other] = paired(arm, other, rs, by[other])
    meta = {"system": runs[0]["system"], "budget_evals": budget, "best_known": best_known, "reference_omega": ref,
            "delta_eV": a.delta, "n_runs": len(runs),
            "beaten_reference": bool(ref is not None and min(e[1] for r in runs for e in r["events"]) < ref - 1e-6)}
    os.makedirs(a.results, exist_ok=True)
    json.dump({"meta": meta, "arms": rows}, open(os.path.join(a.results, a.tag + "_summary.json"), "w"), indent=1)
    L = [f"System `{meta['system']}`, budget {budget} force evaluations (all walkers, initial relaxations included); best-known Omega "
         f"{best_known:.4f} eV (reference {'n/a' if ref is None else f'{ref:.4f}'}; best found, not proven global); success = within {a.delta} eV; "
         f"{len(runs)} runs.\n",
         "| arm | seeds | final best, mean [95% CI] | P(success) [Wilson 95%] | evals to target, median (reached) | unique minima | unique low (<0.1 eV) | duplicate rate | failed | prefiltered/relax | wall s / 1000 evals |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for arm, r in rows.items():
        L.append(f"| {arm} | {r['n_seeds']} | {r['final_best_mean']:.3f} [{r['final_best_ci95'][0]:.3f}, {r['final_best_ci95'][1]:.3f}] | "
                 f"{r['p_success']:.2f} [{r['p_success_ci95'][0]:.2f}, {r['p_success_ci95'][1]:.2f}] | {r['evals_to_target_median_censored']:.0f} ({r['n_reached']}/{r['n_seeds']}) | "
                 f"{r['unique_minima_mean']:.0f} | {r['unique_low_minima_mean']:.1f} | {r['duplicate_rate']:.2f} | {r['failed_rate']:.2f} | {r['prefiltered_per_relax']:.2f} | {r['wall_s_per_1000_evals']:.0f} |")
    for other in ("gcbh", "walkers+shared"):
        L += ["", f"Paired against `{other}` (same seed index; negative = lower Omega = better):", "",
              "| arm | mean diff [bootstrap 95% CI] (eV) | wins / losses / ties | Wilcoxon p |", "|---|---|---|---|"]
        for arm, r in rows.items():
            v = r.get("vs_" + other)
            if v:
                L.append(f"| {arm} | {v['mean_diff']:+.3f} [{v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}] | {v['wins']} / {v['losses']} / {v['ties']} | {v['wilcoxon_p']:.3f} |")
    open(os.path.join(a.results, a.tag + "_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    os.makedirs(a.figdir, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9), dpi=200)
    for arm in rows:
        col, ls = PALETTE.get(arm, "#888"), "-" if arm == a.baseline else "--"
        c = curves[arm]
        med = np.median(np.where(np.isfinite(c), c, np.nanmax(c[np.isfinite(c)])), axis=0)
        axes[0].plot(grid, med - best_known, color=col, ls=ls, lw=2.0 if arm == a.baseline else 1.4, label=f"{arm}")
        q1 = np.percentile(np.where(np.isfinite(c), c, 1e3), 25, axis=0); q3 = np.percentile(np.where(np.isfinite(c), c, 1e3), 75, axis=0)
        axes[0].fill_between(grid, q1 - best_known, np.minimum(q3, med + 5) - best_known, color=col, alpha=0.08, lw=0)
        axes[1].plot(grid, succ_curves[arm], color=col, ls=ls, lw=2.0 if arm == a.baseline else 1.4)
    axes[0].set_yscale("symlog", linthresh=0.01); axes[0].set_ylabel(r"best $\Omega$ $-$ best known (eV), median and IQR")
    axes[1].set_ylabel(f"fraction of runs within {a.delta} eV of best known"); axes[1].set_ylim(-0.02, 1.02)
    for ax in axes:
        ax.set_xlabel("force evaluations, all walkers"); ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.figdir, a.tag + "_convergence.png")); fig.savefig(os.path.join(a.figdir, a.tag + "_convergence.pdf"))


if __name__ == "__main__":
    main()
