"""Plots (static PNG) and a Markdown report from aggregated campaign metrics.

Colours follow the method (entity), never its rank, from a fixed, colour-vision-deficiency-validated categorical
order; every figure also carries a legend or direct labels, so identity never depends on colour alone.
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
ORDER = ["conventional_bh", "grammar_gcbh", "grammar_ucb", "grammar_thompson", "network_explore", "population",
         "descriptor_novelty", "legacy", "rigid", "flexible", "uniform", "dfs", "random_geometric",
         "random", "bandit", "novelty", "bandit+descriptor"]
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"


def color(name):
    groups = [ORDER[:7], ORDER[7:13], ORDER[13:]]  # each figure draws from one group: <= 7 distinct series
    for g in groups:
        if name in g:
            return PALETTE[g.index(name) % len(PALETTE)]
    return MUTED


def _style(ax, xlabel, ylabel, title):
    ax.set_xlabel(xlabel, color=TEXT)
    ax.set_ylabel(ylabel, color=TEXT)
    ax.set_title(title, color=TEXT, loc="left", fontsize=11)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED)


def _curves(out, curves, key, ylabel, fname, title, xkey="grid"):
    systems = sorted({k.split("/")[0] for k in curves})
    paths = []
    for sysname in systems:
        fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=150)
        for k, c in sorted(curves.items()):
            s, m = k.split("/", 1)
            if s != sysname:
                continue
            x = c[xkey]
            y = c[key]
            ax.plot(x, y, color=color(m), linewidth=2, label=m, marker="o" if len(x) < 4 else None, markersize=8)
            if key == "median":
                ax.fill_between(x, c["q25"], c["q75"], color=color(m), alpha=0.12, linewidth=0)
        _style(ax, "wall-clock time (s)" if xkey == "wall_median" else "force evaluations", ylabel, f"{title}: {sysname}")
        ax.legend(frameon=False, fontsize=8)
        p = os.path.join(out, "plots", f"{fname}_{sysname}.png")
        fig.tight_layout()
        fig.savefig(p)
        plt.close(fig)
        paths.append(p)
    return paths


def _bars(out, items, ylabel, fname, title, err=None):
    if not items:
        return []
    fig, ax = plt.subplots(figsize=(max(5, 0.6 * len(items) + 2), 4.0), dpi=150)
    names = list(items)
    vals = [items[n] if items[n] is not None else 0 for n in names]
    cols = [color(n.split("/")[-1]) for n in names]
    ax.bar(range(len(names)), vals, color=cols, width=0.6, edgecolor="white", linewidth=2,
           yerr=None if err is None else [[max(v - e[0], 0) for v, e in zip(vals, err)], [max(e[1] - v, 0) for v, e in zip(vals, err)]],
           ecolor=MUTED, capsize=3)
    ax.set_xticks(range(len(names)), names, rotation=35, ha="right", fontsize=8)
    _style(ax, "", ylabel, title)
    fig.tight_layout()
    p = os.path.join(out, "plots", f"{fname}.png")
    fig.savefig(p)
    plt.close(fig)
    return [p]


def plots(out, summary):
    os.makedirs(os.path.join(out, "plots"), exist_ok=True)
    cur = summary["_curves"]
    paths = []
    paths += _curves(out, cur["search"], "median", "best Omega (eV), median and IQR over seeds", "best_vs_evals", "Best grand potential")
    paths += _curves(out, cur["search"], "unique_median", "unique minima (median)", "unique_vs_evals", "Unique minima vs budget")
    if cur["search"]:  # discovery vs wall time: unique minima against median wall time at the same budget points
        for sysname in sorted({k.split('/')[0] for k in cur["search"]}):
            fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=150)
            for k, c in sorted(cur["search"].items()):
                s, m = k.split("/", 1)
                if s == sysname:
                    ax.plot(c["wall_median"], c["unique_median"], color=color(m), linewidth=2, label=m)
            _style(ax, "wall-clock time (s, median)", "unique minima (median)", f"Discovery efficiency: {sysname}")
            ax.legend(frameon=False, fontsize=8)
            fig.tight_layout()
            p = os.path.join(out, "plots", f"unique_vs_wall_{sysname}.png")
            fig.savefig(p)
            plt.close(fig)
            paths.append(p)
    paths += _curves(out, cur["descriptor"], "median", "best Omega (eV)", "descriptor_best_vs_evals", "Descriptor ablation")
    pm = summary["placement"]
    if pm:
        conv = {k: v["converged"]["rate"] for k, v in pm.items()}
        paths += _bars(out, conv, "relaxation convergence rate (Wilson 95 % CI)", "placement_convergence",
                       "Relaxation convergence by placement method",
                       [(v["converged"]["lo"] or 0, v["converged"]["hi"] or 0) for v in pm.values()])
        paths += _bars(out, {k: v["force_evals_per_unique_minimum"] for k, v in pm.items()},
                       "force evaluations per unique relaxed minimum", "placement_cost_per_minimum",
                       "Cost per unique minimum (placement)")
        # outcome composition: rigid vs flexible (and others)
        cats = ["connectivity_preserved", "mode_changed", "dissociated", "desorbed"]
        fig, ax = plt.subplots(figsize=(max(6, 0.9 * len(pm)), 4.0), dpi=150)
        w = 0.8 / len(cats)
        for i, cat in enumerate(cats):
            ax.bar([j + i * w for j in range(len(pm))], [v[cat]["rate"] or 0 for v in pm.values()], width=w,
                   color=PALETTE[i], label=cat.replace("_", " "), edgecolor="white", linewidth=1)
        ax.set_xticks([j + 0.4 - w / 2 for j in range(len(pm))], list(pm), rotation=35, ha="right", fontsize=8)
        _style(ax, "", "fraction of converged relaxations", "Physical outcomes after relaxation")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        p = os.path.join(out, "plots", "placement_outcomes.png")
        fig.savefig(p)
        plt.close(fig)
        paths.append(p)
    for case, s in summary["sampling"].items():
        fig, ax = plt.subplots(figsize=(7, 4.0), dpi=150)
        keys = list(s["uniform"]["counts"])
        n = len(keys)
        for i, mode in enumerate(("uniform", "dfs")):
            tot = max(sum(s[mode]["counts"].values()), 1)
            ax.bar([j + (i - 0.5) * 0.4 for j in range(n)], [s[mode]["counts"][k] / tot for k in keys], width=0.4,
                   color=PALETTE[i], label=f"{mode} (TV={s[mode]['tv']:.3f})")
        ax.axhline(1 / n, color=MUTED, linestyle="--", linewidth=1, label="uniform target")
        ax.set_xticks([])
        _style(ax, f"symmetry-reduced assignment (n={n})", "empirical probability",
               f"Assignment sampling: {case} (TV noise floor 95 %: {s['uniform']['tv_noise_floor_95']:.3f})")
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        p = os.path.join(out, "plots", f"sampling_{case}.png")
        fig.savefig(p)
        plt.close(fig)
        paths.append(p)
    moves = {}
    if summary.get("throughput"):
        paths += _bars(out, {k: v["seconds_per_force_eval"] for k, v in summary["throughput"].items()},
                       "seconds per force evaluation (median)", "throughput", "CPU vs GPU throughput")
    del moves
    return paths


def _fmt(x, nd=3):
    if x is None:
        return "-"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def _ci(d, nd=3):
    if not d or d.get("median") is None:
        return "-"
    return f"{d['median']:.{nd}f} [{d['lo']:.{nd}f}, {d['hi']:.{nd}f}]"


def report(out, summary, campaign):
    paths = plots(out, summary)
    L = [f"# gg MLIP benchmark report: `{summary['campaign']}` campaign", ""]
    calc = campaign.get("calculator", {})
    L += [f"Calculator: `{json.dumps(calc)}`; relaxation `{json.dumps(campaign.get('relax'))}`; seeds {campaign.get('seeds')}.",
          f"Jobs: {summary['n_completed']}/{summary['n_jobs']} completed, {summary['n_failed']} failed "
          f"(see `failed_jobs.json`). Cost: `{json.dumps(summary['cost'])}`.", ""]
    if calc.get("model") in ("emt", "lj"):
        L += ["> **Calculator caveat.** EMT/LJ are software-test potentials, not validated for these chemistries. "
              "These numbers verify the pipeline and show qualitative algorithm behaviour; they are not physical "
              "adsorption energies and must not be read as MLIP results.", ""]
    if summary["mu"]:
        L += ["## Chemical potentials", "", "mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.", ""]
        for s, m in summary["mu"].items():
            L.append(f"- `{s}`: mu = `{json.dumps({k: round(v, 4) for k, v in m['mu'].items()})}`, "
                     f"E_ref = `{json.dumps({k: round(v, 4) for k, v in m['reference_energies'].items()})}`")
        L.append("")
    if summary["placement"]:
        L += ["## Molecular placement", "",
              "| system/method | n | converged (95 % CI) | median force evals | median Omega final (95 % CI) | best Omega | "
              "unique minima | evals / unique min | dissociated | mode changed | cold first (s) | cached first (s) | gen. rate (/s) |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for k, v in summary["placement"].items():
            c = v["converged"]
            g = v["generation"]
            L.append(f"| {k} | {v['n_candidates']} | {_fmt(c['rate'], 2)} [{_fmt(c['lo'], 2)}, {_fmt(c['hi'], 2)}] | "
                     f"{_fmt(v['force_evals_median'], 0)} | {_ci(v['omega_final'])} | {_fmt(v['omega_best'])} | "
                     f"{v['unique_minima']} | {_fmt(v['force_evals_per_unique_minimum'], 1)} | {_fmt(v['dissociated']['rate'], 2)} | "
                     f"{_fmt(v['mode_changed']['rate'], 2)} | {_fmt(g['cold_first_s'], 4)} | {_fmt(g['cached_first_s'], 4)} | "
                     f"{_fmt(g['throughput_per_s'], 1)} |")
        L.append("")
    if summary["sampling"]:
        L += ["## Assignment sampling bias (exhaustively enumerated systems)", "",
              "| case | mode | support | samples | coverage | entropy / max | TV | TV noise floor (95 %) | KL | chi2 p | s/sample | nodes/sample |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for case, s in summary["sampling"].items():
            for mode in ("uniform", "dfs"):
                m = s[mode]
                L.append(f"| {case} | {mode} | {m['support']} | {m['n_samples']} | {m['coverage']:.3f} | "
                         f"{m['entropy']:.3f} / {m['entropy_max']:.3f} | {m['tv']:.3f} | {m['tv_noise_floor_95']:.3f} | "
                         f"{m['kl']:.3f} | {_fmt(m.get('chi2_p'))} | {m['seconds_per_sample']:.4f} | {m['nodes_per_sample']:.1f} |")
        L += ["", "Interpretation: a TV above the 95 % noise floor (or chi2 p < 0.05) is evidence of bias. A TV *below* the "
              "noise floor or a non-significant chi2 test only means that no bias was detected at this sample size; it "
              "is not proof of exact uniformity (the detectable bias shrinks with ~1/sqrt(samples)). Sampling "
              "efficiency (s/sample, nodes/sample) is reported separately from the downstream effect on relaxed "
              "energies below. These are proposal distributions of an optimization heuristic; no detailed-balance "
              "claim is made.", ""]
    if summary.get("placement_sampler_energy_distributions"):
        L += ["### Downstream relaxed-energy distributions: uniform vs DFS samplers", "",
              "| system | n uniform | n DFS | median Omega uniform | median Omega DFS | KS statistic | KS p |",
              "|---|---|---|---|---|---|---|"]
        for k, v in summary["placement_sampler_energy_distributions"].items():
            L.append(f"| {k} | {v['n_uniform']} | {v['n_dfs']} | {_fmt(v['median_uniform'])} | {_fmt(v['median_dfs'])} | "
                     f"{_fmt(v['ks_statistic'])} | {_fmt(v['ks_p'])} |")
        L += ["", "A large KS p-value means no difference was detected, not that the distributions are equal.", ""]
    for ens, title in (("fixed", "Fixed-composition global optimization"),
                       ("grand_canonical", "Grand-canonical (variable-composition) search")):
        b = (summary.get("search_by_ensemble") or {}).get(ens)
        if not b:
            continue
        L += [f"## {title}: paired, matched force-evaluation budgets", "",
              f"Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every "
              f"method finished): **{b['n_complete_blocks']}** of {b['n_blocks']}. Incomplete blocks are excluded from "
              f"every comparison: {b['incomplete_blocks_excluded'] or 'none'}. Budgets are strict (the model is never "
              f"run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never "
              f"ranked against the other one.", "",
              "| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | "
              "flags |", "|---|---|---|---|---|---|---|---|"]
        for k, v in b["methods"].items():
            L.append(f"| {k} | {v['n_seeds']} | {_ci(v['best_omega'])} | {_ci(v['best_omega_valid'])} | "
                     f"{_ci(v['unique_minima'], 1)} | {_ci(v['force_evals'], 0)} | {v['overshoot_max']} | "
                     f"{json.dumps(v['diagnostic_flags'])} |")
        if b["paired"]:
            L += ["", f"Paired differences against `{b['baseline']}` (best valid Omega, method - baseline):", "",
                  "| comparison | pairs | median difference [95 % CI] | Wilcoxon p |", "|---|---|---|---|"]
            for k, v in b["paired"].items():
                L.append(f"| {k} | {v['n_pairs']} | {_ci(v['median_difference'])} | {_fmt(v.get('wilcoxon_p'))} |")
        L.append("")
    for title, key, unk in (("All search trajectories (per method, unpaired, both ensembles; see the paired sections "
                             "above for comparisons)", "search", "search_unavailable"),
                            ("Descriptor-guided ablation", "descriptor", "descriptor_unavailable")):
        if summary[key] or summary.get(unk):
            L += [f"## {title}", "",
                  "| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |",
                  "|---|---|---|---|---|---|---|"]
            for k, v in summary[key].items():
                L.append(f"| {k} | {v['n_seeds']} | {v['budget']} | {_ci(v['best_omega'])} | {_ci(v['best_omega_valid'])} | "
                         f"{_ci(v['unique_minima'], 1)} | {_ci(v['force_evals_per_unique_minimum'], 1)} |")
            for k, why in summary.get(unk, {}).items():
                L.append(f"| {k} | not run: {why} | | | | | |")
            L.append("")
    if summary["throughput"]:
        L += ["## Throughput", "", "| system/device | s per force eval | force evals | atoms |", "|---|---|---|---|"]
        for k, v in summary["throughput"].items():
            L.append(f"| {k} | {v['seconds_per_force_eval']:.5f} | {v['force_evals']} | {v['n_atoms']} |")
        L.append("")
    if summary.get("descriptor_overhead_s"):
        L += ["Descriptor extraction overhead (s per structure, median): "
              + ", ".join(f"{k} {v * 1e3:.2f} ms" for k, v in summary["descriptor_overhead_s"].items()), ""]
    L += ["## Figures", ""] + [f"![{os.path.basename(p)}](plots/{os.path.basename(p)})" for p in paths]
    L += ["", "Deduplication: same composition, |dE| <= 0.01 eV and sorted-distance descriptor distance <= 0.3 A. "
          "Unique anchor assignments are proposal identities, not minima."]
    with open(os.path.join(out, "report.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    return os.path.join(out, "report.md")
