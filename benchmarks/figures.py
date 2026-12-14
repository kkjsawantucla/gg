"""Figure from ``benchmarks/results/uniqueness.json``: false merges and false splits versus tolerance.

    python benchmarks/figures.py
"""
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main(path="benchmarks/results/uniqueness.json", figdir="benchmarks/figures"):
    r = json.load(open(path))
    os.makedirs(figdir, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6), dpi=200, sharey=True)
    for ax, (stage, title) in zip(axes, (("relaxed", "post-relaxation (minima)"), ("unrelaxed", "pre-relaxation (candidates)"))):
        info = r["stages"][stage]
        for name, color in (("sorted(rcut=4.0)", "#d95f02"), ("rdf(rcut=4.0,sigma=0.2,per_atom)", "#1b9e77")):
            sweep = info["criteria"][name]["sweep"]
            tol = [row["tol"] for row in sweep]
            ax.plot(tol, [row["descriptor_only"]["false_merge"] for row in sweep], color=color, ls="-", marker="o", ms=3,
                    label=f"{name.split('(')[0]}: false merge")
            ax.plot(tol, [row["descriptor_only"]["false_split"] for row in sweep], color=color, ls="--", marker="s", ms=3,
                    label=f"{name.split('(')[0]}: false split")
        g = info["graph_only"]
        ax.axhline(g["false_merge"], color="#444", ls="-", lw=1, alpha=0.7, label="graph only: false merge")
        ax.axhline(g["false_split"], color="#444", ls="--", lw=1, alpha=0.7, label="graph only: false split")
        ax.set_xscale("log")
        ax.set_yscale("symlog", linthresh=1e-3)
        ax.set_xlabel("tolerance (A for sorted distances; pairs per atom for rdf)")
        ax.set_title(title, fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("rate")
    axes[0].legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "uniqueness_rates.png"))
    fig.savefig(os.path.join(figdir, "uniqueness_rates.pdf"))


if __name__ == "__main__":
    main()
