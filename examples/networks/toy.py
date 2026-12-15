"""Shared helpers for the network examples.

``BondModelEvaluator`` is a deliberately *synthetic* energy model: E = sum over bonds of a pair
energy (from the GG connectivity graph) + a per-atom term. It is instantaneous and lets the
examples exercise exploration, caching, budgets and grand-potential ranking for elements that
ASE's EMT does not support. Its numbers are NOT physical predictions.
"""
import argparse
import os
import numpy as np
from gg.budget import Evaluation
from gg.graph import ConnectivityPolicy
from gg.periodic import PeriodicGraph


class BondModelEvaluator:
    """Single-point bond-counting energy with an optional quadratic coordination penalty
    (no relaxation; geometry unchanged)."""

    fidelity = "toy"

    def __init__(self, pair: dict, atom: dict, policy=None, name: str = "toy-bond-model", coordination=None):
        self.pair = {tuple(sorted(k.split("-"))): v for k, v in pair.items()}
        self.atom, self.name = atom, name
        self.coordination = coordination or {}  # element -> (k, z0): k (z - z0)^2 per atom
        self.policy = ConnectivityPolicy.from_any(policy)

    def energy(self, atoms) -> float:
        g = PeriodicGraph.from_atoms(atoms, self.policy)
        sym = atoms.get_chemical_symbols()
        e = sum(self.atom.get(s, 0.0) for s in sym)
        for i, j, _ in g.edges:
            e += self.pair.get(tuple(sorted((sym[i], sym[j]))), 0.0)
        z = g.coordination()
        for k, s in enumerate(sym):
            if s in self.coordination:
                c, z0 = self.coordination[s]
                e += c * (z[k] - z0) ** 2
        return float(e)

    def relax(self, atoms, budget=None) -> Evaluation:
        if budget is not None:
            budget.charge(calculator_calls=1, force_evaluations=1)
        out = atoms.copy()
        return Evaluation(out, self.energy(out), "converged", 1, self.name, self.fidelity)


def args(doc):
    p = argparse.ArgumentParser(description=doc)
    p.add_argument("--db", default=None, help="network database (default: next to the script's cwd)")
    p.add_argument("--evals", type=int, default=None, help="force-evaluation budget")
    p.add_argument("--seed", type=int, default=0)
    return p.parse_args()


def fresh(path):
    for ext in ("", "-wal", "-shm"):
        if os.path.exists(path + ext):
            os.remove(path + ext)
    return path


def show(net, rep, mu_sets=(), top=5):
    from gg.thermo import rank  # pylint: disable=import-outside-toplevel
    print(f"states={len(net)} events={net.n_events()} complete={rep.complete} stopped={rep.stopped} "
          f"truncated={rep.truncated} cache_hits={rep.cache_hits}")
    for mu in mu_sets:
        rows = rank(net, mu)[:top]
        print(f"lowest Omega at mu={mu}: " + ", ".join(f"{r['id']}:{r['formula']}:{r['omega']:.3f}" for r in rows))
    print("integrity:", "OK" if not net.check() else net.check())
    return np
