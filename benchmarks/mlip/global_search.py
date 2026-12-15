"""Global optimization benchmark at matched force-evaluation budgets.

Every method starts from the same structure (``System.build(seed)``), uses the same calculator object, relaxation
settings (``fmax``, step limit, BFGS), chemical potentials and budget, which counts **actual calculator executions**
(:class:`~benchmarks.mlip.calculators.CountingCalculator`), the initial relaxation included. A run stops at the first
step boundary at or beyond the budget, so the last step can overshoot; curves are therefore compared on a common
grid ``<= budget``.

Methods (``METHODS``; ``available: False`` entries are listed, never run, never substituted):

================================  =========  =================================================================
conventional_bh                   yes        Gcbh, one move: rattle of every free atom (sigma 0.25 A), fixed composition
legacy_gcbh                       no         gg 0.8.0 run harness not ported (its placement modifiers are benchmarked in
                                             placement.py); not substituted by the current engine
grammar_gcbh                      yes        Gcbh with the system's declarative transformations, heuristic policy
grammar_ucb / grammar_thompson    yes        same, adaptive bandit move selection (gg.policies)
stochastic_walk                   no         gg 0.9.0 has no separate configuration-space random walker
network_explore                   yes        gg.explore.Explorer, ``grand_potential`` best-first on a persistent network
population                        yes        gg.population.Population, 2 walkers, shared visited filter
descriptor_novelty                yes        Gcbh + ``novelty_eps`` policy + sorted-distance structure descriptor
mlip_local_descriptor             no         no local-environment / MLIP-feature move proposals exist in gg 0.9.0
activation_memory                 no         no persistent activation memory exists in gg 0.9.0
================================  =========  =================================================================

Reported per trajectory: history ``[(force_evals, best_omega_all, best_omega_valid, n_unique_minima, wall_s)]``.
``best_omega_all`` is over every converged minimum; ``best_omega_valid`` additionally requires a physically valid
structure (one connected bond graph: no desorbed/dissociated gas fragment, no atom detached from a cluster).
"""
from __future__ import annotations

import os
import time

import networkx as nx
import numpy as np
import yaml

from gg.transform import adsorb, desorb, rattle, swap
from benchmarks.mlip.metrics import MinimaSet, bond_graph, grand_potential

METHODS = {
    "conventional_bh": {"available": True},
    "legacy_gcbh": {"available": False, "reason": "gg 0.8.0 GCBH harness not ported; not substituted"},
    "grammar_gcbh": {"available": True, "config": {}},
    "grammar_ucb": {"available": True, "config": {"modifier_policy": "ucb"}},
    "grammar_thompson": {"available": True, "config": {"modifier_policy": "thompson"}},
    "stochastic_walk": {"available": False, "reason": "no separate stochastic configuration-space walker in gg 0.9.0"},
    "network_explore": {"available": True},
    "population": {"available": True},
    "descriptor_novelty": {"available": True, "config": {"modifier_policy": "novelty_eps", "geometry": {
        "descriptor": "sorted", "rcut": 4.0, "tol_pre": 0.2, "tol_post": 0.3}}},
    "mlip_local_descriptor": {"available": False, "reason": "no local-environment descriptor proposals in gg 0.9.0"},
    "activation_memory": {"available": False, "reason": "no persistent activation memory in gg 0.9.0"},
}
CU = {"element": "Cu", "depth": 1}


def modifiers(system) -> list:
    """``[(name, modifier)]``: the system's declarative transformations (same set for every grammar method)."""
    n = system.name
    if n in ("cu13", "cu38"):
        # free single-element clusters: the declarative set is two rattles of different size (cluster_translate /
        # cluster_rotate act on a supported cluster relative to its support and do not apply here)
        return [("rattle", rattle(0.25)), ("rattle_large", rattle(0.6))]
    if n == "cuau38":
        return [("swap", swap(["Cu", "Au"])), ("rattle", rattle(0.15))]
    if n == "o-cu111":
        return [("add O", adsorb("O", 1, [1, 2, 3], CU)), ("remove O", desorb("O")), ("rattle", rattle(0.1))]
    if n == "oh-cu111":
        return [("add OH", adsorb("OH", 1, [1, 2, 3], CU)), ("remove OH", desorb("OH")), ("rattle", rattle(0.1))]
    if n == "formate-cu111":
        return [("add HCOO", adsorb("HCOO", 2, [1, 2], CU)), ("add HCOO mono", adsorb("HCOO", 1, [1, 2, 3], CU)),
                ("remove HCOO", desorb("HCOO")), ("rattle", rattle(0.1))]
    raise NotImplementedError(f"no global-search transformation set defined for {n}")


def grammar_rules(system) -> dict:
    n = system.name
    sp = {"o-cu111": "O", "oh-cu111": "OH", "formate-cu111": "HCOO"}.get(n)
    if sp is None:
        raise NotImplementedError(f"network exploration rules not defined for {n}")
    return {"graph": {"max_bond_ratio": 1.2}, "rules": {
        f"add {sp}": {"preset": "add_fragment", "species": sp, "denticity": system.denticity,
                      "coordination": system.site["coordination"], "surface": CU},
        f"remove {sp}": {"preset": "remove_fragment", "species": sp}}}


def physically_valid(atoms) -> bool:
    return len(atoms) < 2 or nx.is_connected(bond_graph(atoms))


class Tracker:
    def __init__(self, calc, mu):
        self.calc, self.mu, self.minima = calc, mu, MinimaSet()
        self.best_all = self.best_valid = None
        self.history, self.t0 = [], time.perf_counter()

    def add(self, atoms, energy):
        om = grand_potential(energy, atoms, self.mu)
        self.minima.add(atoms, energy)
        self.best_all = om if self.best_all is None else min(self.best_all, om)
        if physically_valid(atoms):
            self.best_valid = om if self.best_valid is None else min(self.best_valid, om)

    def mark(self):
        self.history.append((self.calc.n_calls, self.best_all, self.best_valid, len(self.minima),
                             time.perf_counter() - self.t0))


def _gcbh(system, start, calc, mu, cfg, seed, extra):
    from gg.gcbh import Gcbh  # pylint: disable=import-outside-toplevel
    conf = {"temp": 800, "fmax": cfg["fmax"], "stop_opt": cfg["steps"], "stop_steps": 10 ** 9, "max_bond_ratio": 1.2,
            "seed": int(seed), "chemical_potential": mu or {start.get_chemical_symbols()[0]: 0.0}, **extra}
    with open("input.yaml", "w", encoding="utf-8") as f:
        yaml.safe_dump(conf, f)
    start.calc = calc
    return Gcbh(start, logfile="gcbh.log", config_file="input.yaml")


def run_gcbh(system, start, calc, mu, cfg, seed, budget, extra, mods):
    tr = Tracker(calc, mu)
    bh = _gcbh(system, start, calc, mu, cfg, seed, extra)
    for name, m in mods:
        bh.add_modifier(m, name)
    seen = 0
    while True:
        recs = bh.memory.records
        for r in recs[seen:]:
            if r.get("energy") is not None and r.get("kind", "minimum") == "minimum":
                tr.add(bh.memory.read_structure(r["structure"]), r["energy"])
        seen = len(recs)
        tr.mark()
        if calc.n_calls >= budget:
            break
        try:
            bh.run(steps=1)
        except RuntimeError as exc:  # no valid proposal after maximum_trial attempts: a recorded search failure
            return tr, {"stopped": f"proposal_exhausted: {exc}"[:200], "n_steps": bh.c["nsteps"]}
    return tr, {"stopped": "budget", "n_steps": bh.c["nsteps"], "n_failed": bh.c["n_failed"],
                "n_prefiltered": bh.c["n_prefiltered"], "gcbh_n_evals": bh.c["n_evals"],
                "policy": bh.policy.state_dict().get("stats")}


def run_explore(system, start, calc, mu, cfg, seed, budget):
    from gg.budget import ASEEvaluator, Budget  # pylint: disable=import-outside-toplevel
    from gg.explore import Explorer  # pylint: disable=import-outside-toplevel
    from gg.network import Network  # pylint: disable=import-outside-toplevel
    from gg.transform.grammar import Grammar  # pylint: disable=import-outside-toplevel
    g = Grammar(grammar_rules(system))
    net = Network("network.sqlite", policy=g.policy)
    ev = ASEEvaluator(calc, name=calc.label_name, fmax=cfg["fmax"], steps=cfg["steps"])
    bud = Budget(max_force_evaluations=budget)
    ex = Explorer(net, g, evaluator=ev, strategy="grand_potential", mu=mu, seed=int(seed), budget=bud, max_depth=4,
                  max_candidates_per_rule=4, run="bench")
    tr = Tracker(calc, mu)
    ex.add_initial(start)
    rep = None
    while calc.n_calls < budget:
        rep = ex.run(max_expansions=1)
        tr.minima, tr.best_all, tr.best_valid = MinimaSet(), None, None
        for st in net.states():
            e = net.energy(st["id"])
            if e is not None:
                tr.add(net.structure(st["id"]), e)
        tr.mark()
        if rep.stopped not in ("max_expansions",):
            break
    net.close()
    return tr, {"stopped": rep.stopped if rep else None, "states": len(tr.minima), "network": "network.sqlite"}


def run_population(system, start, calc, mu, cfg, seed, budget, mods_fn):
    from gg.population import Population, PopulationConfig  # pylint: disable=import-outside-toplevel

    class Factory:  # picklable only in-process: n_procs stays 1 (one model per worker)
        def __call__(self, ctx):
            from gg.population import PopulationWalker  # pylint: disable=import-outside-toplevel
            conf = {"temp": 800, "fmax": cfg["fmax"], "stop_opt": cfg["steps"], "stop_steps": 10 ** 9,
                    "max_bond_ratio": 1.2, "chemical_potential": mu or {start.get_chemical_symbols()[0]: 0.0}}
            a = start.copy()
            a.calc = calc
            with open("input.yaml", "w", encoding="utf-8") as f:
                yaml.safe_dump({**conf, "seed": ctx.seed}, f)
            w = PopulationWalker(a, logfile="gcbh.log", config_file="input.yaml", **ctx.walker_kwargs())
            for name, m in mods_fn():
                w.add_modifier(m, name)
            return w

    pop = Population(Factory(), os.path.abspath("pool"), PopulationConfig(n_walkers=2, epoch_evals=max(budget // 10, 20),
                                                                          seed=int(seed), share_visited=True))
    tr = Tracker(calc, mu)
    while calc.n_calls < budget:
        before = calc.n_calls
        pop.step()
        tr.minima, tr.best_all, tr.best_valid = MinimaSet(), None, None
        from gg.memory import SearchMemory  # pylint: disable=import-outside-toplevel
        from gg.network import Network  # pylint: disable=import-outside-toplevel
        arch = SearchMemory(Network(pop.network_path, readonly=True))
        for r in arch.records:
            if r.get("energy") is not None:
                tr.add(arch.read_structure(r["structure"]), r["energy"])
        tr.mark()
        if calc.n_calls == before:
            break
    return tr, {"stopped": "budget", "population_evals": pop.total_evals()}


def run(system, method, calc, mu, relax_cfg, seed, budget, workdir) -> dict:
    """One independent trajectory in its own ``workdir`` (its own network database: no shared SQLite writers)."""
    info = METHODS[method]
    if not info["available"]:
        return {"method": method, "status": "unavailable", "reason": info["reason"]}
    os.makedirs(workdir, exist_ok=True)
    home = os.getcwd()
    os.chdir(workdir)
    start = system.build(seed)
    n0 = calc.n_calls
    calc.n_calls = 0
    try:
        if method == "conventional_bh":
            tr, extra = run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, {"check_graphs": False},
                                 [("rattle_all", rattle(0.25))])
        elif method == "network_explore":
            tr, extra = run_explore(system, start, calc, mu, relax_cfg, seed, budget)
        elif method == "population":
            tr, extra = run_population(system, start, calc, mu, relax_cfg, seed, budget, lambda: modifiers(system))
        else:
            tr, extra = run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, info.get("config", {}), modifiers(system))
        status = "ok"
    except NotImplementedError as exc:
        return {"method": method, "status": "not_configured", "reason": str(exc)}
    finally:
        os.chdir(home)
    out = {"method": method, "status": status, "seed": seed, "budget": budget, "force_evals": calc.n_calls,
           "calc_seconds": calc.seconds, "history": tr.history, "best_omega": tr.best_all,
           "best_omega_valid": tr.best_valid, "unique_minima": len(tr.minima), **extra}
    calc.n_calls = n0
    return out
