"""Global optimization benchmark at matched force-evaluation budgets, in two separate ensembles.

Fixed composition (``ensemble: fixed``) and grand-canonical search (``ensemble: grand_canonical``) are different
problems and are **never ranked against each other**: a fixed-composition basin hopping run cannot change the number
of adsorbates, so its best energy is not comparable to a grand potential minimised over compositions.

Within one ensemble, every method of a comparison block starts from the same structure (``start_structure``), uses
the same calculator object and checkpoint, relaxation settings, chemical potentials, seed and force-evaluation budget.
The budget counts **model executions** (:class:`~benchmarks.mlip.calculators.CountingCalculator`), the initial
relaxation included, and is **strict**: the calculator refuses the execution that would exceed it
(``ForceBudgetExhausted``), the unfinished relaxation is discarded, and no minimum found after the budget is counted.

=======================  ================  =========  ================================================================
method                   ensemble          available  moves
=======================  ================  =========  ================================================================
conventional_bh          fixed             yes        rattle of every free atom (sigma 0.25 A), no graph filter
graph_fixed              fixed             yes        composition-preserving graph moves: fragment re-placement
                                                      (desorb+adsorb composite), swap (alloys), rattle; graph filter on
graph_fixed_ucb          fixed             yes        same moves, UCB move selection
random_gcbh              grand_canonical   yes        baseline: random geometric insertion / random deletion of a
                                                      fragment + rattle, no graph filter (variable-composition control)
grammar_gcbh             grand_canonical   yes        Gcbh with declarative adsorb/desorb/rattle, heuristic policy
grammar_ucb/_thompson    grand_canonical   yes        same, bandit move selection
network_explore          grand_canonical   yes        gg.explore best-first on a persistent network
population               grand_canonical   yes        gg.population, 2 walkers
descriptor_novelty       grand_canonical   yes        Gcbh + novelty_eps policy
legacy_gcbh, stochastic_walk, mlip_local_descriptor, activation_memory: not available in gg 0.9.0 (listed, never run,
never substituted)
=======================  ================  =========  ================================================================

Reported per trajectory: history ``[(force_evals, best_omega_all, best_omega_valid, n_unique_minima, wall_s)]`` over
**converged** minima only (optimizer verdict and stored final fmax <= fmax). ``best_omega_valid`` excludes minima
whose physical diagnostics (:mod:`benchmarks.mlip.diagnostics`) hit the system's ``invalid`` policy; dissociation,
desorption and reconstruction are reported as flags, not silently treated as invalid.
"""
from __future__ import annotations

import os
import time

import numpy as np
import yaml
from ase import Atoms

from gg.transform import ParentModifier, adsorb, compose, desorb, rattle, swap
from gg.utils import NoReasonableStructureFound
from benchmarks.mlip import diagnostics as D
from benchmarks.mlip.calculators import ForceBudgetExhausted
from benchmarks.mlip.metrics import MinimaSet, bond_graph, grand_potential

FIXED, GC = "fixed", "grand_canonical"
METHODS = {
    "conventional_bh": {"available": True, "ensemble": FIXED},
    "graph_fixed": {"available": True, "ensemble": FIXED, "config": {}},
    "graph_fixed_ucb": {"available": True, "ensemble": FIXED, "config": {"modifier_policy": "ucb"}},
    "random_gcbh": {"available": True, "ensemble": GC},
    "legacy_gcbh": {"available": False, "ensemble": GC, "reason": "gg 0.8.0 GCBH harness not ported; not substituted"},
    "grammar_gcbh": {"available": True, "ensemble": GC, "config": {}},
    "grammar_ucb": {"available": True, "ensemble": GC, "config": {"modifier_policy": "ucb"}},
    "grammar_thompson": {"available": True, "ensemble": GC, "config": {"modifier_policy": "thompson"}},
    "stochastic_walk": {"available": False, "ensemble": GC,
                        "reason": "no separate stochastic configuration-space walker in gg 0.9.0"},
    "network_explore": {"available": True, "ensemble": GC},
    "population": {"available": True, "ensemble": GC},
    "descriptor_novelty": {"available": True, "ensemble": GC, "config": {"modifier_policy": "novelty_eps", "geometry": {
        "descriptor": "sorted", "rcut": 4.0, "tol_pre": 0.2, "tol_post": 0.3}}},
    "mlip_local_descriptor": {"available": False, "ensemble": GC,
                              "reason": "no local-environment descriptor proposals in gg 0.9.0"},
    "activation_memory": {"available": False, "ensemble": GC, "reason": "no persistent activation memory in gg 0.9.0"},
}
CU = {"element": "Cu", "depth": 1}
SUBSTRATE = {"Cu"}  # substrate of every adsorbate system benchmarked here
SPECIES = {"o-cu111": "O", "oh-cu111": "OH", "formate-cu111": "HCOO"}


def ensemble(method: str) -> str:
    return METHODS[method]["ensemble"]


def start_structure(system, seed: int, ens: str) -> Atoms:
    """Common start of a comparison block. Fixed-composition searches on adsorbate systems need the adsorbate: when
    the system builder gives a clean slab, one fragment is placed with the seeded rigid placer."""
    a = system.build(seed)
    if ens == FIXED and system.name in ("oh-cu111", "formate-cu111"):
        from benchmarks.mlip.placement import candidates  # pylint: disable=import-outside-toplevel
        c, _ = candidates(system, a, "rigid", 1, np.random.default_rng([seed, 99]))
        if not c:
            raise NotImplementedError(f"no fixed-composition start structure for {system.name}")
        a = c[0]["atoms"]
        a.info = {"system": system.name}
    return a


class RandomInsertDelete(ParentModifier):
    """Variable-composition *baseline* (not a graph transformation): insert the system fragment at a random lateral
    position and orientation (same generator as the ``random_geometric`` placement baseline), or delete a random
    adsorbate component whose formula equals the fragment's."""

    graph_filter = False

    def __init__(self, system, mode: str, weight: float = 1.0):
        super().__init__(weight)
        self.system, self.mode = system, mode

    def get_modified_atoms(self, atoms):
        from benchmarks.mlip.placement import random_geometric_candidates  # pylint: disable=import-outside-toplevel
        if self.mode == "insert":
            c, _ = random_geometric_candidates(self.system, atoms, 1, self.rng, max_tries=2000)
            if not c:
                raise NoReasonableStructureFound("random insertion: no non-overlapping position")
            return c[0]["atoms"]
        import networkx as nx  # pylint: disable=import-outside-toplevel
        sub = SUBSTRATE
        frag = self.system.fragment
        formula = Atoms(frag).get_chemical_formula() if isinstance(frag, str) else frag.atoms.get_chemical_formula()
        g = bond_graph(atoms)
        ads = [i for i, s in enumerate(atoms.get_chemical_symbols()) if s not in sub]
        comps = [sorted(c) for c in nx.connected_components(g.subgraph(ads))
                 if atoms[sorted(c)].get_chemical_formula() == formula]
        if not comps:
            raise NoReasonableStructureFound("random deletion: no fragment to remove")
        out = atoms.copy()
        del out[comps[int(self.rng.integers(len(comps)))]]
        return out


def modifiers(system, ens: str = GC) -> list:
    """``[(name, modifier)]`` for the graph methods of one ensemble (the same set for every graph method)."""
    n = system.name
    if ens == GC and n not in SPECIES:
        raise NotImplementedError(f"{n} has a fixed composition: no grand-canonical search is defined")
    if n in ("cu13", "cu38"):
        return [("rattle", rattle(0.25)), ("rattle_large", rattle(0.6))]
    if n == "cuau38":
        return [("swap", swap(["Cu", "Au"])), ("rattle", rattle(0.15))]
    sp = SPECIES.get(n)
    if sp is None:
        raise NotImplementedError(f"no global-search transformation set defined for {n}")
    den = {"O": [(1, [1, 2, 3])], "OH": [(1, [1, 2, 3])], "HCOO": [(2, [1, 2]), (1, [1, 2, 3])]}[sp]
    if ens == FIXED:  # composition-preserving: remove one fragment and place it again elsewhere (graph moves)
        return [(f"replace {sp} d{d}", compose([desorb(sp), adsorb(sp, d, c, CU)])) for d, c in den] + \
            [("rattle", rattle(0.1))]
    return [(f"add {sp} d{d}", adsorb(sp, d, c, CU)) for d, c in den] + \
        [(f"remove {sp}", desorb(sp)), ("rattle", rattle(0.1))]


def baseline_modifiers(system, ens: str) -> list:
    if ens == FIXED:
        return [("rattle_all", rattle(0.25))]
    if system.name not in SPECIES:
        raise NotImplementedError(f"{system.name} has a fixed composition: no grand-canonical baseline is defined")
    return [("random insert", RandomInsertDelete(system, "insert")), ("random delete", RandomInsertDelete(system, "delete")),
            ("rattle", rattle(0.1))]


def grammar_rules(system) -> dict:
    sp = SPECIES.get(system.name)
    if sp is None:
        raise NotImplementedError(f"network exploration rules not defined for {system.name}")
    return {"graph": {"max_bond_ratio": 1.2}, "rules": {
        f"add {sp}": {"preset": "add_fragment", "species": sp, "denticity": system.denticity,
                      "coordination": system.site["coordination"], "surface": CU},
        f"remove {sp}": {"preset": "remove_fragment", "species": sp}}}


class Tracker:
    """Converged minima found within the budget; physical diagnostics per minimum."""

    def __init__(self, calc, mu, system, start, fmax, budget):
        self.calc, self.mu, self.minima = calc, mu, MinimaSet()
        self.system, self.start, self.fmax, self.budget = system, start, fmax, budget
        self.substrate = SUBSTRATE if SPECIES.get(system.name) else set(start.get_chemical_symbols())
        self.diag_cfg = D.config(system)
        if SPECIES.get(system.name):
            frag = system.fragment
            self.diag_cfg.setdefault("fragment_formulas", [Atoms(frag).get_chemical_formula() if isinstance(frag, str)
                                                           else frag.atoms.get_chemical_formula()])
        self.best_all = self.best_valid = None
        self.history, self.t0 = [], time.perf_counter()
        self.flags, self.unverified, self.post_budget = {}, 0, 0

    def reset(self):
        self.minima, self.best_all, self.best_valid, self.flags, self.unverified = MinimaSet(), None, None, {}, 0

    def add(self, atoms, energy, fmax=None, evals_at=None):
        if evals_at is not None and evals_at > self.budget:
            self.post_budget += 1
            return
        if fmax is not None and fmax > self.fmax * (1 + 1e-6):
            self.unverified += 1  # optimizer said converged but the stored final fmax disagrees: not a minimum
            return
        om = grand_potential(energy, atoms, self.mu)
        diag = D.classify(atoms, "converged", self.substrate, self.start, self.diag_cfg)
        for f in diag["flags"]:
            self.flags[f] = self.flags.get(f, 0) + 1
        self.minima.add(atoms, energy)
        self.best_all = om if self.best_all is None else min(self.best_all, om)
        if diag["valid"]:
            self.best_valid = om if self.best_valid is None else min(self.best_valid, om)

    def mark(self):
        self.history.append((min(self.calc.n_calls, self.budget), self.best_all, self.best_valid, len(self.minima),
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
    """GCBH-style trajectory; model executions are attributed to initial / accepted / rejected / failed steps."""
    tr = Tracker(calc, mu, system, start, cfg["fmax"], budget)
    cats = {"initial": 0, "accepted": 0, "rejected": 0, "failed": 0}
    calc.category = "initial"
    try:
        bh = _gcbh(system, start, calc, mu, cfg, seed, extra)
        for name, m in mods:
            bh.add_modifier(m, name)
    except ForceBudgetExhausted:
        return tr, {"stopped": "budget_exhausted_in_initial_relaxation", "eval_categories": cats}
    cats["initial"] = calc.n_calls
    seen, stopped = 0, "budget"
    while True:
        recs = bh.memory.records
        for r in recs[seen:]:
            if r.get("energy") is not None and r.get("kind", "minimum") in ("minimum", "initial") and \
                    r.get("relax_status", "converged") == "converged":
                tr.add(bh.memory.read_structure(r["structure"]), r["energy"], r.get("fmax"), calc.n_calls)
        seen = len(recs)
        tr.mark()
        if calc.n_calls >= budget:
            break
        before, failed_before = calc.n_calls, bh.c["n_failed"]
        calc.category = "proposal"
        try:
            bh.run(steps=1)
        except ForceBudgetExhausted:
            stopped = "budget"
        except RuntimeError as exc:  # no valid proposal after maximum_trial attempts: a recorded search failure
            stopped = f"proposal_exhausted: {exc}"[:200]
        d = calc.n_calls - before
        new = [r for r in bh.memory.records[seen:] if r.get("kind", "minimum") == "minimum"]
        if bh.c["n_failed"] > failed_before or not new:
            cats["failed"] += d
        elif new[-1].get("accepted"):
            cats["accepted"] += d
        else:
            cats["rejected"] += d
        if stopped != "budget" or calc.n_calls >= budget:
            for r in bh.memory.records[seen:]:
                if r.get("energy") is not None and r.get("kind", "minimum") == "minimum":
                    tr.add(bh.memory.read_structure(r["structure"]), r["energy"], r.get("fmax"), calc.n_calls)
            seen = len(bh.memory.records)
            tr.mark()
            break
    return tr, {"stopped": stopped, "n_steps": bh.c["nsteps"], "n_failed": bh.c["n_failed"],
                "n_prefiltered": bh.c["n_prefiltered"], "gcbh_n_evals": bh.c["n_evals"], "eval_categories": cats,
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
    tr = Tracker(calc, mu, system, start, cfg["fmax"], budget)
    calc.category = "initial"
    ex.add_initial(start)
    calc.category = "proposal"
    rep = None
    while calc.n_calls < budget:
        try:
            rep = ex.run(max_expansions=1)
        except ForceBudgetExhausted:
            rep = None
        tr.reset()
        for st in net.states():
            e = net.energy(st["id"])
            if e is not None:
                tr.add(net.structure(st["id"]), e)
        tr.mark()
        if rep is None or rep.stopped not in ("max_expansions",):
            break
    net.close()
    return tr, {"stopped": rep.stopped if rep else "budget", "states": len(tr.minima), "network": "network.sqlite"}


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
    tr = Tracker(calc, mu, system, start, cfg["fmax"], budget)
    while calc.n_calls < budget:
        before = calc.n_calls
        try:
            pop.step()
        except ForceBudgetExhausted:
            pass
        tr.reset()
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
        return {"method": method, "ensemble": info["ensemble"], "status": "unavailable", "reason": info["reason"]}
    os.makedirs(workdir, exist_ok=True)
    home = os.getcwd()
    os.chdir(workdir)
    ens = info["ensemble"]
    calc.reset(limit=int(budget))  # strict: the model never runs beyond the budget
    try:
        start = start_structure(system, seed, ens)
        if method == "conventional_bh":
            tr, extra = run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, {"check_graphs": False},
                                 baseline_modifiers(system, FIXED))
        elif method == "random_gcbh":
            tr, extra = run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, {"check_graphs": False},
                                 baseline_modifiers(system, GC))
        elif method == "network_explore":
            tr, extra = run_explore(system, start, calc, mu, relax_cfg, seed, budget)
        elif method == "population":
            tr, extra = run_population(system, start, calc, mu, relax_cfg, seed, budget, lambda: modifiers(system, GC))
        else:
            tr, extra = run_gcbh(system, start, calc, mu, relax_cfg, seed, budget, info.get("config", {}),
                                 modifiers(system, ens))
        status = "ok"
    except NotImplementedError as exc:
        return {"method": method, "ensemble": ens, "status": "not_configured", "reason": str(exc)}
    finally:
        os.chdir(home)
    out = {"method": method, "ensemble": ens, "status": status, "seed": seed, "budget": budget,
           "force_evals": calc.n_calls, "overshoot": max(calc.n_calls - budget, 0), "strict_budget": True,
           "model_calls_by_category": dict(calc.by_category), "calc_seconds": calc.seconds, "history": tr.history,
           "best_omega": tr.best_all, "best_omega_valid": tr.best_valid, "unique_minima": len(tr.minima),
           "diagnostic_flags": tr.flags, "unverified_minima": tr.unverified, "post_budget_minima_excluded": tr.post_budget,
           "start_formula": start.get_chemical_formula(), **extra}
    calc.limit = None
    return out
