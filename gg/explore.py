"""Bounded, resumable configuration-space exploration on a persistent network.

Loop (one *expansion*): select an open frontier state → for each allowed rule or composite,
enumerate pattern matches (bounded) and construct candidates → deduplicate against the network
→ relax new candidates (reusing earlier relaxations of equivalent candidates: cache hits) →
record states and events → push new states onto the frontier.

Strategies (``strategy``): ``bfs``, ``dfs``, ``best_first`` / ``energy`` (lowest energy first),
``grand_potential`` (lowest Omega at ``mu`` first). Restrictions: ``rules`` (allowed rule /
composite names), ``composition`` window (``{min: {O: 0}, max: {O: 4}}``), ``target`` pattern
(states containing it are reported; ``stop_on_target`` ends the run).

Limits: ``max_depth``, ``max_states``, ``max_events``, ``max_candidates_per_rule``,
``max_matches`` (pattern enumeration), and a shared :class:`gg.budget.Budget` (force evaluations,
calculator calls, walltime ...). Every truncation is reported (:class:`Report.truncated`).

Exhaustive vs. sampled: a rule whose actions are discrete relabellings (``remove``/``replace``/
``swap``) yields one candidate per match, so a run with only such rules, no truncation and an
empty frontier has **exactly enumerated** the finite configuration space reachable within
``max_depth`` (``Report.complete``). Rules that place atoms continuously (``add``/``move``/
displacements) or composites with random choices *sample* candidates; such runs are never
reported complete.

Resume: the frontier, run configuration and budget counters are in the database; events carry
deterministic keys and stochastic choices use seeds derived from ``(seed, state, rule)``, so a
resumed run skips work already recorded and does not duplicate events.
"""

from dataclasses import dataclass, field
import hashlib
from itertools import islice
from typing import Optional
import numpy as np
from ase import Atoms
from gg.budget import Budget, Evaluator
from gg.reference import ReferenceError  # pylint: disable=redefined-builtin
from gg.selection import ensure_ids
from gg.thermo import grand_potential
from gg.transform.engine import TransformationError
from gg.transform.grammar import Grammar, RuleStep
from gg.transform.patterns import Pattern

STRATEGIES = ("bfs", "dfs", "best_first", "energy", "grand_potential")

__all__ = ["Explorer", "Report", "STRATEGIES"]


@dataclass
class Report:
    run: str
    expanded: int = 0
    candidates: int = 0
    new_states: int = 0
    duplicates: int = 0
    cache_hits: int = 0
    failures: int = 0
    filtered: int = 0
    targets: list = field(default_factory=list)
    truncated: dict = field(default_factory=dict)  # reason -> count
    sampled: bool = False
    stopped: Optional[str] = None
    open_frontier: int = 0
    budget: dict = field(default_factory=dict)

    @property
    def complete(self) -> bool:
        """Finite space exactly enumerated (module docstring)."""
        return not self.truncated and not self.sampled and self.open_frontier == 0 and self.stopped is None

    def to_dict(self) -> dict:
        return {**self.__dict__, "complete": self.complete}


def _seed(*parts) -> int:
    return int(hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()[:15], 16)


class Explorer:
    """Systematic exploration (module docstring).

    Args:
        network: :class:`gg.network.Network`.
        grammar: :class:`gg.transform.grammar.Grammar`.
        evaluator: relaxes candidates (:class:`gg.budget.ASEEvaluator`); ``None`` explores the
            unrelaxed (purely combinatorial) space.
        rules: allowed rule / composite names (default: every rule definition).
        run: run identifier (resume by passing the same identifier).
    """

    def __init__(self, network, grammar: Grammar, evaluator: Optional[Evaluator] = None, rules=None,
                 strategy: str = "bfs", run: str = "explore", seed: int = 0, budget: Optional[Budget] = None,
                 max_depth: int = 3, max_states: Optional[int] = None, max_events: Optional[int] = None,
                 max_candidates_per_rule: int = 20, max_matches: int = 1000, samples_per_match: int = 1,
                 mu: Optional[dict] = None, fixed_elements=None, composition: Optional[dict] = None,
                 target: Optional[dict] = None, stop_on_target: bool = False, reference: Optional[str] = None):
        if strategy not in STRATEGIES:
            raise ValueError(f"strategy must be one of {STRATEGIES}")
        if strategy == "grand_potential" and not mu:
            raise ValueError("grand_potential strategy needs mu (chemical potentials)")
        self.net, self.grammar, self.evaluator = network, grammar, evaluator
        self.rules = list(rules) if rules else list(grammar.definitions)
        for r in self.rules:
            grammar.step(r)  # validates names early
        self.strategy, self.run_id, self.seed = strategy, run, int(seed)
        self.budget = budget or Budget()
        self.max_depth, self.max_states, self.max_events = int(max_depth), max_states, max_events
        self.max_candidates, self.max_matches = int(max_candidates_per_rule), int(max_matches)
        self.samples_per_match = int(samples_per_match)
        self.mu, self.fixed_elements, self.reference = mu, fixed_elements, reference
        self.composition = composition or {}
        self.target = Pattern(target["pattern"] if "pattern" in target else target) if target else None
        self.stop_on_target = stop_on_target
        self.report = Report(run)
        prev = {r["id"]: r for r in network.runs()}.get(run)
        if prev and prev.get("stats"):
            self.budget.restore(prev["stats"].get("budget"))
            for k in ("expanded", "candidates", "new_states", "duplicates", "cache_hits", "failures", "filtered"):
                setattr(self.report, k, prev["stats"].get(k, 0))
            self.report.truncated = dict(prev["stats"].get("truncated", {}))
            self.report.sampled = bool(prev["stats"].get("sampled", False))
            self.report.targets = list(prev["stats"].get("targets", []))
        network.run_record(run, "explore", config=self.config(), status="running")
        for row in network.frontier(run, "expanding"):  # interrupted mid-expansion: redo (idempotent)
            network.frontier_set(run, row["structure"], "open")

    def config(self) -> dict:
        return {"strategy": self.strategy, "rules": self.rules, "seed": self.seed, "max_depth": self.max_depth,
                "max_states": self.max_states, "max_events": self.max_events,
                "max_candidates_per_rule": self.max_candidates, "max_matches": self.max_matches,
                "mu": self.mu, "composition": self.composition,
                "grammar": {n: self.grammar.hash_of(n) for n in self.rules},
                "evaluator": getattr(self.evaluator, "name", None)}

    # ------------------------------------------------------------------ helpers
    def _allowed(self, atoms: Atoms) -> bool:
        counts = {}
        for s in atoms.get_chemical_symbols():
            counts[s] = counts.get(s, 0) + 1
        lo, hi = self.composition.get("min") or {}, self.composition.get("max") or {}
        return all(counts.get(e, 0) >= v for e, v in lo.items()) and all(counts.get(e, 0) <= v for e, v in hi.items())

    def _priority(self, sid: int, depth: int, order: int) -> float:
        if self.strategy == "bfs":
            return depth * 1e9 + order
        if self.strategy == "dfs":
            return -depth * 1e9 + order
        e = self.net.energy(sid, getattr(self.evaluator, "name", None), self.reference)
        if e is None:
            return float("inf")
        if self.strategy == "grand_potential":
            try:
                return grand_potential(e, self.net.state(sid)["formula"], self.mu, self.fixed_elements)
            except ReferenceError:
                return float("inf")
        return e

    def _push(self, sid: int, depth: int):
        if self.net.db.execute("SELECT 1 FROM frontier WHERE run=? AND structure=?", (self.run_id, sid)).fetchone():
            return
        if depth > self.max_depth:
            self._truncate("max_depth")
            return
        n = len(self.net.frontier(self.run_id, None))
        self.net.frontier_push(self.run_id, sid, depth, self._priority(sid, depth, n))

    def _truncate(self, why: str):
        self.report.truncated[why] = self.report.truncated.get(why, 0) + 1

    def _check_target(self, sid: int, atoms: Atoms):
        if self.target is None:
            return
        if next(iter(self.target.iter_matches(self.grammar.context(atoms))), None) is not None:
            if sid not in self.report.targets:
                self.report.targets.append(sid)

    def _stop_reason(self) -> Optional[str]:
        why = self.budget.exhausted()
        if why:
            return f"budget:{why}"
        if self.max_states is not None and len(self.net) >= self.max_states:
            return "max_states"
        if self.max_events is not None and self.net.n_events() >= self.max_events:
            return "max_events"
        if self.stop_on_target and self.report.targets:
            return "target_found"
        return None

    def _save(self, status="running"):
        self.report.open_frontier = len(self.net.frontier(self.run_id, "open"))
        self.report.budget = self.budget.snapshot()
        stats = {k: v for k, v in self.report.to_dict().items() if k not in ("run",)}
        self.net.run_record(self.run_id, status=status, stats=stats)

    # ------------------------------------------------------------------ public
    def add_initial(self, atoms: Atoms, relax: bool = True) -> int:
        """Add a starting structure (relaxed with the evaluator if ``relax``) to the frontier."""
        atoms = atoms.copy()
        ensure_ids(atoms)
        key = f"{self.run_id}:initial:{_seed(atoms.get_chemical_formula(), atoms.positions.round(4).tobytes())}"
        if self.net.has_event(key):
            sid = self.net.db.execute("SELECT product FROM events WHERE key=?", (key,)).fetchone()[0]
            return sid
        energy, status = None, None
        if self.evaluator is not None and relax:
            ev = self.evaluator.relax(atoms, self.budget)
            if ev.atoms is None:
                raise RuntimeError(f"relaxation of the initial structure failed: {ev.message}")
            atoms, energy, status = ev.atoms, ev.energy, ev.status
        sid, _, _ = self.net.add_structure(atoms, "minimum" if energy is not None else "initial", self.run_id)
        if energy is not None:
            self.net.add_evaluation(sid, energy, self.evaluator.name, self.reference, self.evaluator.fidelity, status,
                                    run=self.run_id)
        self.net.add_event("discovery", key=key, product=sid, run=self.run_id, relax_status=status, energy=energy,
                           message="initial structure")
        self._check_target(sid, atoms)
        self._push(sid, 0)
        self._save()
        return sid

    def _next(self):
        rows = self.net.frontier(self.run_id, "open")
        if not rows:
            return None
        if self.strategy in ("best_first", "energy", "grand_potential"):  # energies may be filled later
            for r in rows:
                r["priority"] = self._priority(r["structure"], r["depth"], 0)
        return min(rows, key=lambda r: (r["priority"], r["depth"], r["structure"]))

    def _candidates(self, name: str, atoms: Atoms, sid: int):
        """Yield ``(k, candidate atoms or None, trace, error, match ids)`` for one rule / composite."""
        step = self.grammar.step(name)
        rng = np.random.default_rng(_seed(self.seed, sid, name))
        if isinstance(step, RuleStep) and len(step.rules) >= 1:
            k = 0
            for alt, rule in enumerate(step.rules):
                matches = list(islice(rule.pattern.iter_matches(rule.context(atoms)), self.max_matches + 1))
                if len(matches) > self.max_matches:
                    self._truncate("max_matches")
                    matches = matches[: self.max_matches]
                reps = 1 if rule.deterministic else self.samples_per_match
                if not rule.deterministic:
                    self.report.sampled = True
                for m in matches:
                    for _ in range(reps):
                        if k >= self.max_candidates:
                            self._truncate("max_candidates_per_rule")
                            return
                        sub = np.random.default_rng(_seed(self.seed, sid, name, k))
                        rule.site_cache.clear()
                        try:
                            new, ch = rule.apply_traced(atoms, m, sub)
                            ids = ensure_ids(atoms)
                            trace = [{"op": "rule", "rule": name, "alternative": rule.name,
                                      "match": {lab: int(ids[i]) for lab, i in m.items()}, **ch}]
                            yield k, new, trace, None, {lab: int(ids[i]) for lab, i in m.items()}
                        except TransformationError as exc:
                            yield k, None, None, str(exc), None
                        k += 1
            return
        self.report.sampled = True  # composites are sampled
        relax = None
        if step.needs_relax and self.evaluator is not None:
            def relax(a):
                ev = self.evaluator.relax(a, self.budget)
                return ev.atoms
        for k in range(self.max_candidates):
            try:
                out = self.grammar.apply(step, atoms, rng, relax=relax, defer_relax=self.evaluator is None)
                first = next((e for e in out.trace if e["op"] == "rule"), {})
                yield k, out.atoms, out.trace, None, first.get("match")
            except TransformationError as exc:
                yield k, None, None, str(exc), None

    def expand(self, row) -> None:
        sid, depth = row["structure"], row["depth"]
        self.net.frontier_set(self.run_id, sid, "expanding")
        atoms = self.net.structure(sid)
        ensure_ids(atoms)
        for name in self.rules:
            for k, cand, trace, err, match in self._candidates(name, atoms, sid):
                why = self._stop_reason()
                if why:
                    self.report.stopped = why
                    self.net.frontier_set(self.run_id, sid, "open")  # not fully expanded
                    return
                key = f"{self.run_id}:{sid}:{name}:{k}"
                if self.net.has_event(key):
                    continue  # already recorded (resume)
                self.budget.charge(candidates=1)
                self.report.candidates += 1
                info = dict(rule=name, rule_version=self.grammar.version_of(name), rule_hash=self.grammar.hash_of(name),
                            run=self.run_id, walker="explorer", step=self.report.expanded, key=key, match=match)
                if cand is None:
                    self.report.failures += 1
                    self.net.record_transformation(sid, None, message=err, **info)
                    continue
                if not self._allowed(cand):
                    self.report.filtered += 1
                    self.net.record_transformation(sid, None, message="outside composition window",
                                                   validation={"composition": "rejected"}, **info)
                    continue
                cid, _ = self.net.find(cand)
                product, energy, status, nfe, cached = None, None, None, None, False
                if self.evaluator is not None:
                    prev = None
                    if cid is not None:
                        prev = self.net.db.execute(
                            "SELECT product, energy, relax_status FROM events WHERE candidate=? AND product IS NOT NULL "
                            "ORDER BY id LIMIT 1", (cid,)).fetchone()
                    if prev is not None:
                        cached = True
                        self.budget.charge(cache_hits=1)
                        self.report.cache_hits += 1
                        product = self.net.structure(prev["product"])
                        energy, status = prev["energy"], "cached"
                    else:
                        ev = self.evaluator.relax(cand, self.budget)
                        product, energy, status, nfe = ev.atoms, ev.energy, ev.status, ev.force_evaluations
                rec = self.net.record_transformation(
                    sid, cand, product, energy=None if cached else energy, calculator=getattr(self.evaluator, "name", "none"),
                    reference=self.reference, relax_status=status, trace=trace, parent_atoms=atoms,
                    cost={"force_evaluations": nfe, "cache_hit": cached}, n_force_calls=nfe, **info)
                if cached and energy is not None:
                    self.net.db.execute("UPDATE events SET energy=? WHERE id=?", (energy, rec["event"]))
                if self.evaluator is not None:
                    new_sid = rec["product"]
                    # a product equivalent to its own (just added) candidate is new as well
                    new_flag = rec["product_new"] or (new_sid == rec["candidate"] and rec["candidate_new"])
                else:
                    new_sid, new_flag = rec["candidate"], rec["candidate_new"]
                if new_sid is None:
                    continue
                self.report.new_states += int(bool(new_flag))
                self.report.duplicates += int(not new_flag)
                final = product if product is not None else cand
                if not self._allowed(final):
                    self.report.filtered += 1
                    continue
                if new_flag:
                    self._check_target(new_sid, final)
                # known states (e.g. found by GCBH in the same network) are expanded too; the
                # frontier insert is idempotent, so a state enters each run's frontier once
                self._push(new_sid, depth + 1)
        self.net.frontier_set(self.run_id, sid, "expanded")
        self.report.expanded += 1

    def run(self, max_expansions: Optional[int] = None) -> Report:
        """Expand frontier states until the frontier is empty, a limit is hit or
        ``max_expansions`` expansions were done in this call. Safe to interrupt and resume."""
        n = 0
        self.report.stopped = None
        while max_expansions is None or n < max_expansions:
            why = self._stop_reason()
            if why:
                self.report.stopped = why
                break
            row = self._next()
            if row is None:
                break
            self.expand(row)
            n += 1
            self._save()
            if self.report.stopped:
                break
        if max_expansions is not None and n >= max_expansions and self.net.frontier(self.run_id, "open"):
            self.report.stopped = self.report.stopped or "max_expansions"
        self._save("complete" if self.report.complete else ("stopped" if self.report.stopped else "finished"))
        return self.report
