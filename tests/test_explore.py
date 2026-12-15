"""Exploration engine: exact enumeration, resume, budgets, caching, strategies; thermodynamics."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111
from ase.calculators.emt import EMT
from gg.budget import ASEEvaluator, Budget
from gg.explore import Explorer
from gg.network import Network
from gg.thermo import IncompatibleEnergies, families, phase_diagram, rank
from gg.transform.grammar import Grammar

RING_GRAMMAR = {"graph": {"max_bond": 2.6, "max_bond_ratio": 0},
                "rules": {"dope": {"rule": {"pattern": {"atoms": {"X": {"element": "Cu"}}},
                                            "actions": [{"replace": {"X": "Au"}}],
                                            "composition": {"max": {"Au": 3}}}}}}


def ring(n=6):
    return Atoms(f"Cu{n}", positions=[[2.5 * i, 5, 5] for i in range(n)], cell=[2.5 * n, 10, 10],
                 pbc=[True, False, False])


def necklaces(n, kmax):
    """Binary necklaces of length n under rotation with at most kmax beads (Burnside)."""
    from math import comb, gcd
    from itertools import product
    total = 0
    for k in range(kmax + 1):
        seen = set()
        for bits in product([0, 1], repeat=n):
            if sum(bits) == k:
                seen.add(min(bits[i:] + bits[:i] for i in range(n)))
        total += len(seen)
    return total


def _explorer(tmp_path, name="n.sqlite", **kw):
    g = Grammar(RING_GRAMMAR)
    net = Network(str(tmp_path / name), policy=g.policy)
    return Explorer(net, g, run="ring", max_depth=10, **kw), net


@pytest.mark.parametrize("strategy", ["bfs", "dfs"])
def test_exact_enumeration_of_finite_space(tmp_path, strategy):
    ex, net = _explorer(tmp_path, strategy=strategy)
    ex.add_initial(ring(), relax=False)
    rep = ex.run()
    assert len(net) == necklaces(6, 3) == 9
    assert rep.complete and not rep.truncated and rep.duplicates > 0
    assert net.check() == []


def test_interrupt_and_resume_is_idempotent(tmp_path):
    ex, net = _explorer(tmp_path)
    ex.add_initial(ring(), relax=False)
    first = ex.run(max_expansions=2)
    assert first.stopped == "max_expansions" and not first.complete
    n_events = net.n_events()
    ex2 = Explorer(net, Grammar(RING_GRAMMAR), run="ring", max_depth=10)
    ex2.add_initial(ring(), relax=False)  # re-adding the seed is a no-op
    rep = ex2.run()
    assert rep.complete and len(net) == 9 and net.n_events() > n_events
    keys = [r[0] for r in net.db.execute("SELECT key FROM events")]
    assert len(keys) == len(set(keys))


def test_budget_and_limits_are_reported(tmp_path):
    ex, net = _explorer(tmp_path, budget=Budget(max_candidates=5))
    ex.add_initial(ring(), relax=False)
    rep = ex.run()
    assert rep.stopped == "budget:candidates" and not rep.complete and rep.candidates == 5
    ex, net = _explorer(tmp_path, name="m.sqlite", max_states=4)
    ex.add_initial(ring(), relax=False)
    assert ex.run().stopped == "max_states" and len(net) == 4
    g = Grammar(RING_GRAMMAR)
    ex = Explorer(Network(str(tmp_path / "d.sqlite"), policy=g.policy), g, run="r", max_depth=1)
    ex.add_initial(ring(), relax=False)
    rep = ex.run()
    assert rep.truncated.get("max_depth") and not rep.complete


def test_composition_window_and_target(tmp_path):
    ex, net = _explorer(tmp_path, composition={"max": {"Au": 1}},
                        target={"pattern": {"atoms": {"A": {"element": "Au"}}}}, stop_on_target=False)
    ex.add_initial(ring(), relax=False)
    rep = ex.run()
    assert sorted(s["formula"] for s in net.states()) == ["AuCu5", "Cu6"] and rep.filtered > 0
    assert len(rep.targets) == 1


def test_relaxation_cache_force_budget_and_thermo(tmp_path):
    slab = fcc111("Cu", (2, 2, 2), vacuum=6.0)
    slab.set_tags([1] * len(slab))
    g = Grammar({"graph": {"max_bond_ratio": 1.2}, "rules": {
        "swap": {"preset": "substitution", "element": "Cu", "new_element": "Au", "select": {"layer": 1}},
    }})
    net = Network(str(tmp_path / "t.sqlite"), policy=g.policy)
    budget = Budget(max_force_evaluations=10 ** 6)
    ev = ASEEvaluator(EMT, name="EMT", fmax=0.2, steps=20)
    ex = Explorer(net, g, evaluator=ev, run="t", max_depth=1, strategy="best_first", budget=budget)
    ex.add_initial(slab)
    rep = ex.run()
    assert budget.used["force_evaluations"] > 0 and budget.used["relaxations"] >= 2
    # the 4 top-layer substitutions are equivalent: 1 relaxation, then cache hits
    assert rep.cache_hits >= 1 and budget.used["cache_hits"] == rep.cache_hits
    rows = rank(net)
    assert [r["formula"] for r in rows] and rows == sorted(rows, key=lambda r: r["omega"])
    om = rank(net, mu={"Au": -1.0, "Cu": 0.0})
    assert {r["id"] for r in om} == {r["id"] for r in rows}
    fam = families(net, mu={"Au": -1.0, "Cu": 0.0})
    assert sum(f["n"] for f in fam) == len(rows)
    pd = phase_diagram(net, {"Au": np.linspace(-5, 5, 5)}, base_mu={"Cu": 0.0})
    assert pd["state"].shape == (5,) and set(pd["stable"]) <= {r["id"] for r in rows}
    net.add_evaluation(rows[0]["id"], -100.0, calculator="other")
    with pytest.raises(IncompatibleEnergies):
        rank(net)
    assert rank(net, calculator="EMT")[0]["energy"] > -100.0


def test_budget_object():
    b = Budget(max_force_evaluations=10, max_walltime=1e9)
    b.charge(force_evaluations=4, cache_hits=2)
    assert b.exhausted() is None and b.remaining("force_evaluations") == 6
    b.charge(force_evaluations=6)
    assert b.exhausted() == "force_evaluations"
    snap = b.snapshot()
    c = Budget(max_force_evaluations=20)
    c.restore(snap)
    assert c.used["force_evaluations"] == 10 and c.used["cache_hits"] == 2
    with pytest.raises(ValueError):
        Budget.from_config({"max_bananas": 1})
