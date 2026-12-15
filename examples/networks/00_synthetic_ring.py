"""Exactly enumerable synthetic configuration space (no calculator).

A periodic 1D ring of 6 sites; rule ``dope`` replaces one Cu by Au, at most 3 Au. States are
binary necklaces under translation: 1 + 1 + 3 + 4 = 9. The script checks reachability,
duplicate handling, exploration completeness, interruption/resume and budget truncation.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase import Atoms  # noqa: E402
from gg.budget import Budget  # noqa: E402
from gg.explore import Explorer  # noqa: E402
from gg.network import Network  # noqa: E402
from gg.transform.grammar import Grammar  # noqa: E402
from toy import args, fresh  # noqa: E402

GRAMMAR = {"graph": {"max_bond": 2.6, "max_bond_ratio": 0},
           "rules": {"dope": {"version": "1", "doc": "Cu -> Au on one site",
                              "rule": {"pattern": {"atoms": {"X": {"element": "Cu"}}},
                                       "actions": [{"replace": {"X": "Au"}}], "composition": {"max": {"Au": 3}}}}}}

if __name__ == "__main__":
    a = args(__doc__)
    ring = Atoms("Cu6", positions=[[2.5 * i, 5, 5] for i in range(6)], cell=[15, 10, 10], pbc=[True, False, False])
    g = Grammar(GRAMMAR)
    net = Network(fresh(a.db or "ring.sqlite"), policy=g.policy)
    ex = Explorer(net, g, run="ring", max_depth=10)
    ex.add_initial(ring, relax=False)
    part = ex.run(max_expansions=3)
    print(f"interrupted after 3 expansions: states={len(net)} stopped={part.stopped}")
    rep = Explorer(net, g, run="ring", max_depth=10).run()  # resume
    counts = sorted(s["formula"] for s in net.states())
    print(f"resumed: states={len(net)} complete={rep.complete} duplicates={rep.duplicates} formulas={counts}")
    assert len(net) == 9 and rep.complete, "expected exactly 9 states"
    net2 = Network(fresh("ring_budget.sqlite"), policy=g.policy)
    ex2 = Explorer(net2, g, run="ring", max_depth=10, budget=Budget(max_candidates=a.evals or 6))
    ex2.add_initial(ring, relax=False)
    rep2 = ex2.run()
    print(f"budget-limited: states={len(net2)} stopped={rep2.stopped} complete={rep2.complete}")
    assert not rep2.complete
    print("OK: exact enumeration, duplicates, resume and truncation verified")
