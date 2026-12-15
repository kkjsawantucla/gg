"""CeO2 oxygen-vacancy network with correlated defect transformations (synthetic energies).

Rules: single O vacancy (deterministic remove), correlated vacancy pair (two O within 3 A
removed together) and vacancy filling. The combinatorial space of a conventional fluorite cell
is enumerated exactly down to Ce4O6; energies come from a toy bond-counting model (NOT DFT).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.build import bulk  # noqa: E402
from gg.budget import Budget  # noqa: E402
from gg.explore import Explorer  # noqa: E402
from gg.network import Network  # noqa: E402
from gg.transform.grammar import Grammar  # noqa: E402
from gg.analysis import families  # noqa: E402
from toy import BondModelEvaluator, args, fresh, show  # noqa: E402

GRAMMAR = {
    # cation-anion connectivity only (Ce covalent radii would also bond Ce-Ce at 3.8 A)
    "graph": {"max_bond": 2.6, "max_bond_ratio": 0, "purpose": "cation-anion network"},
    "libraries": ["bundled:defects"],
    "rules": {
        "vacancy_pair": {"version": "1", "doc": "Remove two neighbouring O (correlated divacancy)",
                         "rule": {"pattern": {"atoms": {"A": {"element": "O"}, "B": {"element": "O"}},
                                              "distances": [["A", "B", None, 3.0]]},
                                  "actions": [{"remove": ["A", "B"]}]}},
    },
    "composites": {
        "O_vacancy": {"rule": "vacancy_formation", "params": {"element": "O"}},
    },
}

if __name__ == "__main__":
    a = args(__doc__)
    ceo2 = bulk("CeO2", "fluorite", a=5.41, cubic=True)
    g = Grammar(GRAMMAR)
    net = Network(fresh(a.db or "ceo2.sqlite"), policy=g.policy)
    # toy model: Ce-O bonds plus a penalty for under-coordinated Ce (makes vacancy pairs that
    # share a Ce cation differ from separated vacancies)
    ev = BondModelEvaluator({"Ce-O": -1.0}, {}, g.policy, coordination={"Ce": (0.15, 8)})
    # O_vacancy is the library rule vacancy_formation instantiated with element=O
    ex = Explorer(net, g, evaluator=ev, run="ceo2", rules=["O_vacancy", "vacancy_pair"], max_depth=2,
                  max_candidates_per_rule=64, composition={"min": {"O": 6}}, budget=Budget(max_force_evaluations=a.evals or 10 ** 5))
    ex.add_initial(ceo2)
    rep = ex.run()
    show(net, rep, [{"O": -4.0}, {"O": -7.0}])
    print("families:", [(f["formula"], f["n"]) for f in families(net)][:6])
