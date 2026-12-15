"""Amorphous-like silica-alumina (tests/POSCAR_SiAl): proton transfer and Al/Si exchange on a
noncrystalline periodic graph.

No lattice is assumed: patterns match the bond graph directly. Proton transfer (bundled
``molecular`` library) is a continuous placement, so the exploration is *sampled* (reported as
not complete). Energies: toy bond model (NOT physical acidity).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.io import read  # noqa: E402
from gg.analysis import motif_query  # noqa: E402
from gg.budget import Budget  # noqa: E402
from gg.explore import Explorer  # noqa: E402
from gg.network import Network  # noqa: E402
from gg.transform.grammar import Grammar  # noqa: E402
from toy import BondModelEvaluator, args, fresh, show  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
STRUCTURE = os.path.join(HERE, "..", "..", "tests", "POSCAR_SiAl")

GRAMMAR = {
    "graph": {"max_bond_ratio": 1.2},
    "libraries": ["bundled:molecular"],
    "rules": {
        "Al_Si_exchange": {"version": "1", "doc": "exchange a bonded Al-O-Si pair of T atoms (Loewenstein not enforced)",
                           "rule": {"pattern": {"atoms": {"A": {"element": "Al"}, "O": {"element": "O"},
                                                          "S": {"element": "Si"}},
                                                "bonds": [["A", "O"], ["O", "S"]]},
                                    "actions": [{"swap": ["A", "S"]}], "composition": {"conserve": True}}},
    },
    "composites": {"proton_hop": {"rule": "proton_transfer", "params": {"donor": "O", "acceptor": "O"}}},
}

if __name__ == "__main__":
    a = args(__doc__)
    atoms = read(STRUCTURE)
    g = Grammar(GRAMMAR)
    net = Network(fresh(a.db or "sial.sqlite"), policy=g.policy)
    ev = BondModelEvaluator({"Al-O": -1.6, "Si-O": -2.0, "O-H": -1.0, "H-H": 1.0}, {}, g.policy)
    ex = Explorer(net, g, evaluator=ev, run="sial", strategy="best_first", seed=a.seed,
                  rules=["proton_hop", "Al_Si_exchange"], max_depth=2, max_candidates_per_rule=4,
                  budget=Budget(max_force_evaluations=a.evals or 40))
    ex.add_initial(atoms)
    rep = ex.run()
    show(net, rep, [{}])
    bridging = {"atoms": {"S": {"element": "Si"}, "O": {"element": "O"}, "A": {"element": "Al"}, "H": {"element": "H"}},
                "bonds": [["S", "O"], ["O", "A"], ["O", "H"]]}
    print("states with a bridging Si-O(H)-Al motif:", [(r["id"], r["matches"]) for r in motif_query(net, bridging)][:5])
