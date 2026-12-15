"""Cu-Zn-O interface: Zn segregation, oxidation and variable-composition exploration.

A Cu(111) slab with two subsurface Zn atoms. Rules from the bundled libraries: Zn/Cu antisite
exchange (segregation, composition conserving), O adsorption (grand canonical) and a composite
``oxidation`` = O adsorption followed by a surface Cu -> Zn exchange next to the new O. The
exploration is ordered by grand potential and restricted to at most 2 O. Energies come from a
toy bond model (Zn-O bonds favourable): NOT a physical model of Cu/ZnO catalysts.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.build import fcc111  # noqa: E402
from gg.budget import Budget  # noqa: E402
from gg.explore import Explorer  # noqa: E402
from gg.network import Network  # noqa: E402
from gg.thermo import phase_diagram  # noqa: E402
from gg.transform.grammar import Grammar  # noqa: E402
from toy import BondModelEvaluator, args, fresh, show  # noqa: E402

GRAMMAR = {
    "graph": {"max_bond_ratio": 1.2},
    "selections": {"metal": {"element": ["Cu", "Zn"]}},
    "libraries": ["bundled:adsorption", "bundled:alloy"],
    "rules": {
        "Zn_up": {"version": "1", "doc": "swap a Zn with a Cu in a higher position (segregation)",
                  "rule": {"pattern": {"atoms": {"Z": {"element": "Zn"}, "C": {"element": "Cu"}}, "bonds": [["Z", "C"]]},
                           "actions": [{"swap": ["Z", "C"]}], "composition": {"conserve": True}}},
    },
    "composites": {
        "O_ads": {"rule": "adsorption", "params": {"element": "O", "surface": "metal"}},
        "oxidation": {"sequence": [{"rule": "adsorption", "params": {"element": "O", "surface": "metal"}},
                                   {"rule": "antisite_swap", "params": {"a": "Cu", "b": "Zn"}}],
                      "composition_change": {"O": 1}},
    },
}

if __name__ == "__main__":
    a = args(__doc__)
    slab = fcc111("Cu", (2, 2, 3), vacuum=7.0)
    sub = [i for i, t in enumerate(slab.get_tags()) if t == 2][:2]
    for i in sub:
        slab[i].symbol = "Zn"
    g = Grammar(GRAMMAR)
    net = Network(fresh(a.db or "cuzno.sqlite"), policy=g.policy)
    ev = BondModelEvaluator({"Zn-O": -1.1, "Cu-O": -0.6, "Cu-Zn": -0.35, "Cu-Cu": -0.4, "Zn-Zn": -0.2}, {}, g.policy)
    mu = {"O": -1.5}
    ex = Explorer(net, g, evaluator=ev, run="cuzno", strategy="grand_potential", mu=mu, seed=a.seed,
                  rules=["Zn_up", "O_ads", "oxidation"], max_depth=3, max_candidates_per_rule=4,
                  composition={"max": {"O": 2}}, budget=Budget(max_force_evaluations=a.evals or 120))
    ex.add_initial(slab)
    rep = ex.run()
    show(net, rep, [mu, {"O": -4.0}])
    pd = phase_diagram(net, {"O": [-5, -4, -3, -2, -1]})
    print("phase diagram (mu_O -> state):", dict(zip(pd["axes"]["O"], pd["state"].tolist())))
