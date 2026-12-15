"""Cu(111) + O/H with EMT: composed adsorption, dissociation/association and subsurface moves.

Composite ``hydroxyl``: O adsorption, H adsorption next to that O (label binding), relax.
Exploration is best-first on Omega at an oxidizing chemical potential; the network is then
re-ranked at a second potential without new calculations. EMT is a toy potential for O/H:
results demonstrate the workflow, not Cu oxidation chemistry.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.build import fcc111  # noqa: E402
from ase.calculators.emt import EMT  # noqa: E402
from ase.constraints import FixAtoms  # noqa: E402
from gg.budget import ASEEvaluator, Budget  # noqa: E402
from gg.explore import Explorer  # noqa: E402
from gg.network import Network  # noqa: E402
from gg.transform.grammar import Grammar  # noqa: E402
from toy import args, fresh, show  # noqa: E402

GRAMMAR = {
    "graph": {"max_bond_ratio": 1.2},
    "selections": {"metal": {"element": "Cu"}, "top": {"surface": {"element": "Cu"}}},
    "libraries": ["bundled:adsorption", "bundled:molecular", "bundled:alloy"],
    "rules": {
        "H_near_O": {"version": "1", "doc": "H on a site within 3.6 A of a labelled O",
                     "rule": {"pattern": {"atoms": {"A": {"element": "O"}}},
                              "actions": [{"add": {"element": "H", "label": "H", "to": {
                                  "type": "adsorption", "surface": "metal", "near": {"atom": "A", "max": 3.6}}}}]}},
    },
    "composites": {
        "O_ads": {"rule": "adsorption", "params": {"element": "O", "surface": "metal"}},
        "hydroxyl": {"sequence": [{"rule": "adsorption", "params": {"element": "O", "surface": "metal"}},
                                  {"rule": "H_near_O", "bind": {"A": "X"}}, {"relax": True}],
                     "composition_change": {"O": 1, "H": 1}},
        "OH_split": {"rule": "dissociation", "params": {"a": "O", "b": "H"}},
        "O_subsurface": {"rule": "subsurface_migration", "params": {"element": "O"}},
    },
}

if __name__ == "__main__":
    a = args(__doc__)
    slab = fcc111("Cu", (2, 2, 3), vacuum=7.0)
    slab.set_constraint(FixAtoms([i for i, t in enumerate(slab.get_tags()) if t == 3]))
    g = Grammar(GRAMMAR)
    net = Network(fresh(a.db or "cu111_oh.sqlite"), policy=g.policy)
    ev = ASEEvaluator(EMT, name="EMT", fmax=0.1, steps=60)
    mu = {"O": 2.0, "H": 1.0}  # EMT reference energies are not atomization energies: toy values
    ex = Explorer(net, g, evaluator=ev, run="cu-oh", strategy="grand_potential", mu=mu, seed=a.seed,
                  rules=["O_ads", "hydroxyl", "OH_split", "O_subsurface"], max_depth=2, max_candidates_per_rule=2,
                  composition={"max": {"O": 2, "H": 2}}, budget=Budget(max_force_evaluations=a.evals or 1500))
    ex.add_initial(slab)
    rep = ex.run()
    show(net, rep, [mu, {"O": 0.0, "H": 1.0}])
    from gg.analysis import rule_statistics, cycles  # noqa: E402
    for r in rule_statistics(net):
        print("rule", r["rule"], {k: v for k, v in r.items() if k != "rule"})
    print("transformation cycles (observed proposals, not reaction paths):", cycles(net)[:3])
