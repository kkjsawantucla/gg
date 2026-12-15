"""A configuration-space network connecting adsorption modes of formate, and its analysis.

    python 06_network_adsorption_modes.py
"""
import os
import tempfile
from common import cu111, SITE
from gg import molecular_network as mn
from gg.network import Network
from gg.selection import ensure_ids
from gg.transform import TransformModifier

net = Network(os.path.join(tempfile.mkdtemp(), "modes.sqlite"))
a = cu111()
ensure_ids(a)
pid, _, _ = net.add_structure(a, "minimum", "demo", "w")
frag = {"pattern": {"fragment": {"species": "HCOO"}}}
rules = {
    "adsorb": ({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": SITE}}]}, a, pid),
}


def step(name, spec, parent_atoms, parent, seed, accept):
    m = TransformModifier(spec, seed=seed)
    cand = m.get_modified_atoms(parent_atoms)
    p = m.last_proposal
    rec = net.record_transformation(parent, cand, cand.copy(), rule=name, rule_hash=p["rule_hash"], match=p["match"],
                                    trace={"molecular": p["molecular"]}, energy=-float(seed), relax_status="converged",
                                    accepted=accept, parent_atoms=parent_atoms)
    return cand, rec["product"]


b, bid = step("adsorb", rules["adsorb"][0], a, pid, 1, True)
for k in range(6):
    step("to_mono", {**frag, "actions": [{"reanchor_fragment": {"denticity": 1, "site": SITE}}]}, b, bid, 10 + k, k % 2 == 0)
    step("diffuse", {**frag, "actions": [{"move_fragment": {"site": SITE}}]}, b, bid, 20 + k, k % 3 == 0)
g = mn.adsorption_mode_graph(net)
print("adsorption-mode edges:", sorted((u, v, d["action"], d["weight"]) for u, v, d in g.edges(data=True)))
print("success rates:", {k: (v["proposed"], v["accepted"]) for k, v in mn.transformation_success_rates(net).items()})
print("most frequent motifs:", mn.motif_frequency(net).most_common(2))
print("repeatedly unsuccessful assignments:", len(mn.repeated_unsuccessful(net, 2)))
print("integrity:", "OK" if not net.check() else net.check())
