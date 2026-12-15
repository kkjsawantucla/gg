"""Adsorption-mode changes, anchor exchange and molecular diffusion of an existing formate (atom ids preserved).

    python 04_anchor_exchange_and_diffusion.py
"""
import numpy as np
from common import cu111, SITE
from gg.selection import ensure_ids
from gg.transform import TransformModifier

a = cu111()
fmt = TransformModifier({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": SITE}}]}, seed=1)
b = fmt.get_modified_atoms(a)
ids = ensure_ids(b).copy()


def run(title, action, seed=0):
    rule = {"pattern": {"fragment": {"species": "HCOO"}}, "actions": [action]}
    m = TransformModifier(rule, seed=seed)
    out = m.get_modified_atoms(b)
    rec = m.last_proposal["molecular"][0]
    same = bool(np.array_equal(ensure_ids(out), ids))
    old = [(x["atom"], x["host_ids"]) for x in rec["previous"]["anchors"]]
    new = [(x["atom"], x["site_atoms"]) for x in rec["anchors"]]
    print(f"{title:22s} atom ids preserved: {same};  {old}  ->  {new}")


run("bidentate -> mono", {"reanchor_fragment": {"denticity": 1, "site": SITE}})
run("anchor exchange (O1)", {"reanchor_fragment": {"retain": ["O1"], "denticity": 2, "site": SITE}})
run("diffusion", {"move_fragment": {"site": SITE}}, seed=3)
