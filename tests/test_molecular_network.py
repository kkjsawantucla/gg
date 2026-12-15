"""Molecular provenance in the configuration-space network and its analysis."""
import numpy as np
import pytest
from ase.build import fcc111
from ase.constraints import FixAtoms
from gg.network import Network
from gg.selection import ensure_ids
from gg.transform import TransformModifier, TransformationError
from gg import molecular_network as mn

SITE = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}


def slab():
    a = fcc111("Cu", (3, 3, 3), vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 2]))
    ensure_ids(a)
    return a


def record(net, parent_atoms, parent, rule, spec, seed, accepted, relaxed=True, **kw):
    m = TransformModifier(spec, seed=seed)
    cand = m.get_modified_atoms(parent_atoms)
    prov = m.last_proposal
    product = cand.copy() if relaxed else None
    rec = net.record_transformation(
        parent, cand, product, rule=rule, rule_hash=prov["rule_hash"], match=prov["match"],
        trace={"molecular": prov["molecular"]}, energy=-1.0 * seed if relaxed else None, relax_status="converged" if relaxed else None,
        accepted=accepted, parent_atoms=parent_atoms, **kw)
    return cand, rec


def test_provenance_round_trip_and_analysis(tmp_path):
    net = Network(str(tmp_path / "net.db"))
    a = slab()
    pid, _, _ = net.add_structure(a, "minimum", "r", "w")
    add = {"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": SITE}}]}
    mode = {"pattern": {"fragment": {"species": "HCOO"}},
            "actions": [{"reanchor_fragment": {"denticity": 1, "site": SITE}}]}
    move = {"pattern": {"fragment": {"species": "HCOO"}}, "actions": [{"move_fragment": {"site": SITE}}]}
    b, rec = record(net, a, pid, "ads", add, 1, True)
    bid = rec["product"]
    c, _ = record(net, b, bid, "mode", mode, 2, True)
    d, _ = record(net, b, bid, "mode", mode, 3, False)
    e, _ = record(net, b, bid, "diffuse", move, 4, True)
    for s in (5, 6):
        record(net, a, pid, "ads", add, 9, False, relaxed=(s == 5))     # the same proposal twice, never accepted
    net.record_transformation(pid, None, rule="ads", message="no valid placement for HCOO")

    ev = mn.molecular_events(net)
    states = {x["state"] for x in ev}
    assert {"accepted", "relaxed", "proposed", "failure"} <= states
    first = [x for x in ev if x["rule"] == "ads"][0]["records"][0]
    for key in ("fragment", "denticity", "anchors", "residual_rms", "assignment_key", "method", "proposal", "atom_ids"):
        assert key in first
    anchor = first["anchors"][0]
    assert anchor["site_atoms"] and "image" in anchor and anchor["site_elements"] == ["Cu"]
    rates = mn.transformation_success_rates(net)
    assert rates["mode"]["proposed"] == 2 and rates["mode"]["accepted"] == 1 and rates["ads"]["failures"] == 1
    g = mn.adsorption_mode_graph(net)
    assert (("HCOO", 2), ("HCOO", 1)) in set((u, v) for u, v, _ in g.edges)
    assert sum(d["weight"] for _, _, d in g.edges(data=True)) >= 3
    freq = mn.motif_frequency(net)
    assert sum(freq.values()) >= 6 and all(k[0] == "HCOO" for k in freq)
    assert mn.motif_frequency(net, accepted_only=True)
    out = mn.assignment_outcomes(net)
    assert any(o["attempts"] >= 2 and o["accepted"] == 0 for o in out.values())
    assert mn.repeated_unsuccessful(net, 2)
    assert mn.failure_messages(net)["no valid placement for HCOO"] == 1
    rows = mn.training_examples(net)
    assert rows and {"fragment", "denticity", "motif", "residual_rms", "state", "delta_energy"} <= set(rows[0])
    dg = mn.diffusion_graph(net)
    assert dg.number_of_edges() >= 1
    net.close()


def test_rule_hash_changes_with_fragment_definition():
    r1 = TransformModifier({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": SITE}}]}).rules[0]
    r2 = TransformModifier({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 1, "site": SITE}}]}).rules[0]
    r3 = TransformModifier({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": SITE}}]}).rules[0]
    assert r1.hash != r2.hash and r1.hash == r3.hash
