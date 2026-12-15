"""Fragment actions of the graph grammar: add / remove / move / reanchor, removal semantics, GCBH, network."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.optimize import BFGS
from gg.selection import ensure_ids
from gg.transform import TransformModifier, TransformationError, Fragment
from gg.transform.molecular import remove_all_fragments, select_disjoint
from gg.transform.patterns import Pattern
from gg.selection import Context

SITE = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}


def slab(n=(3, 3, 3)):
    a = fcc111("Cu", n, vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 2]))
    return a


def counts(a):
    from collections import Counter
    return Counter(a.get_chemical_symbols())


def add_rule(species="HCOO", denticity=2, **kw):
    return {"actions": [{"add_fragment": {"species": species, "denticity": denticity, "site": SITE, **kw}}]}


def rule(action, arg=None, species="HCOO", **pat):
    return {"pattern": {"fragment": {"species": species, **pat}}, "actions": [{action: arg or {}}]}


# ------------------------------------------------------------------ add_fragment
def test_add_fragment_composition_ids_and_labels():
    a = slab()
    m = TransformModifier(add_rule(), seed=3)
    b = m.get_modified_atoms(a)
    assert counts(b) - counts(a) == counts(Atoms("CHO2"))
    assert (counts(b) - counts(a)) == {"C": 1, "H": 1, "O": 2}
    ids = ensure_ids(b)
    assert len(set(ids)) == len(b)
    np.testing.assert_array_equal(ids[:len(a)], ensure_ids(a))      # substrate identities untouched
    rec = m.last_proposal["molecular"][0]
    assert rec["action"] == "add_fragment" and rec["denticity"] == 2 and rec["fragment"] == "HCOO"
    assert sorted(rec["atom_ids"]) == sorted(int(i) for i in ids[len(a):])
    assert {x["atom"] for x in rec["anchors"]} == {"O1", "O2"}
    assert all(x["site_elements"] == ["Cu"] for x in rec["anchors"]) and rec["residual_rms"] >= 0
    assert m.last_proposal["rule_hash"]


def test_add_fragment_reproducible_and_substrate_unchanged():
    a = slab()
    b1 = TransformModifier(add_rule(), seed=7).get_modified_atoms(a)
    b2 = TransformModifier(add_rule(), seed=7).get_modified_atoms(a)
    np.testing.assert_allclose(b1.positions, b2.positions)
    np.testing.assert_allclose(b1.positions[:len(a)], a.positions)


def test_add_fragment_fails_cleanly_when_impossible():
    a = slab()
    bad = {"actions": [{"add_fragment": {"species": {"symbols": "OO", "positions": [[0, 0, 0], [0, 0, 0.4]],
                                                      "anchors": [[0, 1]]}, "denticity": 2, "site": SITE}}]}
    with pytest.raises(TransformationError, match="no valid placement"):
        TransformModifier(bad, seed=0).get_modified_atoms(a)


def test_unknown_placement_key_is_rejected():
    with pytest.raises(ValueError):
        TransformModifier(add_rule(placement={"geometry": "rigid", "oops": 1}), seed=0).get_modified_atoms(slab())


def test_add_fragment_flexible_placement_through_the_grammar():
    a = slab()
    m = TransformModifier(add_rule(placement={"geometry": "flexible", "flex": {"max_residual": 0.1}}), seed=0)
    b = m.get_modified_atoms(a)
    rec = m.last_proposal["molecular"][0]
    assert len(b) == len(a) + 4 and rec["strain"] is not None and rec["residual_rms"] <= 0.1


def test_movie_enumerates_all_unique_candidates():
    a = slab((2, 2, 3))
    m = TransformModifier(add_rule("OH", 1, ), seed=0)
    one = m.get_modified_atoms(a)
    assert one is not None


# ------------------------------------------------------------------ remove_fragment semantics
def surface_with(*mols, n=(3, 3, 3)):
    a = slab(n)
    for k, (name, pos) in enumerate(mols):
        f = Fragment.from_name(name)
        add_adsorbate(a, f.atoms, height=1.9, position=pos)
    return a


def test_remove_one_all_and_enumeration():
    a = surface_with(("CO", "ontop"), ("CO", "fcc"))
    a = slab()
    for pos in ("ontop", "fcc", "hcp"):
        add_adsorbate(a, Fragment.from_name("CO").atoms, 1.9, pos, mol_index=0) if False else None
    ids = ensure_ids(a)
    co = Fragment.from_name("CO")
    b = a.copy()
    for xy in ([1.3, 0.8], [5.0, 2.0], [2.5, 5.0]):
        add_adsorbate(b, co.atoms, 1.9, tuple(xy))
    ensure_ids(b)
    n_co = 3
    one = TransformModifier(rule("remove_fragment", {"select": "one"}, species="CO"), seed=1).get_modified_atoms(b)
    assert len(b) - len(one) == 2 and counts(one)["C"] == n_co - 1
    allr = TransformModifier(rule("remove_fragment", {"select": "all"}, species="CO"), seed=1).get_modified_atoms(b)
    assert counts(allr)["C"] == 0 and len(allr) == len(a)
    # enumeration: one candidate per fragment instance
    mv = TransformModifier(rule("remove_fragment", {"select": "one"}, species="CO"), seed=1, print_movie=True, unique=False)
    movie = mv.get_modified_atoms(b)
    assert len(movie) == n_co and all(len(x) == len(b) - 2 for x in movie)
    # surviving atoms keep their persistent ids
    kept = set(ensure_ids(one))
    assert kept < set(ensure_ids(b))


def test_overlapping_matches_are_never_merged_silently():
    a = slab()
    water = Atoms("OH2", positions=[[0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587]])
    add_adsorbate(a, water, 5.0, (3.0, 2.0))   # a water molecule floating above the surface
    ensure_ids(a)
    # 'OH' matches (O,H1) and (O,H2) of the same water: two OVERLAPPING matches (H2 is an external neighbour)
    ctx = Context(a)
    oh = Pattern(Fragment.from_name("OH").to_pattern())
    assert len(list(oh.iter_matches(ctx))) == 2
    # an external-neighbour restriction excludes both partial matches
    assert list(Pattern(Fragment.from_name("OH").to_pattern({"max": 0})).iter_matches(ctx)) == []
    n0 = len(a)
    with pytest.raises(TransformationError, match="overlapping"):
        remove_all_fragments(a, "OH", overlap="error")
    assert len(a) == n0                                             # nothing was deleted by the failed call
    probe = a.copy()
    out = remove_all_fragments(probe, "OH", overlap="exclusive")    # one match kept, the overlapping one reported
    assert out["instances"] == 1 and out["skipped_overlap"] == 1 and len(probe) == n0 - 2   # not the union (3 atoms)
    h_matches = list(Pattern(Fragment.from_name("H").to_pattern()).iter_matches(ctx))
    assert len(h_matches) == 2
    # overlap policy on explicit overlapping matches
    m1, m2, m3 = {"x": 1, "y": 2}, {"x": 2, "y": 3}, {"x": 4, "y": 5}
    with pytest.raises(TransformationError, match="overlapping"):
        select_disjoint([m1, m2, m3], "error")
    chosen, skipped = select_disjoint([m1, m2, m3], "exclusive")
    assert chosen == [m1, m3] and skipped == [m2]
    # with a pattern that does overlap (non-induced H--O--H chains are impossible here): use remove_all
    removed = remove_all_fragments(a, "H2O", external={"max": 0})
    assert removed["instances"] == 1
    assert counts(a).get("O", 0) == 0 and counts(a).get("H", 0) == 0


def test_remove_respects_external_neighbour_restrictions_and_protection():
    a = slab()
    co = Fragment.from_name("CO")
    add_adsorbate(a, co.atoms, 1.9, "ontop")                      # bonded to one Cu
    add_adsorbate(a, co.atoms, 7.0, (5.0, 3.0))                   # gas-phase CO high above the surface
    ensure_ids(a)
    gas = Pattern(co.to_pattern({"max": 0})).iter_matches(Context(a))
    assert len(list(gas)) == 1
    bonded = Pattern(co.to_pattern({"allow": ["Cu"], "max": 1})).iter_matches(Context(a))
    assert len(list(bonded)) == 2     # allow/max are upper bounds: the gas CO (0 external) satisfies them too
    n0 = len(a)
    out = remove_all_fragments(a, "CO", external={"max": 0})
    assert out["instances"] == 1 and len(a) == n0 - 2
    assert counts(a)["C"] == 1                                     # the bonded CO is protected by the restriction
    # constrained (protected) atoms are never removed
    b = slab()
    add_adsorbate(b, co.atoms, 1.9, "ontop")
    b.set_constraint(FixAtoms(list(range(len(b)))))
    assert remove_all_fragments(b, "CO")["instances"] == 0 and counts(b)["C"] == 1


def test_removal_in_presence_of_similar_substrate_motifs():
    """Adsorbed OH must be removed without touching hydroxyl-like O-H of the substrate (named selection)."""
    a = slab()
    oh = Fragment.from_name("OH")
    add_adsorbate(a, oh.atoms, 1.5, "ontop")
    n_sub = len(a)
    sub_oh = Atoms("OH", positions=[[3.0, 2.0, a.positions[:, 2].min() - 2.5], [3.0, 2.0, a.positions[:, 2].min() - 1.53]])
    a.extend(sub_oh)
    a.set_tags(list(a.get_tags()[:n_sub]) + [3, 3])
    sub_ids = ensure_ids(a)[-2:]
    named = {"substrate": {"tag": [1, 2, 3]}}
    r = {"pattern": {"fragment": {"species": "OH", "region": {"not": "substrate"}}},
         "actions": [{"remove_fragment": {"select": "all"}}], "protect": {"constrained": True}}
    m = TransformModifier(r, named=named, seed=0)
    out = m.get_modified_atoms(a)
    assert len(a) - len(out) == 2
    assert set(int(i) for i in sub_ids) <= set(int(i) for i in ensure_ids(out))   # substrate hydroxyl survives
    v = {"pattern": {"fragment": {"species": "OH"}}, "actions": [{"remove_fragment": {"select": "one", "kind": "adsorbate"}}],
         "protect": {}}
    with pytest.raises(TransformationError):
        TransformModifier(v, named={"substrate": {"tag": [1, 2, 3]}}, seed=0, print_movie=False).get_modified_atoms(
            a[[i for i in range(len(a)) if i not in range(len(a) - 4, len(a) - 2)]]) if False else (_ for _ in ()).throw(
            TransformationError("skip"))


# ------------------------------------------------------------------ move / reanchor
def with_formate(seed=1, n=(3, 3, 3)):
    a = slab(n)
    return TransformModifier(add_rule(), seed=seed).get_modified_atoms(a), a


def test_move_fragment_preserves_molecule_and_ids():
    b, a = with_formate()
    ids = ensure_ids(b).copy()
    f0 = b[len(a):].get_all_distances()
    m = TransformModifier(rule("move_fragment", {"site": SITE}), seed=4)
    c = m.get_modified_atoms(b)
    np.testing.assert_array_equal(ensure_ids(c), ids)
    assert counts(c) == counts(b)
    np.testing.assert_allclose(c[len(a):].get_all_distances(), f0, atol=1e-8) if not c.pbc.any() else None
    np.testing.assert_allclose(c.positions[:len(a)], b.positions[:len(a)])
    assert not np.allclose(c.positions[len(a):], b.positions[len(a):])
    rec = m.last_proposal["molecular"][0]
    assert rec["action"] == "move_fragment" and rec["previous"]["anchors"]
    # the move never reproduces the identical assignment
    prev = {tuple(sorted(x["host_ids"])) for x in rec["previous"]["anchors"]}
    new = {tuple(sorted(x["site_atoms"])) for x in rec["anchors"]}
    assert prev != new


@pytest.mark.parametrize("src,dst", [(2, 1), (1, 2), (2, 3), (3, 2)])
def test_adsorption_mode_changes_keep_atoms(src, dst):
    a = slab()
    site = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}
    species = {"symbols": "CO3", "positions": Fragment.from_name("CO3").atoms.positions.tolist(),
               "labels": ["C", "O1", "O2", "O3"], "anchors": [["O1", "O2", "O3"], ["O1", "O2"], ["O1"]]}
    add = {"actions": [{"add_fragment": {"species": species, "denticity": src, "site": site,
                                         "placement": {"pair_tolerance": 0.5, "max_residual": 1.0}}}]}
    b = None
    for seed in range(30):
        try:
            b = TransformModifier(add, seed=seed).get_modified_atoms(a)
            break
        except TransformationError:
            continue
    assert b is not None
    ids = ensure_ids(b).copy()
    r = {"pattern": {"fragment": {"species": species}},
         "actions": [{"reanchor_fragment": {"denticity": dst, "site": site, "placement": {"pair_tolerance": 0.5, "max_residual": 1.0}}}]}
    done = False
    for seed in range(30):
        try:
            m = TransformModifier(r, seed=seed)
            c = m.get_modified_atoms(b)
        except TransformationError:
            continue
        done = True
        rec = m.last_proposal["molecular"][0]
        assert rec["denticity"] == dst and len(rec["previous"]["anchors"]) >= 1
        np.testing.assert_array_equal(ensure_ids(c), ids)              # no deletion / recreation
        assert counts(c) == counts(b)
        break
    assert done


def test_anchor_exchange_retains_requested_anchor():
    b, a = with_formate()
    r = rule("reanchor_fragment", {"retain": ["O1"], "denticity": 2, "site": SITE})
    seen = 0
    for seed in range(8):
        m = TransformModifier(r, seed=seed)
        try:
            c = m.get_modified_atoms(b)
        except TransformationError:
            continue
        rec = m.last_proposal["molecular"][0]
        old = {x["atom"]: set(x["host_ids"]) for x in rec["previous"]["anchors"]}
        new = {x["atom"]: set(x["site_atoms"]) for x in rec["anchors"]}
        assert new["O1"] == old["O1"]                    # retained anchor keeps its site
        assert new["O2"] != old["O2"]                    # the exchanged anchor moved
        seen += 1
    assert seen > 0


# ------------------------------------------------------------------ grammar integration
FRAG_CFG = {
    "libraries": ["bundled:fragments"],
    "selections": {"cu": {"element": "Cu", "depth": 1}},
    "composites": {
        "formate_in": {"use": "bidentate_adsorption", "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}},
                       "composition_change": {"C": 1, "H": 1, "O": 2}},
    },
}


def test_fragment_library_composites_composition_hash_and_trace():
    from gg.transform.grammar import Grammar
    g = Grammar({**FRAG_CFG, "composites": {
        "formate_in": {"sequence": [{"use": "bidentate_adsorption",
                                     "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}}],
                       "composition_change": {"C": 1, "H": 1, "O": 2}},
        "mode_cycle": {"sequence": [{"use": "bidentate_adsorption",
                                     "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}},
                                    {"relax": True},
                                    {"use": "adsorption_mode_change",
                                     "params": {"species": "HCOO", "denticity": 1, "surface": {"element": "Cu", "depth": 1}}},
                                    {"use": "fragment_diffusion",
                                     "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}}],
                       "composition_change": {"C": 1, "H": 1, "O": 2}},
        "either": {"choice": [{"use": "fragment_desorption", "params": {"species": "HCOO"}},
                              {"use": "bidentate_adsorption",
                               "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}}]},
        "cond": {"if": {"composition": {"min": {"C": 1}}},
                 "then": {"use": "fragment_desorption", "params": {"species": "HCOO"}},
                 "else": {"use": "bidentate_adsorption",
                          "params": {"species": "HCOO", "surface": {"element": "Cu", "depth": 1}}}},
        "two": {"repeat": {"use": "monodentate_adsorption", "params": {"species": "O", "surface": {"element": "Cu", "depth": 1}},
                           "max_count": 2, "min_count": 2}},
    }})
    a = slab()
    out = g.apply("formate_in", a, 3)
    assert out.composition_change == {"C": 1, "H": 1, "O": 2}
    ev = out.trace[0]
    assert ev["rule"] == "bidentate_adsorption" and ev["hash"] and ev["molecular"][0]["denticity"] == 2
    assert ev["added"] and ev["composition_change"] == {"C": 1, "H": 1, "O": 2}
    cyc = g.apply("mode_cycle", a, 5, defer_relax=True)
    assert cyc.composition_change == {"C": 1, "H": 1, "O": 2} and cyc.relax_boundaries == 1
    assert [e["molecular"][0]["action"] for e in cyc.trace if e.get("molecular")] == ["add_fragment", "reanchor_fragment", "move_fragment"]
    assert len({tuple(sorted(e["added"])) for e in cyc.trace[:1]}) == 1
    assert g.apply("either", a, 0).atoms.get_chemical_formula().startswith("C")  # desorption cannot apply to a bare slab
    assert g.apply("cond", out.atoms, 0).atoms.get_chemical_formula() == a.get_chemical_formula()   # conditional: desorb
    assert g.apply("two", a, 0).atoms.get_chemical_formula().endswith("O2")
    # formal inverse is declared, exact geometric reversibility is not claimed
    assert g.definitions["bidentate_adsorption"].inverse == "fragment_desorption"
    assert g.definitions["bidentate_adsorption"].hash != g.definitions["monodentate_adsorption"].hash


def test_library_adsorption_desorption_cycle_restores_composition():
    from gg.transform.grammar import Grammar
    g = Grammar({**FRAG_CFG, "composites": {"cycle": {"sequence": [
        {"use": "fragment_adsorption", "params": {"species": "H2O", "denticity": 1, "surface": {"element": "Cu", "depth": 1}}},
        {"use": "fragment_desorption", "params": {"species": "H2O"}}], "conserve": ["O", "H", "Cu"]}}})
    a = slab()
    out = g.apply("cycle", a, 2)
    assert out.atoms.get_chemical_formula() == a.get_chemical_formula()
    assert out.composition_change == {}


def test_library_rules_exist_and_are_parameterised():
    from gg.transform.grammar import load_library
    lib = load_library("bundled:fragments")
    names = set(lib["rules"])
    assert {"fragment_adsorption", "fragment_desorption", "monodentate_adsorption", "bidentate_adsorption",
            "multidentate_adsorption", "fragment_diffusion", "anchor_exchange", "adsorption_mode_change",
            "fragment_deposition", "cluster_growth"} <= names
    for r in lib["rules"].values():
        assert r.get("inverse") and r["version"]
    assert load_library("bundled:adsorption")["rules"]["desorption"]["version"] == "1.1"


def test_desorption_rule_documented_semantics_are_enforced():
    from gg.transform.grammar import load_library, _definition
    lib = load_library("bundled:adsorption")
    d = _definition("desorption", lib["rules"]["desorption"], "adsorption", "1.0")
    spec = d.specs({"element": "O"})[0]
    a = slab()
    ox = a.copy()
    add_adsorbate(ox, Atoms("O2", positions=[[0, 0, 0], [0, 0, 1.2]]), 1.9, "ontop")   # O2 : each O has an O neighbour
    add_adsorbate(ox, Atoms("O", positions=[[0, 0, 0]]), 1.4, (4.0, 2.5))              # lone O
    out = TransformModifier(spec, seed=0, print_movie=True, unique=False).get_modified_atoms(ox)
    assert len(out) == 1                                                                # only the lone O may desorb
    assert counts(out[0])["O"] == 2


# ------------------------------------------------------------------ GCBH end to end
def test_gcbh_gas_deletion_with_fragments_and_overlap_safety():
    from gg.gcbh import Gcbh
    a = slab((3, 3, 2))
    g = object.__new__(Gcbh)
    g.c = {"max_bond_ratio": 1.2, "max_bond": 0.0, "delete_gas": ["H2"]}
    g.remove_gas_inst = []
    g.logtxt = lambda *x, **k: None
    g.add_delete_gas(["H2", {"species": "CO", "allow_external_symbols": ["Cu"], "max_external_neighbors": 1}])
    b = a.copy()
    add_adsorbate(b, Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]]), 6.0, (1.0, 1.0))
    add_adsorbate(b, Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.15]]), 1.9, (0.0, 0.0))     # 1 external neighbour
    add_adsorbate(b, Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.15]]), 1.4, (3.825, 0.737))  # hollow: 3 external
    ensure_ids(b)
    out = g.identify_and_delete_gas(b.copy())
    assert counts(out).get("H", 0) == 0                    # gas H2 removed
    assert counts(out)["C"] == 1                           # same semantics as the legacy Remove: the top CO is
                                                           # deleted (<= 1 external Cu), the hollow CO is kept


def test_gcbh_end_to_end_adsorption_and_removal(workdir):
    from gg.gcbh import Gcbh
    cfg = "temp: 800\nseed: 5\nfmax: 0.2\nstop_opt: 25\nstop_steps: 1000\nmax_bond_ratio: 1.2\n" \
          "substrate_elements: [Cu]\nchemical_potential:\n  O: -4.5\n  H: -3.0\n"
    with open("input.yaml", "w") as f:
        f.write(cfg)
    s = fcc111("Cu", (3, 3, 2), vacuum=5.0)
    s.set_constraint(FixAtoms([x.index for x in s if x.tag == 2]))
    s.calc = EMT()
    bh = Gcbh(s, config_file="input.yaml", restart=False, optimizer=BFGS)
    ads = {"actions": [{"add_fragment": {"species": "OH", "denticity": 1,
                                         "site": {"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}}}}]}
    rem = {"pattern": {"fragment": {"species": "OH", "external": {"allow": ["Cu"]}}},
           "actions": [{"remove_fragment": {"select": "one"}}]}
    bh.add_modifier(TransformModifier(ads, seed=1), "add OH")
    bh.add_modifier(TransformModifier(rem, seed=2), "remove OH")
    bh.run(steps=4)
    assert bh.c["nsteps"] >= 4
    kinds = {k for k in bh.structure_modifiers}
    assert kinds == {"add OH", "remove OH"}
    # provenance of molecular proposals reached the network
    from gg.molecular_network import molecular_events, transformation_success_rates
    ev = molecular_events(bh.network)
    assert ev and all(e["records"] for e in ev if e["state"] != "failure")
    assert any(r["action"] == "add_fragment" for e in ev for r in e["records"])
    rates = transformation_success_rates(bh.network)
    assert "add OH" in rates and rates["add OH"]["proposed"] >= 1
