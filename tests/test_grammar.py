"""Composable graph grammar: operators, label propagation, conflicts, conservation, rollback, bounds."""
import numpy as np
import pytest
from ase.build import fcc111
from gg.transform.engine import TransformationError
from gg.transform.grammar import Grammar, GrammarError, GrammarModifier

BUNDLED = ["bundled:" + n for n in ("adsorption", "molecular", "defects", "alloy", "reconstruction")]

LOCAL = {
    "selections": {"top": {"surface": {"element": "Cu"}}},
    "rules": {
        "add_O": {"version": "2", "parameters": {"el": {"default": "O"}}, "inverse": "remove_O",
                  "rule": {"actions": [{"add": {"element": "${el}", "label": "X",
                                                "to": {"type": "adsorption", "surface": "top"}}}]}},
        "remove_O": {"preset": "vacancy", "element": "O", "inverse": "add_O"},
        "H_on_O": {"rule": {"pattern": {"atoms": {"A": {"element": "O"}}},
                            "actions": [{"add": {"element": "H", "label": "H",
                                                 "to": {"type": "adsorption", "surface": "top",
                                                        "near": {"atom": "A", "max": 3.5}}}}]}},
        "swap_CuZn": {"preset": "antisite", "element_a": "Cu", "element_b": "Zn", "inverse": "self"},
    },
    "composites": {
        "hydroxyl": {"sequence": ["add_O", {"rule": "H_on_O", "bind": {"A": "X"}}],
                     "composition_change": {"O": 1, "H": 1}},
        "three_O": {"repeat": {"use": "add_O", "max_count": 3, "min_count": 3}},
        "two_independent": {"parallel": ["add_O", "add_O"]},
        "round_trip": {"sequence": ["add_O", {"inverse": "add_O"}], "conserve": ["O"]},
        "with_relax": {"sequence": ["add_O", {"relax": True}, "add_O"]},
        "either": {"choice": ["remove_O", "add_O"]},
        "cond": {"if": {"composition": {"min": {"O": 1}}}, "then": "remove_O", "else": "add_O"},
        "nested": {"sequence": ["hydroxyl", "add_O"]},
    },
}


@pytest.fixture
def slab():
    s = fcc111("Cu", (3, 3, 3), vacuum=7.0)
    s.set_tags([1] * len(s))
    return s


@pytest.fixture
def g():
    return Grammar(LOCAL)


def test_sequence_binds_labels_between_rules(g, slab):
    out = g.apply("hydroxyl", slab, 1)
    assert out.rules == ["add_O", "H_on_O"]
    o_id = out.trace[0]["added"][0]
    assert out.trace[1]["match"]["A"] == o_id  # the H was placed next to the O added before
    assert out.composition_change == {"H": 1, "O": 1}


@pytest.mark.parametrize("name,formula", [("three_O", "Cu27O3"), ("two_independent", "Cu27O2"),
                                          ("round_trip", "Cu27"), ("nested", "HCu27O2")])
def test_operators(g, slab, name, formula):
    assert g.apply(name, slab, 3).atoms.get_chemical_formula() == formula


def test_choice_and_conditional(g, slab):
    assert g.apply("either", slab, 0).atoms.get_chemical_formula() == "Cu27O"  # remove_O cannot apply
    one = g.apply("add_O", slab, 0).atoms
    assert g.apply("cond", one, 0).atoms.get_chemical_formula() == "Cu27"
    assert g.apply("cond", slab, 0).atoms.get_chemical_formula() == "Cu27O"


def test_failed_composite_leaves_parent_untouched(slab):
    bad = Grammar({**LOCAL, "composites": {"bad": {"sequence": ["add_O", "add_O"], "composition_change": {"O": 5}}}})
    before = slab.copy()
    with pytest.raises(TransformationError):
        bad.apply("bad", slab, 0)
    assert len(slab) == len(before) and np.allclose(slab.positions, before.positions)


def test_conservation_law_rejects(slab):
    gr = Grammar({**LOCAL, "composites": {"c": {"sequence": ["add_O"], "conserve": ["O"]}}})
    with pytest.raises(TransformationError, match="not conserved"):
        gr.apply("c", slab, 0)


def test_parallel_conflict_detection(slab):
    from ase.build import fcc111 as f
    s = f("Cu", (2, 1, 1), vacuum=6)
    s.symbols[1] = "Zn"  # a single Cu-Zn pair: two swaps must touch the same atoms
    gr = Grammar({**LOCAL, "composites": {"p": {"parallel": ["swap_CuZn", "swap_CuZn"], "attempts": 3}}})
    with pytest.raises(TransformationError, match="conflict"):
        gr.apply("p", s, 0)


def test_relax_boundaries(g, slab):
    with pytest.raises(GrammarError, match="relaxer"):
        g.apply("with_relax", slab, 0)
    out = g.apply("with_relax", slab, 0, defer_relax=True)
    assert out.trace[1] == {"op": "relax", "status": "deferred"}
    calls = []

    def relax(a):
        calls.append(len(a))
        return a.copy()

    out = g.apply("with_relax", slab, 0, relax=relax)
    assert calls == [len(slab) + 1] and out.relax_boundaries == 1
    assert g.step("with_relax").needs_relax and not g.step("hydroxyl").needs_relax


def test_recursion_and_unknown_names():
    with pytest.raises(GrammarError, match="recursive"):
        Grammar({**LOCAL, "composites": {"x": ["y"], "y": {"sequence": ["x"]}}})
    with pytest.raises(GrammarError, match="unknown"):
        Grammar({**LOCAL, "composites": {"x": ["nope"]}})
    with pytest.raises(GrammarError, match="max_count"):
        Grammar({**LOCAL, "composites": {"x": {"repeat": {"use": "add_O"}}}})
    with pytest.raises(GrammarError, match="no inverse"):
        Grammar({**LOCAL, "composites": {"x": {"inverse": "H_on_O"}}})


def test_bounded_execution(slab):
    gr = Grammar({**LOCAL, "composites": {"many": {"repeat": {"use": "add_O", "max_count": 50, "min_count": 50}}}},
                 max_applications=5)
    with pytest.raises(TransformationError, match="bound"):
        gr.apply("many", slab, 0)


def test_parameters_versions_and_hashes(g, slab):
    d = g.describe("add_O")
    assert d["version"] == "2" and len(d["hash"]) == 16 and d["inverse"] == "remove_O"
    out = g.apply("add_O", slab, 0, params={"el": "N"})
    assert out.atoms.get_chemical_formula() == "Cu27N" and out.trace[0]["params"] == {"el": "N"}
    other = Grammar({**LOCAL, "rules": {**LOCAL["rules"], "add_O": {**LOCAL["rules"]["add_O"], "version": "3"}}})
    assert other.hash_of("add_O") != g.hash_of("add_O") and other.hash_of("hydroxyl") != g.hash_of("hydroxyl")
    with pytest.raises(GrammarError, match="unknown parameters"):
        g.rule_step("add_O", {"bogus": 1})


def test_bundled_libraries_compose(slab):
    gr = Grammar({"libraries": BUNDLED, "composites": {"ox": {"sequence": [
        {"rule": "adsorption", "params": {"element": "O"}},
        {"rule": "substitution", "params": {"element": "Cu", "new_element": "Zn", "select": {"surface": "all"}}}]}}})
    assert gr.validate() == []
    assert {lib["name"] for lib in gr.libraries} >= {"adsorption", "molecular", "defects", "alloy", "reconstruction"}
    out = gr.apply("ox", slab, 0)
    assert out.composition_change == {"Cu": -1, "O": 1, "Zn": 1}
    sub = gr.rule_step("substitution", {"element": "Cu", "new_element": "Zn"})
    assert all(r.deterministic for r in sub.rules)


def test_grammar_modifier_in_config(slab, tmp_path):
    from gg.config import build_modifiers

    cfg = {"graph": {"max_bond_ratio": 1.2}, "grammar": LOCAL, "modifiers": {"oh": {"grammar": "hydroxyl", "weight": 2}}}
    mods = build_modifiers(cfg)
    mod = mods["oh"]
    assert isinstance(mod, GrammarModifier) and mod.weight == 2
    out = mod.get_modified_atoms(slab)
    assert out.get_chemical_formula() == "HCu27O" and len(mod.last_proposal["trace"]) == 2
