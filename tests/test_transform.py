"""Declarative transformation engine: patterns, actions, validation, YAML, Gcbh integration."""
import os
import numpy as np
import pytest
from ase import Atoms
from ase.build import add_adsorbate, fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from gg.config import apply_modifier, build_modifiers
from gg.modifiers import ModifierAdder
from gg.selection import Context, connectivity_graph, ensure_ids
from gg.transform import Pattern, Rule, TransformationError, TransformModifier

NAMED = {"substrate": {"tag": {"min": 1}}, "adsorbate": {"not": "substrate"}}
WATER = Atoms("OH2", positions=[[0, 0, 0], [0.76, 0, 0.59], [-0.76, 0, 0.59]])


def cu(size=(4, 4, 3)):
    s = fcc111("Cu", size=size, vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == size[2]]))
    return s


@pytest.fixture
def wet():
    s = cu()
    add_adsorbate(s, WATER, 2.2, "ontop")
    s[-3].tag = s[-2].tag = s[-1].tag = -1
    return s


def mod(rule, seed=0, **kw):
    m = TransformModifier(rule, named=NAMED, **kw)
    m.set_rng(np.random.default_rng(seed))
    return m


DISSOCIATE = {
    "name": "H2O -> OH + H",
    "pattern": {"atoms": {"O": "O", "H1": "H", "H2": "H"}, "bonds": [["O", "H1"], ["O", "H2"]]},
    "actions": [{"move": {"atom": "H1", "to": {"type": "adsorption", "near": {"atom": "O", "max": 4.0}}}}],
    "expect": {"not_bonded": [["O", "H1"]], "bonded": [["O", "H2"]]},
    "composition": {"conserve": True},
}
ASSOCIATE = {
    "name": "OH + H -> H2O",
    "pattern": {"atoms": {"O": "O", "H1": "H", "H2": "H"}, "bonds": [["O", "H1"]],
                "not_bonded": [["O", "H2"]], "distances": [["O", "H2", None, 4.5]]},
    "actions": [{"bond": {"atom": "H2", "to": "O"}}],
    "expect": {"bonded": [["O", "H2"]]},
}


# ----------------------------------------------------------------------------- patterns
def test_pattern_matching_bonds_nonbonds_and_distances(wet):
    ctx = Context(wet, named=NAMED)
    water = Pattern({"atoms": {"O": "O", "H1": "H", "H2": "H"}, "bonds": [["O", "H1"], ["O", "H2"]]})
    assert len(list(water.iter_matches(ctx))) == 2  # two label orders of the same molecule
    water_u = Pattern({**water.spec, "unique": True})
    assert len(list(water_u.iter_matches(ctx))) == 1
    hh = Pattern({"atoms": {"A": "H", "B": "H"}, "bonds": [["A", "B"]]})
    assert list(hh.iter_matches(ctx)) == []
    o_cu = Pattern({"atoms": {"O": "O", "M": {"element": "Cu", "surface": "substrate"}},
                    "not_bonded": [["O", "M"]], "distances": [["O", "M", None, 3.5]]})
    got = list(o_cu.iter_matches(ctx))
    assert got and all(2.4 < ctx.distances[m["O"], m["M"]] <= 3.5 for m in got)
    with pytest.raises(ValueError):
        Pattern({"atoms": {"O": "O"}, "bonds": [["O", "X"]]})


def test_randomised_search_finds_the_same_matches(wet):
    ctx = Context(wet, named=NAMED)
    p = Pattern({"atoms": {"M": {"surface": "substrate"}, "N": {"surface": "substrate"}}, "bonds": [["M", "N"]]})
    plain = sorted(tuple(m.values()) for m in p.iter_matches(ctx))
    shuffled = sorted(tuple(m.values()) for m in p.iter_matches(ctx, np.random.default_rng(1)))
    assert plain == shuffled and len(plain) == 16 * 6


# ----------------------------------------------------------------------------- actions
def test_dissociation_and_association_roundtrip(wet):
    out = mod(DISSOCIATE).get_modified_atoms(wet)
    g = connectivity_graph(out)
    o = out.get_chemical_symbols().index("O")
    assert sorted(out.get_chemical_symbols()) == sorted(wet.get_chemical_symbols())
    assert sum(out[n].symbol == "H" for n in g.neighbors(o)) == 1
    back = mod(ASSOCIATE).get_modified_atoms(out)
    g = connectivity_graph(back)
    assert sum(back[n].symbol == "H" for n in g.neighbors(o)) == 2


def test_unaffected_atoms_constraints_tags_and_ids_are_preserved(wet):
    ensure_ids(wet)
    out = mod(DISSOCIATE).get_modified_atoms(wet)
    assert np.allclose(out.positions[:-3], wet.positions[:-3])
    assert np.array_equal(out.get_tags(), wet.get_tags())
    assert np.array_equal(out.arrays["gg_id"], wet.arrays["gg_id"])
    assert out.constraints[0].index.tolist() == wet.constraints[0].index.tolist()
    removed = mod({"pattern": {"atoms": {"M": {"element": "Cu", "surface": "substrate"}}},
                   "actions": [{"remove": ["M"]}]}).get_modified_atoms(wet)
    # FixAtoms indices still point at the same (bottom-layer) atoms after a deletion
    fixed = removed.constraints[0].index
    assert np.allclose(removed.positions[fixed], wet.positions[wet.constraints[0].index])
    assert set(removed.arrays["gg_id"]) < set(wet.arrays["gg_id"])


@pytest.mark.parametrize("action, check", [
    ({"replace": {"M": "Zn"}}, lambda a, b: a.get_chemical_symbols().count("Zn") == 1),
    ({"remove": ["M"]}, lambda a, b: len(a) == len(b) - 1),
    ({"displace": {"atoms": ["M"], "vector": [0, 0, 0.3]}}, lambda a, b: len(a) == len(b)),
    ({"add": {"element": "O", "to": {"type": "adsorption", "coordination": [3]}}},
     lambda a, b: a.get_chemical_symbols().count("O") == 2),
])
def test_elementary_actions(wet, action, check):
    rule = {"pattern": {"atoms": {"M": {"element": "Cu", "surface": "substrate"}}}, "actions": [action]}
    out = mod(rule).get_modified_atoms(wet)
    assert check(out, wet)
    assert np.allclose(out.positions[:16], wet.positions[:16])  # fixed bottom layer untouched


def test_swap_exchanges_positions_and_needs_different_elements(wet):
    s = wet.copy()
    s[40].symbol = "Zn"
    rule = {"pattern": {"atoms": {"A": "Zn", "B": {"element": "Cu", "surface": "substrate"}},
                        "bonds": [["A", "B"]]}, "actions": [{"swap": ["A", "B"]}],
            "composition": {"conserve": True}}
    out = mod(rule).get_modified_atoms(s)
    zn = out.get_chemical_symbols().index("Zn")
    assert not np.allclose(out.positions[zn], s.positions[40])
    same = {"pattern": {"atoms": {"A": "Zn", "B": "Zn"}}, "actions": [{"swap": ["A", "B"]}]}
    s[41].symbol = "Zn"
    with pytest.raises(TransformationError):
        mod(same).get_modified_atoms(s)


# ----------------------------------------------------------------------------- validation
def test_invalid_candidates_are_rejected(wet):
    protected = {"pattern": {"atoms": {"M": {"constrained": True}}}, "actions": [{"remove": ["M"]}]}
    with pytest.raises(TransformationError, match="protected"):
        mod(protected).get_modified_atoms(wet)
    overlap = {"pattern": {"atoms": {"O": "O"}}, "actions": [{"displace": {"atoms": ["O"], "vector": [0, 0, -2.0]}}]}
    with pytest.raises(TransformationError, match="overlap"):
        mod(overlap).get_modified_atoms(wet)
    window = {"pattern": {"atoms": {"O": "O"}}, "actions": [{"remove": ["O"]}], "composition": {"min": {"O": 1}}}
    with pytest.raises(TransformationError, match="fewer"):
        mod(window).get_modified_atoms(wet)
    with pytest.raises(TransformationError, match="pattern not found"):
        mod({"pattern": {"atoms": {"X": "Pt"}}, "actions": [{"remove": ["X"]}]}).get_modified_atoms(wet)
    reservoir = {"pattern": {"atoms": {"H": "H"}}, "actions": [{"remove": ["H"]}],
                 "chemical_potential": {"H2O": -14.0}, "substrate_elements": ["Cu"]}
    with pytest.raises(TransformationError, match="reservoir"):  # OH is not made of H2O units
        mod(reservoir).get_modified_atoms(wet)
    bad_expect = {**DISSOCIATE, "expect": {"bonded": [["O", "H1"]]}}
    with pytest.raises(TransformationError, match="expected"):
        mod(bad_expect).get_modified_atoms(wet)
    with pytest.raises(ValueError):
        Rule({"pattern": {"atoms": {"O": "O"}}, "actions": [{"explode": ["O"]}]})


def test_periodic_placement_across_the_cell_boundary():
    s = cu((2, 2, 3))
    add_adsorbate(s, "O", 1.2, "fcc")
    s[-1].tag = -1
    s.positions[-1, :2] = s.cell[0, :2] * 0.98 + s.cell[1, :2] * 0.98  # O sits at the cell corner
    rule = {"pattern": {"atoms": {"O": "O"}}, "actions": [{"add": {"element": "H", "label": "H",
            "to": {"type": "adsorption", "near": {"atom": "O", "max": 3.2}}}}],
            "expect": {"not_bonded": [["O", "H"]]}}
    out = mod(rule).get_modified_atoms(s)
    d = out.get_distance(len(out) - 2, len(out) - 1, mic=True)
    assert 1.4 < d <= 3.2  # found through the periodic image
    assert np.all(out.get_scaled_positions()[:, :2] < 1.0 + 1e-9)


def test_seeded_execution_is_deterministic(wet):
    a = mod([DISSOCIATE], seed=5).get_modified_atoms(wet)
    b = mod([DISSOCIATE], seed=5).get_modified_atoms(wet)
    assert np.array_equal(a.positions, b.positions)


def test_forward_and_reverse_and_print_movie(wet):
    m = mod([DISSOCIATE, ASSOCIATE])
    out = m.get_modified_atoms(wet)  # only the forward rule applies to intact water
    back = m.get_modified_atoms(out)  # ... and only the reverse rule to OH + H
    o = back.get_chemical_symbols().index("O")
    assert sum(back[n].symbol == "H" for n in connectivity_graph(back).neighbors(o)) == 2
    movie = TransformModifier(DISSOCIATE, named=NAMED, print_movie=True, unique=False).get_modified_atoms(wet)
    assert len(movie) >= 2 and m.graph_filter
    shake = TransformModifier({"pattern": {"atoms": {"O": "O"}},
                               "actions": [{"displace": {"atoms": ["O"], "vector": {"random": [0.1] * 3}}}]})
    assert not shake.graph_filter


# ----------------------------------------------------------------------------- YAML / integration
YAML = """
graph: {max_bond_ratio: 1.2}
selections:
  substrate: {tag: {min: 1}}
  adsorbate: {not: substrate}
modifiers:
  water:
    weight: 2.0
    rule:
      pattern: {atoms: {O: O, H1: H, H2: H}, bonds: [[O, H1], [O, H2]]}
      actions: [{move: {atom: H1, to: {type: adsorption, near: {atom: O, max: 4.0}}}}]
    reverse:
      pattern: {atoms: {O: O, H1: H, H2: H}, bonds: [[O, H1]], not_bonded: [[O, H2]], distances: [[O, H2, null, 4.5]]}
      actions: [{bond: {atom: H2, to: O}}]
  add_O:
    preset: add_fragment
    species: O
    denticity: 1
    coordination: [3]
    surface: {element: Cu, depth: 1}
  both:
    type: ModifierAdder
    modifiers: [add_O, water]
"""


def test_yaml_builds_transformations_and_historical_modifiers(tmp_path, wet):
    path = tmp_path / "mods.yaml"
    path.write_text(YAML)
    mods = build_modifiers(str(path))
    assert list(mods) == ["water", "add_O", "both"]
    assert isinstance(mods["water"], TransformModifier) and len(mods["water"].rules) == 2
    assert mods["water"].weight == 2.0 and isinstance(mods["both"], ModifierAdder)
    out = apply_modifier(wet, mods["both"], n=2, seed=3)
    assert len(out) == 2 and all(a.get_chemical_symbols().count("O") == 2 for a in out)


def test_gcbh_runs_and_restarts_with_yaml_modifiers(tmp_path, monkeypatch):
    from gg.gcbh import Gcbh  # pylint: disable=import-outside-toplevel

    monkeypatch.chdir(tmp_path)
    (tmp_path / "mods.yaml").write_text(YAML)
    cfg = ("temp: 800\nseed: 7\nfmax: 0.2\nstop_opt: 30\nstop_steps: 100\nmax_bond_ratio: 1.2\n"
           "substrate_elements: [Cu]\nchemical_potential: {O: -4.5, H: -3.0}\nmodifiers: mods.yaml\n")
    (tmp_path / "input.yaml").write_text(cfg)

    def run(restart, steps, where):
        os.makedirs(where, exist_ok=True)
        os.chdir(where)
        s = cu((3, 3, 2))
        add_adsorbate(s, WATER, 2.2, "ontop")
        s[-3].tag = s[-2].tag = s[-1].tag = -1
        s.calc = EMT()
        bh = Gcbh(s, config_file="../input.yaml", restart=restart)
        bh.run(steps)
        os.chdir("..")
        return bh.c["nsteps"], round(bh.c["fe"], 8), np.round(bh.atoms.positions, 6).tolist()

    full = run(False, 4, "a")
    run(False, 2, "b")
    assert run(True, 2, "b") == full


def test_repeat_applies_the_rule_several_times(wet):
    rule = {"pattern": {"atoms": {"M": {"element": "Cu", "surface": "substrate"}}},
            "actions": [{"replace": {"M": "Zn"}}], "repeat": 3}
    out = mod(rule).get_modified_atoms(wet)
    assert out.get_chemical_symbols().count("Zn") == 3
    rng_rule = {**rule, "repeat": [1, 2]}
    counts = {mod(rng_rule, seed=s).get_modified_atoms(wet).get_chemical_symbols().count("Zn") for s in range(8)}
    assert counts == {1, 2}
