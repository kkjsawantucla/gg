"""Moves migrated from the retired ``gg.modifiers`` package (replace, swap, cluster moves, composition)."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from gg.selection import ensure_ids
from gg.transform import (replace, swap, rattle, cluster_translate, cluster_rotate, compose, adsorb, desorb,
                          TransformModifier)
from gg.transform.engine import TransformationError


def slab():
    s = fcc111("Cu", (3, 3, 3), vacuum=8, a=3.61)
    s.set_constraint(FixAtoms([i for i, t in enumerate(s.get_tags()) if t > 2]))
    return s


def test_replace_molecule_is_centred_keeps_tags_and_reports_ids():
    s = slab()
    add_adsorbate(s, Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.15]]), 1.9, "ontop")
    s.set_tags(list(s.get_tags()[:-2]) + [-1, -1])
    ensure_ids(s)
    m = replace("CO", "OH", seed=0)
    out = m.get_modified_atoms(s)
    assert out.get_chemical_symbols().count("O") == 1 and out.get_chemical_symbols().count("H") == 1
    assert out.get_chemical_symbols().count("C") == 0 and len(out) == len(s)
    assert out.get_tags()[-2:].tolist() == [-1, -1]
    old_c = s.positions[-2:].mean(axis=0)
    assert np.allclose(out.positions[-2:].mean(axis=0), old_c, atol=1e-6)
    rec = m.last_proposal["molecular"][0]
    assert rec["action"] == "replace_fragment" and rec["composition"] == {"O": 1, "H": 1}


def test_atom_replacement_keeps_the_persistent_id():
    s = slab()
    ids = ensure_ids(s).copy()
    out = replace("Cu", "Zn", select={"depth": 1}, seed=1).get_modified_atoms(s)
    assert (out.numbers != s.numbers).sum() == 1
    np.testing.assert_array_equal(ensure_ids(out), ids)


def test_swap_exchanges_elements_conserves_composition_and_indices_option():
    s = slab()
    s[9].symbol = "Zn"
    m = swap(["Cu", "Zn"], select="all", seed=2)
    out = m.get_modified_atoms(s)
    assert sorted(out.get_chemical_symbols()) == sorted(s.get_chemical_symbols())
    assert not np.array_equal(out.numbers, s.numbers) or not np.allclose(out.positions, s.positions)
    one = swap(indices=[9, 10], seed=0).get_modified_atoms(s)
    assert {one[9].symbol, one[10].symbol} == {"Cu", "Zn"}
    with pytest.raises(ValueError):
        swap(["Cu"])
    with pytest.raises(TransformationError):
        swap(indices=[10, 11], seed=0).get_modified_atoms(s)    # same element: nothing to exchange


def test_cluster_moves_move_only_the_cluster_and_are_reproducible():
    s = fcc111("Au", (4, 4, 2), vacuum=8)
    s.set_constraint(FixAtoms(range(16)))
    cl = Atoms("Cu4", positions=[[0, 0, 0], [2.5, 0, 0], [1.25, 2.1, 0], [1.25, 0.7, 2.0]])
    cl.positions += s.positions[16:].mean(axis=0) + [0, 0, 2.3]
    s += cl
    s.set_tags([0] * 32 + [-1] * 4)
    for mod in (cluster_translate({"tag": -1}, max_displace=0.5, seed=4, contact_error=0.5),
                cluster_rotate({"tag": -1}, max_angle=45, rotate_vector=(0, 0, 1), seed=4, contact_error=0.5)):
        a, b = mod.get_modified_atoms(s), type(mod)(mod.rules, named=mod.named, seed=4).get_modified_atoms(s)
        assert np.allclose(a.positions, b.positions)
        assert np.allclose(a.positions[:32], s.positions[:32])
        assert not np.allclose(a.positions[32:], s.positions[32:])
    movie = cluster_translate({"tag": -1}, max_displace=0.5, nmovie=3, contact_error=0.5, print_movie=True,
                              unique=False).get_modified_atoms(s)
    assert len(movie) == 3


def test_stagnation_scaling_does_not_change_the_rule_hash():
    m = rattle(0.05)
    h = m.rules[0].hash
    m.stdev = 0.15
    assert m.stdev == pytest.approx(0.15) and m.rules[0].hash == h
    assert not hasattr(desorb("O"), "stdev")


def test_compose_runs_stages_in_sequence_and_draws_reproducibly():
    s = slab()
    surf = {"element": "Cu", "depth": 1}
    c = compose([adsorb("OH", 1, [1], surf), rattle(0.02)], seed=3)
    a, b = c.get_modified_atoms(s), compose([adsorb("OH", 1, [1], surf), rattle(0.02)], seed=3).get_modified_atoms(s)
    assert len(a) == len(s) + 2 and np.allclose(a.positions, b.positions)
    assert c.graph_filter is True and compose([rattle(0.02), rattle(0.1)]).graph_filter is False
