"""Adsorption through the unified engine (replacement of the retired ``Add`` / ``AddBi`` tests).

Counts are regression values of 0.9 recorded on these structures. They differ from the retired implementation
(24 CO / 7 formate / 10 H2O candidates) because site generation, adsorption heights and the contact rule differ;
the differences are analysed in ``docs/source/molecular_placement.rst`` and ``test_fragment_legacy_parity.py``.
"""
import os
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.io import read
from gg.modifiers import ModifierAdder
from gg.transform import adsorb

AU = {"element": "Au", "depth": 1}


@pytest.fixture
def slab_with_multiple_co():
    slab = fcc111("Au", size=(3, 3, 4), vacuum=10.0)
    top = [a.index for a in slab if a.tag == 1]
    slab[top[3]].symbol = "Cu"
    for i in top[:2]:
        add_adsorbate(slab, Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.1]]), height=2.0, position=slab[i].position[:2])
    return slab


@pytest.fixture
def slab_with_si_alumina():
    return read(os.path.join(os.path.dirname(os.path.abspath(__file__)), "POSCAR_SiAl"))


def test_add_CO(slab_with_multiple_co):
    raw = adsorb("CO", 1, [1, 2, 3], AU, print_movie=True, unique=False).get_modified_atoms(slab_with_multiple_co)
    uniq = adsorb("CO", 1, [1, 2, 3], AU, print_movie=True, unique=True).get_modified_atoms(slab_with_multiple_co)
    assert isinstance(uniq, list) and len(raw) == 23 and 1 < len(uniq) <= len(raw)
    for s in raw:
        assert len(s) == len(slab_with_multiple_co) + 2


def test_add_CO_subgraphs_method(slab_with_multiple_co):
    m = adsorb("CO", 1, [1, 2, 3], AU, print_movie=True, unique=True)
    assert 1 < len(m.get_modified_atoms(slab_with_multiple_co)) <= 23


def test_add_formate(slab_with_multiple_co):
    mono = adsorb("HCOO", 1, [1], AU, print_movie=True, unique=True).get_modified_atoms(slab_with_multiple_co)
    bi = adsorb("HCOO", 2, [1], AU, print_movie=True, unique=True).get_modified_atoms(slab_with_multiple_co)
    assert (len(mono), len(bi)) == (4, 7)
    for s in bi:
        assert len(s) == len(slab_with_multiple_co) + 4


def test_add_H2O_dissociatively(slab_with_si_alumina):
    add_oh = adsorb("OH", 1, [1], {"element": ["Al", "Si"], "depth": 1}, print_movie=True, unique=True)
    add_h = adsorb("H", 1, [1], {"element": "O", "depth": 1}, print_movie=True, unique=True)
    both = ModifierAdder([add_oh, add_h], print_movie=True, unique=True).get_modified_atoms(slab_with_si_alumina)
    assert len(both) == 33
    assert all(len(s) == len(slab_with_si_alumina) + 3 for s in both)
