"""Molecular dissociation, association, hydrogenation and proton transfer presets."""
import os
from collections import Counter
import numpy as np
import pytest
from ase import Atoms
from ase.build import add_adsorbate, fcc111
from ase.constraints import FixAtoms
from ase.io import read
from gg.config import PRESETS
from gg.selection import connectivity_graph
from gg.transform import TransformationError, TransformModifier

NAMED = {"substrate": {"element": "Cu"}, "adsorbate": {"not": "substrate"}}
MOLECULES = {
    "H2O": Atoms("OH2", positions=[[0, 0, 0], [0.76, 0, 0.59], [-0.76, 0, 0.59]]),
    "O2": Atoms("O2", positions=[[0, 0, 0], [1.21, 0, 0]]),
    "CO2": Atoms("CO2", positions=[[0, 0, 0], [1.16, 0, 0], [-1.16, 0, 0]]),
}


def cu_with(mol, height=2.2):
    s = fcc111("Cu", (4, 4, 3), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    add_adsorbate(s, MOLECULES[mol], height, "ontop")
    return s


def apply(rule, atoms, seed=0, named=NAMED):
    m = TransformModifier(rule, named=named)
    m.set_rng(np.random.default_rng(seed))
    return m.get_modified_atoms(atoms)


def bonded(atoms, a, b):
    return connectivity_graph(atoms).has_edge(a, b)


def components(atoms, named_ads=lambda s: s != "Cu"):
    g = connectivity_graph(atoms)
    ads = [i for i in range(len(atoms)) if named_ads(atoms[i].symbol)]
    sub = g.subgraph(ads)
    import networkx as nx  # pylint: disable=import-outside-toplevel
    return sorted("".join(sorted(atoms[i].symbol for i in c)) for c in nx.connected_components(sub))


@pytest.mark.parametrize("mol, bond, fragments", [
    ("H2O", ["O", "H"], ["H", "HO"]),
    ("O2", ["O", "O"], ["O", "O"]),
    ("CO2", ["C", "O"], ["CO", "O"]),
])
def test_dissociation_then_association_restores_the_molecule(mol, bond, fragments):
    s = cu_with(mol)
    assert len(components(s)) == 1
    d = apply(PRESETS["dissociate"](bond, select="adsorbate"), s)
    assert components(d) == fragments
    assert Counter(d.get_chemical_symbols()) == Counter(s.get_chemical_symbols())
    assert np.allclose(d.positions[:48], s.positions[:48])  # substrate untouched
    back = apply(PRESETS["associate"](bond, select="adsorbate", max_distance=4.5), d)
    assert len(components(back)) == 1


def test_dissociation_carries_the_whole_fragment():
    """OH split off H2O... and HO-CO: moving C carries the attached O (fragment) but not across O-C."""
    s = cu_with("CO2")
    # break C-O; with fragment the moving O takes nothing else, the CO stays intact
    d = apply(PRESETS["dissociate"](["O", "C"], select="adsorbate"), s)
    assert components(d) == ["CO", "O"]
    c = d.get_chemical_symbols().index("C")
    o_bonded = [n for n in connectivity_graph(d).neighbors(c) if d[n].symbol == "O"]
    assert len(o_bonded) == 1


def test_hydrogenation_and_dehydrogenation():
    s = cu_with("H2O")
    dh = apply(PRESETS["dehydrogenate"]("O", select="adsorbate"), s)
    assert components(dh) == ["H", "HO"]
    h = apply(PRESETS["hydrogenate"]("O", select="adsorbate", select_hydrogen="adsorbate"), dh)
    assert components(h) == ["HHO"]


def test_proton_transfer_on_hydroxylated_silica_alumina():
    path = os.path.join(os.path.dirname(__file__), "POSCAR_SiAl")
    a = read(path)
    named = {"substrate": {"not": {"element": "H"}}, "adsorbate": {"element": "H"}}
    rule = PRESETS["proton_transfer"]("O", "O", max_distance=3.2)
    out = apply(rule, a, named=named)
    assert Counter(out.get_chemical_symbols()) == Counter(a.get_chemical_symbols())
    moved = np.flatnonzero(np.linalg.norm(out.positions - a.positions, axis=1) > 1e-8)
    assert len(moved) == 1 and out[moved[0]].symbol == "H"
    g = connectivity_graph(out)
    o_nbrs = [n for n in g.neighbors(moved[0]) if out[n].symbol == "O"]
    assert len(o_nbrs) == 1 and not connectivity_graph(a).has_edge(moved[0], o_nbrs[0])
    # deterministic for a given seed
    again = apply(rule, a, named=named)
    assert np.array_equal(again.positions, out.positions)


def test_no_partner_in_range_is_invalid():
    s = cu_with("O2")
    with pytest.raises(TransformationError):
        apply(PRESETS["associate"](["O", "O"], select="adsorbate"), s)  # already bonded: no match
    with pytest.raises(TransformationError):
        apply(PRESETS["proton_transfer"](), s)  # no H at all
