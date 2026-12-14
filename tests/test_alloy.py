"""Alloy segregation / ordering and surface <-> subsurface migration presets."""
from collections import Counter
import numpy as np
import pytest
from ase.build import add_adsorbate, fcc111
from ase.cluster import Octahedron
from ase.constraints import FixAtoms
from gg.config import PRESETS
from gg.selection import select
from gg.transform import TransformModifier

NAMED = {"substrate": {"element": ["Cu", "Zn"]}, "adsorbate": {"not": "substrate"}}


def cuzn():
    s = fcc111("Cu", (3, 3, 4), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 4]))
    for i in (19, 22, 25, 10):  # Zn in the subsurface (tag 2) and in the bulk (tag 3)
        s[i].symbol = "Zn"
    return s


def apply(rule, atoms, seed=0, named=NAMED):
    m = TransformModifier(rule, named=named)
    m.set_rng(np.random.default_rng(seed))
    return m.get_modified_atoms(atoms)


def zn_layers(atoms):
    return Counter(int(atoms[i].tag) for i in range(len(atoms)) if atoms[i].symbol == "Zn")


def test_surface_subsurface_segregation_both_directions():
    s = cuzn()
    seen = set()
    for seed in range(6):
        out = apply(PRESETS["segregation"]("Zn", "Cu", depth=[1, 2]), s, seed)
        assert Counter(out.get_chemical_symbols()) == Counter(s.get_chemical_symbols())
        # positions are swapped, tags travel with the atoms; recompute the region geometrically
        top = set(select(out, {"surface": "substrate"}, NAMED))
        seen.add(sum(out[i].symbol == "Zn" for i in top))
    assert seen == {1}  # starting with 0 surface Zn, one exchange brings exactly one up
    up = apply(PRESETS["segregation"]("Zn", "Cu", depth=[1, 2]), s, 0)
    counts = set()
    for seed in range(12):  # from one surface Zn both directions (anti-segregation and more) occur
        back = apply(PRESETS["segregation"]("Zn", "Cu", depth=[1, 2]), up, seed)
        counts.add(sum(back[i].symbol == "Zn" for i in select(back, {"surface": "substrate"}, NAMED)))
    assert counts == {0, 2}


def test_surface_bulk_exchange_and_constraints():
    s = cuzn()
    out = apply(PRESETS["segregation"]("Zn", "Cu", depth=[1, {"min": 3}]), s, 2)
    assert np.allclose(out.positions[s.constraints[0].index], s.positions[s.constraints[0].index])
    assert Counter(out.get_chemical_symbols()) == Counter(s.get_chemical_symbols())


def test_multi_pair_exchange_and_nonlocal_dopant_hop():
    s = cuzn()
    out = apply(PRESETS["exchange"]("Zn", "Cu", region_a={"subsurface": "substrate"},
                                    region_b={"surface": "substrate"}, pairs=2, both_directions=False), s)
    assert sum(out[i].symbol == "Zn" for i in select(out, {"surface": "substrate"}, NAMED)) == 2
    hop = apply(PRESETS["dopant_redistribution"]("Zn", "Cu", select={"not": {"constrained": True}},
                                                 min_distance=4.0), s)
    moved = np.flatnonzero(np.linalg.norm(hop.positions - s.positions, axis=1) > 1e-8)
    assert len(moved) == 2 and hop.get_distance(*moved, mic=True) >= 4.0


def test_grand_canonical_composition_change():
    s = cuzn()
    out = apply(PRESETS["composition_change"](["Cu", "Zn"], select={"surface": "substrate"}), s)
    assert len(out) == len(s) and Counter(out.get_chemical_symbols()) != Counter(s.get_chemical_symbols())


def test_chemical_ordering_of_a_bimetallic_particle_stays_inside_the_particle():
    p = Octahedron("Pt", 4)
    for i in range(0, len(p), 3):
        p[i].symbol = "Au"
    named = {"substrate": "all"}
    shell = {"depth": {"value": 1, "within": "all", "direction": "radial"}}
    out = apply(PRESETS["chemical_ordering"](["Pt", "Au"], select=shell), p, named=named)
    moved = np.flatnonzero(np.linalg.norm(out.positions - p.positions, axis=1) > 1e-8)
    assert len(moved) == 2 and set(moved) <= set(select(p, shell, named))


def test_oxygen_surface_to_subsurface_and_back():
    s = fcc111("Cu", (3, 3, 4), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 4]))
    add_adsorbate(s, "O", 1.2, "fcc")
    named = {"substrate": {"element": "Cu"}, "adsorbate": {"not": "substrate"}}
    down = apply(PRESETS["surface_to_subsurface"]("O", select="adsorbate", host="substrate"), s, named=named)
    o = down.get_chemical_symbols().index("O")
    assert down.positions[o, 2] < s.positions[:36, 2].max()
    up = apply(PRESETS["subsurface_to_surface"]("O", select="adsorbate"), down, named=named)
    assert up.positions[o, 2] > s.positions[:36, 2].max()
    assert np.allclose(up.positions[:36], s.positions[:36])
