"""Void / vacancy site detection and defect presets (gg.transform.voids, gg.transform.presets)."""
from collections import Counter
import numpy as np
import pytest
from ase.build import bulk, fcc111, surface
from ase.constraints import FixAtoms
from gg.config import PRESETS, build_modifiers
from gg.selection import Context, connectivity_graph, mic_vectors
from gg.transform import TransformationError, TransformModifier
from gg.transform.voids import find_voids, vacancy_sites, void_sites


def ceo2_slab():
    s = surface(bulk("CeO2", "fluorite", a=5.41), (1, 1, 1), 3, vacuum=8.0).repeat((2, 2, 1))
    z = s.positions[:, 2]
    s.set_constraint(FixAtoms(np.flatnonzero(z < z.min() + 1.0)))
    return s


def run(rule, atoms, seed=0, named=None):
    m = TransformModifier(rule, named=named or {})
    m.set_rng(np.random.default_rng(seed))
    return m.get_modified_atoms(atoms)


# ----------------------------------------------------------------------------- void detection
def test_fcc_bulk_has_two_tetrahedral_and_one_octahedral_void_per_atom():
    b = bulk("Cu", "fcc", a=3.61, cubic=True).repeat((2, 2, 2))
    counts = Counter(v["coordination"] for v in find_voids(Context(b), {}))
    assert counts == {4: 2 * len(b), 6: len(b)}
    assert len(void_sites(Context(b), {"kind": "octahedral"}, "H")) == len(b)


def test_subsurface_voids_of_a_slab_and_region_filters():
    s = fcc111("Cu", (3, 3, 4), vacuum=8.0)
    named = {"substrate": "all"}
    ztop = s.positions[:, 2].max()
    ctx = Context(s, named=named)
    sub = void_sites(ctx, {"exposed": False}, "O")
    assert sub and all(p[2] < ztop for p in sub)
    first = void_sites(ctx, {"exposed": False, "within": {"layer": [1, 2]}}, "O")
    assert len(first) == 27 and all(ztop - 2.2 < p[2] < ztop for p in first)  # 2 tetra + 1 octa per cell
    octa = void_sites(ctx, {"kind": "octahedral", "within": {"layer": [1, 2]}}, "O")
    assert len(octa) == 9


@pytest.mark.parametrize("make, element", [
    (lambda: bulk("Cu", "fcc", a=3.61, cubic=True).repeat((2, 2, 2)), "Cu"),
    (lambda: fcc111("Cu", (3, 3, 4), vacuum=8.0), "Cu"),
    (lambda: bulk("CeO2", "fluorite", a=5.41).repeat((2, 2, 2)), "O"),
    (ceo2_slab, "O"),
])
def test_vacancy_sites_recover_removed_atoms_only(make, element):
    atoms = make()
    assert vacancy_sites(Context(atoms), {"host": "all"}, element) == []  # intact: no vacancy
    i = [a.index for a in atoms if a.symbol == element][-2]  # near the top for slabs
    removed = atoms.positions[i]
    del atoms[i]
    found = vacancy_sites(Context(atoms), {"host": "all"}, element)
    assert len(found) == 1 and np.linalg.norm(mic_vectors(atoms, removed, found)) < 0.05


# ----------------------------------------------------------------------------- presets
def test_vacancy_fill_roundtrip_conserves_identity_of_other_atoms():
    s = ceo2_slab()
    top_o = {"and": [{"element": "O"}, {"surface": "all"}]}
    v = run(PRESETS["vacancy"]("O", select=top_o), s)
    assert Counter(v.get_chemical_symbols())["O"] == Counter(s.get_chemical_symbols())["O"] - 1
    f = run(PRESETS["fill_vacancy"]("O", host="all"), v)
    assert sorted(f.get_chemical_symbols()) == sorted(s.get_chemical_symbols())
    # the refilled site is one of the original oxygen sites (minimum image)
    new = f.positions[-1]
    d = np.linalg.norm(f.cell.cartesian_positions(
        (f.cell.scaled_positions(s.positions - new) + 0.5) % 1.0 - 0.5), axis=1)
    assert d.min() < 0.05


def test_interstitial_frenkel_schottky_and_migration():
    s = ceo2_slab()
    n = len(s)
    ins = run(PRESETS["interstitial"]("O", host="all", coordination=[14], exposed=False), s)
    assert len(ins) == n + 1
    fr = run(PRESETS["frenkel"]("O", select={"not": {"constrained": True}}, host="all", exposed=False), s)
    assert sorted(fr.get_chemical_symbols()) == sorted(s.get_chemical_symbols())
    moved = np.flatnonzero(np.linalg.norm(fr.positions - s.positions, axis=1) > 1e-6)
    assert len(moved) == 1
    sch = run(PRESETS["schottky"]("Ce", "O", select={"not": {"constrained": True}}), s)
    c0, c1 = Counter(s.get_chemical_symbols()), Counter(sch.get_chemical_symbols())
    assert (c0["Ce"] - c1["Ce"], c0["O"] - c1["O"]) == (1, 2)
    vac = s.copy()
    del vac[[a.index for a in s if a.symbol == "O"][-2]]
    hop = run(PRESETS["vacancy_migration"]("O", select={"not": {"constrained": True}}, host="all"), vac)
    assert sorted(hop.get_chemical_symbols()) == sorted(vac.get_chemical_symbols())
    assert len(vacancy_sites(Context(hop), {"host": "all"}, "O")) == 1  # still exactly one vacancy


def test_substitution_and_antisite_respect_regions():
    s = fcc111("Cu", (3, 3, 4), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag >= 3]))
    named = {"substrate": "all"}
    sub = run(PRESETS["substitution"]("Cu", "Zn", select={"subsurface": "all"}), s, named=named)
    zn = sub.get_chemical_symbols().index("Zn")
    assert s[zn].tag == 2
    anti = run(PRESETS["antisite"]("Zn", "Cu", select={"layer": [1, 2]}), sub, named=named)
    zn2 = anti.get_chemical_symbols().index("Zn")
    assert anti[zn2].symbol == "Zn" and not np.allclose(anti.positions[zn2], sub.positions[zn])
    with pytest.raises(TransformationError):  # constrained bottom layer is protected
        run(PRESETS["substitution"]("Cu", "Zn", select={"constrained": True}), s, named=named)


def test_presets_from_yaml():
    cfg = {"selections": {"substrate": "all"},
           "modifiers": {"ovac": {"preset": "vacancy", "element": "O", "weight": 2.0},
                         "ofill": {"preset": "fill_vacancy", "element": "O", "host": "all"}}}
    mods = build_modifiers(cfg)
    assert mods["ovac"].weight == 2.0 and mods["ofill"].rules[0].name == "fill O vacancy"
    with pytest.raises(ValueError):
        build_modifiers({"modifiers": {"x": {"preset": "nonexistent"}}})


def test_insertion_with_no_room_is_invalid_not_an_error():
    b = bulk("Cu", "fcc", a=3.61, cubic=True)
    with pytest.raises(TransformationError, match="no valid site"):
        run(PRESETS["fill_vacancy"]("Cu", host="all"), b)
    assert connectivity_graph(b).number_of_nodes() == 4
