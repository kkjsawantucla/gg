"""Collective / reconstruction transformations (group translate/rotate/rattle, rows, adatoms)."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import add_adsorbate, fcc111
from ase.constraints import FixAtoms
from gg.config import PRESETS
from gg.selection import mic_vectors, select
from gg.transform import TransformModifier

NAMED = {"substrate": {"tag": {"min": 1}}, "adsorbate": {"not": "substrate"},
         "overlayer": {"tag": -1}}


def slab_with_island():
    """Cu(111) 4x4x3 (bottom fixed), a (ZnO)3 ring (tag -1, the 'overlayer') and one H adsorbate."""
    s = fcc111("Cu", (4, 4, 3), vacuum=9.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    ring = Atoms("ZnOZnOZnO", positions=[[1.9 * np.cos(t), 1.9 * np.sin(t), 0.0] for t in np.arange(6) * np.pi / 3])
    add_adsorbate(s, ring, 2.2, position=(5.0, 4.4))
    add_adsorbate(s, "H", 1.6, position=(0.0, 0.0))
    tags = s.get_tags()
    tags[-7:-1], tags[-1] = -1, 0
    s.set_tags(tags)
    return s


def apply(rule, atoms, seed=0):
    m = TransformModifier(rule, named=NAMED)
    m.set_rng(np.random.default_rng(seed))
    return m.get_modified_atoms(atoms), m


def moved(a, b, tol=1e-8):
    return set(np.flatnonzero(np.linalg.norm(a.positions - b.positions, axis=1) > tol).tolist())


def test_layer_translation_carries_attached_adsorbates():
    s = slab_with_island()
    top = set(select(s, {"surface": "substrate"}, NAMED))
    out, m = apply(PRESETS["group_translate"]({"surface": "substrate"}, max_shift=0.8,
                                              include_attached="adsorbate"), s)
    mv = moved(out, s)
    assert top <= mv and mv - top  # the layer and the adsorbates bonded to it
    shifts = np.array([mic_vectors(s, s.positions[i], [out.positions[i]])[0] for i in mv])
    assert np.allclose(shifts, shifts[0]) and abs(shifts[0, 2]) < 1e-9  # one rigid in-plane shift
    assert not m.graph_filter
    assert np.allclose(out.positions[s.constraints[0].index], s.positions[s.constraints[0].index])


def test_overlayer_rotation_is_rigid():
    s = slab_with_island()
    out, _ = apply(PRESETS["group_rotate"]("overlayer", axis="z", angle=[20, 40]), s)
    idx = select(s, "overlayer", NAMED)
    assert moved(out, s) == set(idx)
    assert np.allclose(out.get_all_distances(mic=True)[np.ix_(idx, idx)],
                       s.get_all_distances(mic=True)[np.ix_(idx, idx)], atol=1e-8)


def test_fragment_move_moves_one_connected_fragment():
    s = slab_with_island()
    out, _ = apply(PRESETS["fragment_move"]("adsorbate", translate=1.0, angle=20.0), s, seed=3)
    mv = moved(out, s)
    assert mv in (set(select(s, "overlayer", NAMED)), {len(s) - 1})


def test_row_shift_moves_a_single_row_along_a():
    s = slab_with_island()
    out, _ = apply(PRESETS["row_shift"]({"surface": "substrate"}, direction="a", width=0.5, length=[0.3, 0.6]), s)
    mv = sorted(moved(out, s))
    assert len(mv) == 4  # a 4x4 cell has four atoms per row
    d = np.array([mic_vectors(s, s.positions[i], [out.positions[i]])[0] for i in mv])
    assert np.allclose(d[:, 1:], 0) and np.allclose(d[:, 0], d[0, 0])
    assert len({round(s.positions[i, 1], 4) for i in mv}) == 1


def test_adatom_extraction_and_incorporation():
    s = fcc111("Cu", (3, 3, 3), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    named = {"substrate": "all"}
    m = TransformModifier(PRESETS["adatom_extraction"]("Cu", within="all"), named=named)
    m.set_rng(np.random.default_rng(0))
    out = m.get_modified_atoms(s)
    mv = moved(out, s)
    assert len(mv) == 1 and out.positions[mv.pop(), 2] > s.positions[:, 2].max() + 1.0
    back = TransformModifier(PRESETS["adatom_incorporation"]("Cu", select={"surface": "all"}, host="all"),
                             named=named)
    back.set_rng(np.random.default_rng(0))
    filled = back.get_modified_atoms(out)
    assert filled.positions[:, 2].max() == pytest.approx(s.positions[:, 2].max(), abs=1e-6)


def test_island_growth_brings_two_adatoms_together():
    s = fcc111("Cu", (5, 5, 2), vacuum=8.0)
    add_adsorbate(s, "Cu", 2.0, "fcc", offset=(0, 0))
    add_adsorbate(s, "Cu", 2.0, "fcc", offset=(2, 2))
    s[-1].tag = s[-2].tag = 0
    named = {"substrate": {"tag": {"min": 1}}, "adsorbate": {"not": "substrate"}}
    assert s.get_distance(-1, -2, mic=True) > 4.0
    m = TransformModifier(PRESETS["island_growth"]("Cu", select="adsorbate", hop_distance=10.0), named=named)
    m.set_rng(np.random.default_rng(1))
    out = m.get_modified_atoms(s)
    assert out.get_distance(-1, -2, mic=True) < 3.3


def test_region_rattle_skips_protected_atoms():
    s = slab_with_island()
    out, _ = apply(PRESETS["region_rattle"]({"element": "Cu"}, stdev=0.05), s)
    assert not moved(out, s) & set(int(i) for i in s.constraints[0].index)
    assert moved(out, s)
