"""Modifier regression tests: RNG, input immutability, constraints, tags, empty candidates."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from gg.modifiers import (Add, AddBi, ClusterRotate, ClusterTranslate, ModifierAdder, Rattle,
                          Remove, Replace, Swap, Translate)
from gg.predefined_sites import FlexibleSites
from gg.utils import NoReasonableStructureFound


@pytest.fixture
def slab():
    """Au(111) 3x3x3, bottom layer fixed, one Cu, two CO, top layer tagged -1 (a 'cluster')."""
    s = fcc111("Au", size=(3, 3, 3), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    top = [a.index for a in s if a.tag == 1]
    s[top[3]].symbol = "Cu"
    for i in top[:2]:
        add_adsorbate(s, Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.1]]), 2.0, position=s[i].position[:2])
    return s


def _modifiers(sites, cluster_sites):
    kw = dict(print_movie=False)
    return {
        "add": Add(sites, "H", surf_coord=[1], surf_sym=["Au"], ads_id=["H"], **kw),
        "addbi": AddBi(sites, "CO", surf_coord=[2], surf_sym=["Au"], ads_id=["C", "O"], **kw),
        "remove": Remove(sites, "CO", **kw),
        "replace": Replace(sites, "CO", "OH", **kw),
        "swap": Swap(sites, ["Au", "Cu"], **kw),
        "rattle": Rattle(sites, stdev=0.02),
        "translate": Translate(sites, max_translate=(0.1,) * 3, pick_random=True),
        "adder": ModifierAdder([Remove(sites, "CO"), Swap(sites, ["Au", "Cu"])]),
        "crot": ClusterRotate(cluster_sites, max_angle=20),
        "ctrans": ClusterTranslate(cluster_sites, max_displace=0.3),
    }


def test_modifiers_never_mutate_their_input(slab):
    sites = FlexibleSites(constraints=True, contact_error=0.4)
    cluster = FlexibleSites(constraints=True, contact_error=0.4)
    before = (slab.positions.copy(), slab.numbers.copy(), slab.get_tags().copy(), slab.cell.array.copy(),
              [c.todict() for c in slab.constraints])
    for name, mod in _modifiers(sites, cluster).items():
        mod.set_rng(np.random.default_rng(3))
        try:
            mod.get_modified_atoms(slab)
        except NoReasonableStructureFound:
            pass  # an honest "no candidate" is allowed, mutation is not
        assert np.array_equal(before[0], slab.positions), name
        assert np.array_equal(before[1], slab.numbers), name
        assert np.array_equal(before[2], slab.get_tags()), name
        assert np.array_equal(before[3], slab.cell.array), name
        assert [c.todict() for c in slab.constraints] == before[4], name


def test_translate_pick_random_moves_exactly_one_atom(slab):
    sites = FlexibleSites(constraints=True)
    out = Translate(sites, max_translate=(0.2, 0.2, 0.2), pick_random=True, seed=1).get_modified_atoms(slab)
    moved = np.where(np.linalg.norm(out.positions - slab.positions, axis=1) > 1e-12)[0]
    assert len(moved) == 1
    assert slab[moved[0]].index in sites.get_sites(slab)
    assert np.all(np.abs(out.positions[moved[0]] - slab.positions[moved[0]]) <= 0.2 + 1e-12)


def test_rattle_and_translate_respect_constraints(slab):
    sites = FlexibleSites(index=list(range(len(slab))))  # deliberately includes fixed atoms
    fixed = slab.constraints[0].index
    for mod in (Rattle(sites, stdev=0.02, seed=1), Translate(sites, max_translate=(0.1,) * 3, seed=1)):
        out = mod.get_modified_atoms(slab)
        assert np.allclose(out.positions[fixed], slab.positions[fixed]), type(mod).__name__


def test_one_seeded_stream_is_reproducible_and_not_reset_per_call(slab):
    sites = FlexibleSites(constraints=True)
    a, b = Rattle(sites, stdev=0.02, seed=7), Rattle(sites, stdev=0.02, seed=7)
    a1, a2, b1 = (a.get_modified_atoms(slab), a.get_modified_atoms(slab), b.get_modified_atoms(slab))
    assert np.array_equal(a1.positions, b1.positions)       # same seed -> same stream
    assert not np.array_equal(a1.positions, a2.positions)   # stream advances (old code re-seeded every call)
    # Gcbh-style injection of a shared generator
    m1, m2 = Remove(sites, "CO"), Remove(sites, "CO")
    m1.set_rng(np.random.default_rng(1)); m2.set_rng(np.random.default_rng(1))
    assert m1.get_modified_atoms(slab) == m2.get_modified_atoms(slab)


def test_empty_candidates_raise_cleanly(slab):
    nothing = FlexibleSites(index=[])
    with pytest.raises(NoReasonableStructureFound):
        Rattle(nothing).get_modified_atoms(slab)
    with pytest.raises(NoReasonableStructureFound):
        Translate(nothing).get_modified_atoms(slab)
    with pytest.raises(NoReasonableStructureFound):
        Remove(FlexibleSites(constraints=True), "NH3").get_modified_atoms(slab)
    with pytest.raises(NoReasonableStructureFound):
        Swap(FlexibleSites(constraints=True), ["Au", "Pt"]).get_modified_atoms(slab)  # no Pt present
    with pytest.raises(NoReasonableStructureFound):
        Swap(FlexibleSites(constraints=True), ["Au", "Au"]).get_modified_atoms(slab)


def test_replace_keeps_tag_of_replaced_atoms():
    s = fcc111("Cu", size=(3, 3, 3), vacuum=8.0)
    s.set_tags(0)
    s[[a.index for a in s if a.tag == 0][-1]].symbol = "Zn"
    tagged = [27 - 1]
    s.set_tags([-1 if i in tagged else 0 for i in range(len(s))])
    rep = Replace(FlexibleSites(tag=-1), to_del="Zn", with_replace="Cu")
    rep.set_rng(np.random.default_rng(0))
    out = rep.get_modified_atoms(s)
    assert out.get_tags().tolist().count(-1) == 1
    assert out[[i for i, t in enumerate(out.get_tags()) if t == -1][0]].symbol == "Cu"


def test_cluster_rotate_honours_rotate_vector_and_both_directions():
    s = fcc111("Au", size=(4, 4, 2), vacuum=8.0)
    s.set_constraint(FixAtoms(range(16)))
    cl = Atoms("Cu4", positions=[[0, 0, 0], [2.5, 0, 0], [1.25, 2.1, 0], [1.25, 0.7, 2.0]])
    cl.positions += s.positions[16:].mean(axis=0) + [0, 0, 2.3]
    s += cl
    s.set_tags([0] * 32 + [-1] * 4)
    rot = ClusterRotate(FlexibleSites(tag=-1), max_angle=90, rotate_vector=(0, 0, 1), contact_error=0.5)
    rot.set_rng(np.random.default_rng(0))
    signs = set()
    for _ in range(12):
        out = rot.get_modified_atoms(s)
        # rotation about z must preserve the cluster's heights (up to small collision adjustment)
        assert np.allclose(np.sort(out.positions[-4:, 2]), np.sort(s.positions[-4:, 2]), atol=0.3)
        v0, v1 = (s.positions[-3, :2] - s.positions[-4:, :2].mean(0)), (out.positions[-3, :2] - out.positions[-4:, :2].mean(0))
        signs.add(np.sign(v0[0] * v1[1] - v0[1] * v1[0]))
    assert signs == {-1.0, 1.0}
