"""Atom selection language and structural regions (gg.selection)."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import add_adsorbate, fcc100, fcc111
from ase.cluster import Octahedron
from ase.constraints import FixAtoms
from gg.transform import desorb, rattle
from gg.predefined_sites import FlexibleSites
from gg.selection import (Context, SelectionSites, connectivity_graph, ensure_ids, exposure_depth,
                          index_of_ids, parse_selection, select)
from gg.sites import get_surface_by_normals

NAMED = {"substrate": {"element": "Cu", "tag": {"min": 1}}, "adsorbate": {"not": "substrate"}}


@pytest.fixture
def slab():
    """Cu(111) 3x3x4, bottom two layers fixed, O in fcc hollow, an extra Cu adatom (tag 0)."""
    s = fcc111("Cu", size=(3, 3, 4), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag >= 3]))
    add_adsorbate(s, "O", 1.2, "fcc")
    add_adsorbate(s, "Cu", 2.0, "hcp", offset=(1, 1))  # same element as the substrate, but not substrate
    return s


@pytest.mark.parametrize(
    "spec, expected",
    [
        ({"layer": {"value": 1, "within": "substrate"}}, list(range(27, 36))),
        ({"surface": "substrate"}, list(range(27, 36))),
        ({"subsurface": "substrate"}, list(range(18, 27))),
        ({"bulk": "substrate"}, list(range(18))),
        ({"constrained": True}, list(range(18))),
        ({"element": "O"}, [36]),
        ("adsorbate", [36, 37]),  # the Cu adatom is adsorbate although it is Cu
        ({"and": ["adsorbate", {"element": "Cu"}]}, [37]),
        ({"tag": 0}, [36, 37]),
        ({"index": [-1, 0]}, [0, 37]),
        ({"position": {"z": [None, 9.0]}}, list(range(9))),
        ({"component": {"within": "adsorbate", "max_size": 1}}, [36, 37]),
        ({"or": [{"element": "O"}, {"index": 0}]}, [0, 36]),
        ([{"element": "O"}, {"index": 0}], [0, 36]),
    ],
)
def test_selection_primitives(slab, spec, expected):
    assert select(slab, spec, NAMED) == expected


def test_graph_and_distance_selections(slab):
    o_neighbors = select(slab, {"neighbors": {"of": {"element": "O"}}}, NAMED)
    assert len(o_neighbors) == 3 and all(slab[i].symbol == "Cu" for i in o_neighbors)
    assert select(slab, {"distance": {"from": {"element": "O"}, "max": 2.2}}, NAMED) == o_neighbors
    two_hops = select(slab, {"neighbors": {"of": {"element": "O"}, "hops": 2}}, NAMED)
    assert set(o_neighbors) < set(two_hops)
    # coordination counted against a sub-selection: surface Cu atoms bonded to the O
    assert select(slab, {"coordination": {"min": 1, "element": "O"}}, NAMED) == o_neighbors


def test_boolean_operators_and_named_recursion(slab):
    sel = parse_selection({"element": "Cu"}) & {"not": {"constrained": True}}
    assert sel.indices(slab) == list(range(18, 36)) + [37]
    assert (~parse_selection("all")).indices(slab) == []
    with pytest.raises(RuntimeError):
        select(slab, "loop", {"loop": {"or": ["loop"]}})
    with pytest.raises(ValueError):
        parse_selection({"elemnt": "Cu"})


def test_regions_are_recomputed_after_reconstruction(slab):
    """Removing the top layer makes the former subsurface the surface."""
    a = slab.copy()
    del a[list(range(27, 36))]
    assert select(a, {"surface": "substrate"}, NAMED) == list(range(18, 27))


def test_exposure_depth_on_100_and_on_a_cluster():
    s = fcc100("Pt", (2, 2, 4), vacuum=6)
    depth = exposure_depth(s, np.ones(len(s), bool))
    top = s.positions[:, 2] > s.positions[:, 2].max() - 0.1
    assert np.all(depth[top] == 1) and np.all(depth[~top] > 1)
    c = Octahedron("Pt", 5)  # 85 atoms: 66 surface, 18 subsurface, 1 centre
    depth = exposure_depth(c, np.ones(len(c), bool), direction="radial")
    assert np.bincount(depth)[1:].tolist() == [66, 18, 1]


def test_persistent_ids_follow_atoms_through_deletion_sorting_and_append(slab):
    a = slab.copy()
    ids = ensure_ids(a).copy()
    assert len(set(ids)) == len(a)
    oid = ids[36]
    del a[[0, 1]]
    a = a[np.argsort(a.get_chemical_symbols(), kind="stable")]
    assert a[index_of_ids(a, [oid])[0]].symbol == "O"
    a += Atoms("H", positions=[[0, 0, 20]])
    new = ensure_ids(a)
    assert len(set(new)) == len(a) and new[-1] > ids.max()
    assert select(a, {"id": [int(oid)]}) == index_of_ids(a, [oid])


def test_connectivity_graph_is_periodic():
    s = fcc111("Cu", size=(2, 2, 1), vacuum=6.0)
    g = connectivity_graph(s)
    assert all(d == 6 or d == 3 for _, d in g.degree()) and g.number_of_edges() > 0


def test_selection_sites_drive_existing_modifiers(slab):
    """SelectionSites plugs into the historical modifiers (Rattle); fragment removal uses selections directly."""
    sites = SelectionSites({"surface": "substrate"}, named=NAMED, contact_error=0.2)
    rat = rattle(0.05, select={"surface": "substrate"}, named=NAMED)
    rat.set_rng(np.random.default_rng(0))
    out = rat.get_modified_atoms(slab)
    moved = np.flatnonzero(np.linalg.norm(out.positions - slab.positions, axis=1) > 1e-9)
    assert set(moved) <= set(range(27, 36)) and len(moved) > 0
    rem = desorb("Cu", region="adsorbate", named=NAMED)
    rem.set_rng(np.random.default_rng(0))
    out = rem.get_modified_atoms(slab)  # only the adatom may go, never a substrate Cu
    assert len(out) == len(slab) - 1 and out.get_chemical_symbols().count("O") == 1
    assert np.allclose(out.positions[:36], slab.positions[:36])


def test_sites_objects_and_callables_are_selections(slab):
    fs = FlexibleSites(constraints=True)
    assert select(slab, fs) == sorted(fs.get_sites(slab))
    assert select(slab, lambda atoms: [0, 2]) == [0, 2]


def test_context_labels():
    s = fcc111("Cu", size=(2, 2, 2), vacuum=5.0)
    ctx = Context(s, labels={"X": 3})
    assert ctx.indices({"neighbors": {"of": "@X"}}).tolist() == sorted(
        n for n in connectivity_graph(s).neighbors(3))


def test_get_surface_by_normals_returns_original_indices(slab):
    surf = get_surface_by_normals(slab, rem_symbols=["O"])
    assert 36 not in surf and max(surf) == 37  # index of the adatom in the *input* structure
