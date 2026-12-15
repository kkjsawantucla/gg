"""Geometry-aware uniqueness: descriptor invariances and the search memory's pre/post-relaxation use."""
import numpy as np
import networkx as nx
import pytest
from ase.build import fcc111, add_adsorbate
from gg.memory import SearchMemory
from gg.network import Network
from gg.descriptors import (rdf_descriptor, descriptor_distance, sorted_distance_descriptor,
                            sorted_distance_metric)


def structure(site="fcc", species="O", height=1.2):
    s = fcc111("Cu", (3, 3, 3), vacuum=6.0)
    add_adsorbate(s, species, height, site)
    return s


def twin(atoms, seed=0):
    """Same structure: C3 rotation about the cell origin... of the lattice, translation, permutation."""
    t = atoms.copy()
    t.rotate(120, "z", center=t.positions[np.argmax(t.positions[:, 2] * (t.numbers == 29))])
    t.translate(t.cell[0] / 3 + 2 * t.cell[1] / 3)
    t.wrap()
    return t[np.random.default_rng(seed).permutation(len(t))]


SORTED = (sorted_distance_descriptor, sorted_distance_metric)
RDF = (rdf_descriptor, descriptor_distance)


@pytest.mark.parametrize("desc,dist", [SORTED, RDF])
def test_descriptors_are_invariant_to_symmetry_operations(desc, dist):
    a = structure()
    assert dist(desc(a), desc(twin(a))) < 1e-4
    assert dist(desc(a), desc(a)) == 0


@pytest.mark.parametrize("desc,dist", [SORTED, RDF])
def test_descriptors_separate_adsorption_sites_and_species(desc, dist):
    fcc, hcp, top = structure("fcc"), structure("hcp"), structure("ontop")
    assert dist(desc(fcc), desc(hcp)) > 0.15 and dist(desc(fcc), desc(top)) > 0.15


def test_sorted_metric_refuses_different_species():
    d = sorted_distance_descriptor
    assert sorted_distance_metric(d(structure(species="O")), d(structure(species="H"))) == float("inf")


def test_sorted_metric_is_in_angstrom_and_tracks_a_displacement():
    a = structure()
    b = a.copy()
    b.positions[-1, 0] += 0.3  # one atom moves laterally by 0.3 A
    d = sorted_distance_metric(sorted_distance_descriptor(a), sorted_distance_descriptor(b))
    assert 0.05 < d <= 0.31  # a pair distance cannot change by more than the displacement


def test_periodic_images_are_handled_by_minimum_image():
    a = structure()
    b = a.copy()
    b.positions[0] += b.cell[0]  # one atom moved by a full lattice vector, not wrapped
    assert sorted_distance_metric(sorted_distance_descriptor(a), sorted_distance_descriptor(b)) < 1e-4


def blind_graph(atoms):
    """A graph that cannot tell structures apart (stand-in for 'topologically equivalent')."""
    g = nx.Graph()
    g.add_node("x", symbol="X")
    return g


@pytest.fixture
def archive(tmp_path):
    class Memory(SearchMemory):
        def add(self, atoms, kind="minimum", **kw):  # minima by default, as a GCBH step records them
            return super().add(atoms, kind, **kw)

    def make(geometry, n_records=None):
        return Memory(Network(str(tmp_path / "n.sqlite")), blind_graph,
                      {"check_graphs": True, "method": "fullgraph", "depth": 3},
                      geometry=geometry, run="r", walker="0", n_records=n_records)
    return make


def test_graph_only_merges_what_the_graph_cannot_see(archive):
    ar = archive(None)
    ar.add(structure("fcc"), proposal=structure("fcc"), energy=0.0)
    assert not ar.is_new(blind_graph(None), atoms=structure("hcp"))  # graph criterion alone: duplicate


def test_geometric_prefilter_keeps_different_sites_and_drops_symmetric_twins(archive):
    ar = archive({"tol_pre": 0.2})
    ar.add(structure("fcc"), proposal=structure("fcc"), energy=0.0)
    g = blind_graph(None)
    assert ar.is_new(g, atoms=structure("hcp"))  # same graph, different geometry: not a duplicate
    assert not ar.is_new(g, atoms=twin(structure("fcc")))  # symmetry twin: duplicate
    near = structure("fcc")
    near.positions[-1] += 0.03  # the parent's slab/adsorbate differs by relaxation noise
    assert not ar.is_new(g, atoms=near)


def test_postrelax_new_minimum_flag(archive):
    ar = archive({"tol_post": 0.3})
    r1 = ar.add(structure("fcc"), energy=0.0)
    r2 = ar.add(twin(structure("fcc")), energy=0.0)
    r3 = ar.add(structure("hcp"), energy=0.0)
    assert (r1["new_minimum"], r2["new_minimum"], r3["new_minimum"]) == (True, False, True)


def test_geometry_buckets_are_rebuilt_after_a_restart(archive):
    ar = archive({"tol_post": 0.3})
    ar.add(structure("fcc"), energy=0.0)
    again = archive({"tol_post": 0.3}, n_records=1)  # same database, fresh process state
    assert not again._geo
    assert again.add(twin(structure("fcc")), energy=0.0)["new_minimum"] is False


def test_no_geometry_config_leaves_records_unchanged(archive):
    ar = archive(None)
    assert "new_minimum" not in ar.add(structure("fcc"), energy=0.0)
