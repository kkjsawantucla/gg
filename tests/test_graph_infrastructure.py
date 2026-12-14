"""Shared graph infrastructure (gg.graph): equivalence with the historical graph and periodic
edge cases (small, triclinic, partially periodic cells)."""

import networkx as nx
import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, fcc111, molecule, add_adsorbate
from ase.data import covalent_radii
from ase.neighborlist import NeighborList, natural_cutoffs

from gg.graph import (
    GRAPH_VERSION, bond_pairs, connectivity_graph, coordination, periodic_multigraph, structure_graph,
)
from gg.utils_graph import atoms_to_graph, get_graph_hash, compare_fullgraph_uniqueness


def legacy_graph(atoms, max_bond=0.0, max_bond_ratio=0.0):
    """Frozen copy of the gg <= 0.6 algorithm (edges only), the reference for equivalence."""
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    edges = set()
    for i in range(len(atoms)):
        for j, off in zip(*nl.get_neighbors(i)):
            d = np.linalg.norm(atoms.positions[i] - atoms.positions[j] - off @ atoms.cell.array)
            rr = covalent_radii[atoms.numbers[i]] + covalent_radii[atoms.numbers[j]]
            if d <= max(max_bond, max_bond_ratio * rr):
                edges.add((f"{atoms[i].symbol}_{i}", f"{atoms[j].symbol}_{j}"))
    g = nx.Graph()
    g.add_edges_from(edges)
    return g


def _slab_with_water():
    slab = fcc111("Pt", (3, 3, 3), vacuum=8.0)
    add_adsorbate(slab, molecule("H2O"), 2.2, "ontop")
    add_adsorbate(slab, "O", 1.2, "fcc")
    return slab


def _triclinic():
    a = bulk("Cu", "fcc", a=3.6).repeat((3, 3, 3))  # primitive fcc cell: non-orthogonal
    a.rattle(0.05, seed=1)
    return a


def _cluster():
    rng = np.random.default_rng(0)
    return Atoms("Pt6O4H2", positions=rng.uniform(0, 4.5, (12, 3)), cell=[20, 20, 20], pbc=False)


@pytest.mark.parametrize("make", [_slab_with_water, _triclinic, _cluster])
@pytest.mark.parametrize("bond", [{"max_bond": 2.0}, {"max_bond_ratio": 1.2}, {"max_bond": 2.6, "max_bond_ratio": 1.1}])
def test_equivalent_to_legacy_graph(make, bond):
    atoms = make()
    new = atoms_to_graph(atoms, **bond)
    ref = legacy_graph(atoms, **bond)
    assert {frozenset(e) for e in new.edges} == {frozenset(e) for e in ref.edges}
    assert not new.graph["periodic_multi"]


def test_selection_and_uniqueness_share_connectivity():
    atoms = _slab_with_water()
    a = connectivity_graph(atoms, max_bond_ratio=1.2, bond_cap=0.6)
    b = structure_graph(atoms, max_bond_ratio=1.2)
    assert {(min(u, v), max(u, v)) for u, v in a.edges} == {
        tuple(sorted((b.nodes[u]["index"], b.nodes[v]["index"]))) for u, v in b.edges}
    assert a.graph["graph_version"] == GRAPH_VERSION


def test_small_cell_multi_image_and_self_image():
    # one-atom simple-cubic cell: six self-image bonds, coordination 6
    sc = Atoms("Po", cell=[3.0, 3.0, 3.0], pbc=True)
    g = connectivity_graph(sc, max_bond=3.1)
    assert g.nodes[0]["self_images"] == 3 and coordination(g, 0) == 6
    assert g.graph["periodic_multi"]
    mg = periodic_multigraph(sc, max_bond=3.1)
    assert mg.number_of_edges() == 3  # +a, +b, +c (one direction each)
    # two-atom cell where atom 1 bonds to atom 0 through two images (historical RuntimeError)
    chain = Atoms("Cu2", positions=[[0, 0, 0], [1.7, 0, 0]], cell=[3.4, 10, 10], pbc=[True, False, False])
    g = atoms_to_graph(chain, max_bond_ratio=1.2)
    edge = g.edges["Cu_0", "Cu_1"]
    assert edge["images"] == 2 and coordination(g, "Cu_0") == 2
    assert len(periodic_multigraph(chain).edges) == 2


def test_small_cell_fingerprints_distinguish_multiplicity():
    # same simple graph (one Cu-Cu edge) but different numbers of bonded images
    two = Atoms("Cu2", positions=[[0, 0, 0], [1.7, 0, 0]], cell=[3.4, 10, 10], pbc=[True, False, False])
    one = Atoms("Cu2", positions=[[0, 0, 0], [2.4, 0, 0]], cell=[8.0, 10, 10], pbc=[True, False, False])
    g2, g1 = atoms_to_graph(two, max_bond_ratio=1.2), atoms_to_graph(one, max_bond_ratio=1.2)
    assert g1.number_of_edges() == g2.number_of_edges() == 1
    assert get_graph_hash(g1) != get_graph_hash(g2)
    assert not compare_fullgraph_uniqueness(g1, g2)
    assert compare_fullgraph_uniqueness(g2, atoms_to_graph(two.copy(), max_bond_ratio=1.2))


@pytest.mark.parametrize("pbc", [[True, True, False], [True, False, False], [False, False, False]])
def test_partial_periodicity(pbc):
    atoms = Atoms("Cu2", positions=[[0.2, 0.2, 0.2], [2.3, 0.2, 0.2]], cell=[2.5, 2.5, 2.5], pbc=pbc)
    p = bond_pairs(atoms, max_bond_ratio=1.2)
    # bonds only ever cross periodic directions
    assert not np.any(p.shift[:, ~np.asarray(pbc)])


def test_bond_cap_is_explicit():
    a = Atoms("H2", positions=[[0, 0, 0], [1.5, 0, 0]], cell=[10] * 3)
    assert connectivity_graph(a, max_bond=2.0, max_bond_ratio=0).number_of_edges() == 1
    assert structure_graph(a, max_bond=2.0).number_of_edges() == 0  # historical ceiling r+r+0.6
    assert structure_graph(a, max_bond=2.0, bond_cap=None).number_of_edges() == 1


def test_archive_fingerprints_from_older_graph_version_are_recomputed(tmp_path):
    import json
    from gg.archive import MinimaArchive

    atoms = _cluster()
    make = lambda a: atoms_to_graph(a, max_bond=2.0)  # noqa: E731
    params = {"max_bond": 2.0, "max_bond_ratio": 0, "method": "fullgraph", "depth": 3, "check_graphs": True}
    base = str(tmp_path / "minima")
    arch = MinimaArchive(base, make, params)
    arch.add(atoms, step=0, energy=0.0)
    arch.close()
    header = json.loads(open(base + ".jsonl").readline())
    assert header["graph"]["graph_version"] == GRAPH_VERSION
    # simulate a gg <= 0.6 header (no graph_version): stored fingerprints must not be trusted
    lines = open(base + ".jsonl").read().splitlines()
    old = json.loads(lines[0]); old["graph"].pop("graph_version")
    open(base + ".jsonl", "w").write("\n".join([json.dumps(old)] + lines[1:]) + "\n")
    ro = MinimaArchive.open_readonly(base, make, params)
    assert ro._stored_fp_valid is False
