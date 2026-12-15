"""Periodic graph semantics: gauge invariance, lattice labels, basis changes, equivalence levels."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, fcc111, add_adsorbate
from gg.graph import ConnectivityPolicy
from gg.periodic import (
    PeriodicGraph, basis_change, fingerprint, geometric_equivalence, periodic_equivalence, quotient_isomorphic,
    smith_invariants, structural_equivalence,
)

CHAIN = ConnectivityPolicy(max_bond=1.6, max_bond_ratio=0)


def _rattled_fcc():
    a = bulk("Cu", "fcc", a=3.6, cubic=True).repeat(2)
    a.rattle(0.03, seed=1)
    return a


def _permuted_translated(a, seed=0, shift=(0.7, -0.3, 5.1)):
    b = a.copy()
    b.positions += shift
    b.wrap()
    return b[np.random.default_rng(seed).permutation(len(b))]


def test_edges_are_lattice_labelled_and_canonical():
    sc = Atoms("Po", cell=[3.0] * 3, pbc=True)
    g = PeriodicGraph.from_atoms(sc, ConnectivityPolicy(max_bond=3.1, max_bond_ratio=0))
    assert sorted(g.edges) == [(0, 0, (0, 0, 1)), (0, 0, (0, 1, 0)), (0, 0, (1, 0, 0))]
    assert g.coordination().tolist() == [6]


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_wrapping_translation_permutation_invariance(seed):
    a = _rattled_fcc()
    b = _permuted_translated(a, seed)
    ga, gb = PeriodicGraph.from_atoms(a), PeriodicGraph.from_atoms(b)
    assert fingerprint(ga) == fingerprint(gb)
    eq = periodic_equivalence(ga, gb)
    assert eq.equivalent and eq.level == "periodic_graph"
    geo = geometric_equivalence(a, b)
    assert geo.equivalent and geo.rmsd < 1e-8
    assert structural_equivalence(a, b).equivalent


def test_gauge_shifts_transform_offsets():
    """Moving one atom by a lattice vector changes its edge labels by n -> n + t_i - t_j."""
    a = _rattled_fcc()
    b = a.copy()
    b.positions[3] += b.cell[0] - 2 * b.cell[2]  # another periodic representative of atom 3
    ga, gb = PeriodicGraph.from_atoms(a), PeriodicGraph.from_atoms(b)
    assert ga.edges != gb.edges  # labels differ ...
    eq = periodic_equivalence(ga, gb, perm=list(range(len(a))))  # ... but the net is the same
    assert eq.equivalent and eq.shifts[3] != eq.shifts[0]


def test_same_multiplicities_different_lattice_labels_are_distinguished():
    x = Atoms("Cu2", positions=[[0, 0, 0], [1.5, 0, 0]], cell=[3, 3, 10], pbc=[1, 1, 0])  # chain along a
    y = Atoms("Cu2", positions=[[0, 0, 0], [0, 1.5, 0]], cell=[3, 3, 10], pbc=[1, 1, 0])  # chain along b
    gx, gy = PeriodicGraph.from_atoms(x, CHAIN), PeriodicGraph.from_atoms(y, CHAIN)
    assert quotient_isomorphic(gx, gy)  # identical element labels and edge multiplicities
    assert not periodic_equivalence(gx, gy).equivalent


def test_dimensionality_from_cycle_voltages():
    # 1D chain vs. 2D sheet built from the same quotient multiplicities differ by voltage rank
    chain = Atoms("Cu", cell=[1.5, 3.0, 10], pbc=[1, 1, 0])
    sheet = Atoms("Cu", cell=[1.5, 1.5, 10], pbc=[1, 1, 0])
    gc, gs = (PeriodicGraph.from_atoms(a, CHAIN) for a in (chain, sheet))
    assert [smith_invariants(v) for _, v in gc.components()] == [(1,)]
    assert [smith_invariants(v) for _, v in gs.components()] == [(1, 1)]
    assert fingerprint(gc) != fingerprint(gs)


def test_smith_invariants_detect_sublattice_index():
    assert smith_invariants([[2, 0, 0], [0, 2, 0]]) == (2, 2)
    assert smith_invariants([[1, 1, 0], [1, -1, 0]]) == (1, 2)
    assert smith_invariants([[1, 0, 0], [0, 1, 0], [1, 1, 0]]) == (1, 1)


def test_triclinic_and_unimodular_basis_change():
    a = bulk("Cu", "fcc", a=3.6).repeat((2, 2, 2))  # primitive (triclinic) cell
    a.rattle(0.02, seed=4)
    m = np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]])
    b = a.copy()
    b.set_cell(m @ a.cell.array, scale_atoms=False)
    b.wrap()
    assert (basis_change(b.cell.array, a.cell.array, a.pbc) == m).all()
    assert periodic_equivalence(PeriodicGraph.from_atoms(a), PeriodicGraph.from_atoms(b), a.cell.array, b.cell.array)
    assert structural_equivalence(a, b).equivalent


def test_supercells_are_excluded():
    a = bulk("Cu", "fcc", a=3.6, cubic=True)
    assert basis_change(a.repeat((2, 1, 1)).cell.array, a.cell.array, a.pbc) is None
    assert not geometric_equivalence(a.repeat((2, 1, 1)), a).equivalent


def test_partial_periodicity_basis_change_must_keep_vacuum_axis():
    s = fcc111("Cu", (2, 2, 3), vacuum=6)
    bad = np.eye(3, dtype=int)
    bad[0, 2] = 1  # mixes the non-periodic axis into a
    assert basis_change(bad @ s.cell.array, s.cell.array, s.pbc) is None


def test_geometric_isomers_with_equal_quotient_graphs():
    s = fcc111("Cu", (2, 2, 3), vacuum=6)
    fcc, hcp = s.copy(), s.copy()
    add_adsorbate(fcc, "O", 1.2, "fcc")
    add_adsorbate(hcp, "O", 1.2, "hcp")
    gf, gh = PeriodicGraph.from_atoms(fcc), PeriodicGraph.from_atoms(hcp)
    assert quotient_isomorphic(gf, gh)
    assert not structural_equivalence(fcc, hcp).equivalent


def test_policies_must_match():
    a = _rattled_fcc()
    with pytest.raises(ValueError):
        periodic_equivalence(PeriodicGraph.from_atoms(a), PeriodicGraph.from_atoms(a, ConnectivityPolicy(1.3)))


def test_policy_key_is_versioned():
    p = ConnectivityPolicy.from_any({"max_bond_ratio": 1.2})
    assert p.to_dict()["graph_version"] >= 3 and p.key == ConnectivityPolicy().key
    assert ConnectivityPolicy(1.2, purpose="motif").key != p.key
    with pytest.raises(ValueError):
        ConnectivityPolicy.from_any({"bond_cap": 0.6})
