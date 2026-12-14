"""The fast proposal-generation paths must equal the original (slow) algorithms exactly.

The reference implementations below are the pre-optimisation code, kept here as the oracle.
"""
import networkx as nx
import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, fcc111
from ase.data import covalent_radii
from ase.neighborlist import NeighborList, natural_cutoffs
from gg.utils import AppendedContactChecker, check_contact
from gg.utils_add import generate_surf_sites
from gg.utils_cluster import adjust_positions, check_and_adjust, minimum_image_distance
from gg.utils_graph import atoms_to_graph, node_symbol, relative_position


def is_cycle(g, nodes: list) -> bool:
    """Check if the nodes in graph G form a cycle
    Args:
       G (networkx Graph):
       nodes ([list of networkx nodes]):

    Returns:
       Boolean: True if they form cycle
    """
    start_node = next(iter(nodes))  # Get any node as starting point
    subgraph = g.subgraph(nodes)
    try:
        nx.find_cycle(subgraph, source=start_node)
        return True
    except nx.NetworkXNoCycle:
        return False


def ref_check_contact(atoms, error):
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    for index, atom in enumerate(atoms):
        for neighbor, offset in zip(*nl.get_neighbors(index)):
            d = np.linalg.norm(atom.position - relative_position(atoms, neighbor, offset))
            if d < (1 - error) * (covalent_radii[atom.number] + covalent_radii[atoms[neighbor].number]):
                return True
    return False


def random_structures(n, seed=0):
    rng = np.random.default_rng(seed)
    for k in range(n):
        kind = k % 4
        if kind == 0:
            a = fcc111("Pt", (3, 3, 2), vacuum=5)
            a.rattle(rng.uniform(0.05, 0.9), seed=k)
        elif kind == 1:  # fully periodic
            a = bulk("Cu", cubic=True).repeat(2)
            a.rattle(rng.uniform(0.05, 0.7), seed=k)
        elif kind == 2:  # molecule without pbc
            a = Atoms("O2H2C", positions=rng.uniform(0, 3, (5, 3)), cell=[20] * 3)
        else:  # atom closer to its own periodic image than to anything else
            a = Atoms("Cu2", positions=[[0, 0, 0], [rng.uniform(0.5, 2.6), 0, 0]],
                      cell=[3.0, 10, 10], pbc=[True, False, False])
        yield a


@pytest.mark.parametrize("error", [0.0, 0.1, 0.3, 0.5])
def test_check_contact_equals_neighbor_loop(error):
    results = [(ref_check_contact(a, error), check_contact(a, error)) for a in random_structures(60)]
    assert all(r == n for r, n in results)
    assert any(r for r, _ in results) and not all(r for r, _ in results)  # both outcomes covered


def test_appended_contact_checker_equals_full_check():
    rng = np.random.default_rng(1)
    outcomes = []
    for k, base in enumerate(random_structures(60, seed=5)):
        for error in (0.1, 0.4):
            checker = AppendedContactChecker(base, error)
            for _ in range(4):
                cand = base.copy()
                n_add = int(rng.integers(1, 4))
                cand += Atoms(rng.choice(["H", "O", "C"], n_add),
                              positions=base.positions[rng.integers(len(base), size=n_add)]
                              + rng.normal(0, 1.5, (n_add, 3)))
                assert checker.touches(cand) == check_contact(cand, error)
                outcomes.append(checker.touches(cand))
    assert any(outcomes) and not all(outcomes)
    # a candidate that is not "substrate + appended atoms" falls back to the full check
    base = fcc111("Pt", (3, 3, 2), vacuum=5)
    other = base.copy()
    other.positions[0] += 0.1
    assert AppendedContactChecker(base, 0.2).touches(other) == check_contact(other, 0.2)


def test_surface_sites_triangle_test_equals_is_cycle():
    slab = fcc111("Pt", (4, 4, 3), vacuum=5)
    nl = NeighborList(natural_cutoffs(slab), self_interaction=False, bothways=True)
    nl.update(slab)
    g = atoms_to_graph(slab, nl, max_bond_ratio=1.2)
    index = [a.index for a in slab if a.tag <= 2]
    from itertools import combinations
    from gg.utils_graph import are_points_collinear_with_tolerance as collinear
    expected = [list(c) for c in combinations(index, 3)
                if is_cycle(g, [node_symbol(slab[i]) for i in c])
                and not collinear(*[slab[i].position for i in c], tolerance=0.05)]
    got = generate_surf_sites(slab, g, index, 3)
    assert got == expected and len(got) > 20
    pairs = [list(c) for c in combinations(index, 2) if g.has_edge(node_symbol(slab[c[0]]), node_symbol(slab[c[1]]))]
    assert generate_surf_sites(slab, g, index, 2) == pairs


def ref_check_and_adjust(atoms, positions, indices, tolerance):
    check, cell = False, atoms.get_cell().diagonal()
    for idx1 in indices:
        for idx2 in range(len(atoms)):
            if idx1 == idx2:
                continue
            distance = minimum_image_distance(positions[idx1], positions[idx2], cell)
            r1, r2 = covalent_radii[atoms.numbers[idx1]], covalent_radii[atoms.numbers[idx2]]
            if distance < (r1 + r2) * (1 - tolerance):
                positions = adjust_positions(positions, idx1, idx2, (r1 + r2) - distance)
                check = True
    return positions, check


def test_check_and_adjust_is_bit_identical_to_the_double_loop():
    rng = np.random.default_rng(0)
    adjusted = 0
    for k in range(40):
        a = fcc111(["Cu", "Ag", "Pt"][k % 3], (3, 3, 3), vacuum=6)
        pos = a.positions + rng.normal(0, rng.uniform(0.05, 0.9), a.positions.shape)
        idx = list(rng.choice(len(a), int(rng.integers(1, len(a) // 2)), replace=False))
        for tol in (0.05, 0.2, 0.4):
            ref, c_ref = ref_check_and_adjust(a, pos.copy(), idx, tol)
            new, c_new = check_and_adjust(a, pos.copy(), idx, tol)
            assert c_ref == c_new and np.array_equal(ref, new)
            adjusted += c_ref
    assert adjusted > 30
