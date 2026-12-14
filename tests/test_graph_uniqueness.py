"""Periodic graph construction and uniqueness: hash and criterion must be consistent."""
import numpy as np
import pytest
from ase.build import fcc111, add_adsorbate
from ase.neighborlist import NeighborList, natural_cutoffs
from gg.utils_graph import (atoms_to_graph, get_unique_atoms, get_unique_graph_indexes,
                            is_unique_graph)


def graph(atoms):
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    return atoms_to_graph(atoms, nl, max_bond_ratio=1.2)


@pytest.fixture(scope="module")
def slab():
    return fcc111("Pt", (4, 4, 2), vacuum=6.0)


def with_ads(slab, *ads):
    a = slab.copy()
    for sym, h, site in ads:
        add_adsorbate(a, sym, h, position=site if not isinstance(site, str) else site)
    return a


def test_periodic_graph_is_translation_and_permutation_invariant(slab):
    a = with_ads(slab, ("O", 1.2, "fcc"))
    g0 = graph(a)
    shifted = a.copy()
    shifted.translate(2.0 * a.cell[0] / 4 + 1.3 * a.cell[1] / 4)  # moves atoms through the boundary
    shifted.wrap()
    perm = a[np.random.default_rng(0).permutation(len(a))]
    assert not is_unique_graph(graph(shifted), [g0])
    assert not is_unique_graph(graph(perm), [g0])
    # a bond across the periodic boundary exists: every surface Pt has 6 in-plane neighbours
    deg = dict(g0.degree())
    assert max(deg.values()) >= 9 and g0.number_of_nodes() == len(a)


def test_symmetry_equivalent_sites_collapse_and_different_sites_do_not(slab):
    top = [a.position[:2] for a in slab if a.tag == 1]
    movie = [with_ads(slab, ("O", 1.8, tuple(p))) for p in top]
    assert len(get_unique_atoms(movie, max_bond_ratio=1.2)) == 1
    mixed = [with_ads(slab, ("O", 1.2, "fcc")), with_ads(slab, ("O", 1.8, "ontop")),
             with_ads(slab, ("O", 1.2, "fcc"))]
    assert get_unique_graph_indexes([graph(a) for a in mixed]) == [0, 1]


def test_subgraph_criterion_is_not_pre_empted_by_a_full_graph_hash(slab):
    """Two structures with the same local O environment but a far-away H differ for the
    full graph, yet are equal under the local criterion. The old degree/element hash
    declared them 'unique' before the local criterion was ever consulted."""
    o_only = with_ads(slab, ("O", 1.8, tuple(slab.positions[[a.index for a in slab if a.tag == 1][0], :2])))
    far = [a.position[:2] for a in slab if a.tag == 1]
    o_h = with_ads(slab, ("O", 1.8, tuple(far[0])), ("H", 1.8, tuple(far[8])))
    g1, g2 = graph(o_only), graph(o_h)
    assert is_unique_graph(g2, [g1], comp_type="fullgraph")
    assert not is_unique_graph(g2, [g1], comp_type=["O"], depth=1)
    assert len(get_unique_graph_indexes([g1, g2], unique_method=["O"], depth=1)) == 1
    assert len(get_unique_graph_indexes([g1, g2], unique_method="fullgraph")) == 2


def test_subgraph_criterion_is_rooted_and_handles_missing_centres(slab):
    g_clean = graph(slab)
    g_o = graph(with_ads(slab, ("O", 1.8, tuple(slab.positions[-1, :2]))))
    # no O in either: equivalent (empty multisets), and no exception
    assert not is_unique_graph(g_clean, [graph(slab)], comp_type=["O"])
    assert is_unique_graph(g_o, [g_clean], comp_type=["O"])


# ---------------------------------------------------------------- VF2++ must equal VF2
def test_vf2pp_agrees_with_vf2_on_lattice_graphs_and_random_graphs():
    import networkx as nx
    from networkx.algorithms.isomorphism import GraphMatcher
    from gg.utils_graph import compare_fullgraph_uniqueness
    same = lambda a, b: a["symbol"] == b["symbol"]
    rng = np.random.default_rng(0)
    # (1) surface graphs: translated duplicates, permuted atoms, different decorations
    base = fcc111("Cu", (4, 4, 2), vacuum=5.0)
    top = base.positions[[a.index for a in base if a.tag == 1]][:, :2]

    def deco(sites):
        a = base.copy()
        for i in sites:
            add_adsorbate(a, "O", 1.3, position=tuple(top[i]))
        return a

    pairs = []
    for _ in range(12):
        sites = rng.choice(len(top), 3, replace=False)
        a = deco(sites)
        moved = a.copy()
        moved.translate(a.cell[0] / 4 + 2 * a.cell[1] / 4)
        moved.wrap()
        pairs += [(a, moved), (a, a[rng.permutation(len(a))]), (a, deco(rng.choice(len(top), 3, replace=False)))]
    verdicts = []
    for x, y in pairs:
        gx, gy = graph(x), graph(y)
        expected = GraphMatcher(gx, gy, node_match=same).is_isomorphic()
        assert compare_fullgraph_uniqueness(gx, gy) == expected
        verdicts.append(expected)
    assert any(verdicts) and not all(verdicts)
    # (2) random coloured graphs (relabelled copies and edge-perturbed copies)
    for k in range(40):
        g = nx.gnp_random_graph(14, 0.25, seed=k)
        for n in g:
            g.nodes[n]["symbol"] = "AB"[int(rng.integers(2))]
        h = nx.relabel_nodes(g, dict(zip(g, rng.permutation(len(g)))))
        if k % 2:
            u, v = list(h.edges())[0]
            h.remove_edge(u, v)
            h.add_edge(*rng.choice(list(h), 2, replace=False))
        assert compare_fullgraph_uniqueness(g, h) == GraphMatcher(g, h, node_match=same).is_isomorphic()
