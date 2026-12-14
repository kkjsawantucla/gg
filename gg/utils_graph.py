""" Utilities for graph manipulation """

from typing import Union
import weakref
import networkx as nx
from networkx import Graph
from networkx.algorithms import weisfeiler_lehman_graph_hash
from networkx.algorithms.isomorphism import GraphMatcher
import numpy as np
from numpy.linalg import norm
import matplotlib.pyplot as plt
from ase.data import covalent_radii, chemical_symbols
from ase import Atoms
from ase.neighborlist import NeighborList, natural_cutoffs
from ase.data.colors import jmol_colors
from ase.build import molecule
from ase.collections import g2
from gg.data import adsorbates

__author__ = "Kaustubh Sawant"


def node_symbol(atom: Atoms) -> str:
    """Ensure symbol and index are converted to proper string types."""
    return f"{str(atom.symbol)}_{int(atom.index)}"


def relative_position(atoms: Atoms, neighbor: int, offset: np.array) -> np.array:
    """
    Args:
         atoms (ase.Atoms):
         neighbor (int): Index of the neighbor
         offset (array):

     Returns:
       np.array: position of neighbor wrt to offset
    """
    return atoms[neighbor].position + np.dot(offset, atoms.get_cell())


def node_match(n1: dict, n2: dict) -> bool:
    """Nodes match if they have the same element and (for rooted subgraphs) the same role."""
    return n1["symbol"] == n2["symbol"] and n1.get("is_center", False) == n2.get("is_center", False)


def is_cycle(g: Graph, nodes: list) -> bool:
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


def are_points_collinear_with_tolerance(
    p1: Union[list, np.array],
    p2: Union[list, np.array],
    p3: Union[list, np.array],
    tolerance: float = 1e-7,
) -> bool:
    """Check if three points are collinear with some tolerance
    Args:
        p1 (list or np_array):
        p2 (list or np_array):
        p3 (list or np_array):
        tolerance (_type_, optional): Defaults to 1e-7.

    Returns:
        Boolean: True if collinear
    """
    p1 = np.array(p1)
    p2 = np.array(p2)
    p3 = np.array(p3)

    cross_product = np.cross(p2 - p1, p3 - p1)
    norm_cycle = norm(cross_product)

    return norm_cycle < tolerance


def atoms_to_graph(
    atoms: Atoms, nl, max_bond: float = 0, max_bond_ratio: float = 0
) -> Graph:
    """
    Args:
        atoms (ase.Atoms): an ase atoms object
        nl (ase.nl): Ase neighborlist
        max_bond (int, optional): . Defaults to 0.
        max_bond_ratio (int, optional): . Defaults to 0.

    Returns:
       (Graph):
    """
    if max_bond == 0 and max_bond_ratio == 0:
        raise RuntimeError("Please Specify bond information")
    g = Graph()
    for index, atom in enumerate(atoms):
        index_n = []
        if not g.has_node(node_symbol(atom)):
            g.add_node(node_symbol(atom), index=atom.index, symbol=atom.symbol)
        for neighbor, offset in zip(*nl.get_neighbors(index)):
            atom2 = atoms[neighbor]
            vector = atom.position - relative_position(atoms, neighbor, offset)
            distance = np.linalg.norm(vector)
            eqm_radii = covalent_radii[atom.number] + covalent_radii[atom2.number]
            check = max(max_bond, eqm_radii * max_bond_ratio)
            if distance > check:
                continue
            index_n.append(neighbor)
            if not g.has_node(node_symbol(atom2)):
                g.add_node(node_symbol(atom2), index=atom2.index, symbol=atom2.symbol)
            if not g.has_edge(node_symbol(atom), node_symbol(atom2)):
                g.add_edge(
                    node_symbol(atom),
                    node_symbol(atom2),
                    weight=distance,
                    weight2=vector,
                    start=index,
                )
        if len(index_n) != len(set(index_n)):
            raise RuntimeError(
                "Two atoms connected multiple times! unit cell is too small to make graphs"
            )
    return g


def get_wl_hash(graph: Graph, iterations: int = 3, node_attr: str = "symbol") -> str:
    """Weisfeiler-Lehman hash (isomorphism invariant, deterministic across processes)."""
    return weisfeiler_lehman_graph_hash(graph, node_attr=node_attr, iterations=iterations)


def get_graph_hash(graph: Graph) -> tuple:
    """Fingerprint for the full-graph criterion: equal for all isomorphic (element-coloured)
    graphs, so unequal fingerprints prove two graphs differ. Cached on the graph object."""
    if "_fp" not in graph.graph:
        graph.graph["_fp"] = (graph.number_of_nodes(), graph.number_of_edges(), get_wl_hash(graph))
    return graph.graph["_fp"]


_SUBGRAPH_CACHE = weakref.WeakKeyDictionary()


def _centers(center_symbol) -> list:
    return [center_symbol] if isinstance(center_symbol, str) else list(center_symbol)


def _get_subgraphs(graph: Graph, center_symbol, depth: int) -> list:
    """Cached centered subgraphs (see generate_centered_subgraphs)."""
    key = f"{sorted(_centers(center_symbol))}|{depth}"
    cache = _SUBGRAPH_CACHE.setdefault(graph, {})  # not stored on the graph: keeps pickles small
    if key not in cache:
        cache[key] = generate_centered_subgraphs(graph, center_symbol, depth)
    return cache[key]


def get_subgraph_fingerprint(graph: Graph, center_symbol, depth: int = 3) -> tuple:
    """Fingerprint for the local-subgraph criterion: sorted WL hashes of all rooted subgraphs
    around ``center_symbol`` atoms. Isomorphic subgraph multisets give equal fingerprints."""
    key = f"{sorted(_centers(center_symbol))}|{depth}"
    cache = graph.graph.setdefault("_sg_fp", {})
    if key not in cache:
        subgraphs = _get_subgraphs(graph, center_symbol, depth)
        cache[key] = tuple(sorted(get_wl_hash(sg, depth, node_attr="label") for sg in subgraphs))
    return cache[key]


def _fingerprint(graph: Graph, unique_method, depth: int):
    """Hash consistent with the equivalence criterion that is selected by ``unique_method``."""
    if unique_method == "fullgraph":
        return get_graph_hash(graph)
    return get_subgraph_fingerprint(graph, unique_method, depth)


def _equivalent(g1: Graph, g2: Graph, unique_method, depth: int) -> bool:
    if unique_method == "fullgraph":
        return compare_fullgraph_uniqueness(g1, g2)
    return compare_subgraph_uniqueness(g1, g2, center_symbol=unique_method, depth=depth)


# public names for the archive
graph_fingerprint = _fingerprint
graphs_equivalent = _equivalent


def get_unique_graph_indexes(
    graph_list: list, unique_method: str = "fullgraph", depth: int = 3
) -> list:
    """Indexes of the first member of every equivalence class in ``graph_list``.

    The pre-filter hash and the exact comparison always use the *same* criterion
    (``unique_method``); graphs are only compared inside a hash bucket.
    """
    buckets = {}
    unique_indexes = []
    for index, graph in enumerate(graph_list):
        bucket = buckets.setdefault(_fingerprint(graph, unique_method, depth), [])
        if not any(_equivalent(graph, other, unique_method, depth) for other in bucket):
            bucket.append(graph)
            unique_indexes.append(index)
    return unique_indexes


def list_atoms_to_graphs(
    list_atoms: list, max_bond: float = 0, max_bond_ratio: float = 0
) -> list:
    """
    Args:
        list_atoms (list[Atoms]): list of atoms to convert to graphs
        max_bond (int, optional): . Defaults to 0.
        max_bond_ratio (int, optional): . Defaults to 0.

    Returns:
        list[Graph]: converted list of graphs
    """
    graph_list = []
    for atoms in list_atoms:
        graph_list.append(_process_single_atoms(atoms, max_bond, max_bond_ratio))
    return graph_list


def get_unique_atoms(
    movie: list,
    max_bond: float = 0,
    max_bond_ratio: float = 0,
    unique_method: str = "fullgraph",
    depth: int = 3,
) -> list:
    """
    Args:
        movie (list[Atoms]): _description_
        max_bond (float, optional): _description_. Defaults to 0.
        max_bond_ratio (float, optional): _description_. Defaults to 0.

    Returns:
        list[Atoms]: _description_
    """
    graph_list = list_atoms_to_graphs(
        movie, max_bond=max_bond, max_bond_ratio=max_bond_ratio
    )
    unique_indexes = get_unique_graph_indexes(
        graph_list, unique_method=unique_method, depth=depth
    )
    return [movie[i] for i in unique_indexes]


def is_unique_graph(
    graph: Graph, graph_list: list, comp_type: str = "fullgraph", depth: int = 3
) -> bool:
    """Check that ``graph`` is not equivalent to any graph in ``graph_list``.

    Args:
        graph (Graph): The graph to check.
        graph_list (list of Graph): The list of graphs to compare against.
        comp_type (str or list[str]): ``"fullgraph"`` (isomorphism of the whole graph) or the
            centre symbols / molecule names of the local-subgraph criterion.
        depth (int): Subgraph radius (ignored for ``"fullgraph"``).

    Returns:
        bool: True if the graph is unique, False otherwise.
    """
    fingerprint = _fingerprint(graph, comp_type, depth)
    for other in graph_list:
        if _fingerprint(other, comp_type, depth) == fingerprint and _equivalent(
            graph, other, comp_type, depth
        ):
            return False
    return True


def draw_graph(
    graph: Graph, graph_type: str = "none", atoms: Atoms = None, **kwargs
) -> plt.Figure:
    """Draw an atomic graph with different layout options, displaying node degrees.

    Args:
        graph (Graph): Graph to draw.
        graph_type (str, optional): Layout type ("none", "circular", "kamada_kawai").
        **kwargs: Additional keyword arguments for the NetworkX draw functions.

    Returns:
        plt.Figure: The created matplotlib figure.
    """
    color = []
    edgecolors = []

    for node in graph.nodes(data=True):
        symbol = node[1].get("symbol")  # Default to carbon if symbol is missing
        color.append(jmol_colors[chemical_symbols.index(symbol)])
        edgecolors.append("black")

    fig, ax = plt.subplots(figsize=(10, 10))

    if graph_type == "circular":
        pos = nx.circular_layout(graph)
    elif graph_type == "kamada_kawai":
        pos = nx.kamada_kawai_layout(graph)
    elif graph_type == "atoms":
        if isinstance(atoms, Atoms):
            pos = {
                i[0]: (
                    atoms.positions[i[1]["index"]][0],
                    atoms.positions[i[1]["index"]][2],
                )
                for i in graph.nodes(data=True)
            }
        else:
            raise RuntimeError("Please provide ase.Atoms object")
    else:
        pos = nx.spring_layout(graph, seed=4)

    nx.draw(graph, pos, node_color=color, edgecolors=edgecolors, ax=ax, **kwargs)

    # Add node degrees as labels
    node_degrees = dict(graph.degree())
    for node, (x, y) in pos.items():
        ax.text(
            x,
            y,
            str(node_degrees[node]),
            fontsize=12,
            ha="center",
            va="center",
            color="black",
        )
    return fig


def get_connecting_nodes(graph: Graph, cluster_ind: list, atoms: Atoms) -> list:
    """
    Find nodes that connect the cluster to the rest of the graph and return their 'index' attribute.

    Parameters:
    graph (Graph): The input graph.
    cluster_nodes (list): The list of nodes in the cluster.

    Returns:
    list: A list of 'index' are part of the connecting edges to the cluster.
    """
    cluster_nodes = [node_symbol(atoms[i]) for i in cluster_ind]
    cluster = set(cluster_nodes)
    connecting_nodes = set()

    for node in cluster:
        for neighbor in graph.neighbors(node):
            if neighbor not in cluster:
                connecting_nodes.add(neighbor)

    # Get the 'index' attribute of each connecting node
    connecting_indices = [graph.nodes[node]["index"] for node in connecting_nodes]
    return connecting_indices


def replace_subgraph_with_node(
    graph: nx.Graph, subgraph: nx.Graph, new_node_label: str
) -> nx.Graph:
    """
    Find instances of a subgraph and replace them with a single node while preserving connectivity.

    Args:
        graph (nx.Graph): The input graph.
        subgraph (nx.Graph): The subgraph to be replaced.
        new_node_label (str): The label of the new node that replaces the subgraph.

    Returns:
        nx.Graph: A modified graph with the subgraph replaced by a new node.
    """
    temp_graph = graph.copy()
    matcher = GraphMatcher(temp_graph, subgraph, node_match=node_match)
    matched_subgraphs = []

    # Step 1: Collect all subgraph matches before making modifications
    for match in matcher.subgraph_isomorphisms_iter():
        matched_subgraphs.append(set(match.keys()))  # Store node sets

    nodes_to_remove = set()
    replacement_mapping = {}

    for subgraph_nodes in matched_subgraphs:
        # Create the new replacement node
        new_node = f"{new_node_label}_{len(temp_graph.nodes)}"
        temp_graph.add_node(new_node, symbol=new_node_label)

        # Identify external edges (edges connecting subgraph to the rest of the graph)
        external_edges = []
        for node in subgraph_nodes:
            for neighbor in temp_graph.neighbors(node):
                if neighbor not in subgraph_nodes:
                    external_edges.append((new_node, neighbor))

        # Store the mapping and mark nodes for removal later
        replacement_mapping[frozenset(subgraph_nodes)] = new_node
        nodes_to_remove.update(subgraph_nodes)

        # Add external edges to the new node
        temp_graph.add_edges_from(external_edges)

    # Step 3: Remove all matched subgraph nodes after replacements
    for nodes in replacement_mapping:
        temp_graph.remove_nodes_from(nodes)

    return temp_graph


def generate_centered_subgraphs(
    graph: Graph, center_symbol: str, depth: int
) -> list[Graph]:
    """
    Generate subgraphs centered around nodes with `center_symbol`,
    up to `depth` levels using ego_graph.
    """
    if isinstance(center_symbol, str):
        center_symbol = [center_symbol]

    center_symbol = set(center_symbol)

    if not all(item in chemical_symbols for item in center_symbol):
        for symbol in center_symbol:
            if symbol in adsorbates:
                atoms = adsorbates[symbol]
            elif symbol in g2.names:
                atoms = molecule(symbol)
            else:
                raise RuntimeError("Cannot generate graphs")

            # Make the ase.NeighborList
            nl = NeighborList(
                natural_cutoffs(atoms), self_interaction=False, bothways=True
            )
            nl.update(atoms)
            subgraph = atoms_to_graph(atoms, nl, max_bond_ratio=1.2)
            graph = replace_subgraph_with_node(graph, subgraph, symbol)

    center_nodes = [
        node for node, data in graph.nodes(data=True) if data["symbol"] in center_symbol
    ]
    subgraphs = []
    for node in center_nodes:
        sub = nx.ego_graph(graph, node, radius=depth)
        # rooted comparison: the centre must map onto a centre
        for n, data in sub.nodes(data=True):
            data["is_center"] = n == node
            data["label"] = data["symbol"] + ("*" if n == node else "")
        subgraphs.append(sub)

    # A structure without any centre atom has an empty local-environment multiset.
    return subgraphs


def _isomorphic(g1: Graph, g2: Graph, label: str = "symbol") -> bool:
    """Exact element-coloured graph isomorphism with VF2++.

    Same answer as ``GraphMatcher(...).is_isomorphic()`` but far faster at refuting graphs that
    share their WL fingerprint (regular surface lattices): 3 ms instead of >1 s for two
    112-atom slabs; true duplicates cost a few ms either way.
    """
    if g1.number_of_nodes() != g2.number_of_nodes() or g1.number_of_edges() != g2.number_of_edges():
        return False
    return nx.vf2pp_is_isomorphic(g1, g2, node_label=label)


def compare_subgraph_uniqueness(
    graph1: Graph, graph2: Graph, center_symbol: str, depth: int = 3
) -> bool:
    """Compare uniqueness of two graphs by checking their subgraphs first."""

    subgraphs1 = _get_subgraphs(graph1, center_symbol, depth)
    subgraphs2 = _get_subgraphs(graph2, center_symbol, depth)

    # If different number of subgraphs, they are not identical
    if len(subgraphs1) != len(subgraphs2):
        return False

    # Compare subgraphs for isomorphism
    matched = set()
    for sg1 in subgraphs1:
        for i, sg2 in enumerate(subgraphs2):
            if i not in matched and _isomorphic(sg1, sg2, label="label"):
                matched.add(i)
                break

    # If all subgraphs from graph1 found a match in graph2, they are equivalent
    return len(matched) == len(subgraphs1)


def compare_fullgraph_uniqueness(
    graph1: Graph,
    graph2: Graph,
) -> bool:
    """Compare Full Graphs"""

    return _isomorphic(graph1, graph2)


def _process_single_atoms(atoms, max_bond, max_bond_ratio):
    """Atoms -> graph with the default neighbor list."""
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    return atoms_to_graph(atoms, nl, max_bond=max_bond, max_bond_ratio=max_bond_ratio)
