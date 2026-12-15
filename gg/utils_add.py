"""Site helpers kept from the legacy ``Add``/``AddBi`` implementation (retired in 0.9; placement lives in
:mod:`gg.transform.multianchor`)."""

from itertools import combinations
from typing import Union
import numpy as np
import networkx as nx
from ase import Atoms
from numpy.linalg import norm
from gg.utils_graph import node_symbol, are_points_collinear_with_tolerance

def generate_surf_sites(
    atoms: Atoms,
    graph: nx.Graph,
    index: list,
    surface_coord: Union[list, int],
) -> list:
    """
    Args:
        atoms (ase.Atoms):
        ads (ase.Atoms):
        graph (nx.Graph):
        index (list):
        surface_coord (list or int):

    Returns:
       valid surface site coord
    """
    if isinstance(surface_coord, int):
        surface_coord = [surface_coord]

    names = {i: node_symbol(atoms[i]) for i in index}
    total_valid = []
    for s in surface_coord:
        # If the coordination > 1, enumerate different combinations of 2
        valid = []

        for cycle in combinations(index, s):
            if s == 1:
                valid.append(list(cycle))

            # Check of the 2 atoms selected are connected
            elif s == 2:
                if graph.has_edge(names[cycle[0]], names[cycle[1]]):
                    valid.append(list(cycle))

            # Atoms that are connected to each other in a cyclic manner. For three distinct
            # nodes of a simple graph that is exactly "all three pairs are bonded"
            # (equivalent to, and much cheaper than, ``nx.find_cycle`` on the subgraph).
            elif s == 3:
                a, b, c = cycle
                if (
                    graph.has_edge(names[a], names[b])
                    and graph.has_edge(names[b], names[c])
                    and graph.has_edge(names[a], names[c])
                ):
                    # Some small unit cell can give collinear atoms as 3 adsorbate cycle
                    if not are_points_collinear_with_tolerance(
                        atoms.positions[a], atoms.positions[b], atoms.positions[c], tolerance=0.05
                    ):
                        valid.append(list(cycle))
        total_valid = total_valid + valid
    return total_valid


def draw_one(pool: list, build, rng):
    """Uniformly draw one valid candidate without building the others.

    ``pool`` holds the raw candidates (e.g. sites), ``build(item)`` returns the finished
    candidate or ``None`` if it is invalid. Raw candidates are drawn without replacement and
    invalid ones are discarded, so the result is uniform over the *valid* candidates, i.e. the
    same distribution as building all of them and choosing one (but a different random stream).
    Returns ``None`` if no candidate is valid.
    """
    pool = list(pool)
    while pool:
        k = int(rng.integers(len(pool)))
        pool[k], pool[-1] = pool[-1], pool[k]
        candidate = build(pool.pop())
        if candidate is not None:
            return candidate
    return None


def minimum_image_distance(coord1, coord2, cell, get_norm=True):
    """
    Calculate the minimum image distance between two 3D coordinates in a periodic cell.

    Parameters:
    coord1 (tuple): A tuple representing the first coordinate (x1, y1, z1).
    coord2 (tuple): A tuple representing the second coordinate (x2, y2, z2).
    cell (array-like): A 3x3 array representing the periodic cell vectors.

    Returns:
    float: The minimum image distance between the two coordinates.
    """
    coord1 = np.array(coord1, dtype=np.float64)
    coord2 = np.array(coord2, dtype=np.float64)
    cell = np.array(cell, dtype=np.float64)
    delta = coord2 - coord1
    delta -= np.round(delta @ np.linalg.inv(cell)) @ cell
    if get_norm:
        return norm(delta)
    else:
        return delta
