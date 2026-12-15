"""Authoritative atom-connectivity construction for GG.

Every bond graph in GG (uniqueness filtering, the minima archive, site detection, selections,
graph patterns and transformation validation) is built from :func:`bond_pairs`, so element
labels, distance criteria and periodic geometry are identical everywhere.

Bond criterion
--------------
Atoms ``i`` and ``j`` (any periodic image) are bonded when ::

    d_ij <= max(max_bond, max_bond_ratio * (r_i + r_j))

with ``r`` the ASE covalent radii. The two parameters form a :class:`ConnectivityPolicy`, the
single connectivity definition shared by selections, sites, patterns, rule validation,
fingerprints, graph differences and the configuration-space network. (gg <= 0.7 additionally
capped the *uniqueness* graph at ``r_i + r_j + 0.6`` Å; that inconsistency was removed in 0.8.)

Periodic images
---------------
Distances are evaluated with :func:`ase.neighborlist.neighbor_list`, which is exact for full
and partial periodicity and for triclinic cells of any size. Small cells produce

* several bonds between the same pair through different images (``images`` > 1), and
* bonds of an atom to its own periodic image (node attribute ``self_images``).

The historical code raised ``RuntimeError`` on the first case and stored the second as a
self-loop. Here both are kept as attributes of a *simple* graph, so neighbourhood queries and
VF2++ matching are unchanged for ordinary cells, while fingerprints and isomorphism tests of
small cells include the multiplicities (see :func:`gg.utils_graph.get_graph_hash`). For
operations that need the individual image offsets use :func:`periodic_multigraph`.
"""

import hashlib
import json
from dataclasses import asdict, dataclass
import networkx as nx
import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list

#: Version of the graph definition; stored in archive headers. Fingerprints written under a
#: different version are never reused (they are recomputed from the stored structures).
GRAPH_VERSION = 3


__all__ = [
    "GRAPH_VERSION", "ConnectivityPolicy", "BondPairs", "bond_pairs", "connectivity_graph",
    "structure_graph", "periodic_multigraph", "node_label", "is_periodic_multi", "coordination", "edge_vectors",
]


@dataclass(frozen=True)
class ConnectivityPolicy:
    """Bond criterion ``d_ij <= max(max_bond, max_bond_ratio * (r_i + r_j))`` (module docstring).

    One policy object is meant to be shared by every component that reasons about bonds; it is
    recorded (``to_dict`` / ``key``) wherever fingerprints or graph-derived data are stored, so
    data produced under different policies is never compared silently. ``purpose`` documents a
    deliberately different policy (e.g. a looser one for motif queries); it is part of the key.
    """

    max_bond_ratio: float = 1.2
    max_bond: float = 0.0
    purpose: str = "default"

    def __post_init__(self):
        object.__setattr__(self, "max_bond_ratio", float(self.max_bond_ratio))
        object.__setattr__(self, "max_bond", float(self.max_bond))
        if self.max_bond <= 0 and self.max_bond_ratio <= 0:
            raise ValueError("Specify a bond criterion: max_bond > 0 or max_bond_ratio > 0")

    @classmethod
    def from_any(cls, spec=None, **kw) -> "ConnectivityPolicy":
        """Policy from ``None`` (defaults), a policy, or a mapping with ``max_bond_ratio`` /
        ``max_bond`` / ``purpose`` (the ``graph:`` block of GG configurations)."""
        if isinstance(spec, cls):
            return spec
        data = {**dict(spec or {}), **kw}
        unknown = set(data) - {"max_bond_ratio", "max_bond", "purpose"}
        if unknown:
            raise ValueError(f"Unknown connectivity keys {sorted(unknown)}")
        return cls(float(data.get("max_bond_ratio", 1.2)), float(data.get("max_bond", 0.0)),
                   str(data.get("purpose", "default")))

    def to_dict(self) -> dict:
        return {**asdict(self), "graph_version": GRAPH_VERSION}

    @property
    def key(self) -> str:
        """Short stable hash of :meth:`to_dict` (stored with every fingerprint)."""
        return hashlib.sha256(json.dumps(self.to_dict(), sort_keys=True).encode()).hexdigest()[:16]


@dataclass
class BondPairs:
    """Directed bonds ``i -> j + shift`` (both directions present; self-images included)."""

    i: np.ndarray
    j: np.ndarray
    d: np.ndarray
    vec: np.ndarray  # (n, 3) vector from i to the bonded image of j
    shift: np.ndarray  # (n, 3) integer cell offset of that image


def bond_pairs(
    atoms: Atoms,
    max_bond_ratio: float = 1.2,
    max_bond: float = 0.0,
) -> BondPairs:
    """All bonded (atom, image) pairs of ``atoms`` under the GG bond criterion (module doc)."""
    if max_bond <= 0 and max_bond_ratio <= 0:
        raise ValueError("Specify a bond criterion: max_bond > 0 or max_bond_ratio > 0")
    empty = BondPairs(*(np.zeros(0, int),) * 2, np.zeros(0), np.zeros((0, 3)), np.zeros((0, 3), int))
    if len(atoms) == 0:
        return empty
    radii = covalent_radii[atoms.numbers]
    cutoff = max(max_bond, max_bond_ratio * 2 * float(radii.max()))
    i, j, d, vec, shift = neighbor_list("ijdDS", atoms, cutoff, self_interaction=False)
    rsum = radii[i] + radii[j]
    keep = d <= np.maximum(max_bond, max_bond_ratio * rsum)
    return BondPairs(i[keep], j[keep], d[keep], vec[keep], shift[keep])


def node_label(symbol: str, self_images: int = 0) -> str:
    """Isomorphism label of a node: the element, plus the self-image count when non-zero."""
    return f"{symbol}~{self_images}" if self_images else symbol


def _collapse(atoms: Atoms, pairs: BondPairs):
    """Undirected simple-graph edges ``(a, b, data)`` with a < b, and self-image counts."""
    self_images = np.zeros(len(atoms), int)
    edges = {}
    for a, b, d, v, s in zip(pairs.i, pairs.j, pairs.d, pairs.vec, pairs.shift):
        a, b = int(a), int(b)
        if a == b:  # each self-image bond appears twice (+shift and -shift)
            self_images[a] += 1
            continue
        if a > b:
            continue
        e = edges.get((a, b))
        if e is None:
            edges[(a, b)] = {"length": float(d), "vector": v, "start": a, "images": 1,
                             "shift": s, "vectors": [v]}
        else:
            e["images"] += 1
            e["vectors"].append(v)
            if d < e["length"]:
                e.update(length=float(d), vector=v, shift=s)
    return edges, self_images // 2


def is_periodic_multi(graph: nx.Graph) -> bool:
    """True if the graph has multi-image bonds or self-image bonds (small periodic cells)."""
    return bool(graph.graph.get("periodic_multi", False))


def connectivity_graph(
    atoms: Atoms,
    max_bond_ratio: float = 1.2,
    max_bond: float = 0.0,
) -> nx.Graph:
    """Integer-node bond graph.

    Nodes: ``symbol``, ``label`` (:func:`node_label`), ``self_images``.
    Edges (shortest image): ``length``, ``vector`` (from ``start`` to the other atom),
    ``start``, ``shift``, ``images`` (number of bonded images of the pair) and ``vectors``
    (one vector per bonded image, from ``start``; see :func:`edge_vectors`).
    """
    g = nx.Graph()
    symbols = atoms.get_chemical_symbols()
    if len(atoms) == 0:
        return g
    edges, self_images = _collapse(atoms, bond_pairs(atoms, max_bond_ratio, max_bond))
    g.add_nodes_from(
        (i, {"symbol": s, "self_images": int(k), "label": node_label(s, int(k))})
        for i, (s, k) in enumerate(zip(symbols, self_images))
    )
    g.add_edges_from((a, b, data) for (a, b), data in edges.items())
    g.graph["periodic_multi"] = bool(self_images.any() or any(e["images"] > 1 for e in edges.values()))
    g.graph["graph_version"] = GRAPH_VERSION
    return g


def structure_graph(
    atoms: Atoms,
    max_bond_ratio: float = 1.2,
    max_bond: float = 0.0,
) -> nx.Graph:
    """Bond graph with the historical ``"<symbol>_<index>"`` node names (uniqueness / sites).

    Same data as :func:`connectivity_graph` plus the historical attribute names: node ``index``;
    edge ``weight`` (length), ``weight2`` (vector from the other atom to ``start``) and
    ``start``.
    """
    g = connectivity_graph(atoms, max_bond_ratio, max_bond)
    symbols = atoms.get_chemical_symbols()
    names = {i: f"{symbols[i]}_{i}" for i in g.nodes}
    for i, data in g.nodes(data=True):
        data["index"] = i
    for _, _, data in g.edges(data=True):
        data["weight"] = data["length"]
        data["weight2"] = -np.asarray(data["vector"])
    return nx.relabel_nodes(g, names, copy=False)


def periodic_multigraph(
    atoms: Atoms,
    max_bond_ratio: float = 1.2,
    max_bond: float = 0.0,
) -> nx.MultiGraph:
    """One edge per bonded image (key = image shift), self-image bonds as self-loops.

    Lossless representation of periodic connectivity, e.g. for exporting bond lists or for
    algorithms that must distinguish ``i - j`` from ``i - j + a``.
    """
    g = nx.MultiGraph()
    g.add_nodes_from((i, {"symbol": s}) for i, s in enumerate(atoms.get_chemical_symbols()))
    if len(atoms) == 0:
        return g
    p = bond_pairs(atoms, max_bond_ratio, max_bond)
    for a, b, d, v, s in zip(p.i, p.j, p.d, p.vec, p.shift):
        a, b, s = int(a), int(b), tuple(int(x) for x in s)
        if (a, s) > (b, tuple(-x for x in s)):  # keep one direction of every bond
            continue
        g.add_edge(a, b, key=s, length=float(d), vector=v, start=a)
    return g


def coordination(graph: nx.Graph, node, counted=None) -> int:
    """Number of bonded neighbours of ``node`` counting every periodic image.

    ``counted``: optional predicate on neighbour nodes. Equals ``graph.degree(node)`` for cells
    without multi-image bonds.
    """
    n = sum(data.get("images", 1) for nb, data in graph[node].items()
            if nb != node and (counted is None or counted(nb)))
    if counted is None or counted(node):
        n += 2 * graph.nodes[node].get("self_images", 0)
    return n


def edge_vectors(graph: nx.Graph, a, b) -> np.ndarray:
    """All bond vectors from atom ``a`` to the bonded periodic images of ``b`` (n_images, 3)."""
    data = graph.edges[a, b]
    vecs = np.asarray(data.get("vectors", [data["vector"]]), float)
    return vecs if data["start"] == a else -vecs
