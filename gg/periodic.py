"""Periodic graphs: lattice-labelled connectivity, fingerprints and the three equivalence levels.

Representation
--------------
A structure with cell matrix ``H`` (ASE row convention: row ``k`` is lattice vector ``a_k``) and
positions ``r_i`` has the periodic edge set ::

    E = {(i, j, n) : n in Z^3,  |d_ij(n)| bonded under the ConnectivityPolicy},
    d_ij(n) = r_j - r_i + n H                                    (row vector n)

``(i, j, n)`` and ``(j, i, -n)`` are the same undirected edge; self-image bonds are ``(i, i, n)``
with ``n != 0``. Components of ``n`` along non-periodic directions are always zero. This is the
*labelled quotient graph* (voltage graph) of crystal-net theory [Chung, Hahn & Klee 1984;
Sunada 2013]: the infinite periodic graph is its derived cover.

Gauge (representative) freedom
------------------------------
Moving atom ``i`` by a lattice vector ``t_i H`` (coordinate wrapping, or picking another periodic
representative) changes nothing physical but relabels its edges ::

    (i, j, n)  ->  (i, j, n + t_i - t_j)

because ``r_j - r_i + n H`` must be preserved. A change of lattice basis ``H = M H'`` with
``M in GL(3, Z)`` (``|det M| = 1``) maps ``n -> n M``. A global translation changes no edge.

Equivalence levels (strictest last)
-----------------------------------
1. **quotient isomorphism** (:func:`quotient_isomorphic`): an element-preserving bijection of the
   finite multigraphs, ignoring lattice labels. Necessary, never sufficient: two nets with equal
   multiplicities but different ``n`` labels (e.g. chains along ``a`` vs. along ``b``, or a 2D
   sheet vs. two interpenetrating chains) are quotient-isomorphic.
2. **periodic graph equivalence** (:func:`periodic_equivalence`): a permutation ``pi``, shifts
   ``t`` and a basis change ``M`` with ::

       {(pi(i), pi(j), n M + t_pi(i) - t_pi(j))}  ==  E'           (as multisets)

   i.e. isomorphism of the infinite derived graphs that commutes with the lattice action.
   Supercell equivalence (``|det M| > 1``) is **excluded**: a structure and its supercell are
   different configurations in GG (different composition counts per cell).
3. **geometric equivalence** (:func:`geometric_equivalence`): the positions agree within a
   tolerance after ``pi``, a global translation and lattice wrapping (and ``M``). Implies 2 for
   bonds not within the tolerance of the cutoff, but is checked explicitly.

Point-group (rotation/reflection) equivalence is not part of levels 2-3; GG treats
symmetry-related variants via rotation-invariant descriptors (:mod:`gg.descriptors`) only.

Fingerprints
------------
:func:`fingerprint` combines invariants of all of the above gauge freedoms: composition, the
Weisfeiler-Lehman hash of the element-labelled quotient multigraph and, per connected component,
the Smith invariants of the lattice spanned by its cycle voltages (rank = periodic
dimensionality of the component; invariant under shifts and ``GL(3, Z)``). Equal fingerprints
are necessary for periodic equivalence; they are used only as an index.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
import hashlib
import json
from typing import Iterator, Optional
import networkx as nx
from networkx.algorithms import weisfeiler_lehman_graph_hash
from networkx.algorithms.isomorphism import GraphMatcher
import numpy as np
from ase import Atoms
from gg.graph import ConnectivityPolicy, bond_pairs

#: Version of :func:`fingerprint`; stored with every fingerprint in the network.
FINGERPRINT_VERSION = "pg-1"

__all__ = [
    "FINGERPRINT_VERSION", "PeriodicGraph", "Equivalence", "fingerprint", "basis_change",
    "quotient_isomorphic", "periodic_equivalence", "geometric_equivalence", "smith_invariants",
    "structural_equivalence",
]

Offset = tuple


def _neg(n) -> Offset:
    return tuple(-x for x in n)


def canonical_edge(i: int, j: int, n) -> tuple:
    """The representative of ``{(i, j, n), (j, i, -n)}`` (``i < j``; for ``i == j`` the
    lexicographically positive offset)."""
    n = tuple(int(x) for x in n)
    if i < j or (i == j and n > _neg(n)):
        return (i, j, n)
    return (j, i, _neg(n))


@dataclass(frozen=True)
class PeriodicGraph:
    """Labelled quotient graph of a structure: atomic numbers, pbc and canonical edges."""

    numbers: tuple
    pbc: tuple
    edges: tuple  # sorted canonical (i, j, n)
    policy: ConnectivityPolicy = field(default_factory=ConnectivityPolicy)

    @classmethod
    def from_atoms(cls, atoms: Atoms, policy: Optional[ConnectivityPolicy] = None) -> "PeriodicGraph":
        policy = ConnectivityPolicy.from_any(policy)
        p = bond_pairs(atoms, policy.max_bond_ratio, policy.max_bond)
        edges = Counter()
        for a, b, s in zip(p.i, p.j, p.shift):
            edges[canonical_edge(int(a), int(b), s)] += 1
        # neighbor_list lists every bond twice (both directions) -> halve
        out = []
        for e, c in sorted(edges.items()):
            out += [e] * (c // 2)
        return cls(tuple(int(z) for z in atoms.numbers), tuple(bool(x) for x in atoms.pbc), tuple(out), policy)

    @property
    def n(self) -> int:
        return len(self.numbers)

    def pair_offsets(self) -> dict:
        """``{(i, j): Counter(offsets from i to j)}`` for both orientations (self-loops: both signs)."""
        out = defaultdict(Counter)
        for i, j, n in self.edges:
            out[(i, j)][n] += 1
            out[(j, i)][_neg(n)] += 1 if i != j else 0
            if i == j:
                out[(i, i)][_neg(n)] += 1
        return out

    def quotient(self) -> nx.Graph:
        """Collapsed quotient graph: node ``label`` = element + self-loop count, edge ``m`` =
        number of lattice-labelled edges between the pair."""
        g = nx.Graph()
        loops = Counter(i for i, j, _ in self.edges if i == j)
        g.add_nodes_from((i, {"z": z, "label": f"{z}~{loops[i]}"}) for i, z in enumerate(self.numbers))
        mult = Counter((i, j) for i, j, _ in self.edges if i != j)
        g.add_edges_from((i, j, {"m": str(m)}) for (i, j), m in mult.items())
        return g

    def coordination(self) -> np.ndarray:
        c = np.zeros(self.n, int)
        for i, j, _ in self.edges:
            c[i] += 1
            c[j] += 1
        return c

    def components(self) -> list:
        """Connected components as ``(nodes, cycle-voltage list)``; voltages are expressed with
        tree potentials so that tree edges carry zero (gauge-fixed)."""
        adj = defaultdict(list)
        for i, j, n in self.edges:
            adj[i].append((j, np.array(n)))
            adj[j].append((i, -np.array(n)))
        seen, comps = {}, []
        for root in range(self.n):
            if root in seen:
                continue
            seen[root] = np.zeros(3, int)
            stack, nodes = [root], [root]
            while stack:
                a = stack.pop()
                for b, n in adj[a]:
                    if b not in seen:
                        seen[b] = seen[a] + n  # image of b bonded to a sits at offset p_a + n
                        stack.append(b)
                        nodes.append(b)
            vset = set(nodes)
            volts = [tuple(int(x) for x in (seen[i] + np.array(n) - seen[j]))
                     for i, j, n in self.edges if i in vset]
            comps.append((sorted(nodes), [v for v in volts if any(v)]))
        return comps


# ----------------------------------------------------------------------------- integer algebra
def smith_invariants(vectors) -> tuple:
    """Smith normal form diagonal of the integer matrix whose rows are ``vectors``: a complete
    ``GL(Z)`` invariant of the lattice they span (length = rank)."""
    a = [list(map(int, v)) for v in vectors if any(v)]
    if not a:
        return ()
    a = np.array(a, dtype=object)
    m, n = a.shape
    diag, t = [], 0
    while t < min(m, n):
        nz = [(abs(a[i, j]), i, j) for i in range(t, m) for j in range(t, n) if a[i, j] != 0]
        if not nz:
            break
        _, i, j = min(nz)
        a[[t, i]] = a[[i, t]]
        a[:, [t, j]] = a[:, [j, t]]
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = a[i, t] // a[t, t]
                a[i] -= q * a[t]
                if a[i, t] != 0:
                    a[[t, i]] = a[[i, t]]
                    done = False
            for j in range(t + 1, n):
                q = a[t, j] // a[t, t]
                a[:, j] -= q * a[:, t]
                if a[t, j] != 0:
                    a[:, [t, j]] = a[:, [j, t]]
                    done = False
            if done:  # divisibility condition of the SNF
                bad = [(i, j) for i in range(t + 1, m) for j in range(t + 1, n) if a[i, j] % a[t, t]]
                if bad:
                    a[t] += a[bad[0][0]]
                    done = False
        diag.append(abs(int(a[t, t])))
        t += 1
    return tuple(diag)


def basis_change(cell1, cell2, pbc, tol: float = 1e-6) -> Optional[np.ndarray]:
    """Unimodular integer ``M`` with ``cell1 = M cell2`` (rows), or ``None``. Non-periodic axes
    must map onto themselves. ``|det M| > 1`` (supercells) is never returned."""
    c1, c2 = np.asarray(cell1, float), np.asarray(cell2, float)
    if abs(np.linalg.det(c2)) < 1e-12:
        return np.eye(3, dtype=int) if np.allclose(c1, c2, atol=tol) else None
    m = c1 @ np.linalg.inv(c2)
    mi = np.rint(m).astype(int)
    if not np.allclose(m, mi, atol=1e-6) or abs(round(np.linalg.det(mi))) != 1:
        return None
    if not np.allclose(mi @ c2, c1, atol=tol * max(1.0, np.abs(c1).max())):
        return None
    for k in np.where(~np.asarray(pbc, bool))[0]:
        e = np.zeros(3, int)
        e[k] = 1
        if not (abs(mi[k]) == e).all() or not (abs(mi[:, k]) == e).all():
            return None
    return mi


# ----------------------------------------------------------------------------- fingerprint
def fingerprint(graph: PeriodicGraph) -> str:
    """Gauge-, permutation- and basis-invariant hash (module docstring). Includes the policy key."""
    q = graph.quotient()
    wl = weisfeiler_lehman_graph_hash(q, node_attr="label", edge_attr="m", iterations=4)
    comps = sorted((tuple(sorted(Counter(graph.numbers[i] for i in nodes).items())), smith_invariants(v))
                   for nodes, v in graph.components())
    payload = [FINGERPRINT_VERSION, graph.policy.key, sorted(Counter(graph.numbers).items()),
               [p for p, b in zip("abc", graph.pbc) if b], len(graph.edges), wl, comps]
    return hashlib.sha256(json.dumps(payload, default=list).encode()).hexdigest()[:24]


# ----------------------------------------------------------------------------- equivalence
@dataclass
class Equivalence:
    """Result of an equivalence test.

    ``perm[k]`` is the atom of the *second* structure corresponding to atom ``k`` of the first;
    ``shifts[k]`` the lattice translation (in the second structure's basis) of that
    correspondence; ``basis`` the matrix ``M`` (``cell1 = M cell2``). ``conclusive`` is False when
    a search bound was hit before an answer was found (treat as *not* equivalent).
    """

    equivalent: bool
    level: str
    perm: Optional[list] = None
    shifts: Optional[list] = None
    basis: Optional[list] = None
    rmsd: Optional[float] = None
    conclusive: bool = True

    def __bool__(self):
        return self.equivalent


def quotient_isomorphic(g1: PeriodicGraph, g2: PeriodicGraph) -> bool:
    """Level 1 (module docstring)."""
    if Counter(g1.numbers) != Counter(g2.numbers) or len(g1.edges) != len(g2.edges):
        return False
    return nx.is_isomorphic(g1.quotient(), g2.quotient(), node_match=lambda a, b: a["label"] == b["label"],
                            edge_match=lambda a, b: a["m"] == b["m"])


def _check_perm(g1: PeriodicGraph, g2: PeriodicGraph, perm, basis, shifts=None) -> Optional[list]:
    """Shifts ``t`` (per atom of g1) realising periodic equivalence under ``perm`` and ``basis``,
    or ``None``. With ``shifts`` given they are only verified; otherwise solved by propagation
    along a spanning forest with backtracking over parallel edges."""
    M = np.asarray(basis, int)
    p1, p2 = g1.pair_offsets(), g2.pair_offsets()

    def mapped(i, j, t):
        """Offsets of g1 pair (i, j) mapped into g2's frame given shifts."""
        return Counter({tuple(int(x) for x in (np.array(n) @ M + t[i] - t[j])): c
                        for n, c in p1.get((i, j), {}).items()})

    def pair_ok(i, j, t):
        return mapped(i, j, t) == Counter(p2.get((perm[i], perm[j]), {}))

    pairs = sorted({(i, j) for i, j, _ in g1.edges})
    if shifts is not None:
        t = {k: np.asarray(s, int) for k, s in enumerate(shifts)}
        return [list(map(int, t[k])) for k in range(g1.n)] if all(pair_ok(i, j, t) for i, j in pairs) else None
    adj = defaultdict(list)
    for i, j in pairs:
        if i != j:
            adj[i].append(j)
            adj[j].append(i)
    order = []  # (node, parent) BFS forest
    seen = set()
    for r in range(g1.n):
        if r in seen:
            continue
        seen.add(r)
        queue = [r]
        order.append((r, None))
        while queue:
            a = queue.pop(0)
            for b in sorted(adj[a]):
                if b not in seen:
                    seen.add(b)
                    order.append((b, a))
                    queue.append(b)
    assigned_pairs = defaultdict(list)  # node -> pairs whose both ends are assigned once node is
    pos = {node: k for k, (node, _) in enumerate(order)}
    for i, j in pairs:
        assigned_pairs[order[max(pos[i], pos[j])][0]].append((i, j))

    t = {}

    def solve(k):
        if k == len(order):
            return True
        node, parent = order[k]
        if parent is None:
            options = [np.zeros(3, int)]
        else:
            # edge parent->node: some g1 offset n maps to some g2 offset n2: n M + t_p - t_node = n2
            n1 = next(iter(p1[(parent, node)]))
            options = [np.array(n1) @ M + t[parent] - np.array(n2) for n2 in p2.get((perm[parent], perm[node]), {})]
        for opt in options:
            t[node] = opt
            if all(pair_ok(i, j, t) for i, j in assigned_pairs[node]) and solve(k + 1):
                return True
        t.pop(node, None)
        return False

    return [list(map(int, t[k])) for k in range(g1.n)] if solve(0) else None


def _iter_isomorphisms(g1: PeriodicGraph, g2: PeriodicGraph) -> Iterator[list]:
    gm = GraphMatcher(g1.quotient(), g2.quotient(), node_match=lambda a, b: a["label"] == b["label"],
                      edge_match=lambda a, b: a["m"] == b["m"])
    for iso in gm.isomorphisms_iter():
        yield [iso[k] for k in range(g1.n)]


def periodic_equivalence(g1: PeriodicGraph, g2: PeriodicGraph, cell1=None, cell2=None,
                         perm=None, max_isomorphisms: int = 10000) -> Equivalence:
    """Level 2 (module docstring). Cells are needed only when they differ (basis change)."""
    if g1.policy.key != g2.policy.key:
        raise ValueError("graphs built with different connectivity policies cannot be compared")
    if g1.pbc != g2.pbc or Counter(g1.numbers) != Counter(g2.numbers) or len(g1.edges) != len(g2.edges):
        return Equivalence(False, "none")
    basis = np.eye(3, dtype=int)
    if cell1 is not None and cell2 is not None:
        basis = basis_change(cell1, cell2, g1.pbc)
        if basis is None:
            return Equivalence(False, "none")
    if perm is not None:
        shifts = _check_perm(g1, g2, perm, basis)
        return Equivalence(shifts is not None, "periodic_graph" if shifts is not None else "none",
                           list(perm), shifts, basis.tolist())
    if fingerprint(g1) != fingerprint(g2):
        return Equivalence(False, "none")
    for k, p in enumerate(_iter_isomorphisms(g1, g2)):
        if k >= max_isomorphisms:
            return Equivalence(False, "quotient", conclusive=False)
        shifts = _check_perm(g1, g2, p, basis)
        if shifts is not None:
            return Equivalence(True, "periodic_graph", p, shifts, basis.tolist())
    return Equivalence(False, "quotient" if quotient_isomorphic(g1, g2) else "none")


def _geometric_perms(a1: Atoms, a2: Atoms, basis, tol: float):
    """Bijections ``perm`` (and per-atom lattice shifts) mapping a1 onto a2 within ``tol`` after a
    global translation; translations are generated by aligning the rarest element's first atom
    with every atom of that element in a2."""
    n = len(a1)
    if n == 0:
        yield [], [], 0.0
        return
    cell2 = a2.cell.array
    pbc = a2.pbc
    pos1 = a1.positions @ np.linalg.inv(a1.cell.array) @ np.asarray(basis, float) @ cell2 \
        if abs(np.linalg.det(a1.cell.array)) > 1e-12 else a1.positions
    rare = min(set(a1.numbers), key=lambda z: (np.sum(a1.numbers == z), z))
    anchor = int(np.where(a1.numbers == rare)[0][0])
    inv2 = np.linalg.inv(cell2) if abs(np.linalg.det(cell2)) > 1e-12 else None
    for target in np.where(a2.numbers == rare)[0]:
        shift = a2.positions[target] - pos1[anchor]
        moved = pos1 + shift
        perm, shifts, dev = [-1] * n, [None] * n, []
        used = set()
        ok = True
        for k in range(n):
            cands = np.where(a2.numbers == a1.numbers[k])[0]
            d = a2.positions[cands] - moved[k]
            if inv2 is not None:
                f = d @ inv2
                w = np.where(pbc, np.rint(f), 0)
                d = (f - w) @ cell2
            else:
                w = np.zeros((len(cands), 3))
            dist = np.linalg.norm(d, axis=1)
            best = int(np.argmin(dist))
            if dist[best] > tol or int(cands[best]) in used:
                ok = False
                break
            used.add(int(cands[best]))
            perm[k], shifts[k] = int(cands[best]), [int(x) for x in w[best]]
            dev.append(d[best])
        if ok:
            dev = np.array(dev)
            dev -= dev.mean(axis=0)
            yield perm, shifts, float(np.sqrt((dev ** 2).sum(axis=1).mean()))


def geometric_equivalence(a1: Atoms, a2: Atoms, tol: float = 0.2, cell_tol: float = 1e-3) -> Equivalence:
    """Level 3: same elements, cells related by a unimodular basis change, positions within
    ``tol`` (Å, per atom) after a translation and lattice wrapping. Rotations are not searched."""
    if len(a1) != len(a2) or Counter(a1.numbers) != Counter(a2.numbers) or tuple(a1.pbc) != tuple(a2.pbc):
        return Equivalence(False, "none")
    basis = basis_change(a1.cell.array, a2.cell.array, a1.pbc, tol=cell_tol)
    if basis is None:
        return Equivalence(False, "none")
    best = min(_geometric_perms(a1, a2, basis, tol), key=lambda x: x[2], default=None)
    if best is None:
        return Equivalence(False, "none")
    return Equivalence(True, "geometric", best[0], best[1], basis.tolist(), best[2])


def structural_equivalence(a1: Atoms, a2: Atoms, policy=None, tol: float = 0.2,
                           g1: Optional[PeriodicGraph] = None, g2: Optional[PeriodicGraph] = None) -> Equivalence:
    """Geometric **and** periodic-graph equivalence under one atom correspondence (the default
    deduplication criterion of the network). Graph-equal but geometrically different structures
    (fcc vs. hcp site, tilted vs. upright adsorbate) are *not* equivalent; geometrically close
    structures whose bonds differ (a bond at the cutoff) are not either."""
    policy = ConnectivityPolicy.from_any(policy)
    g1 = g1 or PeriodicGraph.from_atoms(a1, policy)
    g2 = g2 or PeriodicGraph.from_atoms(a2, policy)
    if tuple(a1.pbc) != tuple(a2.pbc) or Counter(a1.numbers) != Counter(a2.numbers):
        return Equivalence(False, "none")
    basis = basis_change(a1.cell.array, a2.cell.array, a1.pbc, tol=1e-3)
    if basis is None:
        return Equivalence(False, "none")
    for perm, _, rmsd in sorted(_geometric_perms(a1, a2, basis, tol), key=lambda x: x[2]):
        shifts = _check_perm(g1, g2, perm, basis)
        if shifts is not None:
            return Equivalence(True, "periodic_graph_geometry", perm, shifts, basis.tolist(), rmsd)
    return Equivalence(False, "none")
