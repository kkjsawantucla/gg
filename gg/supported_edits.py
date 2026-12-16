"""Axial single-atom moves and grouped selection of support features."""
from dataclasses import dataclass
from itertools import combinations, permutations, product

import numpy as np
from ase.geometry import find_mic

from gg.diff import graph_diff
from gg.graph import ConnectivityPolicy
from gg.identity import correspondence
from gg.periodic import PeriodicGraph


@dataclass(frozen=True)
class Hop:
    policy: str
    element: str
    sizes: tuple
    topology: tuple
    scale: float


def _neighbors(a, policy):
    adj = [set() for _ in a]
    for i, j, _ in PeriodicGraph.from_atoms(a, policy).edges:
        if i == j or j in adj[i]:
            raise ValueError("ambiguous periodic support")
        adj[i].add(j)
        adj[j].add(i)
    return adj


def _roles(a, b, mobile, policy):
    old, new = _neighbors(a, policy), _neighbors(b, policy)
    for i in range(len(a)):
        if i != mobile and old[i] - {mobile} != new[i] - {mobile}:
            raise ValueError("support reconstruction")
    x, y = old[mobile], new[mobile]
    groups = (x-y, x & y, y-x)
    if any(not 1 <= len(group) <= 3 for group in groups):
        raise ValueError("unsupported boundary")
    return groups, old


def _signature(groups, adj, colors=None):
    # Quotient out role-preserving permutations only.
    def encode(order):
        edges = tuple(int(j in adj[i]) for i, j in combinations(order, 2))
        return edges if colors is None else (edges, tuple(colors[i] for i in order))

    return min(encode(sum(p, ())) for p in product(*(permutations(g) for g in groups)))


def _step(a, mobile, lost, shared):
    def center(indices):
        return a.get_distances(mobile, sorted(indices), mic=True, vector=True).mean(axis=0)
    v = center(shared) - center(lost)
    if np.linalg.norm(v) < 1e-6:
        raise ValueError("degenerate direction")
    return v


def _aligned(parent, outcome):
    mapping, _ = correspondence(outcome, parent)
    if (mapping is None or sorted(mapping) != list(range(len(parent)))
            or not np.array_equal(parent.cell.array, outcome.cell.array)
            or not np.array_equal(parent.pbc, outcome.pbc)):
        raise ValueError("unverified frame")
    if not all(np.isfinite(a.positions).all() for a in (parent, outcome)):
        raise ValueError("nonfinite coordinates")
    return outcome[np.argsort(mapping)]


def infer_hop(parent, outcome, policy=ConnectivityPolicy()):
    """Infer an axial hop from a persistent-ID pair with stationary surroundings."""
    final = _aligned(parent, outcome)
    delta = graph_diff(parent, final, mapping=np.arange(len(parent)), policy=policy)
    vectors, distances = find_mic(final.positions-parent.positions, parent.cell, parent.pbc)
    moving = np.flatnonzero(distances > 1e-6)
    if len(moving) != 1 or delta.image_changes:
        raise ValueError("requires one mobile atom without image changes")
    m = int(moving[0])
    groups, adj = _roles(parent, final, m, policy)
    direction = _step(parent, m, *groups[:2])
    scale = float(vectors[m] @ direction / (direction @ direction))
    if scale <= 0 or np.linalg.norm(vectors[m]-scale*direction) > 1e-6:
        raise ValueError("non-axial hop")
    return Hop(policy.key, parent[m].symbol, tuple(map(len, groups)), _signature(groups, adj), scale)


FEATURES = ("exclusive", "shared_interaction", "aligned_contacts", "exterior_contacts")


def apply_hop(parent, hop, mobile, shared, *, species, policy=ConnectivityPolicy()):
    """Return a proposed structure, species contrasts and element-labelled signature."""
    if not 0 <= mobile < len(parent) or not isinstance(species, str):
        raise ValueError("invalid mobile index or species")
    if parent.constraints or parent[mobile].symbol != hop.element or hop.policy != policy.key:
        raise ValueError("incompatible parent")
    shared = set(shared)
    old = _neighbors(parent, policy)[mobile]
    if not shared < old or len(shared) != hop.sizes[1]:
        raise ValueError("invalid support selection")
    candidate = parent.copy()
    step = hop.scale * _step(parent, mobile, old-shared, shared)
    if not np.isfinite(step).all() or not np.allclose(
            step, find_mic(step, parent.cell, parent.pbc)[0], rtol=0, atol=1e-6):
        raise ValueError("ambiguous displacement")
    candidate.positions[mobile] += step
    if graph_diff(parent, candidate, mapping=np.arange(len(parent)), policy=policy).image_changes:
        raise ValueError("image change")
    groups, adj = _roles(parent, candidate, mobile, policy)
    if (groups[1] != shared or tuple(map(len, groups)) != hop.sizes
            or _signature(groups, adj) != hop.topology):
        raise ValueError("boundary mismatch")
    lost, common, gained = groups
    shell = set.union(*groups)
    selected = {i for i, atom in enumerate(parent) if atom.symbol == species}

    def difference(f):
        return sum(f(i) for i in gained) - sum(f(i) for i in lost)

    contrast = difference(lambda i: int(i in selected))
    aligned = difference(lambda i: len(adj[i] & common & selected) if i in selected else 0)
    outside = difference(lambda i: len((adj[i] - shell) & selected))
    features = (contrast, contrast*len(common & selected), aligned, outside)
    literal = _signature(groups, adj, parent.get_chemical_symbols())
    return candidate, features, literal


@dataclass(frozen=True)
class Model:
    columns: tuple
    weights: tuple
    cv_mae: float

    def predict(self, features):
        return float(sum(features[i]*w for i, w in zip(self.columns, self.weights)))


def fit(training, *, tolerance=0.0):
    """Block cross-validation. Inputs are (feature vector, gain, group ID)."""
    training = list(training)
    x = np.array([r[0] for r in training], float)
    y = np.array([r[1] for r in training], float)
    groups = [r[2] for r in training]
    if (x.ndim != 2 or x.shape[1] != len(FEATURES) or y.ndim != 1 or
            not np.isfinite(x).all() or not np.isfinite(y).all() or not 0 <= tolerance < np.inf):
        raise ValueError("expected finite support features, scalar gains and nonnegative tolerance")
    if len(set(groups)) < 2:
        raise ValueError("at least two training groups required")
    models = []
    for size in range(x.shape[1]+1):
        for cols in combinations(range(x.shape[1]), size):
            design = x[:, list(cols)]
            pred = np.zeros(len(y))
            for group in dict.fromkeys(groups):
                test = np.array([g == group for g in groups])
                w = np.linalg.lstsq(design[~test], y[~test], rcond=None)[0]
                pred[test] = design[test] @ w
            weights = np.linalg.lstsq(design, y, rcond=None)[0]
            models.append(Model(cols, tuple(weights), float(np.mean(abs(y-pred)))))
    limit = min(m.cv_mae for m in models) + tolerance
    selected = min((m for m in models if m.cv_mae <= limit),
                   key=lambda m: (len(m.columns), m.cv_mae, m.columns))
    return selected, models
