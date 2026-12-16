"""Experimental context-ranked bond edits on caller-matched, ordered roles."""
from dataclasses import dataclass
from itertools import combinations
from operator import index

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.geometry import find_mic
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from gg.diff import graph_diff
from gg.graph import ConnectivityPolicy
from gg.supported_edits import _aligned, _neighbors


@dataclass(frozen=True)
class Observation:
    source: str
    pattern: tuple
    after: tuple
    context: tuple
    displacement: tuple


@dataclass(frozen=True)
class Proposal:
    atoms: Atoms
    sources: tuple
    formed: tuple
    broken: tuple
    score: float


def _indices(a, ids):
    ids = tuple(map(index, ids))
    if not ids or len(set(ids)) != len(ids) or min(ids) < 0 or max(ids) >= len(a):
        raise ValueError("expected unique, nonempty atom indices")
    return ids


def _movable(a, ids):
    if any(not isinstance(c, FixAtoms) or set(c.get_indices()).intersection(ids)
           for c in a.constraints):
        raise ValueError("unsupported constraint or fixed mobile atom")


def support_context(atoms, anchors, substrate, neighbors, *, normal, policy=ConnectivityPolicy()):
    """Coordination, relative height and sorted neighbor distances per ordered anchor."""
    anchors = _indices(atoms, anchors)
    surface = set(_indices(atoms, substrate))
    neighbors = _indices(atoms, neighbors)
    z = np.asarray(normal, float)
    if (not surface.issuperset(anchors) or surface.intersection(neighbors)
            or z.shape != (3,) or not np.isfinite(z).all() or np.linalg.norm(z) < 1e-10):
        raise ValueError("invalid surface roles or normal")
    z = z / np.linalg.norm(z)
    if np.any(abs(atoms.cell.array[atoms.pbc] @ z) > 1e-8):
        raise ValueError("height requires a nonperiodic normal")
    adj = _neighbors(atoms, policy)
    height = atoms.positions @ z
    top = max(height[list(surface)])
    features = []
    for i in anchors:
        features.extend((len(adj[i] & surface), float(height[i]-top)))
        features.extend(sorted(atoms.get_distances(i, list(neighbors), mic=True)))
    return tuple(features)


def _edges(a, ids, policy):
    adj = _neighbors(a, policy)
    return tuple((i, j) for i, j in combinations(range(len(ids)), 2) if ids[j] in adj[ids[i]])


def _inputs(a, mobile, supports, normal, context, policy):
    mobile, supports = tuple(mobile), tuple(supports)
    ids = _indices(a, mobile + supports)
    x = np.asarray(context, float)
    z = np.asarray(normal, float)
    if (not mobile or len(supports) < 2 or x.ndim != 1 or not x.size or z.shape != (3,)
            or not np.isfinite(x).all() or not np.isfinite(z).all()
            or not np.isfinite(a.positions).all() or np.linalg.norm(z) < 1e-10):
        raise ValueError("invalid roles, geometry, normal or context")
    _movable(a, mobile)
    z = z / np.linalg.norm(z)
    v = a.get_distance(*supports[:2], mic=True, vector=True)
    v -= z * (v @ z)
    if np.linalg.norm(v) < 1e-10:
        raise ValueError("degenerate support frame")
    v /= np.linalg.norm(v)
    frame = np.stack([v, np.cross(z, v), z])
    pattern = (policy.key, len(mobile), tuple(a.numbers[list(ids)]), _edges(a, ids, policy))
    return ids, x, frame, pattern


def observe(parent, outcome, mobile, supports, *, normal, context, source, policy=ConnectivityPolicy()):
    """Record an induced edit in a local frame. Use one source ID per independent event."""
    if not isinstance(source, str) or not source:
        raise ValueError("expected a source ID")
    ids, x, frame, pattern = _inputs(parent, mobile, supports, normal, context, policy)
    final = _aligned(parent, outcome)
    diff = graph_diff(parent, final, mapping=np.arange(len(parent)), policy=policy)
    after = _edges(final, ids, policy)
    n = pattern[1]
    changed = set(pattern[-1]) ^ set(after)
    if diff.image_changes or not changed or any(i >= n for i, j in changed):
        raise ValueError("expected a local mobile edit with stable support topology")
    delta = find_mic(final.positions-parent.positions, parent.cell, parent.pbc)[0]
    local = delta[list(ids[:n])] @ frame.T
    return Observation(source, pattern, after, tuple(x), tuple(map(tuple, local)))


def propose(parent, mobile, supports, samples, *, normal, context, count=2,
            policy=ConnectivityPolicy()):
    """Select the nearest recurring edit and return its mean displacement proposal.

    Formed and broken pairs are targets in parent indices. Return None if unsupported.
    """
    count = index(count)
    if count < 1:
        raise ValueError("positive count required")
    ids, x, frame, pattern = _inputs(parent, mobile, supports, normal, context, policy)
    groups = {}
    for sample in samples:
        if sample.pattern != pattern:
            continue
        if len(sample.context) != len(x):
            raise ValueError("inconsistent context dimension")
        distance = round(float(np.linalg.norm(x-sample.context)), 12)
        key = (distance, sample.source, sample.displacement)
        group = groups.setdefault(sample.after, {})
        if sample.source not in group or key < group[sample.source]:
            group[sample.source] = key
    choices = []
    for after, group in groups.items():
        if len(group) >= count:
            nearest = sorted(group.values())[:count]
            choices.append((round(sum(r[0] for r in nearest)/count, 12), after, nearest))
    if not choices:
        return None
    score, after, nearest = min(choices)
    candidate = parent.copy()
    delta = np.mean([r[2] for r in nearest], axis=0) @ frame
    candidate.positions[list(ids[:pattern[1]])] += delta

    def pairs(edges):
        return tuple((ids[i], ids[j]) for i, j in sorted(edges))

    before = set(pattern[-1])
    return Proposal(candidate, tuple(r[1] for r in nearest), pairs(set(after)-before),
                    pairs(before-set(after)), score)


def project_contacts(atoms, fragments, bounds, *, clearance=0.0):
    """Jointly move rigid fragments to satisfy (i, j, lower, upper) distances in Å.

    Optional clearance is an absolute minimum distance in Å between a fragment
    and all external atoms. No restraints are attached to the returned copy.
    """
    groups = [_indices(atoms, g) for g in fragments]
    mobile = _indices(atoms, [i for g in groups for i in g])
    _movable(atoms, mobile)
    owner = {i: k for k, g in enumerate(groups) for i in g}
    if not np.isfinite(clearance) or clearance < 0 or not np.isfinite(atoms.positions).all():
        raise ValueError("invalid geometry or clearance")
    limits = {}
    for i, j, lo, hi in bounds:
        pair = tuple(sorted(_indices(atoms, [i, j])))
        if not 0 < lo < hi < np.inf or owner.get(i) == owner.get(j) or pair in limits:
            raise ValueError("expected unique external contact intervals")
        limits[pair] = (lo, hi)
    if not limits:
        raise ValueError("no contact bounds")
    if clearance:
        for i in mobile:
            for j in range(len(atoms)):
                if owner[i] != owner.get(j):
                    limits.setdefault(tuple(sorted((i, j))), (clearance, np.inf))
    left, right = np.array(list(limits)).T
    low, high = np.array(list(limits.values())).T
    low = np.maximum(low, clearance)
    if np.any(low >= high):
        raise ValueError("incompatible clearance")
    centered = []
    for g in groups:
        xyz = atoms.get_distances(g[0], list(g), mic=True, vector=True)
        for i, j in combinations(range(len(g)), 2):
            if not np.allclose(xyz[j]-xyz[i], atoms.get_distance(g[i], g[j], mic=True, vector=True)):
                raise ValueError("fragment spans multiple images")
        centered.append(xyz-xyz.mean(axis=0))

    def offset(x):
        shifts = np.zeros_like(atoms.positions)
        for g, xyz, z in zip(groups, centered, x.reshape(-1, 6)):
            shifts[list(g)] = Rotation.from_rotvec(z[3:]).apply(xyz)-xyz+z[:3]
        return shifts

    def margins(x):
        p = atoms.positions + offset(x)
        d = find_mic(p[left]-p[right], atoms.cell, atoms.pbc)[1]
        return np.r_[d-low, (high-d)[np.isfinite(high)]]

    # Central differences avoid spurious torques on symmetric fragments.
    # Check actual distances separately from the solver's stopping criterion.
    fit = minimize(lambda x: np.sum(offset(x)**2), np.zeros(6*len(groups)),
                   method="SLSQP", jac="3-point", constraints={"type": "ineq", "fun": margins},
                   options={"ftol": 1e-8, "maxiter": 300})
    if not fit.success or not np.all(margins(fit.x) >= -1e-6):
        raise ValueError(f"no feasible projection found ({fit.message})")
    result = atoms.copy()
    result.positions[:] += offset(fit.x)
    return result
