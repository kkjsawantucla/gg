"""Experimental inference of isolated, collinear edits from converged GG events."""
from dataclasses import asdict, dataclass
from itertools import permutations

import numpy as np
from ase.data import covalent_radii
from ase.geometry import find_mic

from gg.diff import graph_diff
from gg.graph import ConnectivityPolicy
from gg.identity import correspondence
from gg.network import atoms_from_json
from gg.periodic import PeriodicGraph

VERSION = "line-edit-v1"


@dataclass(frozen=True)
class Edit:
    policy: str
    elements: tuple
    before: tuple
    after: tuple
    # Each changed coordinate is reconstructed from a stationary role.
    anchors: tuple
    span: tuple
    offsets: tuple

    @property
    def key(self):
        return (self.policy, self.elements, self.before, self.after, self.anchors)


def _safe(a):
    # Restrict the 4 Å motif to a unique periodic copy.
    if a.pbc.any():
        if a.cell.rank != 3 or np.any(np.linalg.norm(a.cell.reciprocal()[a.pbc], axis=1) >= 1/8):
            return False
    return not a.constraints and np.isfinite(a.positions).all()


def _axis(a, ids):
    v = a.get_distances(ids[0], list(ids), mic=True, vector=True)
    length = np.linalg.norm(v[-1])
    if not 0 < length <= 4:
        return None
    unit = v[-1] / length
    x = v @ unit
    if np.any(np.diff(x) <= 0) or np.max(abs(v - x[:, None]*unit)) > 1e-6:
        return None
    return unit, x


def _edges(a, ids, policy):
    # Return an induced pattern only if the patch has no external bonds.
    distances = a.get_all_distances(mic=True)
    radii = covalent_radii[a.numbers]
    for i in ids:
        for j in range(len(a)):
            if j == i:
                continue
            d = distances[i, j]
            r = radii[i] + radii[j]
            cutoff = max(policy.max_bond, policy.max_bond_ratio*r)
            if abs(d-cutoff) < 0.04 or d < 0.75*r:
                return None
    edges = set()
    for i, j, _ in PeriodicGraph.from_atoms(a, policy).edges:
        if i not in ids and j not in ids:
            continue
        if i == j or i not in ids or j not in ids:
            return None
        pair = tuple(sorted((ids.index(i), ids.index(j))))
        if pair in edges:  # ambiguous bonded image
            return None
        edges.add(pair)
    return tuple(sorted(edges))


def infer(candidate, product, policy=ConnectivityPolicy()):
    """Infer a before/after edge set without dispatching on the edit type."""
    if not (_safe(candidate) and _safe(product)):
        return None
    mapping, _ = correspondence(product, candidate, substitutions=True)
    if (mapping is None or sorted(mapping) != list(range(len(candidate)))
            or not np.array_equal(candidate.cell.array, product.cell.array)
            or not np.array_equal(candidate.pbc, product.pbc)):
        return None
    diff = graph_diff(candidate, product, mapping=mapping, policy=policy)
    core = sorted({i for edge in diff.formed + diff.broken for i in edge["a"]})
    if diff.substituted or diff.image_changes or not 2 <= len(core) <= 4:
        return None
    final = product[np.argsort(mapping)]
    motion, lengths = find_mic(final.positions - candidate.positions, candidate.cell, candidate.pbc)
    moving = set(np.flatnonzero(lengths > 1e-6))
    if not moving or not moving < set(core):
        return None
    options = []
    for ids in permutations(core):
        axis = _axis(candidate, ids)
        if axis is None or _axis(final, ids) is None:
            continue
        unit, x = axis
        shift = motion[list(ids)] @ unit
        if np.max(abs(motion[list(ids)] - shift[:, None]*unit)) > 1e-6:
            continue
        y = x + shift
        if np.any(np.diff(y) <= 0) or y[-1]-y[0] > 4:
            continue
        before, after = _edges(candidate, ids, policy), _edges(final, ids, policy)
        if before is None or after is None or before == after:
            continue
        fixed = [k for k, i in enumerate(ids) if i not in moving]
        anchors = tuple(min(fixed, key=lambda j: abs(y[j]-v)) for v in y)
        options.append(Edit(policy.key, tuple(candidate[i].symbol for i in ids),
                            before, after, anchors, tuple(x), tuple(y-y[list(anchors)])))
    return min(options, key=lambda e: (e.key, e.span, e.offsets), default=None)


def proposals(parent, edit, policy=ConnectivityPolicy()):
    """Enumerate compatible placements, checking the entire incident edge set."""
    if not _safe(parent) or edit.policy != policy.key:
        return
    seen = set()
    for ids in permutations(range(len(parent)), len(edit.elements)):
        if tuple(parent[i].symbol for i in ids) != edit.elements:
            continue
        axis = _axis(parent, ids)
        if axis is None:
            continue
        unit, x = axis
        if np.max(abs(x-edit.span)) > 0.35 or _edges(parent, ids, policy) != edit.before:
            continue
        y = x[list(edit.anchors)] + edit.offsets
        if np.any(np.diff(y) <= 0) or y[-1]-y[0] > 4:
            continue
        out = parent.copy()
        out.positions[list(ids)] += (y-x)[:, None]*unit
        if _edges(out, ids, policy) != edit.after:
            continue
        key = np.round(out.positions, 8).tobytes()
        if key not in seen:
            seen.add(key)
            yield ids, out


def discover(network, run):
    """Pool distinct raw events and persist supporting evidence by source ID."""
    groups = {}
    for row in network.events("WHERE run=? AND kind='transformation'", (run,)):
        frames = (row["info"] or {}).get("frames")
        if row["relax_status"] != "converged" or not frames or len(frames) != 3:
            continue
        edit = infer(atoms_from_json(frames[1]), atoms_from_json(frames[2]), network.policy)
        if edit is None:
            continue
        source = row["id"]
        network.add_event("discovery", run=run, rule_version=VERSION, key=f"{VERSION}/{source}",
                          info={"source": source, "edit": asdict(edit)})
        groups.setdefault(edit.key, {})[source] = edit
    for key, events in groups.items():
        offsets = np.array([e.offsets for e in events.values()])
        spans = np.array([e.span for e in events.values()])
        if len(events) >= 2 and np.ptp(offsets, axis=0).max() <= 0.05:
            yield Edit(*key, tuple(np.median(spans, axis=0)),
                       tuple(np.median(offsets, axis=0))), sorted(events)
