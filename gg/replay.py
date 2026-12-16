"""Experimental isolated-pair association. No change to the production grammar."""
from dataclasses import asdict, dataclass
from itertools import permutations

import numpy as np
from ase.data import covalent_radii
from ase.geometry import find_mic
from ase.neighborlist import neighbor_list

from gg.diff import graph_diff
from gg.graph import ConnectivityPolicy, bond_pairs
from gg.identity import correspondence
from gg.network import atoms_from_json


@dataclass(frozen=True)
class Association:
    anchor: str
    mobile: str
    distance: float
    policy: str

    @property
    def key(self):
        return f"associate-v1/{self.policy}/{self.anchor}/{self.mobile}"


def _open(a, i, j, policy):
    # Both vertices must be isolated. Reject competing periodic images.
    pairs = bond_pairs(a, policy.max_bond_ratio, policy.max_bond)
    if i in pairs.i or j in pairs.i:
        return False
    cutoff = max(policy.max_bond, policy.max_bond_ratio * sum(covalent_radii[a.numbers[[i, j]]]))
    left, right, distances = neighbor_list("ijd", a, 1.7 * cutoff)
    ds = distances[(left == i) & (right == j)]
    return len(ds) == 1 and ds[0] > cutoff + 0.05


def extract(before, after, policy=ConnectivityPolicy()):
    """One new bond, one moving endpoint, unchanged spectators and cell."""
    mapping, _ = correspondence(after, before, substitutions=True)
    if (mapping is None or sorted(mapping) != list(range(len(before)))
            or not np.array_equal(before.pbc, after.pbc)
            or not np.array_equal(before.cell.array, after.cell.array)):
        return None
    diff = graph_diff(before, after, mapping=mapping, policy=policy)
    if len(diff.formed) != 1 or diff.broken or diff.image_changes or diff.substituted:
        return None
    i, j = diff.formed[0]["a"]
    if i == j or before[i].symbol == before[j].symbol or not _open(before, i, j, policy):
        return None
    aligned = after[np.argsort(mapping)]
    for anchor, mobile in ((i, j), (j, i)):
        d = aligned.get_distance(anchor, mobile, mic=True)
        rule = Association(before[anchor].symbol, before[mobile].symbol, float(d), policy.key)
        expected = _embed(before, anchor, mobile, rule, policy)
        if expected is not None:
            # Compare in minimum images even on the wrapping seam.
            _, residual = find_mic(aligned.positions - expected.positions, before.cell, before.pbc)
            if np.all(residual < 1e-6):
                return rule
    return None


def _embed(a, i, j, rule, policy):
    radii = sum(covalent_radii[a.numbers[[i, j]]])
    cutoff = max(policy.max_bond, policy.max_bond_ratio * radii)
    if not 0.8 * radii <= rule.distance < cutoff - 0.05:
        return None
    vector = a.get_distance(i, j, mic=True, vector=True)
    b = a.copy()
    b.positions[j] += vector * (rule.distance / np.linalg.norm(vector) - 1)
    delta = graph_diff(a, b, mapping=range(len(a)), policy=policy)
    if (len(delta.formed) == 1 and set(delta.formed[0]["a"]) == {i, j}
            and not delta.broken and not delta.image_changes):
        return b
    return None


def proposals(a, rule, policy=ConnectivityPolicy()):
    """Enumerate embeddings, leaving site selection to the caller."""
    if policy.key != rule.policy or a.constraints:
        return
    for i, j in permutations(range(len(a)), 2):
        if (a[i].symbol, a[j].symbol) != (rule.anchor, rule.mobile):
            continue
        if _open(a, i, j, policy):
            b = _embed(a, i, j, rule, policy)
            if b is not None:
                yield (i, j), b


def observe(network, source):
    """Attach a provisional rule to its converged transformation, once."""
    row = network.event(source)
    if row["kind"] != "transformation" or row["relax_status"] != "converged":
        return
    frames = (row["info"] or {}).get("frames")
    if not frames or len(frames) != 3:
        return
    learned = extract(atoms_from_json(frames[1]), atoms_from_json(frames[2]), network.policy)
    if learned:
        network.add_event("discovery", run=row["run"], step=row["step"], rule=learned.key,
                          rule_version="associate-v1", key=f"source/{source}",
                          info=dict(source=source, association=asdict(learned)))


def library(network, run):
    """Group distinct supporting events. Abstain on dispersed lengths."""
    groups = {}
    for row in network.events("WHERE run=? AND kind='discovery' AND rule_version='associate-v1'", (run,)):
        rule = Association(**row["info"]["association"])
        groups.setdefault(rule.key, {})[row["info"]["source"]] = rule
    for support in groups.values():
        distances = [r.distance for r in support.values()]
        if len(support) >= 2 and np.ptp(distances) <= 0.05:
            prototype = asdict(next(iter(support.values())))
            prototype["distance"] = float(np.median(distances))
            yield Association(**prototype), sorted(support)
