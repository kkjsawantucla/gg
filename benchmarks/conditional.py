"""Frozen selection on unseen spectator graphs. Run with a new output directory."""
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import platform
import sys
from time import process_time

import numpy as np

from benchmarks.interacting import Ring

FAMILIES = ("density", "adjacency", "parity", "permuted")
ARMS = ("rewrite", "guard_static", "adaptive", "exemplar", "exact", "count")
FIXED = (0.90, 1.08)
PENALTY = 0.004


def orbit(bits):
    return {s[i:] + s[:i] for s in (bits, bits[::-1]) for i in range(8)}


PATTERNS = sorted({min(orbit(p)) for p in product((0, 1), repeat=8)})
TEST = tuple(range(1, 30, 3))
TRAIN = tuple(i for i in range(30) if i not in TEST)


def features(p):
    return (sum(p),) + tuple(sum(p[i] * p[(i+d) % 8] for i in range(4 if d == 4 else 8))
                             for d in range(1, 5))


X = tuple(map(features, PATTERNS))


def universe(family, seed):
    rng = np.random.default_rng(seed)
    opened = rng.uniform(1.58, 1.90, 30)
    shifts = rng.uniform(-0.035, 0.035, 30)
    centers = np.column_stack([opened, 0.915 + shifts, 1.065 + shifts])
    labels = {"density": [x[0] >= 4 for x in X],
              "adjacency": [x[1] >= 2 for x in X],
              "parity": [x[0] % 2 for x in X]}
    labels["permuted"] = rng.permutation(labels["adjacency"])
    return centers, np.asarray(labels[family], int) ^ int(rng.integers(2))


def offsets(label):
    return (0., -0.084, -0.078) if label == 0 else (0., -0.078, -0.084)


def isolated(centers, label, radius):
    energy = offsets(label)
    state = int(np.argmin((centers - radius)**2 + energy))
    if state == 0:
        raise ValueError("open product")
    return float(centers[state]), energy[state]


def reference(costs):
    """Condition on the first site and propagate minimum chain energies."""
    def edge(a, b):
        return PENALTY if a == b and a != 0 else 0.

    best = float("inf")
    for first in range(3):
        prev = {first: costs[0][first]}
        for cost in costs[1:]:
            prev = {b: cost[b] + min(v + edge(a, b) for a, v in prev.items())
                    for b in range(3)}
        best = min(best, min(v + edge(a, first) for a, v in prev.items()))
    return best


class ConditionalRing(Ring):
    """Reuse the exact active-branch descent with site-specific offsets."""
    def __init__(self, centers, labels):
        n = len(labels)
        self.states = np.array(list(product(range(3), repeat=n)))
        costs = np.array([offsets(y) for y in labels])
        self.centers = centers[np.arange(n), self.states]
        same = (self.states == np.roll(self.states, 1, axis=1)) & (self.states != 0)
        self.energy = costs[np.arange(n), self.states].sum(axis=1) + PENALTY * same.sum(axis=1)
        self.opt = reference(costs)
        if abs(self.opt - self.energy.min()) > 1e-12:
            raise ValueError("inconsistent ring reference")
        # Changing one bound label can save at most .006 + 2 penalties.
        # Opening/closing saves at most .084 + 2 penalties. Telescope over sites.
        if (np.min((centers[:, 1] - centers[:, 2])**2) <= 0.006 + 2*PENALTY or
                np.min((centers[:, :1] - centers[:, 1:])**2) <= 0.084 + 2*PENALTY):
            raise ValueError("cannot certify stable centers")


def majority(values):
    return int(2 * sum(values) > len(values))


def fit(observations):
    """Only training outcomes enter this function. IDs index public geometry."""
    ids = tuple(sorted(observations))
    wins = {i: int(o["energy"][1] < o["energy"][0]) for i, o in observations.items()}

    @lru_cache(None)
    def grow(group, depth):
        action = majority([wins[i] for i in group])
        sources = [i for i in group if wins[i] == action]
        radius = float(np.median([observations[i]["radii"][action] for i in sources]))
        node = dict(action=action, radius=radius, sources=sources)
        score = (len(group) - len(sources), 0)
        if not depth or not score[0]:
            return score, node
        for f in range(5):
            for threshold in sorted({X[i][f] for i in group})[1:]:
                left = tuple(i for i in group if X[i][f] < threshold)
                right = tuple(i for i in group if X[i][f] >= threshold)
                a, lo = grow(left, depth-1)
                b, hi = grow(right, depth-1)
                trial = (a[0]+b[0], 1+a[1]+b[1])
                if trial < score:
                    score = trial
                    node = dict(feature=f, threshold=threshold, lo=lo, hi=hi)
        return score, node

    _, tree = grow(ids, 2)
    x = np.array([X[i] for i in ids], float)
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    scale[scale == 0] = 1
    gram = np.diag([0.] + [1.]*5)
    rhs = np.zeros(6)
    for i in ids:
        row = np.r_[1., (X[i] - center)/scale]
        e = observations[i]["energy"]
        gram += np.outer(row, row)
        rhs += row * (e[0] - e[1])
    weights = np.linalg.solve(gram, rhs)
    default = majority(list(wins.values()))

    def predict(i, opened):
        leaf = tree
        while "feature" in leaf:
            leaf = leaf["lo" if X[i][leaf["feature"]] < leaf["threshold"] else "hi"]
        score = np.r_[1., (X[i]-center)/scale] @ weights
        peers = [wins[j] for j in ids if X[i][0] == X[j][0]]

        def distance(j):
            h = min(sum(a != b for a, b in zip(PATTERNS[i], p)) for p in orbit(PATTERNS[j]))
            return h, abs(opened - observations[j]["open"]), j

        source = min(ids, key=distance)
        return dict(rewrite=leaf["radius"], guard_static=FIXED[leaf["action"]],
                    adaptive=FIXED[int(score > 1e-12)],
                    exemplar=observations[source]["radii"][wins[source]],
                    exact=FIXED[wins.get(i, default)],
                    count=FIXED[majority(peers) if peers else default])

    return tree, predict


def block(family, seed):
    centers, labels = universe(family, seed)
    training = {}
    for i in TRAIN:
        radii, energy = zip(*(isolated(centers[i], labels[i], r) for r in FIXED))
        training[i] = dict(open=float(centers[i, 0]), radii=radii, energy=energy)
    tree, predict = fit(training)
    # Materialize all choices before any held-out outcomes are evaluated.
    choices = {i: predict(i, float(centers[i, 0])) for i in TEST}
    rng = np.random.default_rng([seed, 47])
    layouts = rng.permutation(TEST).reshape(2, 5).tolist()
    orders = [rng.permutation(5).tolist() for _ in layouts]
    rings = [ConditionalRing(centers[p], labels[p]) for p in layouts]
    arms = {}
    for arm in ARMS:
        radii = [choices[i][arm] for i in TEST]
        hits = [int(isolated(centers[i], labels[i], r)[1] == -0.084)
                for i, r in zip(TEST, radii)]
        traces, gaps = [], []
        for ring, layout, order in zip(rings, layouts, orders):
            state = 0
            trace, curve = [], []
            best = 0.
            for site in order:
                state = ring.descend(state, site, choices[layout[site]][arm])
                trace.append(state)
                best = min(best, ring.energy[state])
                curve.append(round(float(best - ring.opt), 10))
            traces.append(trace)
            gaps.append(curve)
        arms[arm] = dict(radii=radii, hits=hits, traces=traces, gaps=gaps)
    return dict(family=family, seed=seed, training=training, tree=tree, layouts=layouts,
                orders=orders, optima=[float(r.opt) for r in rings], arms=arms)


def summarize(rows):
    samples = np.random.default_rng(1234).integers(30, size=(10000, 30))
    summary = {}
    for family in FAMILIES:
        group = [row["arms"] for row in rows if row["family"] == family]
        summary[family] = {}
        curves = {a: np.array([g[a]["gaps"] for g in group]) for a in ARMS}
        for arm, curve in curves.items():
            final = curve[:, :, -1]
            delta = (curves["rewrite"][:, :, -1] - final).mean(axis=1)
            summary[family][arm] = dict(
                correct=sum(sum(g[arm]["hits"]) for g in group),
                gap=float(final.mean()), prefix=float(curve.mean()),
                optimal=int((final == 0).sum()), delta=float(delta.mean()),
                ci=np.quantile(delta[samples].mean(axis=1), [.025, .975]).tolist())
    return summary


def main(folder):
    start = process_time()
    folder.mkdir()
    rows = []
    with (folder / "blocks.jsonl").open("x", encoding="utf8", newline="\n") as log:
        for family in FAMILIES:
            for seed in range(30):
                row = block(family, seed)
                rows.append(row)
                log.write(json.dumps(row, separators=(",", ":")) + "\n")
    summary = dict(results=summarize(rows), train=TRAIN, test=TEST, patterns=PATTERNS,
                   calls=len(rows)*(2*len(TRAIN) + 2*len(TEST)*len(ARMS)),
                   python=platform.python_version(), numpy=np.__version__,
                   cpu_seconds=process_time()-start)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
