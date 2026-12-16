"""Offline, finite interacting wells. See docs/research/interacting-plan.md."""
import hashlib
import json
import platform
import sys
from itertools import product
from pathlib import Path
from time import process_time

import ase
import numpy as np
from ase import Atoms

from gg.network import Network, atoms_to_json
from gg.replay import library, observe
from gg.selection import ensure_ids

FAMILIES = ("aligned", "rotated", "decoy", "alternative")
ARMS = ("lab", "static", "rewrite", "nearest", "swapped")
GRID = (0.30, 0.45, 0.60, 0.75, 0.90)
J = 0.075
DONORS = np.array([1.56, 1.90])


def exact_ring(cost):
    """Min-sum chain conditioned on the first state, closing the last edge."""
    best = float("inf")
    for first in range(len(cost)):
        prev = {first: cost[first]}
        for _ in range(3):
            prev = {j: cost[j] + min(v + J * bool(i and j) for i, v in prev.items())
                    for j in range(len(cost))}
        best = min(best, min(v + J * bool(last and first) for last, v in prev.items()))
    return float(best)


class Ring:
    def __init__(self, family, seed):
        rng = np.random.default_rng(seed)
        base = rng.uniform(0.94, 1.04)
        self.donors = base + rng.permutation([-0.02, 0.02])
        opened = rng.uniform(*DONORS, 4)
        bound = np.interp(opened, DONORS, self.donors)
        angle = rng.uniform(-np.pi, np.pi, 4)
        self.cos = np.ones(4) if family == "aligned" else np.cos(angle)
        costs = [0., -0.084]
        lengths = [opened, bound]
        if family in ("decoy", "alternative"):
            lengths.append(bound + 0.09 * rng.choice([-1, 1], 4))
            costs.append(costs[1] + (0.0064 if family == "decoy" else -0.0064))
        self.k = len(costs)
        self.states = np.array(list(product(range(self.k), repeat=4)))
        self.centers = np.array(lengths)[self.states, np.arange(4)]
        occupied = self.states != 0
        edges = (occupied & np.roll(occupied, 1, axis=1)).sum(axis=1)
        self.energy = np.array(costs)[self.states].sum(axis=1) + J * edges
        self.opt = exact_ring(costs)
        if not np.isclose(self.energy.min(), self.opt, atol=1e-12, rtol=0):
            raise ValueError("reference mismatch")
        values = ((self.centers[:, None] - self.centers)**2).sum(axis=2) + self.energy
        if np.any(np.partition(values, 1)[:, 1] <= self.energy + 1e-12):
            raise ValueError("unstable center")

    def descend(self, parent, site, radius):
        x = self.centers[parent].copy()
        x[site] = radius
        return int(np.argmin(self.energy + ((self.centers - x)**2).sum(axis=1)))

    def probes(self, seed):
        rng = np.random.default_rng([seed, 1])
        for t in range(24):
            site = (t + t // 8) % 4
            state = np.zeros(4, dtype=int)
            for j in range(3):
                if (t % 8) & (1 << j):
                    state[(site + 1 + j) % 4] = rng.integers(1, self.k)
            yield int(np.ravel_multi_index(tuple(state), (self.k,) * 4)), site


def learn(ring):
    """One isolated GG network per block. Read observed radii from products."""
    examples = []
    with Network(":memory:") as net:
        for step, (opened, equilibrium) in enumerate(zip(DONORS, ring.donors)):
            a = Atoms("OH", positions=[[0, 0, 0], [opened, 0, 0]], cell=[8]*3, pbc=True)
            ensure_ids(a)
            b = a.copy()
            b.positions[1, 0] = 1.24
            z = b.copy()
            which = np.argmin([(1.24 - opened)**2, (1.24 - equilibrium)**2 - 0.084])
            z.positions[1, 0] = (opened, equilibrium)[which]
            sid = net.add_structure(a, "minimum", "donor")[0]
            row = net.record_transformation(
                sid, b, z, parent_atoms=a, rule="donor-kick", run="donor", step=step,
                calculator="isolated-well", energy=-0.084 * which, relax_status="converged",
                info={"frames": list(map(atoms_to_json, (a, b, z)))})
            observe(net, row["event"])
            examples.append(float(z.get_distance(0, 1)))
        (rule, sources), = library(net, "donor")
    return dict(radius=rule.distance, examples=examples, sources=sources, key=rule.key)


def place(ring, parent, site, arm, amplitude, evidence):
    """Analytic radial projection of each intervention on an isolated pair."""
    if ring.states[parent, site]:
        return ring.centers[0, site]
    r = ring.centers[parent, site]
    if arm == "lab":
        return np.sqrt(r*r + 0.09 - 0.6*r*ring.cos[site])
    if arm == "static":
        return r - amplitude
    if arm == "rewrite":
        return evidence["radius"]
    idx = int(np.argmin(abs(DONORS - r)))
    return evidence["examples"][idx if arm == "nearest" else 1 - idx]


def tune(family):
    scores = []
    rings = [Ring(family, seed) for seed in range(100, 105)]
    for amp in GRID:
        scores.append(float(np.mean([ring.energy[ring.descend(0, i, ring.centers[0, i] - amp)]
                                     for ring in rings for i in range(4)])))
    return GRID[int(np.argmin(scores))], scores


def block(family, seed, amplitude):
    ring = Ring(family, seed)
    evidence = learn(ring)
    probes = list(ring.probes(seed))
    sites = np.random.default_rng([seed, 2]).integers(4, size=22).tolist()
    arms = {}
    for arm in ARMS:
        def attempt(parent, site):
            radius = place(ring, parent, site, arm, amplitude, evidence)
            if not 0.6 <= radius <= 2.21:
                raise ValueError("outside radial domain")
            return ring.descend(parent, site, radius)

        outcomes = [attempt(p, i) for p, i in probes]
        parent = 0
        best = 0.
        trace, gaps = [], []
        for t, site in enumerate(sites, 1):
            end = attempt(parent, site)
            trace.append(end)
            best = min(best, ring.energy[end])
            gaps.append(round(float(best - ring.opt), 10))
            if ring.energy[end] <= ring.energy[parent] + 1e-12 or t % 4 == 0:
                parent = end
        arms[arm] = dict(outcomes=outcomes, trace=trace, gaps=gaps)
    return dict(family=family, seed=seed, evidence=evidence, amp=amplitude, probes=probes,
                sites=sites, optimum=ring.opt, arms=arms)


def summarize(rows):
    out = {}
    for family in FAMILIES:
        group = [x for x in rows if x["family"] == family]
        energy = Ring(family, 0).energy
        def matrix(arm, key):
            return np.array([x["arms"][arm][key] for x in group])

        by_arm = {}
        target = matrix("rewrite", "outcomes")
        bootstrap = np.random.default_rng(1234).integers(30, size=(10000, 30))
        for arm in ARMS:
            gaps = matrix(arm, "gaps")
            delta = (matrix("rewrite", "gaps") - gaps).mean(axis=1)
            results = matrix(arm, "outcomes")
            diff = energy[target] - energy[results]
            by_arm[arm] = dict(gap=float(gaps.mean()), hits=int((gaps[:, -1] == 0).sum()),
                               delta=float(delta.mean()),
                               ci=np.quantile(delta[bootstrap].mean(axis=1), [.025, .975]).tolist(),
                               changed=int((target != results).sum()), lower=int((diff < -1e-10).sum()),
                               higher=int((diff > 1e-10).sum()))
        out[family] = by_arm
    return out


def main(folder):
    start = process_time()
    folder.mkdir()
    rows, tuning = [], {}
    with (folder / "blocks.jsonl").open("x", encoding="utf8", newline="\n") as log:
        for family in FAMILIES:
            amp, scores = tune(family)
            tuning[family] = dict(amp=amp, scores=scores)
            for seed in range(30):
                if process_time() - start > 14300:
                    raise TimeoutError("CPU limit")
                row = block(family, seed, amp)
                rows.append(row)
                log.write(json.dumps(row, separators=(",", ":")) + "\n")
    report = dict(results=summarize(rows), tuning=tuning, blocks=len(rows),
                  calls=len(rows)*(2 + 5*46) + 400, python=platform.python_version(),
                  numpy=np.__version__, ase=ase.__version__, cpu_seconds=process_time()-start,
                  sha256=hashlib.sha256((folder / "blocks.jsonl").read_bytes()).hexdigest())
    (folder / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
