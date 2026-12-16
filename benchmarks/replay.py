"""Run with python -m benchmarks.replay NEW_DIRECTORY."""
import json
import platform
import sys
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

import ase
import numpy as np
from ase import Atoms

from gg.network import Network, atoms_to_json
from gg.replay import library, observe, proposals
from gg.selection import ensure_ids
from gg.transform.grammar import Grammar

STATIC = {"rules": {"kick": {"rule": {
    "pattern": {"atoms": {"X": {"element": "H"}}},
    "actions": [{"translate": {"atom": "X", "vector": [-0.3, 0, 0]}}],
}}}}
MODEL = "paired-wells-v1"


def relax(a):
    """Exact descent on the lower of two quadratics per indexed pair."""
    b = a.copy()
    energy = 0.0
    for i in range(0, len(a), 2):
        v = a.positions[i + 1] - a.positions[i]
        r = np.linalg.norm(v)
        if not 0.6 < r < 2:
            raise ValueError("outside toy domain")
        bound = (r - 0.98)**2 - 0.16 < (r - 1.7)**2
        b.positions[i + 1] = a.positions[i] + v / r * (0.98 if bound else 1.7)
        energy -= 0.16 if bound else 0
    return b, energy


def run(path, seed, adaptive, budget=6, *, site_only=False):
    start = perf_counter()
    path = Path(path)
    path.touch(exist_ok=False)
    grammar = Grammar(STATIC)
    parent = Atoms("OH" * 4, positions=[[x, y, 0] for y in range(0, 20, 5)
                                        for x in (0, 1.7)], cell=[10, 20, 10], pbc=True)
    ensure_ids(parent)
    name = "site" if site_only else "replay" if adaptive else "static"
    adaptive = adaptive or site_only
    energy = 0.0
    curve = []
    reuses = 0
    with Network(str(path), equivalence={"tol": 0.01}) as net:
        net.run_record(name, "synthetic", config=dict(seed=seed, budget=budget, model=MODEL,
                       grammar=STATIC, python=platform.python_version(), numpy=np.__version__, ase=ase.__version__))
        sid, _, _ = net.add_structure(parent, "minimum", name)
        net.add_evaluation(sid, energy, calculator=MODEL, run=name)
        for step in range(budget):
            rng = np.random.default_rng([seed, step])
            choices = [(rule, support, match, b) for rule, support in library(net, name)
                       for match, b in proposals(parent, rule, net.policy)] if adaptive else []
            if choices:
                rule, support, match, candidate = choices[int(rng.integers(len(choices)))]
                move = "matched-kick" if site_only else rule.key
                trace = [dict(sources=support, indices=match, association=asdict(rule))]
                if site_only:
                    # Same learned site, original static translation.
                    action = STATIC["rules"]["kick"]["rule"]["actions"]
                    spec = {"pattern": {"atoms": {"X": {"index": match[1]}}}, "actions": action}
                    out = Grammar({"rules": {"kick": {"rule": spec}}}).apply("kick", parent, rng)
                    candidate = out.atoms
                    trace.extend(out.trace)
                reuses += 1
            else:
                out = grammar.apply("kick", parent, int(rng.integers(2**31)))
                move, trace, candidate = "kick", out.trace, out.atoms
            product, value = relax(candidate)
            accepted = value <= energy
            event = net.record_transformation(
                sid, candidate, product, parent_atoms=parent, rule=move, trace=trace,
                energy=value, omega=value, calculator=MODEL, run=name, step=step,
                accepted=accepted, relax_status="converged", n_force_calls=0,
                cost={"exact_relaxations": 1}, validation={"domain": True},
                info={"applicable_embeddings": len(choices), "mu": {},
                      "frames": list(map(atoms_to_json, (parent, candidate, product)))})
            if adaptive and move == "kick":
                observe(net, event["event"])
            if accepted:
                parent, energy = product, value
                sid = net.find(parent)[0]
            curve.append(energy)
        stats = dict(curve=curve, reuses=reuses, rules=len(list(library(net, name))),
                     seconds=perf_counter() - start)
        net.run_record(name, status="completed", stats=stats)
        return stats


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir()
    for s in range(10):
        for arm in ("static", "replay", "site"):
            result = run(root / f"{s}-{arm}.db", s, arm == "replay", site_only=arm == "site")
            print(json.dumps(dict(seed=s, arm=arm, **result)))
