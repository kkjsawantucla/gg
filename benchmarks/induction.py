"""Missing-edit mechanics check. Run with python -m benchmarks.induction NEW_FOLDER."""
from dataclasses import asdict
import json
from pathlib import Path
import platform
import sys

import ase
import numpy as np
from ase import Atoms

from gg.diff import graph_diff
from gg.induction import discover, proposals
from gg.network import Network, atoms_to_json
from gg.selection import ensure_ids
from gg.transform.grammar import Grammar


def setup(d, held=False):
    a = Atoms("OHO", positions=[[0, 0, 0], [0.98, 0, 0], [d, 0, 0]],
              cell=[14]*3, pbc=True)
    if held:
        a += Atoms("C", positions=[[0, 5, 0]])
        a.rotate(53, "z")
        a.positions[1] += a.cell[0]
        a = a[[2, 3, 0, 1]]
    ensure_ids(a)
    return a


def frame(a):
    h, = np.flatnonzero(a.numbers == 1)
    left, right = sorted(np.flatnonzero(a.numbers == 8), key=lambda i: a.get_distance(i, h, mic=True))
    v = a.get_distance(left, right, vector=True, mic=True)
    return left, h, v / np.linalg.norm(v)


def kick(a):
    _, _, axis = frame(a)
    spec = {"pattern": {"atoms": {"X": {"element": "H"}}},
            "actions": [{"translate": {"atom": "X", "vector": (0.12*axis).tolist()}}]}
    return Grammar({"rules": {"kick": {"rule": spec}}}).apply("kick", a, 0)


def coordinate(parent, candidate):
    i, h, axis = frame(parent)
    return float(candidate.get_distance(i, h, vector=True, mic=True) @ axis)


def relax(parent, candidate, d, barrier):
    _, h, axis = frame(parent)
    x = coordinate(parent, candidate)
    gap = d - 1.96
    delta = gap * (gap - 2*barrier)
    target = d - 0.98
    alternate = (x-target)**2 - delta < (x-0.98)**2
    out = candidate.copy()
    out.positions[h] += ((target if alternate else 0.98)-x)*axis
    return out, -delta if alternate else 0., min(0., -delta), alternate


def record(net, run, name, parent, candidate, d, b, trace):
    product, energy, optimum, alternate = relax(parent, candidate, d, b)
    sid = net.add_structure(parent, "minimum", run)[0]
    # Barrier parameters change the surface even for identical atomic frames.
    model = f"crossing-v1/{d}/{b}"
    net.add_evaluation(sid, 0., calculator=model, run=run)
    event = net.record_transformation(
        sid, candidate, product, parent_atoms=parent, rule=name, trace=trace,
        energy=energy, calculator=model, run=run, relax_status="converged",
        n_force_calls=0, cost={"descents": 1}, accepted=energy <= 0.,
        info={"frames": list(map(atoms_to_json, (parent, candidate, product)))})
    change = graph_diff(parent, candidate)
    return product, dict(event=event["event"], x=round(coordinate(parent, candidate), 8),
                         alternate=alternate, exchange=len(change.formed) == len(change.broken) == 1,
                         final_gap=round(energy-optimum, 8), best_gap=round(min(0., energy)-optimum, 8))


def experiment(net):
    examples = {}
    for d in (2.72, 2.88):
        parent = setup(d)
        move = kick(parent)
        product, _ = record(net, "train", "kick", parent, move.atoms, d, 0.08, move.trace)
        examples[d] = coordinate(parent, product)
    (rule, sources), = discover(net, "train")
    rows = []
    for d in (2.60, 2.80, 3.00):
        parent = setup(d, held=True)
        _, h, axis = frame(parent)
        move = kick(parent)
        donor = min(examples, key=lambda v: (round(abs(v-d), 8), v))
        candidates = {"kick": (move.atoms, move.trace)}
        for name, shift in (("strong", 0.70), ("nearest", examples[donor]-0.98)):
            a = parent.copy()
            a.positions[h] += shift*axis
            candidates[name] = (a, [{"shift": shift}])
        matches = list(proposals(parent, rule, net.policy))
        if len(matches) > 1:
            raise ValueError("ambiguous site")
        if matches:
            ids, a = matches[0]
            candidates["induced"] = (a, [{"match": ids, "sources": sources}])
        for b in (0.08, 0.25, 0.60):
            results = {}
            for name, (a, trace) in candidates.items():
                _, results[name] = record(net, "test", name, parent, a, d, b, trace)
            if not matches:
                results["induced"] = dict(abstain=True, best_gap=max(0., (d-1.96)*(d-1.96-2*b)))
            rows.append(dict(d=d, crossing=b, results=results))
    return dict(rule=asdict(rule), sources=sources, rows=rows, python=platform.python_version(),
                numpy=np.__version__, ase=ase.__version__)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir()
    with Network(str(folder / "trace.db"), equivalence={"tol": 0.001}) as network:
        report = experiment(network)
    (folder / "summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
