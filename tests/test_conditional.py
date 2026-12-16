"""Audit the frozen split, intervention choices and independent references."""
import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from benchmarks import conditional as c

ROOT = Path(__file__).parents[1] / "benchmarks" / "results" / "conditional"


def test_no_symmetry_leakage():
    train = set().union(*(c.orbit(c.PATTERNS[i]) for i in c.TRAIN))
    held = set().union(*(c.orbit(c.PATTERNS[i]) for i in c.TEST))
    assert len(c.TRAIN) == 20 and len(c.TEST) == 10
    assert not train & held
    assert train | held == set(product((0, 1), repeat=8))
    for p in c.PATTERNS:
        assert {c.features(q) for q in c.orbit(p)} == {c.features(p)}
        count, *pairs = c.features(p)
        assert sum(pairs) == count*(count-1)//2


def test_change_unseen_rewards_cannot_change_choices(monkeypatch):
    original = c.universe
    baseline = c.block("adjacency", 7)

    def flip(family, seed):
        centers, labels = original(family, seed)
        labels[list(c.TEST)] ^= 1
        return centers, labels

    monkeypatch.setattr(c, "universe", flip)
    changed = c.block("adjacency", 7)
    assert baseline["tree"] == changed["tree"]
    assert baseline["training"] == changed["training"]
    for arm in c.ARMS:
        a, b = baseline["arms"][arm], changed["arms"][arm]
        assert a["radii"] == b["radii"]
        assert a["hits"] != b["hits"]


def test_all_five_site_preference_patterns():
    centers = np.tile([1.7, 0.915, 1.065], (5, 1))
    for labels in product(range(2), repeat=5):
        ring = c.ConditionalRing(centers, labels)
        # Enumerate only complete assignments, since filling any open site
        # gains at least .078 and can cost at most .008 in pair penalties.
        optimum = min(-.420 + .006*sum(a != b for a, b in zip(labels, y))
                      + .004*sum(a == b for a, b in zip(y, y[1:] + y[:1]))
                      for y in product(range(2), repeat=5))
        assert ring.opt == pytest.approx(optimum)


def test_frozen_results_and_provenance():
    rows = [json.loads(s) for s in (ROOT / "blocks.jsonl").read_text().splitlines()]
    summary = json.loads((ROOT / "summary.json").read_text())
    assert len(rows) == 120
    assert {(r["family"], r["seed"]) for r in rows} == set(product(c.FAMILIES, range(30)))
    assert tuple(summary["test"]) == c.TEST and tuple(summary["train"]) == c.TRAIN
    calls = 0
    for row in rows:
        assert set(map(int, row["training"])) == set(c.TRAIN)
        assert sorted(sum(row["layouts"], [])) == list(c.TEST)
        assert all(sorted(order) == list(range(5)) for order in row["orders"])
        calls += 2 * len(row["training"])
        nodes = [row["tree"]]
        while nodes:
            node = nodes.pop()
            if "feature" in node:
                nodes.extend([node["lo"], node["hi"]])
            else:
                assert set(node["sources"]) <= set(c.TRAIN)
                support = [row["training"][str(i)] for i in node["sources"]]
                assert all(np.argmin(s["energy"]) == node["action"] for s in support)
                assert node["radius"] == np.median([s["radii"][node["action"]] for s in support])
        _, labels = c.universe(row["family"], row["seed"])
        for arm in row["arms"].values():
            calls += len(arm["hits"]) + sum(map(len, arm["traces"]))
            for ids, trace, opt, curve in zip(row["layouts"], arm["traces"], row["optima"], arm["gaps"]):
                assert len(trace) == len(curve) == 5
                for t, state in enumerate(trace):
                    y = np.array(np.unravel_index(state, (3,)*5))
                    assert np.count_nonzero(y) == t+1
                    miss = np.count_nonzero((y > 0) & (y != labels[ids]+1))
                    edges = np.count_nonzero((y > 0) & (y == np.roll(y, 1)))
                    assert curve[t] == pytest.approx(-.084*(t+1) + .006*miss + .004*edges - opt)
    assert calls == summary["calls"] == 19200
    for family, results in c.summarize(rows).items():
        for arm, metrics in results.items():
            for name, value in metrics.items():
                np.testing.assert_allclose(value, summary["results"][family][arm][name], atol=1e-12)
