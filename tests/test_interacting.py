"""Independent checks on the frozen interacting-well development run."""
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from benchmarks.interacting import ARMS, FAMILIES, Ring, block, summarize

ROOT = Path(__file__).parents[1] / "benchmarks" / "results" / "interacting"


@pytest.mark.parametrize("family", FAMILIES)
def test_reference_and_local_boundary(family):
    ring = Ring(family, 0)
    # Two opposite occupied sites minimize this particular four-cycle.
    assert ring.opt == pytest.approx(-0.1808 if family == "alternative" else -0.168)
    assert np.count_nonzero(np.isclose(ring.energy, ring.opt)) == 2
    if ring.k == 2:
        # The open / bound crossing depends on the number of occupied neighbors.
        for count, state in enumerate([(0, 0, 0, 0), (0, 1, 0, 0), (0, 1, 0, 1)]):
            p = int(np.ravel_multi_index(state, (2,) * 4))
            a, b = ring.centers[0, 0], ring.centers[8, 0]
            crossing = (a+b)/2 + (0.084 - count*0.075)/(2*(a-b))
            assert ring.descend(p, 0, crossing - 1e-7) == p + 8
            assert ring.descend(p, 0, crossing + 1e-7) == p


def test_frozen_run():
    data = (ROOT / "blocks.jsonl").read_bytes().replace(b"\r\n", b"\n")
    report = json.loads((ROOT / "summary.json").read_text())
    assert hashlib.sha256(data).hexdigest() == report["sha256"]
    rows = [json.loads(line) for line in data.splitlines()]
    assert len(rows) == report["blocks"] == 120
    assert {(r["family"], r["seed"]) for r in rows} == {
        (f, s) for f in FAMILIES for s in range(30)}
    calls = 400
    for row in rows:
        ring = Ring(row["family"], row["seed"])
        assert row["optimum"] == ring.opt
        assert row["amp"] == report["tuning"][row["family"]]["amp"]
        assert len(set(row["evidence"]["sources"])) == 2
        assert row["evidence"]["radius"] == pytest.approx(np.mean(ring.donors))
        assert set(row["arms"]) == set(ARMS)
        masks = Counter()
        for parent, i in row["probes"]:
            state = ring.states[parent]
            assert state[i] == 0
            masks[tuple(state[(i+j) % 4] > 0 for j in (1, 2, 3))] += 1
        assert len(masks) == 8 and set(masks.values()) == {3}
        calls += 2
        for arm in row["arms"].values():
            assert len(arm["outcomes"]) == 24
            assert len(arm["trace"]) == len(row["sites"]) == 22
            calls += len(arm["outcomes"]) + len(arm["trace"])
            expected = np.minimum.accumulate(ring.energy[arm["trace"]]) - ring.opt
            np.testing.assert_allclose(arm["gaps"], expected, atol=1e-12)
    assert calls == report["calls"] == 28240
    results = summarize(rows)
    for family in FAMILIES:
        for arm in ARMS:
            for key, value in results[family][arm].items():
                np.testing.assert_allclose(value, report["results"][family][arm][key], atol=1e-12)


def test_live_block_reproduces_frozen_interventions():
    row = json.loads((ROOT / "blocks.jsonl").read_text().splitlines()[-1])
    fresh = block(row["family"], row["seed"], row["amp"])
    assert fresh["arms"] == row["arms"]
    assert fresh["sites"] == row["sites"]
