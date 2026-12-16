"""Exercise several edits without supplying their names or bonds to infer()."""
import json
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixAtoms

from benchmarks.induction import experiment, setup
from gg.graph import ConnectivityPolicy
from gg.induction import discover, infer, proposals
from gg.network import Network
from gg.selection import ensure_ids


def frames(symbols, x, y):
    a = Atoms(symbols, positions=[[v, 0., 0.] for v in x], cell=[14]*3, pbc=True)
    ensure_ids(a)
    b = a.copy()
    b.positions[:, 0] = y
    return a, b


@pytest.mark.parametrize("symbols,x,y,broken,formed", [
    ("OH", [0, 1.4], [0, .98], 0, 1),
    ("OH", [0, .98], [0, 1.4], 1, 0),
    ("OHO", [0, 1.10, 2.8], [0, 1.82, 2.8], 1, 1),
    ("OHHO", [0, .98, 2.32, 3.30], [0, 1.32, 1.98, 3.30], 2, 1),
])
def test_edit_types(symbols, x, y, broken, formed):
    a, b = frames(symbols, x, y)
    e = infer(a, b)
    assert len(set(e.before) - set(e.after)) == broken
    assert len(set(e.after) - set(e.before)) == formed
    _, out = next(proposals(a, e))
    np.testing.assert_allclose(out.positions, b.positions, atol=1e-8)


@pytest.mark.parametrize("seed", range(8))
def test_mapping_and_periodic_invariance(seed):
    rng = np.random.default_rng(seed)
    a, b = frames("OHO", [0, 1.10, 2.8], [0, 1.82, 2.8])
    e = infer(a, b)
    for obj in (a, b):
        obj.rotate(17*seed, [1, 2, 3], rotate_cell=True)
        obj.translate([1, -2, 0.5])
        obj.positions += rng.integers(-2, 3, (3, 3)) @ obj.cell.array
    learned = infer(a[rng.permutation(3)], b[rng.permutation(3)])
    assert learned.key == e.key
    np.testing.assert_allclose(learned.offsets, e.offsets, atol=1e-8)
    target = setup(3., held=True)
    (match, out), = proposals(target, learned)
    assert out.get_distance(match[1], match[2], mic=True) == pytest.approx(.98)


def test_rejections():
    a, b = frames("OHO", [0, 1.10, 2.8], [0, 1.82, 2.8])
    e = infer(a, b)
    assert infer(a, a) is None
    assert infer(a, b[:-1]) is None
    foreign = b.copy()
    foreign.info.clear()
    assert infer(a, foreign) is None
    b.positions[1, 1] += 0.1
    assert infer(a, b) is None
    assert not list(proposals(a, e, ConnectivityPolicy(1.1)))
    crowded = a.copy()
    crowded += Atoms("H", positions=[[1.82, 0.45, 0]])
    assert not list(proposals(crowded, e))
    a.set_cell([6., 14., 14.])
    assert not list(proposals(a, e))
    a.set_cell([14.]*3)
    a.set_constraint(FixAtoms([1]))
    assert not list(proposals(a, e))
    assert infer(*frames("OH", [0, 1.17], [0, 1.10])) is None


def test_network_and_frozen_report(tmp_path):
    path = str(tmp_path / "test.db")
    with Network(path, equivalence={"tol": 0.001}) as net:
        report = experiment(net)
        assert net.n_events("discovery") == 2
        for source in report["sources"]:
            row = net.event(source)
            assert row["rule"] == "kick"
            assert not row["diff_candidate"]["connectivity_changed"]
            assert row["diff_product"]["formed"] and row["diff_product"]["broken"]
    with Network(path) as net:
        (_, support), = discover(net, "train")
        assert support == report["sources"]
        assert net.n_events("discovery") == 2
        assert not list(discover(net, "independent"))
    frozen = Path(__file__).parents[1] / "benchmarks/results/induction.json"
    assert report["rows"] == json.loads(frozen.read_text())["rows"]
    assert all(r["results"]["induced"]["exchange"] for r in report["rows"])
