import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixAtoms

from benchmarks.replay import run
from gg.graph import ConnectivityPolicy
from gg.network import Network
from gg.replay import extract, library, observe, proposals


def test_repeated_observation_is_not_independent_support(tmp_path):
    path = tmp_path / "one.db"
    run(path, 0, True, 1)
    with Network(str(path)) as net:
        first, = net.events("WHERE kind='discovery'")
        observe(net, first["info"]["source"])
        assert net.n_events("discovery") == 1
        assert not list(library(net, "replay"))


def test_exclude_unexplained_motion_and_extra_edges():
    a, b = pair()
    b.positions[1, 1] += 0.1
    assert extract(a, b) is None
    a, b = pair()
    a += Atoms("C", positions=[[1.14, 1.27, 0]])
    ensure_ids(a)
    b = a.copy()
    b.positions[1, 0] = 0.98
    assert extract(a, b) is None
from gg.selection import ensure_ids


def pair():
    a = Atoms("OH", positions=[[0, 0, 0], [1.4, 0, 0]], cell=[8, 8, 8], pbc=True)
    ensure_ids(a)
    b = a.copy()
    b.positions[1, 0] = 0.98
    return a, b


@pytest.mark.parametrize("seed", range(8))
def test_symmetries(seed):
    a, b = pair()
    reference = extract(a, b)
    rng = np.random.default_rng(seed)
    shift = rng.normal(size=3)
    for x in (a, b):
        x.rotate(37 * seed, [1, 2, 3], rotate_cell=True)
        x.translate(shift)
        x.positions += rng.integers(-3, 4, (2, 3)) @ x.cell.array
    rule = extract(a[::-1], b)
    assert rule.key == reference.key and rule.distance == pytest.approx(0.98)
    ((match, out),) = proposals(a[::-1], rule)
    assert match == (1, 0)
    assert out.get_distance(0, 1, mic=True) == pytest.approx(0.98)
    assert not list(proposals(out, rule))


def test_abstentions():
    a, b = pair()
    rule = extract(a, b)
    assert rule.anchor == "O" and rule.mobile == "H"
    assert not list(proposals(a, rule, ConnectivityPolicy(1.3)))
    assert extract(a, a) is None
    assert extract(a, b[:1]) is None
    foreign = b.copy()
    foreign.info.clear()
    assert extract(a, foreign) is None
    b.positions[1, 0] = 1.15
    assert extract(a, b) is None
    a.set_cell([2.8, 8, 8])
    assert not list(proposals(a, rule))
    a, _ = pair()
    a.set_constraint(FixAtoms([1]))
    assert not list(proposals(a, rule))


def test_closed_loop(tmp_path):
    path = tmp_path / "learn.db"
    baseline = run(tmp_path / "base.db", 0, False, 12)
    learned = run(path, 0, True, 12)
    control = run(tmp_path / "site.db", 0, False, 12, site_only=True)
    assert control["curve"] == learned["curve"]
    assert learned["reuses"] == 2 and learned["rules"] == 1
    assert min(learned["curve"]) == pytest.approx(-0.64)
    with Network(str(path), readonly=True) as net:
        assert not list(library(net, "different"))
        (rule, support), = library(net, "replay")
        rows = net.events("WHERE kind='transformation'")
        first = next(i for i, row in enumerate(rows) if row["rule"] == rule.key)
        assert baseline["curve"][:first] == learned["curve"][:first]
        assert rows[first]["trace"][0]["sources"] == support
        for source in support:
            event = net.event(source)
            assert event["step"] < first
            assert not event["diff_candidate"]["formed"]
            assert event["diff_product"]["formed"]
    with pytest.raises(FileExistsError):
        run(path, 1, True)
