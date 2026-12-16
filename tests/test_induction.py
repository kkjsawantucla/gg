"""Exercise several edits without supplying their names or bonds to infer()."""

import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixAtoms

from gg.graph import ConnectivityPolicy
from gg.induction import discover, infer, proposals
from gg.network import Network, atoms_to_json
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
    target, _ = frames('OHO', [0, .98, 3.], [0, 2.02, 3.])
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


def test_discovery_preserves_source_ids(tmp_path):
    path = str(tmp_path / "test.db")
    sources = []
    with Network(path) as net:
        for length in (1.35, 1.45):
            a, b = frames("OH", [0, length], [0, .98])
            source, _ = net.add_event("transformation", run="train", relax_status="converged",
                                      info={"frames": list(map(atoms_to_json, (a, a, b)))})
            sources.append(source)
        (_, support), = discover(net, "train")
        assert support == sources
    with Network(path) as net:
        (_, support), = discover(net, "train")
        assert support == sources
        assert net.n_events("discovery") == 2
        assert not list(discover(net, "independent"))
