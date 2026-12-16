"""Standalone geometric examples for role-matched edits."""
import numpy as np
import pytest
from ase import Atoms
from ase.constraints import FixAtoms

from gg.context import observe, propose, project_contacts, support_context
from gg.graph import ConnectivityPolicy
from gg.selection import ensure_ids
from gg.supported_edits import apply_hop, fit, infer_hop

POLICY = ConnectivityPolicy(max_bond=1.1, max_bond_ratio=0)
ARGS = dict(normal=[0, 0, 1], policy=POLICY)


def pair():
    a = Atoms("HCCN", positions=[[.5, .6, 0], [0, 0, 0], [1, 0, 0], [2, 0, 0]],
              cell=[9, 10, 11], pbc=True)
    ensure_ids(a)
    b = a.copy()
    b.positions[0, 0] += 1
    return a, b


def event(source, feature, step):
    a, b = pair()
    b.positions[0, 0] = .5+step
    return observe(a, b, [0], [1, 2, 3], source=source, context=[feature], **ARGS)


def test_context_and_source_votes():
    a, b = pair()
    samples = [event("a", 0, 1), event("b", 0, .9), event("c", 2, -.9), event("d", 2, -1)]
    def choose(x, library):
        return propose(a, [0], [1, 2, 3], library, context=[x], **ARGS)
    assert choose(0, samples[:1]*3) is None
    p = choose(0, samples)
    assert p.sources == ("a", "b")
    assert p.formed == ((0, 3),) and p.broken == ((0, 1),)
    assert p.atoms.positions[0, 0] == pytest.approx(1.45)
    assert choose(2, samples).sources == ("c", "d")
    assert choose(1, samples).sources == choose(1, reversed(samples)).sources
    assert a.positions[0, 0] == .5
    a[3].symbol = "O"
    assert choose(0, samples) is None


@pytest.mark.parametrize("angle", [0, 37, 126])
def test_periodic_reordered_replay(angle):
    a, b = pair()
    b.positions[0] += b.cell[0]
    b = b[[3, 0, 2, 1]]
    sample = observe(a, b, [0], [1, 2, 3], source="one", context=[1], **ARGS)
    hop = infer_hop(a, b, POLICY)
    t = a[[3, 2, 1, 0]]
    t.rotate(angle, "y", rotate_cell=True)
    t.translate([2, -3, 4])
    t.positions[2] += t.cell[0]
    expected = t.positions[3] + t.cell[0]/9
    out, features, literal = apply_hop(t, hop, 3, [1], species="N", policy=POLICY)
    assert features[0] == 1 and literal
    np.testing.assert_allclose(out.positions[3], expected)
    normal = t.cell[2]/11
    p = propose(t, [3], [2, 1, 0], [sample], normal=normal, context=[1], count=1, policy=POLICY)
    np.testing.assert_allclose(p.atoms.positions[3], expected)
    assert p.formed == ((3, 0),)


def test_rejections():
    a, b = pair()
    with pytest.raises(ValueError, match="unverified"):
        infer_hop(a, Atoms(b.numbers, positions=b.positions, cell=b.cell, pbc=b.pbc), POLICY)
    with pytest.raises(ValueError, match="degenerate"):
        observe(a, b, [0], [1, 2], source="one", context=[1], normal=[1, 0, 0])
    with pytest.raises(ValueError, match="expected a local"):
        observe(a, a.copy(), [0], [1, 2, 3], source="one", context=[0], **ARGS)
    hop = infer_hop(a, b, POLICY)
    with pytest.raises(ValueError, match="incompatible"):
        apply_hop(a, hop, 0, [2], species="C")
    a.set_constraint(FixAtoms(indices=[0]))
    with pytest.raises(ValueError, match="fixed"):
        propose(a, [0], [1, 2, 3], [], context=[0], **ARGS)


def test_feature_selection():
    rows = [((i, 0, 0, 0), 3*i, str(i)) for i in (-1, 1, 2)]
    model, models = fit(rows, tolerance=1e-10)
    assert len(models)==16 and model.columns==(0,)
    assert model.predict((4, 0, 0, 0)) == pytest.approx(12)
    with pytest.raises(ValueError, match="groups"):
        fit(rows[:1])


def test_support_context_is_invariant():
    a, _ = pair()
    a.pbc = (True, True, False)
    expected = support_context(a, [1, 2], [1, 2], [0, 3], **ARGS)
    a.positions[3] += a.cell[0]
    a.translate([2, 2, 5])
    a.rotate(50, "x", rotate_cell=True)
    actual = support_context(a, [1, 2], [2, 1], [3, 0], normal=a.cell[2], policy=POLICY)
    np.testing.assert_allclose(actual, expected, atol=1e-10)
    a.pbc = True
    with pytest.raises(ValueError, match="height"):
        support_context(a, [1, 2], [1, 2], [0], **ARGS)


def test_fragment_with_fixed_supports():
    a = Atoms("H2C2", positions=[[0, 1, 0], [.5, 1, 0], [0, 0, 0], [2, 0, 0]])
    ensure_ids(a)
    a.set_constraint(FixAtoms(indices=[2, 3]))
    b = a.copy()
    b.positions[:2, 0] += 1.5
    sample = observe(a, b, [0, 1], [2, 3], context=[1], source="e", **ARGS)
    p = propose(a, [0, 1], [2, 3], [sample], context=[1], count=1, **ARGS)
    assert p.formed == ((1, 3),) and p.broken == ((0, 2),)
    np.testing.assert_allclose(p.atoms.positions, b.positions)
    assert len(p.atoms.constraints) == 1


def test_joint_projection():
    a = Atoms("H4C", positions=[[9.8,0,0],[.2,0,0],[4,0,0],[4.4,0,0],[2,0,0]],
              cell=[10]*3, pbc=True)
    a.set_constraint(FixAtoms(indices=[4]))
    b = project_contacts(a, [[0,1],[2,3]], [(1,4,.9,1.2),(2,4,.9,1.2)], clearance=.7)
    for i,j in [(0,1),(2,3)]:
        assert b.get_distance(i,j,mic=True)==pytest.approx(.4)
    for i in [1,2]:
        assert b.get_distance(i,4,mic=True)==pytest.approx(1.2)
    np.testing.assert_allclose(a.positions[4], b.positions[4])
    assert a.positions[1,0]==.2 and len(b.constraints)==1
    with pytest.raises(ValueError, match="incompatible"):
        project_contacts(a, [[1]], [(1,4,.5,.6)], clearance=.8)
    with pytest.raises(ValueError, match="fixed"):
        project_contacts(a, [[4]], [(1,4,.5,.6)])
