"""Constrained flexible placement: bounded internal strain, smaller anchor residuals, rigid stays the default."""
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111
from gg.transform import Fragment, FragmentPlacer

SITE = {"coordination": [2], "surface": {"element": "Cu", "depth": 1}}


def cu():
    return fcc111("Cu", (3, 3, 3), vacuum=8, a=3.61)


def internal(frag, pos):
    return np.linalg.norm(pos[:, None] - pos[None], axis=2)


def test_flexible_lowers_the_anchor_residual_and_respects_the_strain_limits():
    a, f = cu(), Fragment.from_name("HCOO")
    rigid = FragmentPlacer(a, f, denticity=2, site=SITE).enumerate(unique=True)
    flex = FragmentPlacer(a, f, denticity=2, site=SITE, geometry="flexible")
    res = flex.enumerate(unique=True)
    assert res and all(p.method in ("flex", "axis") for p in res)
    assert max(p.residual_rms for p in res) <= flex.flex["max_residual"] + 1e-9
    assert np.mean([p.residual_rms for p in res]) < np.mean([p.residual_rms for p in rigid])
    d0 = internal(f, f.atoms.positions)
    r = f.restraints()
    for p in res:
        d = internal(f, p.positions)
        bi, bj, bd = r["bonds"]
        ai, aj, ad = r["angles"]
        assert np.max(np.abs(d[bi, bj] - bd) / bd) <= flex.flex["max_bond_strain"] + 1e-6
        assert np.max(np.abs(d[ai, aj] - ad) / ad) <= flex.flex["max_angle_strain"] + 1e-6
        assert p.strain is not None
    assert flex.stats["rejected_residual"] > 0           # placements that would need more strain are refused
    assert d0.shape == (4, 4)


def test_flexible_accepts_what_rigid_rejects_at_the_same_residual_limit():
    """Formate on two top sites (2.55 A apart, O...O 2.2 A): a rigid fit leaves 0.18 A RMS, so a 0.1 A limit
    rejects everything; opening the O-C-O angle (bounded) matches the sites."""
    a, f = cu(), Fragment.from_name("HCOO")
    site = {"coordination": [1], "surface": {"element": "Cu", "depth": 1}}
    rigid = FragmentPlacer(a, f, denticity=2, site=site, max_residual=0.1)
    assert rigid.enumerate(unique=True) == [] and rigid.stats["rejected_residual"] > 0
    flex = FragmentPlacer(a, f, denticity=2, site=site, geometry="flexible",
                          flex={"max_residual": 0.1, "max_angle_strain": 0.2})
    res = flex.enumerate(unique=True)
    assert len(res) == 27 and all(p.residual_rms <= 0.1 + 1e-9 for p in res)
    assert all(0.05 < p.strain["angle"] <= 0.2 + 1e-9 and p.strain["bond"] <= 0.08 + 1e-9 for p in res)
    tight = FragmentPlacer(a, f, denticity=2, site=site, geometry="flexible",
                           flex={"max_residual": 0.1, "max_angle_strain": 0.05})
    assert tight.enumerate(unique=True) == []                 # the strain bound is a hard limit


def test_flexible_is_off_by_default_deterministic_and_leaves_one_anchor_rigid():
    a, f = cu(), Fragment.from_name("HCOO")
    p = FragmentPlacer(a, f, denticity=2, site=SITE).enumerate()[0]
    assert p.strain is None and p.method != "flex"
    kw = dict(denticity=2, site=SITE, geometry="flexible")
    x = [q.key for q in FragmentPlacer(a, f, **kw).enumerate(unique=True)]
    y = [q.key for q in FragmentPlacer(a, f, **kw).enumerate(unique=True)]
    assert x == y
    mono = FragmentPlacer(a, "OH", denticity=1, site=SITE, geometry="flexible").enumerate()[0]
    assert mono.strain is None and mono.method == "mono"
    rec = FragmentPlacer(a, f, **kw).enumerate()[0].record(f)
    assert rec["strain"] is not None and set(rec["strain"]) >= {"bond", "angle"}


def test_flexible_move_keeps_atom_ids_and_records_strain():
    from ase.constraints import FixAtoms
    from gg.selection import ensure_ids
    from gg.transform import TransformModifier
    a = cu()
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 2]))
    place = {"geometry": "flexible"}
    site = {"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}
    b = TransformModifier({"actions": [{"add_fragment": {"species": "HCOO", "denticity": 2, "site": site,
                                                         "placement": place}}]}, seed=2).get_modified_atoms(a)
    ids = ensure_ids(b).copy()
    m = TransformModifier({"pattern": {"fragment": {"species": "HCOO"}},
                           "actions": [{"move_fragment": {"site": site, "placement": place}}]}, seed=5)
    c = m.get_modified_atoms(b)
    np.testing.assert_array_equal(ensure_ids(c), ids)
    assert m.last_proposal["molecular"][0]["strain"] is not None
