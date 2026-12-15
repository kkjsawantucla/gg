"""Parity with the retired 0.8 ``Add`` / ``AddBi`` / ``Remove`` implementations.

``tests/data/legacy_reference.json`` was generated from gg 0.8.0 (commit d14baed) before those modifiers were
removed. The tests pin what has to survive (site coverage, bidentate pairs, removal selections) and document the
intended differences (periodic images, spurious hollows, bridge reference point, overlapping matches).
"""
import json
import os
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from ase.geometry import find_mic
from gg.data import adsorbates
from gg.selection import ensure_ids
from gg.transform import Fragment, FragmentPlacer
from gg.transform.molecular import remove_all_fragments

REF = json.load(open(os.path.join(os.path.dirname(__file__), "data", "legacy_reference.json"), encoding="utf-8"))


def free_top(n=(3, 3, 3)):
    a = fcc111("Cu", n, vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 1]))
    return a


@pytest.mark.parametrize("coord", [[1], [2], [1, 2], [1, 2, 3]])
def test_mono_site_coverage_vs_legacy(coord):
    a = free_top()
    legacy = {frozenset(s) for s in REF["sites"][str(coord)]}
    pl = FragmentPlacer(a, "OH", denticity=1, site={"coordination": coord, "surface": {"element": "Cu", "depth": 1}})
    new = {frozenset(p.site_members[0]) for p in pl.enumerate()}
    assert new <= legacy
    extra = legacy - new
    assert len(extra) == (2 if coord == [1, 2, 3] else 0)
    for site in extra:       # legacy-only "hollows": bonded through different images, the triangle does not close
        s = sorted(site)
        v = [a.get_distance(x, y, mic=True, vector=True) for x, y in ((s[0], s[1]), (s[1], s[2]), (s[2], s[0]))]
        assert len(site) == 3 and np.linalg.norm(sum(v)) > 1.0
    if coord == [1, 2, 3]:
        assert len(new) == 9 + 27 + 18


def test_bidentate_pairs_cover_legacy_and_extras_are_true_periodic_images():
    a = free_top()
    f = Fragment(adsorbates["HCOO"], anchors=[[0, 3]], labels=["O1", "C", "H", "O2"])
    pl = FragmentPlacer(a, f, denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    new = {frozenset(frozenset(m) for m in p.site_members) for p in pl.enumerate()}
    legacy = {frozenset([frozenset(x), frozenset(y)]) for x, y in REF["bi_pairs_hcoo_3x3"]}
    assert len(legacy) == 462 and legacy <= new and len(new) == 540
    d_mol = REF["bi_dist"]
    for extra in new - legacy:
        # sites straddling the cell boundary: use the unwrapped centre via the first member + mic vectors
        pts = []
        for m in map(sorted, extra):
            ref = a.positions[m[0]]
            pts.append(ref + np.mean([a.get_distance(m[0], i, mic=True, vector=True) for i in m], axis=0))
        true = np.linalg.norm(find_mic(np.array([pts[1] - pts[0]]), a.cell, a.pbc)[0][0])
        assert abs(true - d_mol) <= 0.5 * d_mol + 1e-9


def test_legacy_bridge_reference_point_bug_is_not_reproduced():
    """Legacy ``get_average_cycle_position`` divided by 3 for every site size (anchor 1/3 along a bridge)."""
    assert REF["bridge_ref_offset"] == pytest.approx(REF["bridge_half"] * 2 / 3, rel=1e-6)
    a = free_top()
    i, j = 18, 19
    mid = a.positions[i] + a.get_distance(i, j, mic=True, vector=True) / 2
    pl = FragmentPlacer(a, "H", denticity=1, site={"coordination": [2], "surface": {"element": "Cu", "depth": 1}})
    p = [q for q in pl.enumerate() if set(q.site_members[0]) == {i, j}][0]
    lateral = p.positions[0] - mid
    lateral[2] = 0.0
    assert np.linalg.norm(lateral) < 0.05


@pytest.mark.parametrize("species,kw", [("H2", {}), ("CO", {}), ("CO", {"allow_external_symbols": ["Cu"], "max_external_neighbors": 1}),
                                        ("H2O", {})])
def test_removal_selection_equals_legacy_for_disjoint_matches(species, kw):
    a = free_top()
    mol = {"H2": Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]]), "CO": Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.15]]),
           "H2O": Atoms("OH2", positions=[[0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587]])}[species]
    for h, xy in ((6.0, (1.0, 1.0)), (1.9, (0.0, 0.0)), (6.0, (5.0, 3.0))):
        add_adsorbate(a, mol, h, xy)
    legacy = {frozenset(x) for x in REF["remove"][species + json.dumps(kw, sort_keys=True)]}
    ext = {}
    if "allow_external_symbols" in kw:
        ext["allow"] = kw["allow_external_symbols"]
    if "max_external_neighbors" in kw:
        ext["max"] = kw["max_external_neighbors"]
    ids = ensure_ids(a)
    out = remove_all_fragments(a.copy(), Fragment.from_name(species, max_bond=2), external=ext, max_bond=2)
    assert out["skipped_overlap"] == 0 and out["instances"] == len(legacy)
    assert set(out["removed_ids"]) == {int(ids[i]) for s in legacy for i in s}


def test_overlapping_matches_difference_is_documented_behaviour():
    """Legacy deleted the union of overlapping matches; the engine keeps a disjoint subset (or refuses)."""
    assert len(REF["union_OH_in_water"]) == 3                          # legacy: the whole water disappears
    a = free_top()
    add_adsorbate(a, Atoms("OH2", positions=[[0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587]]), 6.0, (1.0, 1.0))
    probe = a.copy()
    out = remove_all_fragments(probe, "OH", overlap="exclusive", max_bond=2)
    assert len(a) - len(probe) == 2 and out["skipped_overlap"] == 1
