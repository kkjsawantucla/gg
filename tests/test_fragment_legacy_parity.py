"""Reference comparison of the unified engine with the legacy ``Add`` / ``Remove`` implementations.

These tests pin the scientific behaviour that has to survive the migration (coverage of sites, removal
selection) and document the *intended* differences (overlapping matches, periodic images).
"""
import contextlib
import io
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate
from ase.constraints import FixAtoms
from gg.modifiers import Add, Remove
from gg.predefined_sites import FlexibleSites
from gg.transform import Fragment, FragmentPlacer
from gg.transform.molecular import remove_all_fragments
from gg.utils_add import generate_surf_sites


def free_top(n=(3, 3, 3)):
    a = fcc111("Cu", n, vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 1]))
    return a


def quiet(fn, *args, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*args, **kw)


@pytest.mark.parametrize("coord", [[1], [2], [1, 2], [1, 2, 3]])
def test_mono_site_coverage_vs_legacy(coord):
    a = free_top()
    ss = FlexibleSites(constraints=True, max_bond=2)
    g, idx = ss.get_graph(a), [i for i in ss.get_sites(a) if a[i].symbol == "Cu"]
    legacy = {frozenset(s) for s in generate_surf_sites(a, g, idx, coord)}
    pl = FragmentPlacer(a, "OH", denticity=1, site={"coordination": coord, "surface": {"element": "Cu", "depth": 1}})
    new = {frozenset(p.site_members[0]) for p in pl.enumerate()}
    assert new <= legacy
    # sites only the legacy finds are mutually-bonded triples that do not close geometrically: the legacy
    # graph has one edge per atom pair, so three atoms bonded through different images pass as a "hollow"
    for site in legacy - new:
        assert len(site) == 3
        s = sorted(site)
        v = [a.get_distance(x, y, mic=True, vector=True) for x, y in ((s[0], s[1]), (s[1], s[2]), (s[2], s[0]))]
        assert np.linalg.norm(sum(v)) > 1.0      # the three bonds do not close: a whole lattice vector is missing
    assert len(legacy - new) <= 2 and (coord != [1, 2, 3] or len(new) == 9 + 27 + 18)
    movie = quiet(Add(ss, "OH", surf_coord=coord, surf_sym=["Cu"], ads_id=["O"], ads_dist=1.8,
                      print_movie=True, unique=False).get_modified_atoms, a)
    assert len(movie) <= len(legacy)


def test_small_cell_sites_with_multiple_images_are_not_representable_by_the_legacy_graph():
    a = free_top((2, 2, 3))
    ss = FlexibleSites(constraints=True, max_bond=2)
    g, idx = ss.get_graph(a), [i for i in ss.get_sites(a) if a[i].symbol == "Cu"]
    legacy = {frozenset(s) for s in generate_surf_sites(a, g, idx, [1, 2, 3])}
    pl = FragmentPlacer(a, "CO", denticity=1, site={"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}})
    res = pl.enumerate()
    assert legacy <= {frozenset(p.site_members[0]) for p in res}      # nothing the legacy finds is lost
    assert len(res) == 4 + 12 + 8 > len(legacy)       # distinct periodic sites with identical member atoms


def test_legacy_bridge_reference_point_bug_is_not_reproduced():
    """Legacy ``get_average_cycle_position`` divides by 3 for every site size, so numeric-distance bridge sites sit at
    1/3 of the bond instead of the midpoint."""
    from gg.utils_add import get_average_cycle_position
    a = free_top()
    i, j = 18, 19
    mid = a.positions[i] + a.get_distance(i, j, mic=True, vector=True) / 2
    legacy_pt = get_average_cycle_position([i, j], a)
    assert np.linalg.norm(legacy_pt - mid) > 0.3                       # legacy: off the midpoint
    pl = FragmentPlacer(a, "H", denticity=1, site={"coordination": [2], "surface": {"element": "Cu", "depth": 1}})
    p = [q for q in pl.enumerate() if set(q.site_members[0]) == {i, j}][0]
    lateral = p.positions[0] - mid
    lateral[2] = 0.0
    assert np.linalg.norm(lateral) < 0.05                              # engine: anchor above the midpoint


@pytest.mark.parametrize("species,kw", [("H2", {}), ("CO", {}), ("CO", {"allow_external_symbols": ["Cu"], "max_external_neighbors": 1}),
                                        ("H2O", {})])
def test_removal_selection_equals_legacy_for_disjoint_matches(species, kw):
    a = free_top()
    mol = Fragment.from_name(species).atoms
    frag = Fragment.from_name(species, max_bond=2)   # same connectivity criterion as the legacy Remove(max_bond=2)
    add_adsorbate(a, mol, 6.0, (1.0, 1.0))                         # gas phase
    add_adsorbate(a, mol, 1.9, (0.0, 0.0))                         # bound through one atom
    add_adsorbate(a, mol, 6.0, (5.0, 3.0))                         # second gas molecule
    ss = FlexibleSites(constraints=True, max_bond=2)
    leg = Remove(ss, species, max_bond=2, **kw)
    try:
        lists = leg.get_ind_to_remove_list(a)
    except Exception:  # no instance
        lists = []
    legacy_sets = {frozenset(x) for x in lists}
    ext = {}
    if "allow_external_symbols" in kw:
        ext["allow"] = kw["allow_external_symbols"]
    if "max_external_neighbors" in kw:
        ext["max"] = kw["max_external_neighbors"]
    b = a.copy()
    out = remove_all_fragments(b, frag, external=ext, max_bond=2)
    assert out["skipped_overlap"] == 0
    assert out["instances"] == len(legacy_sets)
    from gg.selection import ensure_ids
    ids = ensure_ids(a)
    assert set(out["removed_ids"]) == {int(ids[i]) for s in legacy_sets for i in s}


def test_overlapping_matches_difference_is_documented_behaviour():
    """Legacy deleted the union of overlapping matches; the engine refuses (error) or keeps a disjoint subset."""
    a = free_top()
    add_adsorbate(a, Atoms("OH2", positions=[[0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587]]), 6.0, (1.0, 1.0))
    ss = FlexibleSites(constraints=True, max_bond=2)
    union = {i for m in Remove(ss, "OH", max_bond=2).get_ind_to_remove_list(a) for i in m}
    assert len(union) == 3                                             # legacy: the whole water disappears
    probe = a.copy()
    out = remove_all_fragments(probe, "OH", overlap="exclusive")
    assert len(a) - len(probe) == 2 and out["skipped_overlap"] == 1     # new: one OH, the overlap is reported
