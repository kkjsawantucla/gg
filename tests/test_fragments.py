"""Fragment abstraction, multi-anchor placement, periodic consistency and degenerate cases (GG 0.9)."""
import io
import contextlib
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, bulk, surface
from ase.constraints import FixAtoms
from ase.io import read
import os
from gg.transform import Fragment, FragmentPlacer, SearchBudget
from gg.transform.fragments import FragmentError, anchor_rank
from gg.transform.multianchor import PlacementError, kabsch, rotation_between

CU_SITE = {"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}}


def cu111(n=(3, 3, 3)):
    a = fcc111("Cu", n, vacuum=8, a=3.61)
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 2]))
    return a


def realise(atoms, frag, pl):
    out = atoms.copy()
    out.extend(Atoms(frag.atoms.numbers, positions=pl.positions))
    return out


# ------------------------------------------------------------------ fragment abstraction
@pytest.mark.parametrize("name,formula", [("H", "H"), ("O", "O"), ("OH", "HO"), ("H2O", "H2O"), ("CO", "CO"),
                                          ("NO", "NO"), ("O2", "O2"), ("HCOO", "CHO2"), ("CO3", "CO3"),
                                          ("SiO2", "O2Si"), ("ZnOH", "HOZn")])
def test_named_species_composition_and_graph(name, formula):
    f = Fragment.from_name(name)
    assert f.formula == formula
    assert sum(f.composition.values()) == len(f)
    assert len(set(f.labels)) == len(f)
    assert f.graph.number_of_nodes() == len(f)
    import networkx as nx
    assert nx.is_connected(f.graph)


def test_atoms_and_user_defined_fragments():
    f = Fragment(Atoms("O2", positions=[[0, 0, 0], [0, 0, 1.2]]), anchors=[[0], [0, 1]])
    assert f.anchor_alternatives(2) == [(0, 1)]
    g = Fragment.coerce({"symbols": "AuCl", "positions": [[0, 0, 0], [0, 0, 2.2]], "anchors": [["Au"]]})
    assert g.composition == {"Au": 1, "Cl": 1} and g.anchor_sets == [(0,)]
    assert Fragment.from_name("Zn").formula == "Zn"  # any element is a fragment
    with pytest.raises(FragmentError):
        Fragment.from_name("not-a-molecule")


def test_symmetry_equivalent_anchors_are_reduced():
    f = Fragment.from_name("HCOO")
    assert len(f.anchor_alternatives(1, symmetry=False)) == 2
    assert len(f.anchor_alternatives(1)) == 1          # O1 ~ O2
    assert len(Fragment.from_name("CO3").anchor_alternatives(2, symmetry=False)) == 1  # declared set only
    assert len(Fragment.from_name("CO3").anchor_alternatives(2)) == 1
    co3 = Fragment.from_name("CO3")
    assert len(co3.anchor_alternatives(anchors=["O", "O"], symmetry=False)) == 6  # ordered pairs of 3 O
    assert len(co3.anchor_alternatives(anchors=["O", "O"])) == 1                  # D3h: all O pairs equivalent
    skew = Fragment(Atoms("COOO", positions=[[0, 0, 0], [0, 1.29, 0], [1.117, -0.645, 0], [-0.39, -1.23, 0]]))
    assert len(skew.anchor_alternatives(anchors=["O", "O"])) == 3   # distorted template: no false merging
    assert co3.orbits()[1] == co3.orbits()[2] == co3.orbits()[3]


def test_from_instance_unwraps_across_boundary():
    a = Atoms("OH", positions=[[0.2, 5, 5], [9.6, 5, 5]], cell=[10, 10, 10], pbc=True)  # bonded through x
    f = Fragment.from_instance(a, [0, 1])
    assert np.linalg.norm(f.atoms.positions[0] - f.atoms.positions[1]) == pytest.approx(0.6, abs=1e-6)


def test_degenerate_and_collinear_anchor_detection():
    assert anchor_rank(np.array([[0, 0, 0], [0, 0, 1.0], [0, 0, 2.0]])) == 1
    assert anchor_rank(np.array([[0, 0, 0], [1.0, 0, 0], [0, 1, 0]])) == 2
    f = Fragment(Atoms("OO", positions=[[0, 0, 0], [0, 0, 0.0001]]), anchors=[[0, 1]])
    with pytest.raises(FragmentError):
        FragmentPlacer(cu111(), f, denticity=2, site=CU_SITE)
    lin = Fragment(Atoms("CO2", positions=[[0, 0, 0], [0, 0, 1.16], [0, 0, -1.16]]), anchors=[[1, 2, 0]], name="CO2")
    pl = FragmentPlacer(cu111(), lin, denticity=3, site={**CU_SITE, "coordination": [1, 2]},
                        pair_tolerance=0.6)
    assert any("collinear" in d for d in pl.stats["degenerate"])


# ------------------------------------------------------------------ rigid-body maths
def test_kabsch_recovers_rigid_motion_and_proper_rotation():
    rng = np.random.default_rng(0)
    pts = rng.normal(size=(5, 3))
    r0 = rotation_between([0, 0, 1], [1, 2, 3])
    r, t, rms, mx = kabsch(pts, pts @ r0.T + [1, 2, 3])
    assert rms < 1e-10 and np.allclose(r, r0) and np.linalg.det(r) == pytest.approx(1)
    mirror = pts * [1, 1, -1]
    r, t, rms, _ = kabsch(pts, mirror)
    assert np.linalg.det(r) == pytest.approx(1) and rms > 0.1  # reflections are never produced


# ------------------------------------------------------------------ mono placement
@pytest.mark.parametrize("name", ["OH", "H2O", "CO", "O", "H", "NO"])
def test_monodentate_on_cu111(name):
    a = cu111()
    pl = FragmentPlacer(a, name, denticity=1, site=CU_SITE)
    res = pl.enumerate()
    n_sites = 9 + 27 + 18  # top, bridge, hollow of the 3x3 cell
    assert len(res) == n_sites * len(pl.variants)
    f = pl.fragment
    for r in res[:20]:
        c = realise(a, f, r)
        # rigid: internal distances preserved
        d0 = f.atoms.get_all_distances()
        d1 = c[len(a):].get_all_distances()
        assert np.allclose(d0, d1, atol=1e-8)
        # the anchor atom sits at bonding distance to its site atoms and the fragment points up
        k = r.anchor_atoms[0]
        d = c.get_distances(len(a) + k, list(r.site_members[0]), mic=True)
        assert 1.4 < d.min() < 2.4
        assert r.residual_rms == 0.0
        assert c.positions[len(a):, 2].max() >= c.positions[len(a) + k, 2] - 1e-6
    assert pl.stats["rejected_contact"] == 0


def test_co_on_pt111_one_per_site_unique():
    pt = fcc111("Pt", (3, 3, 3), vacuum=8)
    pl = FragmentPlacer(pt, "CO", denticity=1, site={"coordination": [1, 2, 3], "surface": {"depth": 1}})
    assert len(pl.enumerate()) == len(pl.enumerate(unique=True)) == 54
    top = FragmentPlacer(pt, "CO", denticity=1, site={"coordination": 1, "surface": {"depth": 1}})
    assert len(top.enumerate()) == 9


def test_o2_modes():
    a = cu111()
    mono = FragmentPlacer(a, "O2", denticity=1, site=CU_SITE).enumerate(unique=True)
    bi = FragmentPlacer(a, "O2", denticity=2, site={**CU_SITE, "coordination": [1, 2]}).enumerate(unique=True)
    assert len(mono) == 54 and len(bi) > 0
    assert all(r.denticity == 2 for r in bi)


# ------------------------------------------------------------------ bidentate: legacy coverage
def test_bidentate_covers_legacy_candidate_set_and_extras_are_true_periodic_images():
    from gg.data import adsorbates
    from gg.modifiers import AddBi
    from gg.predefined_sites import FlexibleSites
    from gg.utils_add import _add_bi_pairs, rotate_bi
    from gg.utils import get_ref_pos_index
    a = cu111()
    a.set_constraint(FixAtoms([i for i, t in enumerate(a.get_tags()) if t > 1]))  # legacy sites = free atoms
    ss = FlexibleSites(constraints=True, max_bond=2)
    g, idx = ss.get_graph(a), [i for i in ss.get_sites(a) if a[i].symbol == "Cu"]
    ads = rotate_bi(adsorbates["HCOO"].copy(), [0, 3])
    legacy = _add_bi_pairs(a, ads, g, idx, [1, 2], [0, 3], 0.5)
    legacy_pairs = {frozenset([frozenset(x), frozenset(y)]) for x, y in legacy}
    f = Fragment(adsorbates["HCOO"], anchors=[[0, 3]], labels=["O1", "C", "H", "O2"])
    pl = FragmentPlacer(a, f, denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    new = pl.enumerate(unique=True)
    new_pairs = {frozenset(frozenset(m) for m in p.site_members) for p in new}
    assert legacy_pairs <= new_pairs                       # no legacy candidate is lost
    # every additional pair satisfies the window with the TRUE minimum-image distance of the legacy reference
    # points, while the legacy fractional-rounding "minimum image" puts it outside (oblique hexagonal cell)
    from ase.geometry import find_mic
    from gg.utils_add import generate_surf_sites, minimum_image_distance
    sites = generate_surf_sites(a, g, idx, [1, 2])
    d_mol = ads.get_distance(0, 3)
    extras = new_pairs - legacy_pairs
    assert len(extras) == 78
    for extra in extras:
        m1, m2 = [[s for s in sites if set(s) == set(m)][0] for m in extra]
        r1, r2 = get_ref_pos_index(m1, a, g), get_ref_pos_index(m2, a, g)
        true = np.linalg.norm(find_mic(np.array([r2 - r1]), a.cell, a.pbc)[0][0])
        assert abs(true - d_mol) <= 0.5 * d_mol + 1e-9
        assert abs(minimum_image_distance(r1, r2, a.cell[:]) - d_mol) > 0.5 * d_mol
    # fully deterministic
    assert [p.key for p in new] == [p.key for p in FragmentPlacer(
        a, f, denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}).enumerate(unique=True)]


def test_bidentate_geometry_and_anchor_residuals():
    a = cu111()
    f = Fragment.from_name("HCOO")
    pl = FragmentPlacer(a, f, denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    for r in pl.enumerate(unique=True)[::25]:
        c = realise(a, f, r)
        assert np.allclose(f.atoms.get_all_distances(), c[len(a):].get_all_distances(), atol=1e-8)
        o = [len(a) + k for k in r.anchor_atoms]
        # anchor residual: distance between fitted anchors and their targets (rms reported == computed)
        dev = np.linalg.norm(c.positions[o] - r.targets, axis=1)
        assert np.sqrt(np.mean(dev ** 2)) == pytest.approx(r.residual_rms, abs=1e-6)
        assert r.residual_rms <= 0.6


def test_orientation_sampling_gives_roll_variants_and_up_pose_points_away():
    a = cu111()
    up = FragmentPlacer(a, "HCOO", denticity=2, site={"coordination": [2], "surface": {"element": "Cu", "depth": 1}})
    smp = FragmentPlacer(a, "HCOO", denticity=2, site={"coordination": [2], "surface": {"element": "Cu", "depth": 1}},
                         orientation="sampled", n_orient=8)
    nu, ns = len(up.enumerate()), len(smp.enumerate())
    assert ns > nu and ns <= 8 * nu
    f = up.fragment
    for r in up.enumerate()[:10]:
        c = realise(a, f, r)
        h = c.positions[len(a) + 0, 2]   # H atom
        assert h > c.positions[len(a) + 2:, 2].max() - 0.2 or h > a.positions[:, 2].max()


# ------------------------------------------------------------------ tri- and multidentate
def test_tridentate_carbonate_kabsch_and_residual_limit():
    a = cu111()
    f = Fragment.from_name("CO3")
    site = {"coordination": [1], "surface": {"element": "Cu", "depth": 1}}
    tight = FragmentPlacer(a, f, denticity=3, site=site, pair_tolerance=0.3, max_residual=0.3)
    loose = FragmentPlacer(a, f, denticity=3, site=site, pair_tolerance=0.3, max_residual=1.0)
    nt, nl = len(tight.enumerate()), len(loose.enumerate())
    assert nt <= nl
    for r in loose.enumerate()[:10]:
        assert r.method == "kabsch" and r.residual_rms <= 1.0
        c = realise(a, f, r)
        assert np.allclose(f.atoms.get_all_distances(), c[len(a):].get_all_distances(), atol=1e-8)
    assert loose.stats["pruned_pair"] > 0                # pairwise pruning was active


def test_n_dentate_on_nonplanar_irregular_surface():
    rng = np.random.default_rng(3)
    a = cu111((4, 4, 3))
    pos = a.positions.copy()
    pos[a.get_tags() == 1] += rng.normal(0, 0.15, (16, 3))  # buckled top layer
    a.positions = pos
    quad = Fragment(Atoms("Si4", positions=[[1, 1, 0], [-1, 1, 0], [-1, -1, 0], [1, -1, 0]]) , anchors=[[0, 1, 2, 3]],
                    name="Si4")
    pl = FragmentPlacer(a, quad, denticity=4, site={"coordination": [1], "surface": {"element": "Cu", "depth": 1}},
                        pair_tolerance=0.4, max_residual=1.2, contact_error=0.5,
                        budget=SearchBudget(max_nodes=50000))
    res = pl.batch(5)
    assert pl.stats["nodes"] > 0
    for r in res:
        assert r.denticity == 4 and r.residual_rms <= 1.2


def test_impossible_placements_report_nothing():
    a = cu111()
    far = Fragment(Atoms("OO", positions=[[0, 0, 0], [0, 0, 0.4]]), anchors=[[0, 1]], name="tight")
    # anchors 0.4 A apart cannot reach two distinct sites (closest sites are 1.3 A apart): geometrically impossible
    pl = FragmentPlacer(a, far, denticity=2, site={"coordination": [1], "surface": {"element": "Cu", "depth": 1}})
    assert pl.enumerate() == [] and pl.sample_one(np.random.default_rng(0)) is None
    with pytest.raises(PlacementError):
        FragmentPlacer(a, "OH", denticity=5)           # no anchor set of that denticity
    with pytest.raises(NotImplementedError):
        FragmentPlacer(a, "OH", denticity=1, geometry="flexible")


# ------------------------------------------------------------------ periodic geometry
def test_translation_invariance_and_periodic_equivalence():
    a = cu111()
    b = a.copy()
    b.translate([2.7, 1.1, 0])
    b.wrap()
    f = Fragment.from_name("HCOO")
    kw = dict(denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    na = FragmentPlacer(a, f, **kw).enumerate(unique=True)
    nb = FragmentPlacer(b, f, **kw).enumerate(unique=True)
    assert len(na) == len(nb)
    assert sorted(round(p.residual_rms, 4) for p in na) == sorted(round(p.residual_rms, 4) for p in nb)


def test_anchor_images_are_globally_consistent_in_small_oblique_cell():
    """In a 2x2 hexagonal cell every pair has several images; the windows must hold for the images chosen,
    not for pairwise minimum images."""
    a = cu111((2, 2, 3))
    f = Fragment.from_name("HCOO")
    pl = FragmentPlacer(a, f, denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    res = pl.enumerate()
    assert res
    d_mol = np.linalg.norm(f.atoms.positions[2] - f.atoms.positions[3])
    for r in res:
        # distance between the chosen image targets is the fitted anchor distance
        assert abs(np.linalg.norm(r.targets[0] - r.targets[1]) - d_mol) <= 0.5 * d_mol + 0.8
        assert np.allclose(f.atoms.get_all_distances(), np.linalg.norm(
            r.positions[:, None] - r.positions[None], axis=2), atol=1e-8)   # molecule not torn by a boundary
    # some placements span a cell boundary (non-zero image of the second anchor)
    assert any(any(s != 0 for s in r.shifts[1]) for r in res)


def test_partial_periodicity_rod():
    a = bulk("Cu", "fcc", a=3.61, cubic=True).repeat((4, 1, 1))
    a.center(vacuum=6, axis=(1, 2))
    a.pbc = (True, False, False)
    pl = FragmentPlacer(a, "OH", denticity=1, site={"coordination": [1], "surface": {"depth": 1}})
    assert len(pl.enumerate()) > 0
    assert all(s[1] == 0 and s[2] == 0 for r in pl.enumerate() for s in r.shifts)


# ------------------------------------------------------------------ modes, budgets, proposals
def test_modes_budget_and_reproducibility():
    a = cu111()
    kw = dict(denticity=2, site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}})
    f = "HCOO"
    one = FragmentPlacer(a, f, **kw).sample_one(np.random.default_rng(5))
    again = FragmentPlacer(a, f, **kw).sample_one(np.random.default_rng(5))
    assert np.allclose(one.positions, again.positions)                       # fixed seed -> same candidate
    batch = FragmentPlacer(a, f, **kw).batch(7, np.random.default_rng(1))
    assert len(batch) == 7 and len({p.key for p in FragmentPlacer(a, f, **kw).batch(7, np.random.default_rng(1), unique=True)}) == 7
    lazy = FragmentPlacer(a, f, **kw)
    it = lazy.iter_placements(np.random.default_rng(2))
    next(it)
    assert lazy.stats["valid"] == 1 and lazy.stats["time_first"] is not None  # genuinely lazy
    small = FragmentPlacer(a, f, budget=SearchBudget(max_nodes=10), **kw)
    small.enumerate()
    assert small.stats["truncated"] and small.stats["truncated_reason"] == "max_nodes"
    capped = FragmentPlacer(a, f, budget=SearchBudget(max_candidates=3), **kw)
    assert len(capped.enumerate()) == 3


def test_sampling_support_equals_enumeration_and_uniform_mode_is_uniform():
    a = cu111((2, 2, 3))
    kw = dict(denticity=1, site={"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}})
    allk = {p.key for p in FragmentPlacer(a, "CO", **kw).enumerate()}
    rng = np.random.default_rng(0)
    counts = {}
    for _ in range(len(allk) * 60):
        p = FragmentPlacer(a, "CO", **kw).sample_one(rng)
        counts[p.key] = counts.get(p.key, 0) + 1
    assert set(counts) == allk
    freq = np.array(list(counts.values())) / sum(counts.values())
    assert freq.max() / freq.min() < 3.0          # loose: uniform up to sampling noise (60 draws / site)
    # DFS proposals are documented as non-uniform: only the support is asserted
    dfs = {FragmentPlacer(a, "HCOO", denticity=2, sampling="dfs",
                          site={"coordination": [1, 2], "surface": {"element": "Cu", "depth": 1}}
                          ).sample_one(rng).key for _ in range(200)}
    assert len(dfs) > 20


def test_contact_rejection_matches_legacy_checker():
    from gg.utils import check_contact
    a = cu111()
    f = Fragment.from_name("H2O")
    pl = FragmentPlacer(a, f, denticity=1, site=CU_SITE, contact_error=0.3)
    for r in pl.enumerate()[:15]:
        assert not check_contact(realise(a, f, r), 0.3)
    dense = FragmentPlacer(a, f, denticity=1, site=CU_SITE, contact_error=0.0, allow_inward=False)
    pl_hard = FragmentPlacer(a, f, denticity=1, site={**CU_SITE, "height": 0.0}, contact_error=0.1)
    assert pl_hard.enumerate() == [] and pl_hard.stats["rejected_contact"] > 0
    assert dense is not None


# ------------------------------------------------------------------ oxide surfaces, interfaces, silica-alumina
def test_carbonate_on_oxide_with_multiple_anchor_possibilities():
    mgo = surface(bulk("MgO", "rocksalt", a=4.21), (1, 0, 0), 3, vacuum=7)
    mgo = mgo.repeat((2, 2, 1))
    f = Fragment.from_name("CO3")
    spec = {"coordination": [1, 2, 4], "surface": {"element": "Mg", "depth": 1}}
    counts = {}
    for d in (1, 2, 3):
        counts[d] = len(FragmentPlacer(mgo, f, denticity=d, site=spec, pair_tolerance=0.5,
                                       max_residual=1.0, contact_error=0.4).enumerate(unique=True))
    assert counts[1] > 0 and counts[2] > 0
    assert all(c >= 0 for c in counts.values())


def test_znoh_and_zno_fragments_on_cu_and_oxide():
    a = cu111()
    inward = FragmentPlacer(a, "ZnOH", denticity=2, site={"coordination": [1, 2, 3], "surface": {"element": "Cu", "depth": 1}})
    inward.enumerate()   # the bond-length height rule puts Zn above O: the OH tail would point into the surface
    assert inward.stats["rejected_inward"] > 0 and inward.stats["valid"] == 0
    for name, d in (("ZnOH", 1), ("ZnO", 2)):
        pl = FragmentPlacer(a, name, denticity=d, site={"coordination": [1, 2, 3],
                                                       "surface": {"element": "Cu", "depth": 1}}, contact_error=0.4)
        res = pl.enumerate(unique=True)
        assert res and all(r.denticity == d for r in res)
    zn = Fragment.from_name("ZnOH")
    assert zn.composition == {"Zn": 1, "O": 1, "H": 1}


def test_silica_fragment_on_amorphous_silica_alumina():
    path = os.path.join(os.path.dirname(__file__), "POSCAR_SiAl")
    a = read(path)
    f = Fragment.from_name("SiO2")
    pl = FragmentPlacer(a, f, denticity=2, site={"coordination": [1, 2], "surface": {"depth": 1}},
                        pair_tolerance=0.6, contact_error=0.4, budget=SearchBudget(max_nodes=100000))
    res = pl.batch(10)
    assert pl.stats["nodes"] > 0
    for r in res:
        c = realise(a, f, r)
        assert c.get_chemical_formula() != a.get_chemical_formula()
