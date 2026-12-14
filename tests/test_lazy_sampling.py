"""lazy=True: draw one candidate and build only that one.

Contract: uniform over exactly the candidates that building all of them would have produced
(never an invalid one), raises when there is none, never mutates the input, and the default
(lazy=False) is untouched.
"""
import contextlib
import io
import numpy as np
import pytest
from scipy.stats import chi2
from ase.build import add_adsorbate, fcc111
from gg.modifiers import Add, AddBi, Swap
from gg.predefined_sites import FlexibleSites
from gg.utils import NoReasonableStructureFound
from gg.utils_add import generate_surf_sites


def quiet(fn, *args):
    with contextlib.redirect_stdout(io.StringIO()):  # "Issue in distance..." chatter
        return fn(*args)


def key(atoms):
    return hash((atoms.numbers.tobytes(), np.round(atoms.positions, 6).tobytes()))


def assert_uniform_over_valid(mod_all, mod_lazy, atoms, per_candidate=15, seed=0):
    """Draw from ``mod_lazy`` and compare with the full candidate set of ``mod_all``."""
    valid = [key(a) for a in quiet(mod_all.get_modified_atoms, atoms)]
    assert len(valid) == len(set(valid)) > 10
    mod_lazy.set_rng(np.random.default_rng(seed))
    n = per_candidate * len(valid)
    counts = {k: 0 for k in valid}
    for _ in range(n):
        k = key(quiet(mod_lazy.get_modified_atoms, atoms))
        assert k in counts, "lazy returned a candidate that the full enumeration rejects"
        counts[k] += 1
    assert min(counts.values()) > 0, "some valid candidates are never drawn"
    stat = sum((c - n / len(valid)) ** 2 / (n / len(valid)) for c in counts.values())
    assert chi2.sf(stat, len(valid) - 1) > 1e-3, f"not uniform: chi2={stat:.0f}, df={len(valid) - 1}"


@pytest.fixture
def slab():
    s = fcc111("Pt", (3, 3, 2), vacuum=6.0)
    add_adsorbate(s, "O", 1.3, "fcc")
    return s


def sites_all(atoms, contact_error=0.2):
    # includes the lower layer, so part of the raw candidates is rejected by the contact test
    return FlexibleSites(index=list(range(len(atoms))), contact_error=contact_error)


def test_add_lazy_is_uniform_over_the_valid_candidates(slab):
    kw = dict(surf_coord=[1, 2], surf_sym=["Pt"], ads_id=["H"], ads_dist=1.8)
    sites = sites_all(slab, 0.45)
    all_ = Add(sites, "H", print_movie=True, unique=False, **kw)
    n_valid = len(quiet(all_.get_modified_atoms, slab))
    n_raw = len(generate_surf_sites(slab, sites.get_graph(slab), sites.get_sites(slab), [1, 2]))
    assert 10 < n_valid < n_raw  # rejections do happen
    assert_uniform_over_valid(all_, Add(sites, "H", lazy=True, **kw), slab)


def test_addbi_lazy_is_uniform_over_the_valid_candidates(slab):
    kw = dict(surf_coord=[1], surf_sym=["Pt"], ads_id=["O"])
    sites = sites_all(slab, 0.3)
    all_ = AddBi(sites, "HCOO", print_movie=True, unique=False, **kw)
    assert_uniform_over_valid(all_, AddBi(sites, "HCOO", lazy=True, **kw), slab, per_candidate=12)


def test_swap_lazy_draws_only_candidates_of_the_full_enumeration():
    s = fcc111("Pt", (3, 3, 2), vacuum=6.0)
    for i in [a.index for a in s if a.tag == 1][:3]:
        s[i].symbol = "Cu"  # different covalent radii: the candidate set does not depend on draw order
    sites = sites_all(s, 0.3)
    all_ = Swap(sites, ["Pt", "Cu"], print_movie=True, unique=False)
    all_.set_rng(np.random.default_rng(0))
    valid = {key(a) for a in all_.get_modified_atoms(s)}
    lazy = Swap(sites, ["Pt", "Cu"], lazy=True)
    lazy.set_rng(np.random.default_rng(1))
    drawn = [key(lazy.get_modified_atoms(s)) for _ in range(12 * len(valid))]
    assert set(drawn) <= valid and len(set(drawn)) >= 0.9 * len(valid)
    counts = np.array([drawn.count(k) for k in valid])
    stat = ((counts - counts.mean()) ** 2 / counts.mean()).sum()
    assert chi2.sf(stat, len(valid) - 1) > 1e-3


def test_lazy_raises_when_nothing_is_valid_and_never_mutates_the_input(slab):
    kw = dict(surf_coord=[1, 2, 3], surf_sym=["Pt"], ads_id=["H"], ads_dist=1.8)
    before = slab.positions.copy(), slab.numbers.copy()
    for ce in (-5.0,):  # every pair of atoms "touches"
        mod = Add(sites_all(slab, ce), "H", lazy=True, **kw)
        with pytest.raises(NoReasonableStructureFound):
            quiet(mod.get_modified_atoms, slab)
    ok = Add(sites_all(slab), "H", lazy=True, **kw)
    out = quiet(ok.get_modified_atoms, slab)
    assert len(out) == len(slab) + 1
    assert np.array_equal(slab.positions, before[0]) and np.array_equal(slab.numbers, before[1])


def test_default_is_eager_and_lazy_is_ignored_for_movies(slab):
    kw = dict(surf_coord=[1, 2, 3], surf_sym=["Pt"], ads_id=["H"], ads_dist=1.8)
    sites = sites_all(slab)
    assert Add(sites, "H", **kw).lazy is False
    movie = quiet(Add(sites, "H", lazy=True, print_movie=True, unique=False, **kw).get_modified_atoms, slab)
    assert isinstance(movie, list) and len(movie) > 100
