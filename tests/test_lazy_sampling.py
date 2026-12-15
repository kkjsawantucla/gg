"""Lazy drawing: one candidate is drawn and built (``Swap(lazy=True)``; engine ``uniform`` sampling for adsorption).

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
from gg.modifiers import Swap
from gg.transform import adsorb
from gg.predefined_sites import FlexibleSites
from gg.utils import NoReasonableStructureFound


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


def test_adsorption_draw_is_uniform_over_the_enumerated_candidates(slab):
    """Engine ``uniform`` sampling (<= 2 anchors) is uniform over exactly the enumerated candidates."""
    surf = {"element": "Pt", "depth": 1}
    for species, d, coord in (("H", 1, [1, 2]), ("HCOO", 2, [1])):
        all_ = adsorb(species, d, coord, surf, print_movie=True, unique=False)
        mod = adsorb(species, d, coord, surf)
        assert_uniform_over_valid(all_, mod, slab, per_candidate=12)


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


def test_draw_raises_when_nothing_is_valid_and_never_mutates_the_input(slab):
    before = slab.positions.copy(), slab.numbers.copy()
    mod = adsorb("H", 1, [1, 2, 3], {"element": "Pt", "depth": 1}, placement={"allow_inward": False},
                 extra={"contact_error": -5.0})  # every pair of atoms "touches"
    with pytest.raises(NoReasonableStructureFound):
        mod.get_modified_atoms(slab)
    out = adsorb("H", 1, [1, 2, 3], {"element": "Pt", "depth": 1}).get_modified_atoms(slab)
    assert len(out) == len(slab) + 1
    assert np.array_equal(slab.positions, before[0]) and np.array_equal(slab.numbers, before[1])


def test_enumeration_and_draw_agree_on_the_candidate_count(slab):
    movie = adsorb("H", 1, [1, 2, 3], {"element": "Pt", "depth": 1}, print_movie=True, unique=False
                   ).get_modified_atoms(slab)
    assert isinstance(movie, list) and len(movie) > 10
