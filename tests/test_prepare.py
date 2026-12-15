"""Structure preparation (gg.prepare): slabs, terminations, layers, sites, configurations."""

from collections import Counter
import numpy as np
import pytest
from ase.build import bulk
from ase.spacegroup import crystal

from gg import prepare


@pytest.fixture(scope="module")
def cu111():
    return prepare.make_slab(bulk("Cu", "fcc", a=3.61), (1, 1, 1), layers=4, vacuum=8, size=(3, 3), fix=2)


@pytest.fixture(scope="module")
def rutile():
    return crystal(["Ti", "O"], basis=[(0, 0, 0), (0.3, 0.3, 0)], spacegroup=136, cellpar=[4.6, 4.6, 2.95, 90, 90, 90])


def test_slab_layers_tags_constraints(cu111):
    assert len(cu111) == 36 and tuple(cu111.pbc) == (True, True, False)
    assert Counter(cu111.get_tags().tolist()) == {1: 9, 2: 9, 3: 9, 4: 9}
    fixed = cu111.constraints[0].index
    assert sorted(set(cu111.get_tags()[fixed])) == [3, 4]
    assert "gg_id" in cu111.arrays and cu111.info["stoichiometric"]


@pytest.mark.parametrize("miller", [(1, 0, 0), (1, 1, 0), (2, 1, 1)])
def test_arbitrary_miller_indices(miller):
    slab = prepare.make_slab(bulk("Pt", "fcc", a=3.92), miller, layers=3, vacuum=6)
    assert slab.cell[2, 2] > 12 and len(prepare.layer_signature(slab)) >= 3


def test_terminations_and_symmetric_slab(rutile):
    terms = prepare.enumerate_terminations(rutile, (1, 1, 0), layers=3)
    assert len(terms) >= 2 and len({sig for sig, _ in terms}) == len(terms)
    sym = prepare.make_slab(rutile, (1, 1, 0), layers=3, symmetric=True)
    sig = sym.info["layer_signature"]
    assert sig == sig[::-1]
    with pytest.raises(ValueError, match="out of range"):
        prepare.make_slab(rutile, (1, 1, 0), termination=99)


def test_adsorption_sites_fcc111(cu111):
    sites = prepare.find_sites(cu111)
    assert Counter(s.kind for s in sites) == {"ontop": 9, "bridge": 27, "hollow-fcc": 9, "hollow-hcp": 9}
    unique = prepare.find_sites(cu111, unique=True)
    assert sorted(s.kind for s in unique) == ["bridge", "hollow-fcc", "hollow-hcp", "ontop"]
    top = cu111.positions[:, 2].max()
    assert all(s.position[2] > top + 0.5 for s in sites)


def test_subsurface_and_vacancy_sites(cu111):
    sub = prepare.subsurface_sites(cu111)
    top = cu111.positions[:, 2].max()
    assert sub and all(s.position[2] < top for s in sub)
    holed = cu111.copy()
    del holed[[int(np.argmax(holed.positions[:, 2]))]]
    vac = prepare.vacancy_sites(holed, "Cu", method="reference", reference=cu111)
    assert len(vac) == 1


def test_configurations(cu111):
    assert len(prepare.vacancy_structures(cu111, {"layer": 1})) == 1  # all top atoms equivalent
    doped = prepare.dopant_structures(cu111, {"layer": 1}, "Au", n=2, seed=0)
    assert doped and all(Counter(a.get_chemical_symbols())["Au"] == 2 for a in doped)
    cov = prepare.add_coverage(cu111, "CO", 3, seed=1)
    assert cov.get_chemical_formula() == "C3Cu36O3" and (cov.get_tags() == -1).sum() == 6
    assert len(set(cov.arrays["gg_id"].tolist())) == len(cov)


def test_supported_particle_and_overlayer(cu111):
    big = prepare.make_slab(bulk("Cu", "fcc", a=3.61), (1, 1, 1), layers=2, size=(6, 6))
    out = prepare.add_particle(big, prepare.make_particle("Pt", "octahedron", 3))
    assert out.get_chemical_formula() == "Cu72Pt19"
    with pytest.raises(ValueError, match="does not fit"):
        prepare.add_particle(cu111, prepare.make_particle("Pt", "octahedron", 5))
    film = cu111[cu111.get_tags() == 1]
    film.symbols[:] = "Ag"
    layered = prepare.add_overlayer(cu111, film, height=2.3)
    assert layered.info["overlayer_strain"] == pytest.approx(0.0)
