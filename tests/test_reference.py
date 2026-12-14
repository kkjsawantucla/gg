"""Reservoir stoichiometry and chemical-potential consistency."""
import pytest
from gg.reference import ReferenceError, get_ref_coeff, get_ref_energy, parse_chemical_formula


def test_parse_rejects_unsupported_syntax():
    assert parse_chemical_formula("Pt36H2O") == {"Pt": 36, "H": 2, "O": 1}
    with pytest.raises(ValueError):
        parse_chemical_formula("Pt(OH)2")
    with pytest.raises(ValueError):
        parse_chemical_formula("Xx2")


def test_exact_decomposition_with_molecular_reservoirs():
    mu = {"H2O": -14.0, "H2": -6.0}
    c = get_ref_coeff(mu, "Pt4H4O2")  # 2 H2O
    assert c["H2O"] == pytest.approx(2.0) and c["H2"] == pytest.approx(0.0)
    assert get_ref_energy(mu, "Pt4H3O") == pytest.approx(-14.0 - 3.0)  # H2O + 0.5 H2


def test_substrate_elements_carry_no_coefficient():
    assert get_ref_energy({"H": -3.0}, "Pt9H2") == pytest.approx(-6.0)


def test_unrepresentable_structure_is_an_error_not_a_projection():
    # old behaviour: silently 0.4 * mu(H2O) for a lone H atom
    with pytest.raises(ReferenceError, match="cannot be built"):
        get_ref_coeff({"H2O": -14.0}, "H")


def test_undeclared_substrate_element_is_caught():
    with pytest.raises(ReferenceError, match="substrate_elements"):
        get_ref_coeff({"H": -3.0}, "Pt2HO", fixed_elements=["Pt"])  # O has no reservoir
    assert get_ref_coeff({"H": -3.0, "O": -5.0}, "Pt2HO", fixed_elements=["Pt"]) == {"H": 1.0, "O": 1.0}


def test_rank_deficient_reservoirs_must_be_consistent():
    consistent = {"H2": -6.0, "O2": -9.0, "H2O": -6.0 - 4.5}  # mu_H2O = mu_H2 + mu_O2/2
    assert get_ref_energy(consistent, "H2O") == pytest.approx(consistent["H2O"])
    assert get_ref_energy(consistent, "H4O3") == pytest.approx(2 * -6.0 + 1.5 * -9.0)
    inconsistent = dict(consistent, H2O=consistent["H2O"] - 1.0)  # a "formation energy"
    with pytest.raises(ReferenceError, match="inconsistent"):
        get_ref_coeff(inconsistent, "H2O")
    with pytest.raises(ReferenceError, match="linearly dependent"):
        get_ref_coeff(consistent, "H2O", require_independent=True)


def test_non_finite_potential_rejected():
    with pytest.raises(ReferenceError):
        get_ref_coeff({"H": float("nan")}, "H")
