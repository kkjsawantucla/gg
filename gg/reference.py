"""Reservoir (reference chemical potential) bookkeeping for grand-canonical free energies.

Convention used everywhere in ``gg`` (``Gcbh``, ``phase_diag``):

    Omega(structure) = E(structure) - sum_s  n_s * mu_s

* ``mu`` maps a *reservoir species* (an element or a formula such as ``"H2O"``) to the energy of
  one formula unit of that species in the reservoir, in the same energy zero as the calculator.
* ``n_s`` is the (possibly fractional) number of formula units of species ``s`` exchanged with the
  reservoir that the structure contains. It is the exact solution of ``A n = b`` where column ``s``
  of ``A`` is the stoichiometry of species ``s`` and ``b`` the composition of the structure.
* Elements that appear in the structure but in *no* reservoir are **fixed substrate** elements.
  They are never exchanged, contribute nothing to ``Omega`` and therefore only shift it by a
  constant as long as the substrate composition is fixed.

The decomposition is validated instead of being solved in a silent least-squares sense:

* a structure that cannot be written exactly as a combination of the reservoir species
  (e.g. an ``H`` atom with only ``H2O`` as reservoir) raises :class:`ReferenceError`;
* if the reservoir species are linearly dependent (e.g. ``H2``, ``O2`` and ``H2O`` together) the
  chemical potentials must be mutually consistent (``mu_H2O = mu_H2 + 0.5 mu_O2``), otherwise
  ``Omega`` would depend on an arbitrary decomposition and a :class:`ReferenceError` is raised.
"""

import re
from collections import defaultdict
import numpy as np
from ase.data import chemical_symbols

__author__ = "Kaustubh Sawant"

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


class ReferenceError(ValueError):  # pylint: disable=redefined-builtin
    """Raised when reservoir chemical potentials cannot define a well-posed reference."""


def parse_chemical_formula(formula) -> dict:
    """Split a flat formula such as ``"Pt36H2O"`` into ``{"Pt": 36, "H": 2, "O": 1}``.

    Parentheses and other unsupported syntax raise ``ValueError`` instead of being mis-parsed.
    """
    elements = defaultdict(int)
    consumed = 0
    for match in _TOKEN.finditer(formula):
        element, count = match.groups()
        if element not in chemical_symbols:
            raise ValueError(f"Unknown element '{element}' in formula '{formula}'")
        elements[element] += int(count) if count else 1
        consumed += len(match.group(0))
    if consumed != len(formula):
        raise ValueError(f"Cannot parse formula '{formula}' (only flat formulas are supported)")
    return dict(elements)


def get_ref_coeff(ref, product_formula, fixed_elements=None, tol: float = 1e-6, require_independent: bool = False) -> dict:
    """Number of formula units of every reservoir species contained in ``product_formula``.

    Args:
        ref (dict): reservoir species -> chemical potential (eV per formula unit).
        product_formula (str): composition of the structure.
        fixed_elements (iterable[str], optional): elements declared as fixed substrate. If given,
            an element that is neither in a reservoir nor listed here raises an error (catches
            forgotten chemical potentials). If ``None`` any unreserved element is treated as fixed.
        tol (float): tolerance for stoichiometric residuals and potential consistency.
        require_independent (bool): demand linearly independent reservoir species (needed when
            the coefficients themselves, not only ``Omega``, matter, e.g. phase-diagram axes).

    Returns:
        dict: reservoir species -> coefficient ``n_s``.
    """
    species = sorted(ref)
    for key, value in ref.items():
        if not np.isfinite(value):
            raise ReferenceError(f"Chemical potential of {key} is not finite: {value}")
    comps = [parse_chemical_formula(s) for s in species]
    res_elements = sorted({e for c in comps for e in c})
    target = parse_chemical_formula(product_formula)

    fixed = {e for e in target if e not in res_elements}
    if fixed_elements is not None:
        unknown = fixed - set(fixed_elements)
        if unknown:
            raise ReferenceError(
                f"Elements {sorted(unknown)} of {product_formula} are in no reservoir and not "
                f"declared in substrate_elements={sorted(fixed_elements)}"
            )

    a = np.array([[c.get(e, 0) for c in comps] for e in res_elements], dtype=float)
    b = np.array([target.get(e, 0) for e in res_elements], dtype=float)
    if a.size == 0:
        return {s: 0.0 for s in species}
    x = np.linalg.lstsq(a, b, rcond=None)[0]

    residual = b - a @ x
    if np.max(np.abs(residual)) > tol:
        bad = {e: round(float(r), 6) for e, r in zip(res_elements, residual) if abs(r) > tol}
        raise ReferenceError(
            f"{product_formula} cannot be built from the reservoirs {species}: unmatched {bad}. "
            "Add a reservoir species for these elements or declare them as substrate."
        )

    if np.linalg.matrix_rank(a, tol=1e-9) < len(species):
        if require_independent:
            raise ReferenceError(f"Reservoir species {species} are linearly dependent")
        _, s_vals, vt = np.linalg.svd(a)
        rank = int(np.sum(s_vals > 1e-9))
        mus = np.array([ref[s] for s in species], dtype=float)
        for null_vec in vt[rank:]:
            if abs(null_vec @ mus) > tol * max(1.0, np.abs(mus).max()):
                raise ReferenceError(
                    f"Reservoir species {species} are linearly dependent and their chemical "
                    "potentials are inconsistent, so reference energies are ambiguous"
                )

    x[np.abs(x) < 1e-12] = 0.0
    return {s: float(v) for s, v in zip(species, x)}


def get_ref_energy(ref, product_formula, fixed_elements=None, tol: float = 1e-6) -> float:
    """``sum_s n_s * mu_s`` for ``product_formula`` (the term subtracted from ``E``)."""
    coeff = get_ref_coeff(ref, product_formula, fixed_elements, tol)
    return float(sum(coeff[s] * ref[s] for s in coeff))
