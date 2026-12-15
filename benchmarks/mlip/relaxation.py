"""Single points and relaxations with explicit, mutually exclusive outcomes and exact force-evaluation counts.

Outcome classes (``status``):

* ``converged``         max force <= fmax within ``steps``.
* ``unconverged``       optimizer step limit reached (finite energies): optimizer nonconvergence.
* ``numerical_failure`` the calculator raised or returned non-finite energy/forces.
* ``exploded``          an atom moved more than ``max_displacement`` A or two atoms came closer than
                        ``min_contact`` x (sum of covalent radii): unphysical trajectory, not a minimum.

Physically unfavourable results (high energy, dissociation, desorption) are *not* failures; they are recorded
separately by :mod:`benchmarks.mlip.metrics`.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field, asdict
from typing import Optional

import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.optimize import BFGS, FIRE

OPTIMIZERS = {"bfgs": BFGS, "fire": FIRE}


@dataclass
class RelaxResult:
    status: str
    e_initial: Optional[float] = None
    fmax_initial: Optional[float] = None
    energy: Optional[float] = None
    fmax: Optional[float] = None
    n_force_evals: int = 0
    n_steps: int = 0
    seconds: float = 0.0
    message: str = ""
    atoms: Optional[Atoms] = field(default=None, repr=False)

    @property
    def ok(self) -> bool:
        return self.status == "converged"

    def row(self) -> dict:
        d = asdict(self)
        d.pop("atoms")
        return d


def _fmax(atoms) -> float:
    f = atoms.get_forces()
    return float(np.sqrt((f ** 2).sum(axis=1)).max()) if len(f) else 0.0


def min_contact_ratio(atoms: Atoms) -> float:
    """Smallest d_ij / (r_i + r_j) over all pairs (minimum image)."""
    if len(atoms) < 2:
        return np.inf
    d = atoms.get_all_distances(mic=atoms.pbc.any())
    r = covalent_radii[atoms.numbers]
    ratio = d / (r[:, None] + r[None])
    np.fill_diagonal(ratio, np.inf)
    return float(ratio.min())


def single_point(atoms: Atoms, calc) -> tuple:
    a = atoms.copy()
    a.calc = calc
    e = a.get_potential_energy()
    return float(e), _fmax(a)


def relax(atoms: Atoms, calc, fmax: float = 0.05, steps: int = 300, optimizer: str = "bfgs",
          max_displacement: float = 6.0, min_contact: float = 0.5) -> RelaxResult:
    """Relax a copy of ``atoms`` with ``calc`` (a :class:`~benchmarks.mlip.calculators.CountingCalculator`)."""
    a = atoms.copy()
    a.calc = calc
    n0 = calc.n_calls
    t0 = time.perf_counter()
    start = a.positions.copy()
    try:
        e0, f0 = float(a.get_potential_energy()), _fmax(a)
        if not np.isfinite(e0) or not np.isfinite(f0):
            raise FloatingPointError("non-finite initial energy/forces")
        opt = OPTIMIZERS[optimizer](a, logfile=None)
        converged = bool(opt.run(fmax=fmax, steps=steps))
        e, f = float(a.get_potential_energy()), _fmax(a)
        if not np.isfinite(e) or not np.isfinite(f):
            raise FloatingPointError("non-finite energy/forces during relaxation")
    except Exception as exc:  # pylint: disable=broad-except  (calculator errors are data, not crashes)
        return RelaxResult("numerical_failure", n_force_evals=calc.n_calls - n0, seconds=time.perf_counter() - t0,
                           message=f"{type(exc).__name__}: {exc}"[:300])
    res = RelaxResult("converged" if converged else "unconverged", e0, f0, e, f, calc.n_calls - n0,
                      int(opt.nsteps), time.perf_counter() - t0, atoms=a)
    disp = np.linalg.norm(a.positions - start, axis=1).max() if len(a) else 0.0
    if disp > max_displacement or min_contact_ratio(a) < min_contact:
        res.status, res.message = "exploded", f"max displacement {disp:.2f} A, contact {min_contact_ratio(a):.2f}"
    a.calc = None
    from ase.calculators.singlepoint import SinglePointCalculator  # pylint: disable=import-outside-toplevel
    a.calc = SinglePointCalculator(a, energy=e)
    return res
