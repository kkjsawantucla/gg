"""Shared driver for the transformation examples.

Every example can run in two modes:

* candidate generation (default, seconds, no calculator): draw candidates from every modifier of the
  example's ``transformations.yaml``, report how many were valid, and write them to
  ``candidates_<modifier>.traj`` for inspection (e.g. ``ase gui candidates_O_down.traj``);
* ``--steps N``: a short seeded Graph-GCBH run with a lightweight calculator (EMT where it supports
  the elements, otherwise a bookkeeping calculator with per-element constant energies and zero
  forces, which only exercises the workflow). These runs check that the machinery works; their
  energies mean nothing chemically.
"""

import argparse
import os
from collections import Counter
import numpy as np
from ase.io import write
from gg.config import build_modifiers
from gg.utils import NoReasonableStructureFound

HERE = os.path.dirname(os.path.abspath(__file__))


def parse_args(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("-n", type=int, default=4, help="candidates drawn per modifier")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--steps", type=int, default=0, help="also run a short Graph-GCBH search")
    p.add_argument("--no-write", action="store_true", help="do not write candidate trajectories")
    return p.parse_args()


def demo(atoms, yaml_path, n=4, seed=0, write_traj=True, outdir="."):
    """Draw ``n`` candidates from every modifier; returns ``{name: n_valid}``."""
    mods = build_modifiers(yaml_path)
    rng = np.random.default_rng(seed)
    base = Counter(atoms.get_chemical_symbols())
    print(f"{'modifier':28s} {'valid':>5s}  composition change / reason")
    summary = {}
    for name, mod in mods.items():
        mod.set_rng(rng)
        out, reason = [], ""
        for _ in range(n):
            try:
                cand = mod.get_modified_atoms(atoms)
            except NoReasonableStructureFound as exc:
                reason = str(exc)[:70]
                continue
            out.append(cand[0] if isinstance(cand, list) else cand)
        if out:
            diff = Counter(out[0].get_chemical_symbols())
            diff.subtract(base)
            reason = " ".join(f"{k}{v:+d}" for k, v in sorted(diff.items()) if v) or "conserved"
            if write_traj:
                write(os.path.join(outdir, f"candidates_{name}.traj"), out)
        print(f"{name:28s} {len(out):5d}  {reason}")
        summary[name] = len(out)
    return summary


def short_gcbh(atoms, calc, input_yaml, workdir, steps):
    """A short seeded Graph-GCBH run in ``workdir`` (created) with the example's input file."""
    from gg.gcbh import Gcbh  # pylint: disable=import-outside-toplevel

    os.makedirs(workdir, exist_ok=True)
    top = os.getcwd()
    os.chdir(workdir)
    try:
        atoms = atoms.copy()
        atoms.calc = calc
        bh = Gcbh(atoms, config_file=input_yaml)
        bh.run(steps=steps)
        print(f"GCBH: {bh.c['nsteps']} steps, best Omega {bh.c['fe_min']:.3f} eV, "
              f"{bh.c['n_relax']} relaxations, {len(bh.memory)} search records")
        return bh
    finally:
        os.chdir(top)


class BookkeepingCalculator:
    """Energy = sum of per-element constants, zero forces: geometry stays as proposed. It only
    exercises proposal, validation, network records, uniqueness and Omega accounting (no chemistry)."""

    def __new__(cls, energies=None):
        from ase.calculators.calculator import Calculator, all_changes  # pylint: disable=import-outside-toplevel

        class _Calc(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
                super().calculate(atoms, properties, system_changes)
                e = energies or {}
                self.results = {"energy": float(sum(e.get(s, -1.0) for s in self.atoms.get_chemical_symbols())),
                                "forces": np.zeros((len(self.atoms), 3))}

        return _Calc()


def toy_calculator(energies=None):
    """See :class:`BookkeepingCalculator`."""
    return BookkeepingCalculator(energies)
