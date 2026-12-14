"""CeO2(111) defects: python run.py [-n 4] [--steps 3] (GCBH uses a bookkeeping calculator)"""
import os
import sys
import numpy as np
from ase.build import bulk, surface
from ase.constraints import FixAtoms

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import demo, parse_args, short_gcbh, toy_calculator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def structure():
    """Stoichiometric, O-Ce-O terminated CeO2(111) slab (three trilayers, bottom trilayer fixed)."""
    a = 5.41
    s = surface(bulk("CeO2", "fluorite", a=a), (1, 1, 1), 3, vacuum=8.0).repeat((3, 3, 1))
    z = s.positions[:, 2]
    dangling = z > z.max() - 0.1  # ASE cuts through a trilayer: fold the lone top O layer to the bottom
    s.positions[dangling, 2] -= 3 * a / np.sqrt(3)
    s.center(vacuum=8.0, axis=2)
    z = s.positions[:, 2]
    s.set_constraint(FixAtoms(np.flatnonzero(z < z.min() + 2.0)))
    return s


if __name__ == "__main__":
    args = parse_args(__doc__)
    atoms = structure()
    print("intact slab:")
    demo(atoms, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, not args.no_write)
    print("\nslab with one surface O vacancy:")
    vac = atoms.copy()
    del vac[int(np.argmax(np.where(vac.numbers == 8, vac.positions[:, 2], -np.inf)))]
    demo(vac, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, False)
    if args.steps:
        short_gcbh(vac, toy_calculator(), os.path.join(HERE, "input.yaml"), "gcbh_run", args.steps)
