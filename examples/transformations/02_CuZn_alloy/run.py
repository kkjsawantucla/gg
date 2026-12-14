"""Cu-Zn alloy slab: python run.py [-n 4] [--steps 5] (GCBH uses a bookkeeping calculator)"""
import os
import sys
from ase.build import fcc111
from ase.constraints import FixAtoms

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import demo, parse_args, short_gcbh, toy_calculator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def structure():
    s = fcc111("Cu", (3, 3, 5), vacuum=8.0, a=3.7)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag >= 4]))
    for i in (19, 22, 28, 32):  # Zn in the third (bulk) and second (subsurface) layers
        s[i].symbol = "Zn"
    return s


if __name__ == "__main__":
    args = parse_args(__doc__)
    atoms = structure()
    demo(atoms, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, not args.no_write)
    if args.steps:
        short_gcbh(atoms, toy_calculator(), os.path.join(HERE, "input.yaml"), "gcbh_run", args.steps)
