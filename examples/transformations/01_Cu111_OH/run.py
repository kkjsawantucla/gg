"""Cu(111) + O/H with EMT: python run.py [-n 4] [--steps 10]"""
import os
import sys
from ase import Atoms
from ase.build import add_adsorbate, fcc111
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import demo, parse_args, short_gcbh  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def structure():
    s = fcc111("Cu", (3, 3, 4), vacuum=8.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag >= 3]))
    add_adsorbate(s, Atoms("OH2", positions=[[0, 0, 0], [0.76, 0, 0.59], [-0.76, 0, 0.59]]), 2.2, "ontop")
    add_adsorbate(s, "O", 1.2, "fcc", offset=(1, 1))
    tags = s.get_tags()
    tags[-4:] = 0  # adsorbates
    s.set_tags(tags)
    return s


if __name__ == "__main__":
    args = parse_args(__doc__)
    atoms = structure()
    demo(atoms, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, not args.no_write)
    if args.steps:
        short_gcbh(atoms, EMT(), os.path.join(HERE, "input.yaml"), "gcbh_run", args.steps)
