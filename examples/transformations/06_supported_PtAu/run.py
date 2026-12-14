"""Supported Pt-Au particle on Cu(111) with EMT: python run.py [-n 4] [--steps 5]"""
import os
import sys
import numpy as np
from ase.build import fcc111
from ase.calculators.emt import EMT
from ase.cluster import Octahedron
from ase.constraints import FixAtoms

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import demo, parse_args, short_gcbh  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def structure():
    s = fcc111("Cu", (5, 5, 3), vacuum=12.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    p = Octahedron("Pt", 3, cutoff=1)  # 13-atom truncated octahedron (cuboctahedron-like)
    for k in range(0, len(p), 3):
        p[k].symbol = "Au"
    p.positions -= p.positions.mean(axis=0)
    top = s.positions[:, 2].max()
    p.positions += [s.cell[0, 0] / 2 + s.cell[1, 0] / 2, s.cell[1, 1] / 2, top + 2.1 - p.positions[:, 2].min()]
    p.set_tags(-1)
    s += p
    return s


if __name__ == "__main__":
    args = parse_args(__doc__)
    atoms = structure()
    demo(atoms, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, not args.no_write)
    if args.steps:
        short_gcbh(atoms, EMT(), os.path.join(HERE, "input.yaml"), "gcbh_run", args.steps)
