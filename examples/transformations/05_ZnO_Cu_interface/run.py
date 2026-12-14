"""ZnO/Cu interface: python run.py [-n 4] [--steps 3] (GCBH uses a bookkeeping calculator)"""
import os
import sys
from ase.io import read

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import demo, parse_args, short_gcbh, toy_calculator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    args = parse_args(__doc__)
    atoms = read(os.path.join(HERE, "..", "..", "ZnO_Cu_cluster", "POSCAR"))
    demo(atoms, os.path.join(HERE, "transformations.yaml"), args.n, args.seed, not args.no_write)
    if args.steps:
        short_gcbh(atoms, toy_calculator(), os.path.join(HERE, "input.yaml"), "gcbh_run", args.steps)
