"""Runs INSIDE the isolated gg 0.8.0 export (see placement.legacy_candidates); never imports the current gg.

    GG_LEGACY_PATH=<export dir> python -I legacy_worker.py in.extxyz out.extxyz <species> <denticity> <coord,...> <surf_sym> <ads_id,...>
"""
import os
import sys
import time

sys.path.insert(0, os.environ["GG_LEGACY_PATH"])  # the 0.8.0 export (python -I ignores PYTHONPATH)

from ase.io import read, write
import gg
from gg.modifiers import Add, AddBi
from gg.predefined_sites import FlexibleSites


def main():
    src, dst, species, dent, coord, surf_sym, ads_id = sys.argv[1:8]
    assert gg.__version__ == "0.8.0", gg.__version__
    atoms = read(src)
    sites = FlexibleSites(constraints=True, max_bond_ratio=1.2)
    kw = dict(surf_coord=[int(c) for c in coord.split(",")], surf_sym=surf_sym.split(","),
              ads_id=ads_id.split(","), print_movie=True, unique=True)
    cls = AddBi if int(dent) == 2 else Add
    t0 = time.perf_counter()
    out = cls(sites, species, **kw).get_modified_atoms(atoms)
    dt = time.perf_counter() - t0
    out = out if isinstance(out, list) else [out]
    for a in out:
        a.info["legacy_seconds"] = dt
    write(dst, out, format="extxyz")
    print(f"{len(out)} {dt:.4f}")


if __name__ == "__main__":
    main()
