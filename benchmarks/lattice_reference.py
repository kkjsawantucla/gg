"""Reference minimum of the lattice-gas system: enumerate all 2^16 hollow occupations rigidly (exact for the
rigid-lattice model), relax the ``--top`` lowest, report the lowest relaxed Omega. This is the best structure
*found by a systematic procedure*; relaxation can reorder states, so it is a reference, not a proof of
global optimality (runs that beat it are counted and reported).

    python benchmarks/lattice_reference.py --top 1500 --out benchmarks/results/lattice_reference.json
"""
import argparse
import json
from multiprocessing import Pool
import numpy as np
from ase import Atoms
from ase.optimize import BFGS
import lattice_gas as L

HEIGHT = 1.366  # relaxed single-O height above the top layer (A)

MU = -1.0132  # eV; single-O hollow adsorption energy (-1.1332) + 0.12


def relax_state(args):
    mask, pos = args
    a = L.slab()
    idx = [i for i in range(len(pos)) if (mask >> i) & 1]
    if idx:
        a += Atoms("O" * len(idx), positions=pos[idx])
    BFGS(a, logfile=None).run(fmax=0.05, steps=300)
    return len(idx), a.get_potential_energy() - len(idx) * MU, mask


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=1500)
    ap.add_argument("--out", default="benchmarks/results/lattice_reference.json")
    a = ap.parse_args()
    h, W, kinds, pos = L.enumerate_rigid(3, HEIGHT)
    om, st, bits = L.rigid_spectrum(h, W, MU, a.top)
    with Pool(4) as p:
        res = p.map(relax_state, [(int(s), pos) for s in st])
    res.sort(key=lambda r: r[1])
    best = res[0]
    json.dump({"mu": MU, "params": L.PARAMS, "n_enumerated": 2**18, "n_relaxed": len(res),
               "rigid_best_omega": float(om[0]), "best_relaxed_omega": best[1], "best_n_O": best[0],
               "best_mask": best[2], "lowest_relaxed": [[r[0], r[1]] for r in res[:40]],
               "n_O_of_top_100": np.bincount([r[0] for r in res[:100]]).tolist()}, open(a.out, "w"), indent=1)
    print("best relaxed Omega", best[1], "n_O", best[0], "rigid best", om[0])
    print("lowest 10:", [(r[0], round(r[1], 3)) for r in res[:10]])


if __name__ == "__main__":
    main()
