"""Exact reference minimum of the n x n lattice-gas system for n = 4 (32 hollow sites, 2^32 occupations).

The energy is pairwise, E = sum_i h_i x_i + 1/2 sum_ij W_ij x_i x_j (``lattice_gas.enumerate_rigid``). Lattice
translations map the fcc-type hollows onto each other, so every occupation that contains an fcc hollow can be
translated until site 0 is occupied: it is enough to enumerate the 2^31 occupations with site 0 occupied plus the
2^16 occupations that use hcp hollows only. The ``--top`` lowest rigid occupations are then relaxed with the real
calculator and the lowest relaxed Omega is the reference (a reference found by a systematic procedure, not a
proof: relaxation can reorder rigid states, runs that beat it are counted).

    python benchmarks/lattice_reference_large.py --n 4 --out benchmarks/results/lattice4_reference.json
"""
import argparse
import json
import sys
import os
import numpy as np
from ase import Atoms
from ase.optimize import BFGS
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lattice_gas as L  # noqa: E402

MU = -1.0132
HEIGHT = 1.366


def top_states(h, W, mu, top, chunk_bits=20):
    m = len(h)
    h32, W32 = h.astype(np.float32), W.astype(np.float32)
    keep_o = np.empty(0, np.float32)
    keep_s = np.empty(0, np.int64)

    def merge(states):
        nonlocal keep_o, keep_s
        bits = ((states[:, None] >> np.arange(m)) & 1).astype(np.float32)
        e = bits @ h32 + 0.5 * np.einsum("si,si->s", bits @ W32, bits)
        om = e - bits.sum(1) * mu
        o = np.concatenate([keep_o, om]); s = np.concatenate([keep_s, states])
        k = np.argsort(o)[:top]
        keep_o, keep_s = o[k], s[k]

    # fcc sites are the first m/2 entries of hollow_sites (shift k=1), hcp the rest
    fcc = np.arange(m // 2)
    hcp_only = np.array([sum(1 << (m // 2 + i) for i in range(m // 2) if (x >> i) & 1) for x in range(2 ** (m // 2))], dtype=np.int64)
    merge(hcp_only)
    n_free = m - 1
    for start in range(0, 2**n_free, 2**chunk_bits):
        low = np.arange(start, min(start + 2**chunk_bits, 2**n_free), dtype=np.int64)
        merge((low << 1) | 1)  # site 0 occupied
    return keep_o, keep_s


def relax_state(args):
    mask, pos, n = args
    a = L.slab(n)
    idx = [i for i in range(len(pos)) if (mask >> i) & 1]
    if idx:
        a += Atoms("O" * len(idx), positions=pos[idx])
    BFGS(a, logfile=None).run(fmax=0.02, steps=400)
    return len(idx), a.get_potential_energy() - len(idx) * MU, mask


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=4)
    ap.add_argument("--top", type=int, default=300)
    ap.add_argument("--out", default="benchmarks/results/lattice4_reference.json")
    a = ap.parse_args()
    h, W, kinds, pos = L.enumerate_rigid(a.n, HEIGHT)
    om, st = top_states(h, W, MU, a.top)
    print("rigid best", om[:5], [bin(int(s)).count("1") for s in st[:5]], flush=True)
    res = [relax_state((int(s), pos, a.n)) for s in st]
    res.sort(key=lambda r: r[1])
    json.dump({"n": a.n, "mu": MU, "rigid_best_omega": float(om[0]), "best_relaxed_omega": res[0][1], "best_n_O": res[0][0],
               "best_mask": res[0][2], "lowest_relaxed": [[r[0], r[1]] for r in res[:40]], "n_relaxed": len(res)},
              open(a.out, "w"), indent=1)
    print("best relaxed Omega", res[0][1], "n_O", res[0][0]); print([(r[0], round(r[1], 4)) for r in res[:12]])


if __name__ == "__main__":
    main()
