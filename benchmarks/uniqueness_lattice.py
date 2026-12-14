"""Transfer test of the uniqueness tolerances (``benchmarks/uniqueness.py``) to the lattice-gas system.

Same labelled symmetry-twin method as ``uniqueness.py`` (see its docstring for the labels), but on the
second benchmark system: Cu(111) 3x3x2 with the analytic O/Cu lattice-gas calculator of ``lattice_gas.py``
and 1-8 O atoms at random surface positions. Each twin gets its own calculator whose substrate reference is
transformed with the same symmetry operation and atom permutation (the calculator holds the substrate to the
ideal lattice, so it must follow the operation). Labels, criteria and the evaluation are those of
``uniqueness.py`` (``evaluate`` is imported unchanged).

    python benchmarks/uniqueness_lattice.py generate --n 1500 --fmax 0.05 --out /tmp/lat_uniq.pkl
    python benchmarks/uniqueness_lattice.py evaluate --data /tmp/lat_uniq.pkl --out benchmarks/results/uniqueness_lattice.json
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse
import pickle
import sys
import time
from multiprocessing import Pool
import numpy as np
from ase.build import add_adsorbate
from ase.constraints import FixAtoms
from ase.optimize import BFGS
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lattice_gas as L  # noqa: E402
import uniqueness as U  # noqa: E402
from gg.utils import check_contact  # noqa: E402

FMAX = 0.05  # the relaxation criterion of the benchmark runs (policies.py); uniqueness.py used 0.02 for EMT


def relax(s, ref, fmax):
    s.calc = L.LatticeGas(ref=ref)
    dyn = BFGS(s, logfile=None)
    ok = dyn.run(fmax=fmax, steps=400)
    e = s.get_potential_energy()
    ok = ok and not check_contact(s, error=0.5)
    s.calc = None
    return ok, e, dyn.nsteps


def twin(atoms, ideal, rng, rattle):
    """Symmetry twin of ``atoms`` and of ``ideal`` (same operations; ``ideal`` carries the substrate reference)."""
    k = int(rng.integers(0, 3)) if rng.random() < 0.5 else 0
    n1, n2 = int(rng.integers(0, 3)), int(rng.integers(0, 3))
    perm = rng.permutation(len(atoms))
    out = []
    centre = max((a for a in atoms if a.symbol == "Cu"), key=lambda a: a.position[2]).position.copy()
    for a in (atoms, ideal):
        t = a.copy()
        if k:
            t.rotate(120 * k, "z", center=centre)
        t.translate(t.cell[0] / 3 * n1 + t.cell[1] / 3 * n2)
        t.wrap()
        out.append(t[perm])
    t, idl = out
    free = np.array([a.tag != 2 or a.symbol != "Cu" for a in t])
    t.positions[free] += rng.normal(0, rattle, (free.sum(), 3))
    ref = idl.positions[[a.symbol == "Cu" for a in idl]]
    t.set_constraint(FixAtoms([a.index for a in t if a.symbol == "Cu" and a.tag == 2]))
    return t, ref


def one(args):
    seed, fmax = args
    rng = np.random.default_rng(seed)
    ideal = L.slab(calc=False)
    s = ideal.copy()
    ref0 = ideal.positions[[a.symbol == "Cu" for a in ideal]]
    cell = s.cell[:2, :2]
    placed = []
    for _ in range(int(rng.integers(1, 9))):
        for _ in range(100):
            xy = rng.random(2) @ cell
            if all(np.linalg.norm(((xy - q + 0.5 * cell.sum(0)) % cell.sum(0)) - 0.5 * cell.sum(0)) > 1.8 for q in placed):
                break
        placed.append(xy)
        add_adsorbate(s, "O", 1.4, position=tuple(xy))
    if check_contact(s, error=0.5):
        return None
    unrelaxed = s.copy()
    relaxed = s.copy()
    t0 = time.perf_counter()
    ok, e, nsteps = relax(relaxed, ref0, fmax)
    t = time.perf_counter() - t0
    if not ok:
        return None
    z = relaxed.positions[:, 2]
    if z.max() - z[[a.index for a in relaxed if a.symbol == "Cu"]].max() > 3.0 or z[[a.symbol == "O" for a in relaxed]].min() < z[[a.symbol == "Cu" for a in relaxed]].mean():
        return None
    ideal_u = ideal.copy()
    ideal_u += relaxed[[a.symbol == "O" for a in relaxed]].copy()  # same length/order as relaxed (Cu first, then O)
    twin_r, ref_r = twin(relaxed, ideal_u, rng, 0.03)
    ok2, e2, _ = relax(twin_r, ref_r, fmax)
    twin_ok = ok2 and abs(e2 - e) <= U.SAME_MEV / 1000
    twin_u, ref_u = twin(unrelaxed, ideal_u, rng, 0.02)
    ok3, e3, _ = relax(twin_u.copy(), ref_u, fmax)
    twin_u_ok = ok3 and abs(e3 - e) <= U.SAME_MEV / 1000
    return {"seed": seed, "relaxed": relaxed, "unrelaxed": unrelaxed, "energy": e, "n_steps": nsteps, "t": t,
            "twin_relaxed": twin_r if twin_ok else None, "twin_unrelaxed": twin_u if twin_u_ok else None}


def generate(n, out, fmax, procs=4, seed0=0):
    with Pool(procs) as p:
        res = [r for r in p.map(one, [(s, fmax) for s in range(seed0, seed0 + n)]) if r is not None]
    pickle.dump(res, open(out, "wb"))
    print(f"{len(res)}/{n} converged structures -> {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["generate", "evaluate"])
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--fmax", type=float, default=FMAX)
    ap.add_argument("--data", default="uniqueness_lattice.pkl")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.cmd == "generate":
        generate(a.n, a.out or a.data, a.fmax)
    else:
        U.evaluate(a.data, a.out or "benchmarks/results/uniqueness_lattice.json")
