"""Benchmark of structure-uniqueness criteria on a labelled set of relaxed minima.

System: Cu(111) 3x3 slab, 3 layers (bottom fixed), random O/H decorations, EMT. EMT is used
because it is cheap and deterministic, NOT because it is a validated model of O/H on Cu: the
benchmark measures how well a *criterion* separates equal from different minima.

Labels (this is the part that needs care):
    different  two structures of equal composition whose relaxed energies differ by >= 20 meV
               (unambiguous: they are different minima);
    same       a *symmetry twin*: the structure after a symmetry operation of the slab (random
               lattice translation, optional C3 rotation about a surface atom, random atom
               permutation) plus a small random displacement of the free atoms, relaxed again.
               It is the same minimum by construction (verified: |dE| <= 5 meV).
Equal *energies* are deliberately NOT used as "same": with 3 adsorbates the landscape is a
quasi-continuum and unrelated minima coincide within 5 meV by chance.
Criteria: ``graph`` (the current gg criterion), ``graph+descriptor(tol)`` and ``descriptor(tol)``
alone.   false merge = fraction of different pairs called equal,
         false split = fraction of twin pairs called different.
Two stages: post-relaxation (relaxed minima) and pre-relaxation (the unrelaxed candidates; a
twin of a candidate is the symmetry operation + 0.02 A displacement of the free atoms, i.e. what
two different, slightly differently relaxed parents would produce; the label of a different pair
is the energy of the minima they relax to).

Usage:  python benchmarks/uniqueness.py generate --n 1500 --out data.pkl
        python benchmarks/uniqueness.py evaluate --data data.pkl --out benchmarks/results/uniqueness.json
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # many small calculations: one thread each, parallel over processes
import argparse
import json
import pickle
import time
from itertools import combinations
from multiprocessing import Pool
import numpy as np
from ase.build import fcc111, add_adsorbate
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.neighborlist import NeighborList, natural_cutoffs
from ase.optimize import BFGS
from gg.descriptors import (rdf_descriptor, descriptor_distance, sorted_distance_descriptor,
                            sorted_distance_metric)
from gg.utils import check_contact
from gg.utils_graph import atoms_to_graph, graph_fingerprint, graphs_equivalent

SAME_MEV, DIFF_MEV = 5.0, 20.0
HEIGHT = {"O": 1.2, "H": 0.9}


def make_slab():
    s = fcc111("Cu", (3, 3, 3), vacuum=6.0)
    s.set_constraint(FixAtoms([a.index for a in s if a.tag == 3]))
    return s


def make_graph(atoms):
    nl = NeighborList(natural_cutoffs(atoms), self_interaction=False, bothways=True)
    nl.update(atoms)
    return atoms_to_graph(atoms, nl, max_bond=2, max_bond_ratio=1.2)


def twin(atoms, rng, rattle):
    """Symmetry twin: lattice translation (+ C3 rotation about a top-layer Cu atom), wrap, random
    permutation, displacement of the free atoms. Same minimum / same candidate up to ``rattle``."""
    t = atoms.copy()
    cell = np.array(t.cell)
    if rng.random() < 0.5:
        top = max((a for a in t if a.symbol == "Cu"), key=lambda a: a.position[2])
        t.rotate(120 * int(rng.integers(1, 3)), "z", center=top.position)
    shift = (cell[0] / 3 * int(rng.integers(0, 3)) + cell[1] / 3 * int(rng.integers(0, 3)))
    t.translate(shift)
    t.wrap()
    t = t[rng.permutation(len(t))]
    free = np.array([a.tag != 3 or a.symbol != "Cu" for a in t])
    t.positions[free] += rng.normal(0, rattle, (free.sum(), 3))
    t.set_constraint(FixAtoms([a.index for a in t if a.symbol == "Cu" and a.tag == 3]))
    return t


def relax(s, fmax=0.02):
    s.calc = EMT()
    dyn = BFGS(s, logfile=None)
    ok = dyn.run(fmax=fmax, steps=400)
    e = s.get_potential_energy()
    ok = ok and not check_contact(s, error=0.5)
    s.calc = None
    return ok, e, dyn.nsteps


def one(seed):
    rng = np.random.default_rng(seed)
    s = make_slab()
    n_o, n_h = int(rng.integers(1, 4)), int(rng.integers(0, 3))
    cell = s.cell[:2, :2]
    placed = []
    for sym in ["O"] * n_o + ["H"] * n_h:
        for _ in range(100):
            xy = rng.random(2) @ cell
            if all(np.linalg.norm(((xy - q + 0.5 * cell.sum(0)) % cell.sum(0)) - 0.5 * cell.sum(0)) > 1.6
                   for q in placed):
                break
        placed.append(xy)
        add_adsorbate(s, sym, HEIGHT[sym], position=tuple(xy))
    if check_contact(s, error=0.5):
        return None
    unrelaxed = s.copy()
    twin_u = twin(unrelaxed, rng, 0.02)
    relaxed = s.copy()
    t0 = time.perf_counter()
    ok, e, nsteps = relax(relaxed)
    t = time.perf_counter() - t0
    if not ok:
        return None
    z = relaxed.positions[:, 2]
    if z.max() - z[[a.index for a in relaxed if a.symbol == "Cu"]].max() > 3.0:  # desorbed
        return None
    twin_r = twin(relaxed, rng, 0.03)
    ok2, e2, _ = relax(twin_r)
    twin_ok = ok2 and abs(e2 - e) <= SAME_MEV / 1000
    # the unrelaxed twin must relax to the same minimum for its pair to be labelled "same"
    ok3, e3, _ = relax(twin_u.copy())
    twin_u_ok = ok3 and abs(e3 - e) <= SAME_MEV / 1000
    for a in (relaxed, unrelaxed, twin_r, twin_u):
        a.calc = None
    return {"seed": seed, "relaxed": relaxed, "unrelaxed": unrelaxed, "energy": e, "n_steps": nsteps, "t": t,
            "twin_relaxed": twin_r if twin_ok else None, "twin_unrelaxed": twin_u if twin_u_ok else None}


def generate(n, out, seed0=0, procs=4):
    with Pool(procs) as p:
        res = [r for r in p.map(one, range(seed0, seed0 + n)) if r is not None]
    pickle.dump(res, open(out, "wb"))
    print(f"{len(res)}/{n} converged structures -> {out}")


def evaluate(data, out):
    recs = pickle.load(open(data, "rb"))
    n = len(recs)
    E = np.array([r["energy"] for r in recs])
    comp = [r["relaxed"].get_chemical_formula() for r in recs]
    diff_pairs = [(i, j) for i, j in combinations(range(n), 2)
                  if comp[i] == comp[j] and abs(E[i] - E[j]) * 1000 >= DIFF_MEV]
    result = {"n_structures": n, "n_different_pairs": len(diff_pairs), "diff_mev": DIFF_MEV,
              "same_tolerance_mev": SAME_MEV, "stages": {}}

    for stage, twin_key in (("relaxed", "twin_relaxed"), ("unrelaxed", "twin_unrelaxed")):
        tw = [i for i, r in enumerate(recs) if r[twin_key] is not None]
        structs = [r[stage] for r in recs]
        twins = {i: recs[i][twin_key] for i in tw}
        t = time.perf_counter()
        graphs = [make_graph(a) for a in structs]
        t_graph = (time.perf_counter() - t) / n
        tgraphs = {i: make_graph(a) for i, a in twins.items()}
        fp = lambda g: graph_fingerprint(g, "fullgraph", 3)  # noqa: E731
        t = time.perf_counter()
        fps = [fp(g) for g in graphs]
        t_fp = (time.perf_counter() - t) / n
        geq_diff = np.array([fps[i] == fps[j] and graphs_equivalent(graphs[i], graphs[j], "fullgraph", 3)
                             for i, j in diff_pairs])
        geq_twin = np.array([fps[i] == fp(tgraphs[i]) and graphs_equivalent(graphs[i], tgraphs[i], "fullgraph", 3)
                             for i in tw])
        info = {"n_twin_pairs": len(tw), "ms_per_structure": {"graph": 1e3 * t_graph, "wl_fingerprint": 1e3 * t_fp},
                "graph_only": {"false_merge": float(geq_diff.mean()), "false_split": float(1 - geq_twin.mean())},
                "criteria": {}}

        def run(name, fn_desc, fn_dist, tols):
            t = time.perf_counter()
            D = [fn_desc(a) for a in structs]
            ms = 1e3 * (time.perf_counter() - t) / n
            DT = {i: fn_desc(a) for i, a in twins.items()}
            d_diff = np.array([fn_dist(D[i], D[j]) for i, j in diff_pairs])
            d_twin = np.array([fn_dist(D[i], DT[i]) for i in tw])
            rows = []
            for tol in tols:
                rows.append({"tol": tol,
                             "and_graph": {"false_merge": float((geq_diff & (d_diff <= tol)).mean()),
                                           "false_split": float(1 - (geq_twin & (d_twin <= tol)).mean())},
                             "descriptor_only": {"false_merge": float((d_diff <= tol).mean()),
                                                 "false_split": float(1 - (d_twin <= tol).mean())}})
            info["criteria"][name] = {"ms_per_structure": ms, "sweep": rows,
                                      "twin_distance": quant(d_twin), "different_distance": quant(d_diff)}

        for rc, sg, nm in [(4.0, 0.10, "per_atom"), (4.0, 0.20, "per_atom"), (6.0, 0.15, "per_atom"),
                           (4.0, 0.10, "total"), (4.0, 0.20, "total"), (6.0, 0.15, "total")]:
            run(f"rdf(rcut={rc},sigma={sg},{nm})",
                lambda a, rc=rc, sg=sg, nm=nm: rdf_descriptor(a, rcut=rc, sigma=sg, normalize=nm),
                descriptor_distance, [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0])
        for rc in (4.0, 6.0):
            run(f"sorted(rcut={rc})", lambda a, rc=rc: sorted_distance_descriptor(a, rcut=rc),
                sorted_distance_metric, [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0])
        result["stages"][stage] = info
    json.dump(result, open(out, "w"), indent=1)
    print(f"-> {out}")


def quant(x):
    x = x[np.isfinite(x)]
    return None if x.size == 0 else {"n": int(x.size), **{f"q{q}": float(np.quantile(x, q / 100)) for q in (5, 50, 95)}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["generate", "evaluate"])
    ap.add_argument("--n", type=int, default=600)
    ap.add_argument("--data", default="uniqueness_data.pkl")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.cmd == "generate":
        generate(a.n, a.out or a.data)
    else:
        evaluate(a.data, a.out or "benchmarks/results/uniqueness.json")
