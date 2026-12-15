"""Molecular placement benchmark: candidate generation -> single point -> relaxation -> physical analysis.

Methods (``METHODS``):

``legacy``          gg 0.8.0 ``Add``/``AddBi`` (pinned commit ``LEGACY_COMMIT``), run in a subprocess against a
                    ``git archive`` export; the current package never imports it. Exhaustive, deterministic.
``rigid``           ``FragmentPlacer(geometry="rigid")``, default sampling (uniform <= 2 anchors, DFS >= 3).
``flexible``        ``FragmentPlacer(geometry="flexible")`` (strain-bounded refinement, PR #66).
``uniform``         rigid, ``sampling="uniform"``: uniform over the enumerated valid assignments.
``dfs``             rigid, ``sampling="dfs"``: randomized depth-first search (cheap first sample, biased).
``random_geometric`` uniform random position/orientation; accepted only if contact-free with the same
                    ``contact_error`` and every requested anchor lies within bonding distance
                    (<= 1.25 x covalent sum) of a surface atom: the "no site model" control.

Per candidate: generation time, initial energy and max force, relaxation outcome and force evaluations, final
energy, anchor coordination, connectivity preservation, adsorption-mode change, dissociation, minimum identity.
Rejections are separated: ``geometric_rejections`` (attempts the generator discarded), ``invalid`` (generator
produced a structure violating contact rules), relaxation ``status`` (numerical failure / unconverged / exploded),
and physical outcomes (dissociated, desorbed, mode change) which are *results*, not failures.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from io import BytesIO

import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.io import read, write

from gg.transform import Fragment, FragmentPlacer
from benchmarks.mlip.metrics import MinimaSet, bond_graph, fragment_analysis, grand_potential
from benchmarks.mlip.relaxation import min_contact_ratio, relax

LEGACY_COMMIT = "3d38e6a8f1fa24e1ad360b90b0e7f9ea64bdce72"  # "Documentation, roadmap and release 0.8.0"
METHODS = ("legacy", "rigid", "flexible", "uniform", "dfs", "random_geometric")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


# ------------------------------------------------------------------ candidate generators
def _placer(system, slab, method, cache=None):
    kw = dict(denticity=system.denticity, site=system.site, cache=cache)
    if system.denticity >= 3:
        kw.update(max_residual=1.0, pair_tolerance=0.3)
    if method == "flexible":
        kw["geometry"] = "flexible"
    if method in ("uniform", "dfs"):
        kw["sampling"] = method
    return FragmentPlacer(slab, system.fragment, **kw)


def engine_candidates(system, slab, method, n, rng) -> tuple:
    """``(candidates, generation_stats)``; cold = first sample with an empty cache, cached = with the warm cache."""
    cache = {}
    t0 = time.perf_counter()
    pl = _placer(system, slab, method, cache)
    first = pl.sample_one(np.random.default_rng(rng.integers(2 ** 31)))
    cold = time.perf_counter() - t0
    t0 = time.perf_counter()
    pl2 = _placer(system, slab, method, cache)
    pl2.sample_one(np.random.default_rng(rng.integers(2 ** 31)))
    cached = time.perf_counter() - t0
    out = []
    t0 = time.perf_counter()
    pl3 = _placer(system, slab, method, cache)
    frag = pl3.fragment
    if first is not None:
        for p in pl3.iter_placements(np.random.default_rng(rng.integers(2 ** 31))):
            a = slab.copy()
            n0 = len(a)
            a.extend(Atoms(frag.atoms.numbers, positions=p.positions))
            out.append({"atoms": a, "frag_idx": list(range(n0, len(a))), "anchor_idx": [n0 + i for i in p.anchor_atoms],
                        "key": repr(p.key), "residual_rms": float(p.residual_rms)})
            if len(out) >= n:
                break
    gen = time.perf_counter() - t0
    return out, {"cold_first_s": cold, "cached_first_s": cached, "batch_s": gen, "n_generated": len(out),
                 "throughput_per_s": len(out) / gen if gen > 0 else None, "assignments_examined": pl3.stats["nodes"],
                 "geometric_rejections": int(pl3.stats["pruned_pair"] + pl3.stats["rejected_residual"]
                                             + pl3.stats["rejected_contact"] + pl3.stats["rejected_inward"])}


def _rand_rotation(rng) -> np.ndarray:
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def random_geometric_candidates(system, slab, n, rng, max_tries=20000, contact_error=0.3) -> tuple:
    frag = Fragment.coerce(system.fragment)
    anchors = frag.anchor_alternatives(system.denticity)[0]
    surf_el = system.site.get("surface", {}).get("element")
    surf = [i for i, s in enumerate(slab.get_chemical_symbols()) if surf_el is None or s == surf_el]
    ztop = slab.positions[surf, 2].max()
    surf = [i for i in surf if slab.positions[i, 2] > ztop - 1.0]
    out, tries = [], 0
    t0 = time.perf_counter()
    while len(out) < n and tries < max_tries:
        tries += 1
        pos = frag.atoms.positions @ _rand_rotation(rng).T
        xy = rng.random(2) @ slab.cell.array[:2, :2]
        a_pos = pos[list(anchors)].mean(axis=0)
        r_bond = covalent_radii[frag.atoms.numbers[anchors[0]]] + covalent_radii[slab.numbers[surf[0]]]
        z = ztop + rng.uniform(0.5, 1.0) * r_bond
        pos += np.array([xy[0], xy[1], z]) - a_pos
        cand = slab.copy()
        n0 = len(cand)
        cand.extend(Atoms(frag.atoms.numbers, positions=pos))
        d = cand.get_all_distances(mic=True)[n0:, :n0]
        r = covalent_radii[cand.numbers]
        lim = (1 - contact_error) * (r[n0:, None] + r[None, :n0])
        if (d < lim).any():
            continue
        if not all((d[k, surf] <= 1.25 * (r[n0 + k] + r[surf])).any() for k in anchors):
            continue
        out.append({"atoms": cand, "frag_idx": list(range(n0, len(cand))), "anchor_idx": [n0 + k for k in anchors],
                    "key": None, "residual_rms": None})
    gen = time.perf_counter() - t0
    return out, {"cold_first_s": None, "cached_first_s": None, "batch_s": gen, "n_generated": len(out),
                 "throughput_per_s": len(out) / gen if gen > 0 else None, "attempts": tries,
                 "geometric_rejections": tries - len(out)}


def legacy_export(cache_dir=None) -> str:
    """Extract the pinned 0.8.0 package (``gg/`` only) into ``cache_dir`` with ``git archive`` (idempotent)."""
    if os.environ.get("GG_LEGACY_EXPORT") and os.path.isdir(os.path.join(os.environ["GG_LEGACY_EXPORT"], "gg")):
        return os.environ["GG_LEGACY_EXPORT"]  # pre-exported (e.g. baked into the Modal image)
    cache_dir = cache_dir or os.path.join(os.path.expanduser("~"), ".cache", "gg-bench", f"gg-{LEGACY_COMMIT[:7]}")
    if os.path.isdir(os.path.join(cache_dir, "gg", "modifiers")):
        return cache_dir
    blob = subprocess.run(["git", "-C", REPO, "archive", LEGACY_COMMIT, "gg"], check=True, capture_output=True).stdout
    tmp = tempfile.mkdtemp(dir=os.path.dirname(cache_dir) if os.path.isdir(os.path.dirname(cache_dir)) else None)
    with tarfile.open(fileobj=BytesIO(blob)) as t:
        t.extractall(tmp, filter="data")
    os.makedirs(os.path.dirname(cache_dir), exist_ok=True)
    shutil.move(tmp, cache_dir)
    return cache_dir


LEGACY_ARGS = {  # system -> (species, coord, surf_sym, ads_id); the same species/sites as the engine rows
    "oh-cu111": ("OH", "1,2,3", "Cu", "O"),
    "formate-cu111": ("HCOO", "1,2", "Cu", "O"),
    "o-cu111": ("O", "1,2,3", "Cu", "O"),
}


def legacy_candidates(system, slab, n, rng) -> tuple:
    if system.name not in LEGACY_ARGS:
        return [], {"unavailable": f"legacy Add/AddBi run not configured for {system.name}"}
    export = legacy_export()
    species, coord, sym, ads = LEGACY_ARGS[system.name]
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = os.path.join(tmp, "in.extxyz"), os.path.join(tmp, "out.extxyz")
        write(src, slab, format="extxyz")
        env = {**os.environ, "GG_LEGACY_PATH": export}
        t0 = time.perf_counter()
        r = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(__file__), "legacy_worker.py"), src, dst,
                            species, str(system.denticity), coord, sym, ads], capture_output=True, text=True, env=env,
                           cwd=tmp, check=False)
        wall = time.perf_counter() - t0
        if r.returncode != 0:
            return [], {"unavailable": f"legacy run failed: {r.stderr[-400:]}"}
        structs = read(dst, ":")
    n_all = len(structs)
    order = rng.permutation(n_all)[:n]  # legacy enumerates exhaustively; a random subset of equal size is relaxed
    n0 = len(slab)
    nfrag = len(structs[0]) - n0 if structs else 0
    out = []
    for k in order:
        a = structs[k]
        a.set_constraint(slab.constraints)
        frag = list(range(n0, n0 + nfrag))
        anchor = [i for i in frag if a[i].symbol == ads][: system.denticity]
        out.append({"atoms": a, "frag_idx": frag, "anchor_idx": anchor, "key": None, "residual_rms": None})
    t_gen = float(structs[0].info.get("legacy_seconds", wall)) if structs else wall
    return out, {"cold_first_s": wall, "cached_first_s": None, "batch_s": t_gen, "n_generated": n_all,
                 "throughput_per_s": n_all / t_gen if t_gen > 0 else None, "geometric_rejections": None,
                 "note": "exhaustive enumeration in a subprocess (process start + import included in cold_first_s)"}


def candidates(system, slab, method, n, rng):
    if method == "legacy":
        return legacy_candidates(system, slab, n, rng)
    if method == "random_geometric":
        return random_geometric_candidates(system, slab, n, rng)
    return engine_candidates(system, slab, method, n, rng)


# ------------------------------------------------------------------ evaluation
def evaluate(system, method, cands, calc, relax_cfg, mu=None, out_dir=None) -> list:
    """Single point + relaxation + analysis of each candidate; writes relaxed structures to ``out_dir``."""
    frag_template = None
    substrate = set(system.build().get_chemical_symbols())
    minima, rows, relaxed = MinimaSet(), [], []
    for k, c in enumerate(cands):
        a = c["atoms"]
        if frag_template is None:
            frag_template = bond_graph(a[c["frag_idx"]])
        row = {"method": method, "index": k, "assignment_key": c["key"], "residual_rms": c["residual_rms"],
               "invalid": bool(min_contact_ratio(a) < 0.5)}
        before = fragment_analysis(a, c["frag_idx"], c["anchor_idx"], substrate, frag_template)
        res = relax(a, calc, **relax_cfg)
        row.update(res.row())
        row["mode_initial"] = before["mode"]
        if res.atoms is not None and res.status in ("converged", "unconverged"):
            after = fragment_analysis(res.atoms, c["frag_idx"], c["anchor_idx"], substrate, frag_template)
            from benchmarks.mlip import diagnostics as D  # pylint: disable=import-outside-toplevel
            cfg = {**D.config(system), "fragment_formulas": [a[c["frag_idx"]].get_chemical_formula()]}
            diag = D.classify(res.atoms, res.status, substrate, a, cfg)
            row.update({"diagnostic_flags": diag["flags"], "physically_valid": diag["valid"],
                        "substrate_rms": diag["substrate_rms"]})
            row.update({"mode_final": after["mode"], "mode_changed": after["mode"] != before["mode"],
                        "desorbed": after["mode"] == 0, "dissociated": after["dissociated"],
                        "connectivity_preserved": after["connectivity_preserved"],
                        "anchor_coordination": after["anchor_coordination"], "bound_atoms": after["bound_atoms"],
                        "omega": grand_potential(res.energy, res.atoms, mu)})
            if res.ok:
                mid, new = minima.add(res.atoms, res.energy)
                row.update({"minimum_id": mid, "new_minimum": new})
                res.atoms.info.update({"method": method, "candidate": k, "minimum_id": mid, "relaxed_energy": res.energy})
                relaxed.append(res.atoms)
        rows.append(row)
    if out_dir and relaxed:
        write(os.path.join(out_dir, f"relaxed_{method}.extxyz"), relaxed, format="extxyz")
    return rows


def run(system, methods, n, calc, relax_cfg, seed, mu=None, out_dir=None) -> dict:
    slab = system.build(seed)
    results = {"generation": {}, "rows": []}
    for m in methods:
        rng = np.random.default_rng([seed, METHODS.index(m)])
        cands, stats = candidates(system, slab, m, n, rng)
        results["generation"][m] = stats
        results["rows"] += evaluate(system, m, cands, calc, relax_cfg, mu, out_dir)
    return results
