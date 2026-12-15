"""Minimal CPU compatibility test of a pretrained MACE model (Stage 0 of the pilot: zero Modal cost).

    python -m benchmarks.mlip.mace_compat --model mace-mp-0-small --out compat.json
    python -m benchmarks.mlip.mace_compat --model mace-mh-1 --list-heads
    python -m benchmarks.mlip.mace_compat --model mace-mh-1 --head <head> --out compat_mh1.json

Checks (each recorded as pass/fail with values; the process exits non-zero if any *required* check fails):

1. installation: versions of python, torch, mace-torch, ase, numpy, scipy, e3nn
2. checkpoint acquisition: upstream URL, local path, size, SHA-256 (compared with ``--expect-sha256`` if given)
3. model identifier is in mace-torch's own table; license notice; for multi-head models the exact head names
4. energy and forces on Cu(111) 3x3x3 + OH and + bidentate HCOO (finite, correct shapes)
5. force consistency: central finite difference of the energy vs the model force on one adsorbate atom
6. a short BFGS relaxation (``--relax-steps``) with the counting calculator; molecular connectivity afterwards
7. descriptor extraction (per-atom invariant features)
8. determinism: two evaluations of the same structure give bitwise-identical energies
9. a qualitative domain note: the training data of the model and whether surface/adsorbate chemistry is in domain

Checkpoints are downloaded by mace-torch from the upstream release URL into ``XDG_CACHE_HOME``; they are never
committed or uploaded as artifacts (several are under the Academic Software License, which restricts redistribution).
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time

import numpy as np

DOMAIN = {  # what the checkpoint was trained on; used for the appropriateness note (not a validation)
    "mace-mp-0-small": ("MPtrj: PBE/PBE+U relaxation trajectories of bulk crystals. Surfaces and molecular adsorbates "
                        "are out of the training distribution; adsorption energies are known to be systematically "
                        "underbound/softened. Adequate for pipeline and throughput calibration, not for quantitative "
                        "formate binding energies."),
    "mace-omat-0-small": ("OMat24: non-equilibrium bulk PBE/PBE+U. Same caveat for surfaces/adsorbates; ASL license "
                          "(academic, no redistribution)."),
    "mace-mh-1": ("Multi-head foundation model; one head is trained on surface/catalysis data. The head must be chosen "
                  "explicitly and its training set checked against the intended chemistry before quantitative use."),
}


def _versions():
    out = {"python": platform.python_version(), "platform": platform.platform(), "machine": platform.machine(),
           "processor": platform.processor()}
    for mod in ("torch", "mace", "ase", "numpy", "scipy", "e3nn"):
        try:
            m = __import__(mod)
            out[mod] = getattr(m, "__version__", "unknown")
        except ImportError:
            out[mod] = None
    try:
        from importlib.metadata import version  # pylint: disable=import-outside-toplevel
        out["mace-torch"] = version("mace-torch")
    except Exception:  # pylint: disable=broad-except
        out["mace-torch"] = None
    try:
        import torch  # pylint: disable=import-outside-toplevel
        out["torch_threads"] = torch.get_num_threads()
        out["cuda_available"] = torch.cuda.is_available()
    except ImportError:
        pass
    return out


def structures():
    """Cu(111) 3x3x3 with OH (atop-ish start) and with bidentate HCOO from the gg fragment placer (seed 0)."""
    from benchmarks.mlip.placement import candidates  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.systems import SYSTEMS  # pylint: disable=import-outside-toplevel
    out = {}
    for name in ("oh-cu111", "formate-cu111"):
        sysm = SYSTEMS[name]
        slab = sysm.build(0)
        cands, _ = candidates(sysm, slab, "rigid", 1, np.random.default_rng(0))
        out[name] = (cands[0]["atoms"], cands[0]["frag_idx"], set(slab.get_chemical_symbols()))
    return out


def run(model: str, head=None, dtype="float64", relax_steps=60, fd_step=1e-3, expect_sha=None, threads=2) -> dict:
    from benchmarks.mlip import calculators as C  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.metrics import bond_graph  # pylint: disable=import-outside-toplevel
    from benchmarks.mlip.relaxation import relax  # pylint: disable=import-outside-toplevel
    import networkx as nx  # pylint: disable=import-outside-toplevel
    rep = {"model": model, "head": head, "dtype": dtype, "device": "cpu", "started": time.time(), "versions": _versions(),
           "checks": {}, "domain_note": DOMAIN.get(model)}
    chk = rep["checks"]

    def record(name, ok, required=True, **vals):
        chk[name] = {"ok": bool(ok), "required": required, **vals}

    info = C.MACE_MODELS[model]
    try:
        from mace.calculators.foundations_models import mace_mp_urls  # pylint: disable=import-outside-toplevel
        record("model_identifier", mace_mp_urls.get(info["mace_name"]) == info["url"], mace_name=info["mace_name"],
               upstream_url=mace_mp_urls.get(info["mace_name"]), registry_url=info["url"])
    except ImportError as exc:
        record("installation", False, error=str(exc))
        return rep
    spec = {"model": model, "device": "cpu", "dtype": dtype, "threads": threads}
    if head:
        spec["head"] = head
    t0 = time.perf_counter()
    try:
        calc, prov = C.build(spec)
    except Exception as exc:  # pylint: disable=broad-except
        record("checkpoint_and_load", False, error=f"{type(exc).__name__}: {exc}"[:500])
        return rep
    rep["load_s"] = time.perf_counter() - t0
    rep["provenance"] = {k: v for k, v in prov.items() if k != "checkpoint"}
    size = os.path.getsize(prov["checkpoint"])
    record("checkpoint_and_load", True, sha256=prov["checkpoint_sha256"], bytes=size, license=info["license"])
    if expect_sha:
        record("checkpoint_sha256_pin", prov["checkpoint_sha256"] == expect_sha, expected=expect_sha)
    record("heads", (head is None and len(prov["available_heads"]) == 1) or head in prov["available_heads"],
           available_heads=prov["available_heads"], selected=prov.get("head"))
    for name, (atoms, frag, substrate) in structures().items():
        a = atoms.copy()
        a.calc = calc
        calc.reset()
        try:
            e = float(a.get_potential_energy())
            f = a.get_forces()
            record(f"{name}:energy_forces", np.isfinite(e) and f.shape == (len(a), 3) and np.all(np.isfinite(f)),
                   energy=e, fmax=float(np.linalg.norm(f, axis=1).max()), n_atoms=len(a), model_calls=calc.n_calls)
            # force consistency on the first adsorbate atom, z component (central difference)
            i = frag[0]
            b = a.copy()
            b.calc = calc
            b.positions[i, 2] += fd_step
            ep = float(b.get_potential_energy())
            b.positions[i, 2] -= 2 * fd_step
            em = float(b.get_potential_energy())
            fd = -(ep - em) / (2 * fd_step)
            tol = 0.05 if dtype == "float32" else 0.01
            record(f"{name}:force_consistency", abs(fd - f[i, 2]) < max(tol, 0.02 * abs(f[i, 2])), required=True,
                   finite_difference=fd, model=float(f[i, 2]), step=fd_step)
            c = a.copy()
            c.calc = calc
            calc.results, calc.atoms = {}, None          # drop both caches: force a second model execution
            calc.inner.results, calc.inner.atoms = {}, None
            e_again = float(c.get_potential_energy())
            record(f"{name}:determinism", e_again == e, required=False, energy_repeat=e_again, delta=e_again - e)
            calc.reset()
            t1 = time.perf_counter()
            r = relax(atoms, calc, fmax=0.05, steps=relax_steps)
            fr = {"status": r.status, "energy": r.energy, "fmax": r.fmax, "n_steps": r.n_steps,
                  "n_force_evals": r.n_force_evals, "model_calls": calc.n_calls, "by_category": dict(calc.by_category),
                  "seconds": time.perf_counter() - t1}
            if r.atoms is not None:
                g0 = bond_graph(atoms[frag])
                g1 = bond_graph(r.atoms[frag])
                fr["molecular_connectivity_preserved"] = nx.is_isomorphic(g0, g1)
                fr["energy_drop"] = (r.energy - e) if r.energy is not None else None
            record(f"{name}:relaxation", r.status in ("converged", "unconverged") and r.n_force_evals == calc.n_calls
                   and (fr.get("energy_drop") is None or fr["energy_drop"] <= 1e-6), **fr)
            rep.setdefault("seconds_per_force_eval_cpu", {})[name] = fr["seconds"] / max(r.n_force_evals, 1)
            try:
                d = np.asarray(C._LOADED[C.spec_key(spec)][0].get_descriptors(atoms, invariants_only=True))
                record(f"{name}:descriptors", d.shape[0] == len(atoms) and np.all(np.isfinite(d)), shape=list(d.shape))
            except Exception as exc:  # pylint: disable=broad-except
                record(f"{name}:descriptors", False, error=f"{type(exc).__name__}: {exc}"[:300])
        except Exception as exc:  # pylint: disable=broad-except
            record(f"{name}:energy_forces", False, error=f"{type(exc).__name__}: {exc}"[:500])
    rep["passed"] = all(c["ok"] for c in chk.values() if c["required"])
    rep["wall_s"] = time.perf_counter() - t0
    return rep


def list_heads(model):
    from benchmarks.mlip import calculators as C  # pylint: disable=import-outside-toplevel
    spec = {"model": model, "device": "cpu", "dtype": "float64"}
    if model == "mace-mh-1":
        spec["head"] = "__probe__"
    try:
        C.build(spec)
    except ValueError as exc:
        return str(exc)
    return "single-head model"


def markdown(rep) -> str:
    lines = [f"## MACE CPU compatibility: `{rep['model']}`" + (f" head `{rep['head']}`" if rep.get("head") else ""),
             "", f"**Result: {'PASS' if rep.get('passed') else 'FAIL'}**", "",
             "| check | ok | details |", "|---|---|---|"]
    for k, v in rep["checks"].items():
        det = ", ".join(f"{a}={b}" for a, b in v.items() if a not in ("ok", "required") and not isinstance(b, (dict, list)))
        lines.append(f"| {k} | {'yes' if v['ok'] else 'NO'}{'' if v['required'] else ' (info)'} | {det[:220]} |")
    lines += ["", f"Domain note: {rep.get('domain_note')}", "",
              "Versions: " + ", ".join(f"{k} {v}" for k, v in rep["versions"].items() if v is not None)]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True, choices=["mace-mp-0-small", "mace-omat-0-small", "mace-mh-1"])
    ap.add_argument("--head", default=None)
    ap.add_argument("--dtype", default="float64", choices=["float32", "float64"])
    ap.add_argument("--relax-steps", type=int, default=60)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--expect-sha256", default=None)
    ap.add_argument("--list-heads", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.list_heads:
        print(list_heads(a.model))
        return 0
    rep = run(a.model, a.head, a.dtype, a.relax_steps, expect_sha=a.expect_sha256, threads=a.threads)
    md = markdown(rep)
    print(md)
    if a.out:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(rep, f, indent=1, default=str)
        with open(os.path.splitext(a.out)[0] + ".md", "w", encoding="utf-8") as f:
            f.write(md)
    return 0 if rep.get("passed") else 1


if __name__ == "__main__":
    sys.exit(main())
