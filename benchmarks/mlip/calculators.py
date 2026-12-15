"""Calculator factories for the MLIP benchmarks (pretrained models are used as-is; weights are never modified).

A calculator is described by a plain mapping (YAML-friendly, hashable into a job id)::

    {model: emt}                                         # offline, no dependency
    {model: lj}                                          # analytical Lennard-Jones
    {model: mace-mp-0-small, device: cpu, dtype: float64, threads: 2}
    {model: mace-omat-0-small, device: cuda, dtype: float32}
    {model: mace-mh-1, head: <head name>, device: cuda}  # head names are checked against the checkpoint
    {model: generic, factory: "pkg.module:make_calc", kwargs: {...}}   # any ASE calculator

Model identifiers were checked against the ``mace_mp_urls`` table of mace-torch 0.3.17
(``mace/calculators/foundations_models.py``):

=====================  =================  ===========================================================  ===================
benchmark name         ``mace_mp(model=)``  checkpoint URL (ACEsuit GitHub releases)                     license (per mace-torch)
=====================  =================  ===========================================================  ===================
mace-mp-0-small        ``small``          mace_mp_0/2023-12-10-mace-128-L0_energy_epoch-249.model      MIT
mace-omat-0-small      ``small-omat-0``   mace_omat_0/mace-omat-0-small.model                          ASL (academic)
mace-mh-1              ``mh-1``           mace_mh_1/mace-mh-1.model                                    see mace-foundations
=====================  =================  ===========================================================  ===================

MACE-MH-1 is a multi-head model; its head names live inside the checkpoint and cannot be verified offline.
mace-torch silently falls back to the *last* head when given an unknown name; :func:`build` instead reads
``calc.available_heads`` after loading and raises on a mismatch, so a typo can never change the potential.

Every force/energy evaluation goes through :class:`CountingCalculator`, which counts actual calculator
executions (not optimizer steps), so force-evaluation budgets are exact.
"""
from __future__ import annotations

import hashlib
import importlib
import json
import os
import platform
from typing import Optional

from ase.calculators.calculator import Calculator, all_changes

MACE_MODELS = {
    "mace-mp-0-small": {"mace_name": "small", "license": "MIT", "heads": None,
                        "url": "https://github.com/ACEsuit/mace-mp/releases/download/mace_mp_0/"
                               "2023-12-10-mace-128-L0_energy_epoch-249.model",
                        "training": "MPtrj (PBE/PBE+U bulk crystals)"},
    "mace-omat-0-small": {"mace_name": "small-omat-0", "license": "ASL (Academic Software License)", "heads": None,
                          "url": "https://github.com/ACEsuit/mace-mp/releases/download/mace_omat_0/"
                                 "mace-omat-0-small.model",
                          "training": "OMat24 (PBE/PBE+U, non-equilibrium bulk)"},
    "mace-mh-1": {"mace_name": "mh-1", "license": "see https://github.com/ACEsuit/mace-foundations", "heads": "checkpoint",
                  "url": "https://github.com/ACEsuit/mace-foundations/releases/download/mace_mh_1/mace-mh-1.model",
                  "training": "multi-head (materials, surfaces, molecules); select the head explicitly"},
}
ANALYTIC = {"emt": "ase.calculators.emt:EMT", "lj": "ase.calculators.lj:LennardJones"}
KEYS = {"model", "device", "dtype", "threads", "head", "factory", "kwargs", "cache_dir"}

_LOADED: dict = {}  # one model per worker process: key -> calculator


def normalize(spec) -> dict:
    """Canonical calculator spec (raises ``ValueError`` on unknown keys / models)."""
    if isinstance(spec, str):
        spec = {"model": spec}
    spec = dict(spec)
    bad = set(spec) - KEYS
    if bad:
        raise ValueError(f"unknown calculator keys {sorted(bad)}; known {sorted(KEYS)}")
    model = spec.get("model")
    if model not in MACE_MODELS and model not in ANALYTIC and model != "generic":
        raise ValueError(f"unknown model {model!r}; known {sorted(MACE_MODELS) + sorted(ANALYTIC) + ['generic']}")
    if model == "generic" and not spec.get("factory"):
        raise ValueError("model 'generic' needs factory: 'module:callable'")
    if spec.get("dtype", "float64") not in ("float32", "float64"):
        raise ValueError("dtype must be float32 or float64")
    if spec.get("device", "cpu") not in ("cpu", "cuda"):
        raise ValueError("device must be cpu or cuda")
    if model == "mace-mh-1" and not spec.get("head"):
        raise ValueError("mace-mh-1 is multi-head: give 'head' explicitly (checked against the checkpoint)")
    out = {"model": model, "device": spec.get("device", "cpu"), "dtype": spec.get("dtype", "float64"),
           "threads": int(spec.get("threads", 1))}
    for k in ("head", "factory", "kwargs", "cache_dir"):
        if spec.get(k) is not None:
            out[k] = spec[k]
    return out


def is_mlip(spec) -> bool:
    return normalize(spec)["model"] in MACE_MODELS


def spec_key(spec) -> str:
    return json.dumps(normalize(spec), sort_keys=True)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load(spec: dict):
    model = spec["model"]
    if model in ANALYTIC:
        module, attr = ANALYTIC[model].split(":")
        return getattr(importlib.import_module(module), attr)(), {}
    if model == "generic":
        module, attr = spec["factory"].split(":")
        return getattr(importlib.import_module(module), attr)(**spec.get("kwargs", {})), {}
    try:
        import torch  # pylint: disable=import-outside-toplevel
        from mace.calculators import mace_mp  # pylint: disable=import-outside-toplevel
        from mace.calculators.foundations_models import download_mace_mp_checkpoint  # pylint: disable=import-outside-toplevel
    except ImportError as exc:  # optional dependency
        raise RuntimeError("MACE models need the optional dependencies: pip install mace-torch torch") from exc
    torch.set_num_threads(spec["threads"])
    if spec.get("cache_dir"):  # persistent checkpoint cache (e.g. a Modal Volume); mace-torch honours XDG_CACHE_HOME
        os.environ["XDG_CACHE_HOME"] = spec["cache_dir"]
    info = MACE_MODELS[model]
    path = download_mace_mp_checkpoint(info["mace_name"])
    kw = {"model": path, "device": spec["device"], "default_dtype": spec["dtype"]}
    if spec.get("head"):
        kw["head"] = spec["head"]
    calc = mace_mp(**kw)
    heads = list(getattr(calc, "available_heads", ["Default"]))
    if spec.get("head") and spec["head"] not in heads:
        raise ValueError(f"head {spec['head']!r} not in checkpoint heads {heads} (mace-torch would silently use {heads[-1]!r})")
    import mace  # pylint: disable=import-outside-toplevel
    prov = {"checkpoint": path, "checkpoint_sha256": sha256_file(path), "checkpoint_url": info["url"],
            "license": info["license"], "available_heads": heads, "head": getattr(calc, "head", None),
            "mace_version": getattr(mace, "__version__", "unknown"), "torch_version": torch.__version__,
            "cuda": torch.cuda.is_available(), "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None}
    return calc, prov


class CountingCalculator(Calculator):
    """Wraps any ASE calculator and counts executions (one per new geometry): exact force-evaluation accounting."""

    implemented_properties = ["energy", "forces", "free_energy", "stress"]

    def __init__(self, inner, name: str = "calc"):
        super().__init__()
        self.inner, self.label_name = inner, name
        self.n_calls = 0
        self.seconds = 0.0

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        import time  # pylint: disable=import-outside-toplevel
        super().calculate(atoms, properties, system_changes)
        t0 = time.perf_counter()
        work = self.atoms.copy()
        work.calc = self.inner
        props = [p for p in properties if p in ("energy", "forces", "stress")] or ["energy"]
        if "forces" not in props:
            props.append("forces")  # optimizers need both; one model call yields both
        self.results = {"energy": work.get_potential_energy(), "forces": work.get_forces()}
        self.results["free_energy"] = self.results["energy"]
        if "stress" in properties:
            self.results["stress"] = work.get_stress()
        self.n_calls += 1
        self.seconds += time.perf_counter() - t0


def build(spec) -> tuple:
    """``(CountingCalculator, provenance)``; the underlying model is loaded once per process and reused."""
    spec = normalize(spec)
    key = spec_key(spec)
    if key not in _LOADED:
        _LOADED[key] = _load(spec)
    inner, prov = _LOADED[key]
    prov = {**prov, "spec": spec, "python": platform.python_version()}
    return CountingCalculator(inner, name=spec["model"]), prov


def mlip_descriptor(atoms, spec, num_layers: int = -1):
    """Frozen per-atom invariant MACE features (``MACECalculator.get_descriptors``) averaged per element and
    concatenated in sorted element order: a structure descriptor that plugs into :func:`gg.descriptors.descriptor_distance`.
    Weights are frozen (inference only). Raises for non-MACE models."""
    import numpy as np  # pylint: disable=import-outside-toplevel
    spec = normalize(spec)
    if spec["model"] not in MACE_MODELS:
        raise ValueError("MLIP descriptors need a MACE model")
    build(spec)
    inner = _LOADED[spec_key(spec)][0]
    d = np.asarray(inner.get_descriptors(atoms, invariants_only=True, num_layers=num_layers))
    sym = np.array(atoms.get_chemical_symbols())
    return np.concatenate([d[sym == s].mean(axis=0) for s in sorted(set(sym))])


def has_mace() -> bool:
    try:
        importlib.import_module("mace.calculators")
        return True
    except ImportError:
        return False
