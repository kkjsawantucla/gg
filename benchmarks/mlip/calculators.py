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

MACE-MH-1 is a multi-head model; its heads, read from the checkpoint on CPU (mace-torch 0.3.17), are
``matpes_r2scan, mp_pbe_refit_add, spice_wB97M, oc20_usemppbe, omol, omat_pbe``. mace-torch silently falls back to the *last* head when given an unknown name; :func:`build` instead reads
``calc.available_heads`` after loading and raises on a mismatch, so a typo can never change the potential.

Every force/energy evaluation goes through :class:`CountingCalculator`, which counts actual executions of the
underlying model (instrumented ``inner.calculate``), not optimizer steps or ASE property requests.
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
    # sha256: verified by downloading each checkpoint from its upstream release URL (benchmarks/results/mace_compat)
    "mace-mp-0-small": {"mace_name": "small", "license": "MIT", "heads": None, "redistributable": True,
                        "sha256": "2ddb079cee0e131eaaf6912ba581b394551ead283e95c99cfe78c605d10b5736",
                        "url": "https://github.com/ACEsuit/mace-mp/releases/download/mace_mp_0/"
                               "2023-12-10-mace-128-L0_energy_epoch-249.model",
                        "training": "MPtrj (PBE/PBE+U bulk crystals)"},
    "mace-omat-0-small": {"mace_name": "small-omat-0", "license": "ASL (Academic Software License)", "heads": None,
                          "redistributable": False,
                          "sha256": "0abfde07862cf1e93b8b4d03cb702f29ce9c344ff2fc4de2ec0d7166d6c113a5",
                          "url": "https://github.com/ACEsuit/mace-mp/releases/download/mace_omat_0/"
                                 "mace-omat-0-small.model",
                          "training": "OMat24 (PBE/PBE+U, non-equilibrium bulk)"},
    "mace-mh-1": {"mace_name": "mh-1", "license": "ASL (Academic Software License; mace-foundations model table)",
                  "redistributable": False,
                  "heads": ["matpes_r2scan", "mp_pbe_refit_add", "spice_wB97M", "oc20_usemppbe", "omol", "omat_pbe"],
                  "surface_head": "oc20_usemppbe",
                  "sha256": "a522eb7f59c7879963d41586528f4980baf33e086c94aa92e3eafdeccad3be47",
                  "url": "https://github.com/ACEsuit/mace-foundations/releases/download/mace_mh_1/mace-mh-1.model",
                  "training": "multi-head: OMat/MatPES (bulk), OC20 (surfaces/adsorbates), OMol/SPICE (molecules); "
                              "select the head explicitly (oc20_usemppbe for adsorbates on metals)"},
}
ANALYTIC = {"emt": "ase.calculators.emt:EMT", "lj": "ase.calculators.lj:LennardJones"}
KEYS = {"model", "device", "dtype", "threads", "head", "factory", "kwargs", "cache_dir", "checkpoint_sha256"}

_LOADED: dict = {}  # one model per worker process: key -> calculator
DESCRIPTOR_CALLS = {"n": 0}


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
    for k in ("head", "factory", "kwargs", "cache_dir", "checkpoint_sha256"):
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
    digest = sha256_file(path)
    pin = spec.get("checkpoint_sha256") or info.get("sha256")
    if pin and digest != pin:
        raise ValueError(f"checkpoint {path} sha256 {digest} != pinned {pin}: refusing to run")
    kw = {"model": path, "device": spec["device"], "default_dtype": spec["dtype"]}
    if spec.get("head"):
        kw["head"] = spec["head"]
    calc = mace_mp(**kw)
    heads = list(getattr(calc, "available_heads", ["Default"]))
    if spec.get("head") and spec["head"] not in heads:
        raise ValueError(f"head {spec['head']!r} not in checkpoint heads {heads} (mace-torch would silently use {heads[-1]!r})")
    import mace  # pylint: disable=import-outside-toplevel
    prov = {"checkpoint": path, "checkpoint_sha256": digest, "checkpoint_url": info["url"],
            "license": info["license"], "available_heads": heads, "head": getattr(calc, "head", None),
            "mace_version": getattr(mace, "__version__", "unknown"), "torch_version": torch.__version__,
            "cuda": torch.cuda.is_available(), "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None}
    return calc, prov


class ForceBudgetExhausted(RuntimeError):
    """Raised *before* a model execution that would exceed a strict force-evaluation limit."""


def _instrument(inner):
    """Count actual executions of the underlying model (``inner.calculate`` calls), not ASE property requests:
    a property served from the inner calculator's cache is not counted; a second pass (e.g. stress computed
    separately from energy/forces) is."""
    if getattr(inner, "_gg_counted", False):
        return
    orig = inner.calculate

    def calculate(*a, **k):
        inner._gg_model_calls += 1
        return orig(*a, **k)
    inner.calculate = calculate
    inner._gg_model_calls = 0
    inner._gg_counted = True


def _geometry_key(atoms) -> str:
    import numpy as np  # pylint: disable=import-outside-toplevel
    h = hashlib.sha1()
    for arr in (atoms.numbers, np.round(atoms.positions, 8), np.round(atoms.cell.array, 8), atoms.pbc):
        h.update(np.ascontiguousarray(arr).tobytes())
    return h.hexdigest()


class CountingCalculator(Calculator):
    """Wraps any ASE calculator and counts **model executions** (audited, see :func:`_instrument`).

    ``n_calls``      model executions attributed to this wrapper (the force-evaluation budget unit)
    ``by_category``  the same executions split by ``category`` (set by the benchmark code: ``initial``,
                     ``proposal``, ``reference``, ``descriptor``, ...), plus ``extra_passes`` (more than one model
                     execution for one request, e.g. stress), ``failed`` (the model raised or returned non-finite
                     values) and ``repeat_geometry`` (an identical geometry evaluated again because the caller's
                     cache did not hold it)
    ``limit``        strict limit: a request that would need a model execution beyond it raises
                     :class:`ForceBudgetExhausted` before the model runs (``overshoot`` stays 0)
    """

    implemented_properties = ["energy", "forces", "free_energy", "stress"]

    def __init__(self, inner, name: str = "calc", limit: Optional[int] = None):
        super().__init__()
        _instrument(inner)
        self.inner, self.label_name = inner, name
        self.n_calls = 0
        self.seconds = 0.0
        self.limit = limit
        self.category = "unspecified"
        self.by_category: dict = {}
        self._seen: set = set()

    def _count(self, key, n=1):
        self.by_category[key] = self.by_category.get(key, 0) + n

    def reset(self, limit: Optional[int] = None):
        self.n_calls, self.seconds, self.by_category, self._seen, self.limit = 0, 0.0, {}, set(), limit

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        import time  # pylint: disable=import-outside-toplevel
        import numpy as np  # pylint: disable=import-outside-toplevel
        if self.limit is not None and self.n_calls >= self.limit:
            raise ForceBudgetExhausted(f"force-evaluation limit {self.limit} reached")
        super().calculate(atoms, properties, system_changes)
        t0 = time.perf_counter()
        work = self.atoms.copy()
        # mace-torch (0.3.17) compares atoms.info with ``!=`` in check_state, which raises for the array-valued
        # entries gg attaches to structures; only scalar metadata is passed to the model (verified on CPU)
        work.info = {k: v for k, v in work.info.items() if isinstance(v, (str, int, float, bool))}
        work.calc = self.inner
        before = self.inner._gg_model_calls
        key = _geometry_key(work)
        if key in self._seen:
            self._count("repeat_geometry")
        self._seen.add(key)
        try:
            self.results = {"energy": work.get_potential_energy(), "forces": work.get_forces()}
            if "stress" in properties:
                self.results["stress"] = work.get_stress()
            if not np.isfinite(self.results["energy"]) or not np.all(np.isfinite(self.results["forces"])):
                self._count("failed")
        except Exception:
            self._count("failed")
            raise
        finally:
            n = self.inner._gg_model_calls - before
            self.n_calls += n
            self._count(self.category, n)
            if n > 1:
                self._count("extra_passes", n - 1)
            self.seconds += time.perf_counter() - t0
        self.results["free_energy"] = self.results["energy"]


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
    DESCRIPTOR_CALLS["n"] += 1  # a separate model pass, outside the force-evaluation budget; reported separately
    d = np.asarray(inner.get_descriptors(atoms, invariants_only=True, num_layers=num_layers))
    sym = np.array(atoms.get_chemical_symbols())
    return np.concatenate([d[sym == s].mean(axis=0) for s in sorted(set(sym))])


def has_mace() -> bool:
    try:
        importlib.import_module("mace.calculators")
        return True
    except ImportError:
        return False
