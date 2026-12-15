"""Calculator specifications for configuration files and the ``gg`` CLI.

``calculator:`` in a run input (or ``gg run --calculator``) is one of::

    emt                                     # ase.calculators.emt.EMT (offline, for testing)
    lj                                      # ase.calculators.lj.LennardJones
    {name: emt}
    {name: "mypackage.module:make_calc", kwargs: {model: path.pt}}   # any importable factory
    {name: "ase.calculators.vasp.Vasp", kwargs: {xc: PBE}}           # or a dotted class path
    {script: opt.sh, files: [opt.py]}       # external optimizer script (GcbhFlexOpt)

No calculator is imported until :func:`make_calculator` is called, so configurations can be
validated offline and without the calculator's dependencies.
"""

import importlib
from typing import Union

BUILTIN = {"emt": "ase.calculators.emt:EMT", "lj": "ase.calculators.lj:LennardJones"}
_KEYS = {"name", "kwargs", "script", "files"}

__all__ = ["BUILTIN", "normalize", "check", "make_calculator"]


def normalize(spec: Union[str, dict, None]) -> dict:
    """``{"name": ..., "kwargs": {...}}`` or ``{"script": ..., "files": [...]}``."""
    if spec is None:
        return {}
    if isinstance(spec, str):
        return {"name": spec, "kwargs": {}}
    if not isinstance(spec, dict):
        raise ValueError("calculator must be a name or a mapping with 'name' (and 'kwargs') or 'script'")
    unknown = set(spec) - _KEYS
    if unknown:
        raise ValueError(f"unknown calculator keys {sorted(unknown)}; known: {sorted(_KEYS)}")
    if ("name" in spec) == ("script" in spec):
        raise ValueError("calculator needs exactly one of 'name' or 'script'")
    if "kwargs" in spec and not isinstance(spec["kwargs"], dict):
        raise ValueError("calculator kwargs must be a mapping")
    return {"kwargs": {}, "files": [], **spec}


def _target(name: str) -> str:
    name = BUILTIN.get(name.lower(), name)
    if ":" not in name:
        if "." not in name:
            raise ValueError(f"unknown calculator '{name}'; use {sorted(BUILTIN)} or 'module:factory'")
        module, attr = name.rsplit(".", 1)
        return f"{module}:{attr}"
    return name


def check(spec) -> list:
    """Problems with ``spec`` (empty list: fine). Imports the module (no instance is built)."""
    try:
        spec = normalize(spec)
    except ValueError as exc:
        return [str(exc)]
    if not spec or "script" in spec:
        return []
    try:
        module, attr = _target(spec["name"]).split(":", 1)
        obj = importlib.import_module(module)
        for part in attr.split("."):
            obj = getattr(obj, part)
    except (ValueError, ImportError, AttributeError) as exc:
        return [f"cannot load calculator '{spec['name']}': {exc}"]
    if not callable(obj):
        return [f"calculator '{spec['name']}' is not callable"]
    return []


def make_calculator(spec):
    """Instantiate the calculator described by ``spec`` (``None`` for script specs)."""
    spec = normalize(spec)
    if not spec or "script" in spec:
        return None
    module, attr = _target(spec["name"]).split(":", 1)
    obj = importlib.import_module(module)
    for part in attr.split("."):
        obj = getattr(obj, part)
    return obj(**spec["kwargs"])
