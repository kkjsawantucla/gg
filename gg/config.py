"""Build modifiers from a YAML (or dict) configuration.

Format::

    graph: {max_bond_ratio: 1.2, max_bond: 0}     # connectivity used by selections and rules
    selections:                                    # named selections (gg.selection)
      substrate: {tag: {min: 1}}
      adsorbate: {not: substrate}
    modifiers:
      dissociate_water:                            # a declarative transformation
        weight: 1.0
        rule: {pattern: ..., actions: ...}         # or rules: [..] for several
        reverse: {pattern: ..., actions: ...}      # optional reverse transformation
      add_O:                                       # a fragment preset (see gg.transform.presets)
        preset: add_fragment
        species: O
        coordination: [2, 3]
        surface: {surface: substrate}
      swap_O:
        compose: [add_O, dissociate_water]         # names of modifiers defined above, applied in sequence

``type`` is a class name from :mod:`gg.crossover` or a dotted import path; ``compose: [names]`` chains modifiers defined above
(:class:`gg.transform.proposal.Compose`); the former ``gg.modifiers`` classes are the presets ``replace``, ``swap``, ``rattle``,
``translate``, ``cluster_translate``, ``cluster_rotate``, ``add_fragment``, ``remove_fragment``.
Further modifier families (``preset:``) are registered in :data:`PRESETS`.
"""

import importlib
import os
from typing import Optional, Union
import numpy as np
import yaml
from gg.selection import SelectionSites
from gg.transform.engine import TransformModifier

PRESETS = {}  # name -> function(**params) -> rule dict or list of rule dicts


def register_preset(name: str):
    """Decorator: register a function returning rule specification(s) as a YAML ``preset``."""

    def deco(fn):
        PRESETS[name] = fn
        return fn

    return deco


def load_config(config: Union[str, dict]) -> dict:
    """Read a YAML file (or pass through a dict)."""
    if isinstance(config, dict):
        return config
    if not os.path.exists(config):
        raise FileNotFoundError(config)
    with open(config, "r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def _resolve_class(name: str):
    if "." in name:
        module, cls = name.rsplit(".", 1)
        return getattr(importlib.import_module(module), cls)
    crossover = importlib.import_module("gg.crossover")
    if hasattr(crossover, name):
        return getattr(crossover, name)
    raise ValueError(f"Unknown modifier type '{name}'")


_COMMON = {"weight", "seed", "print_movie", "unique", "graph_filter"}


def build_modifier(name: str, spec: dict, named: dict, graph: dict, built: dict, grammar=None):
    """One modifier from its specification (``built`` holds modifiers defined earlier;
    ``grammar``: the configuration's :class:`gg.transform.grammar.Grammar`, if any)."""
    spec = dict(spec)
    kw = {k: spec.pop(k) for k in list(spec) if k in _COMMON}
    if "grammar" in spec:
        from gg.transform.grammar import GrammarModifier  # pylint: disable=import-outside-toplevel

        if grammar is None:
            raise ValueError(f"modifier '{name}' uses 'grammar' but the configuration has no grammar: block")
        target = spec.pop("grammar")
        params = spec.pop("params", None)
        if spec:
            raise ValueError(f"Unknown keys {sorted(spec)} for grammar modifier '{name}'")
        kw.pop("print_movie", None)
        kw.pop("unique", None)
        return GrammarModifier(grammar, target, params=params, **kw)
    if "preset" in spec:
        preset = spec.pop("preset")
        if preset not in PRESETS:
            raise ValueError(f"Unknown preset '{preset}'. Known: {sorted(PRESETS)}")
        rules = PRESETS[preset](**spec)
        return TransformModifier(rules, named=named, **graph, **kw)
    if "rule" in spec or "rules" in spec:
        rules = list(spec.pop("rules", [])) + ([spec.pop("rule")] if "rule" in spec else [])
        if "reverse" in spec:
            rev = dict(spec.pop("reverse"))
            rev.setdefault("name", f"{name} (reverse)")
            rules.append(rev)
        for r in rules:
            r.setdefault("name", name)
        if spec:
            raise ValueError(f"Unknown keys {sorted(spec)} for transformation '{name}'")
        return TransformModifier(rules, named=named, **graph, **kw)
    if "compose" in spec:
        from gg.transform.proposal import Compose  # pylint: disable=import-outside-toplevel

        parts = [built[m] for m in spec.pop("compose")]
        for key in ("print_movie", "unique", "weight"):
            if key in kw:
                spec[key] = kw.pop(key)
        kw.pop("graph_filter", None)
        seed = kw.pop("seed", None)
        instance = Compose(parts, **spec)
        if seed is not None:
            instance.seed = seed
            instance.rng = np.random.default_rng(seed)
        return instance
    if "type" not in spec:
        raise ValueError(f"Modifier '{name}' needs 'rule', 'preset', 'compose' or 'type'")
    cls = _resolve_class(spec.pop("type"))
    if "sites" in spec:
        spec["surface_sites"] = SelectionSites(spec.pop("sites"), named=named, **graph)
    for key in ("print_movie", "unique"):
        if key in kw:
            spec[key] = kw.pop(key)
    seed = kw.pop("seed", None)
    kw.pop("graph_filter", None)
    instance = cls(**spec, **kw)
    if seed is not None:  # private stream, as ParentModifier(seed=...)
        instance.seed = seed
        instance.rng = np.random.default_rng(seed)
    return instance


def build_modifiers(config: Union[str, dict], named: Optional[dict] = None, base_dir: Optional[str] = None) -> dict:
    """``{name: modifier}`` from a configuration file or dict (order preserved).

    A ``grammar:`` block (rule libraries, rules, composites; see :mod:`gg.transform.grammar`)
    makes its rules and composites usable as ``{grammar: <name>}`` modifiers; it shares the
    configuration's ``graph`` connectivity policy and ``selections``."""
    if base_dir is None and isinstance(config, str):
        base_dir = os.path.dirname(os.path.abspath(config))
    cfg = load_config(config)
    graph = {"max_bond_ratio": 1.2, "max_bond": 0.0}
    graph.update(cfg.get("graph") or {})
    sel = dict(cfg.get("selections") or {})
    sel.update(named or {})
    grammar = None
    if cfg.get("grammar"):
        from gg.transform.grammar import Grammar  # pylint: disable=import-outside-toplevel

        gspec = {"graph": graph, "selections": sel, **dict(cfg["grammar"])}
        grammar = Grammar(gspec, base_dir=base_dir)
    built = {}
    for name, spec in (cfg.get("modifiers") or {}).items():
        built[name] = build_modifier(name, spec, sel, graph, built, grammar)
    return built


def apply_modifier(atoms, modifier, n: int = 1, seed: int = 0) -> list:
    """Draw ``n`` candidates from ``modifier`` with a seeded stream (handy outside ``Gcbh``)."""
    from gg.utils import NoReasonableStructureFound  # pylint: disable=import-outside-toplevel

    rng = np.random.default_rng(seed)
    modifier.set_rng(rng)
    out = []
    for _ in range(n):
        try:
            out.append(modifier.get_modified_atoms(atoms))
        except NoReasonableStructureFound:
            continue
    return out


# register the bundled presets (they import ``register_preset`` from this module)
import gg.transform.presets  # noqa: E402,F401  pylint: disable=wrong-import-position,unused-import
