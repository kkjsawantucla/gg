"""Validation of GG configuration files (GCBH run input and transformation YAML).

``validate_run_config`` / ``validate_transform_config`` return a :class:`Report` of
:class:`Issue` objects, each with a configuration *path* (``modifiers.H2O_dissociation.rule.
actions[0].move.atom``) and an actionable message. Nothing is relaxed and no candidate is
generated: the checks are static, followed by a dry construction of every modifier so that
errors raised by the modifier classes themselves are reported with their path too.

No schema library is used: the accepted keys come from the code that consumes them
(``gg.gcbh.DEFAULT_CONFIG``, ``gg.selection`` primitives, ``gg.transform`` actions and rule keys,
modifier constructor signatures), so validation cannot drift from the implementation.
"""

import difflib
import inspect
import os
from dataclasses import dataclass, field
from typing import Optional, Union
from ase.data import chemical_symbols

__all__ = ["Issue", "Report", "ConfigError", "validate_run_config", "validate_transform_config",
           "validate_file", "check_selection"]


@dataclass
class Issue:
    path: str
    message: str
    severity: str = "error"  # "error" | "warning"

    def __str__(self):
        return f"{self.severity}: {self.path or '<root>'}: {self.message}"


@dataclass
class Report:
    issues: list = field(default_factory=list)

    def error(self, path, msg):
        self.issues.append(Issue(path, msg, "error"))

    def warn(self, path, msg):
        self.issues.append(Issue(path, msg, "warning"))

    @property
    def errors(self):
        return [i for i in self.issues if i.severity == "error"]

    @property
    def warnings(self):
        return [i for i in self.issues if i.severity == "warning"]

    @property
    def ok(self) -> bool:
        return not self.errors

    def raise_for_errors(self, what="configuration"):
        if self.errors:
            raise ConfigError(what, self)

    def to_dict(self):
        return {"ok": self.ok, "issues": [i.__dict__ for i in self.issues]}

    def __str__(self):
        return "\n".join(str(i) for i in self.issues) or "ok"


class ConfigError(ValueError):
    """Invalid configuration; ``.report`` holds every issue found."""

    def __init__(self, what, report: Report):
        self.report = report
        super().__init__(f"invalid {what}:\n" + "\n".join(f"  {i}" for i in report.errors))


def _p(path, key):
    if isinstance(key, int):
        return f"{path}[{key}]"
    return f"{path}.{key}" if path else str(key)


def _unknown(report, path, keys, known, what="key", severity="error"):
    for k in sorted(set(keys) - set(known), key=str):
        hint = difflib.get_close_matches(str(k), [str(x) for x in known], n=1)
        msg = f"unknown {what} '{k}'" + (f"; did you mean '{hint[0]}'?" if hint else f"; known: {sorted(known)}")
        (report.error if severity == "error" else report.warn)(_p(path, k), msg)


def _is_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


# ============================================================================ selections
#: selection keys whose value is itself a selection, and sub-keys holding selections
_NESTED = {"within", "select", "of", "from", "through"}


def check_selection(spec, path: str, report: Report, named=(), labels=None):
    """Static check of a selection specification (:mod:`gg.selection`).

    ``named``: names that may be referenced; ``labels``: pattern labels usable as ``@X``
    (``None``: labels not allowed here)."""
    from gg.selection import SELECTION_KEYS  # pylint: disable=import-outside-toplevel

    if spec is None or isinstance(spec, bool) or spec in ("all", "none") or callable(spec):
        return
    if isinstance(spec, str):
        if spec.startswith("@"):
            if labels is None:
                report.error(path, f"'{spec}' refers to a pattern label outside a transformation rule")
            elif spec[1:] not in labels:
                report.error(path, f"unknown pattern label '{spec[1:]}'; defined: {sorted(labels)}")
        elif spec not in named:
            hint = difflib.get_close_matches(spec, list(named), n=1)
            extra = f"; did you mean '{hint[0]}'?" if hint else (
                f" (for the element use {{element: {spec}}})" if spec in chemical_symbols else "")
            report.error(path, f"unknown named selection '{spec}'{extra}")
        return
    if isinstance(spec, (list, tuple)):
        for k, s in enumerate(spec):
            check_selection(s, _p(path, k), report, named, labels)
        return
    if not isinstance(spec, dict):
        if not hasattr(spec, "mask") and not hasattr(spec, "get_sites"):
            report.error(path, f"cannot interpret selection {spec!r}")
        return
    _unknown(report, path, spec, SELECTION_KEYS, "selection key")
    for key, val in spec.items():
        sub = _p(path, key)
        if key in ("and", "or"):
            if not isinstance(val, (list, tuple)):
                report.error(sub, f"'{key}' takes a list of selections")
            else:
                check_selection(list(val), sub, report, named, labels)
        elif key == "not":
            check_selection(val, sub, report, named, labels)
        elif key in ("surface", "subsurface", "bulk"):
            check_selection(val, sub, report, named, labels)
        elif key == "element":
            for el in [val] if isinstance(val, str) else (val or []):
                if el not in chemical_symbols:
                    report.error(sub, f"'{el}' is not a chemical element")
        elif isinstance(val, dict):
            for k2, v2 in val.items():
                if k2 in _NESTED:
                    check_selection(v2, _p(sub, k2), report, named, labels)


# ============================================================================ transformations
_TOP = {"graph", "selections", "modifiers", "grammar"}
_GRAPH = {"max_bond_ratio", "max_bond"}
_PATTERN = {"atoms", "bonds", "not_bonded", "distances", "unique"}
_LABEL_ARGS = {"atom", "to", "atoms"}  # action arguments that name labels (when strings)


def _check_pattern(pat, path, report, named) -> set:
    if not isinstance(pat, dict):
        report.error(path, "a pattern must be a mapping with 'atoms' and optional 'bonds', ...")
        return set()
    _unknown(report, path, pat, _PATTERN, "pattern key")
    atoms = pat.get("atoms") or {}
    if not isinstance(atoms, dict):
        report.error(_p(path, "atoms"), "pattern atoms must map label -> element or selection")
        return set()
    labels = set(atoms)
    for lab, spec in atoms.items():
        sub = _p(_p(path, "atoms"), lab)
        if isinstance(spec, str) and spec in chemical_symbols:
            continue
        if isinstance(spec, list) and spec and all(isinstance(s, str) and s in chemical_symbols for s in spec):
            continue
        if isinstance(spec, dict) and "select" in spec:
            rest = {k: v for k, v in spec.items() if k != "select"}
            check_selection(spec["select"], _p(sub, "select"), report, named)
            check_selection(rest, sub, report, named)
        else:
            check_selection(spec, sub, report, named)
    for key in ("bonds", "not_bonded", "distances"):
        for k, pair in enumerate(pat.get(key) or []):
            n = 4 if key == "distances" else 2
            if not isinstance(pair, (list, tuple)) or len(pair) != n:
                report.error(_p(_p(path, key), k), f"expected a list of {n} items, got {pair!r}")
                continue
            for lab in pair[:2]:
                if lab not in labels:
                    report.error(_p(_p(path, key), k), f"undefined label '{lab}'; defined: {sorted(labels)}")
    n_free = _disconnected(labels, pat.get("bonds") or [])
    if n_free > 2:
        report.warn(_p(path, "atoms"), f"{n_free} labels are not linked by bonds: the number of matches grows "
                    "combinatorially; add bonds/distances or set max_matches (see 'gg preview')")
    return labels


def _disconnected(labels, bonds) -> int:
    """Number of connected components of the pattern's bond graph."""
    parent = {lab: lab for lab in labels}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for pair in bonds:
        if isinstance(pair, (list, tuple)) and len(pair) == 2 and pair[0] in parent and pair[1] in parent:
            parent[find(pair[0])] = find(pair[1])
    return len({find(lab) for lab in labels})


def _label_refs(arg):
    """Label names referenced by an action argument (best effort, explicit keys only)."""
    if isinstance(arg, str):
        return [arg]
    if isinstance(arg, (list, tuple)):
        return [x for a in arg for x in _label_refs(a)] if arg and not isinstance(arg[0], dict) else []
    if isinstance(arg, dict):
        out = []
        for k in _LABEL_ARGS & set(arg):
            v = arg[k]
            if k == "to" and not isinstance(v, str):
                continue
            out += [v] if isinstance(v, str) else [x for x in v if isinstance(x, str)] if isinstance(v, list) else []
        if isinstance(arg.get("carry"), (str, list)):
            out += _label_refs(arg["carry"])
        return out
    return []


def _check_rule(rule, path, report, named, mu):
    from gg.transform.engine import ACTIONS, _RULE_KEYS  # pylint: disable=import-outside-toplevel

    if not isinstance(rule, dict):
        report.error(path, "a rule must be a mapping (pattern, actions, ...)")
        return
    _unknown(report, path, rule, _RULE_KEYS, "rule key")
    labels = _check_pattern(rule.get("pattern") or {}, _p(path, "pattern"), report, named)
    actions = rule.get("actions")
    if not actions:
        report.error(_p(path, "actions"), "a rule needs at least one action")
        actions = []
    defined = set(labels)
    for k, act in enumerate(actions):
        sub = _p(_p(path, "actions"), k)
        if not isinstance(act, dict) or len(act) != 1:
            report.error(sub, f"each action is a one-key mapping like {{remove: [H]}}, got {act!r}")
            continue
        (name, arg), = act.items()
        if name not in ACTIONS:
            _unknown(report, sub, [name], ACTIONS, "action")
            continue
        sub = _p(sub, name)
        if name == "replace" and isinstance(arg, dict) and "element" not in arg:
            refs = list(arg)
            for el in arg.values():
                if el not in chemical_symbols:
                    report.error(sub, f"'{el}' is not a chemical element")
        elif name == "add":
            if not isinstance(arg, dict) or "element" not in arg or "to" not in arg:
                report.error(sub, "add needs 'element' and 'to'")
            elif arg["element"] not in chemical_symbols:
                report.error(_p(sub, "element"), f"'{arg['element']}' is not a chemical element")
            refs = []
            if isinstance(arg, dict) and arg.get("label"):
                defined.add(arg["label"])
        else:
            refs = _label_refs(arg)
        for ref in refs:
            if ref not in defined:
                report.error(sub, f"undefined label '{ref}'; pattern labels: {sorted(defined)}")
        if isinstance(arg, dict) and "select" in arg:
            check_selection(arg["select"], _p(sub, "select"), report, named, labels=defined)
    for key in ("bonded", "not_bonded"):
        for k, pair in enumerate((rule.get("expect") or {}).get(key, [])):
            for lab in pair if isinstance(pair, (list, tuple)) else []:
                if lab not in defined:
                    report.error(_p(_p(_p(path, "expect"), key), k), f"undefined label '{lab}'")
    comp = rule.get("composition") or {}
    if comp:
        _unknown(report, _p(path, "composition"), comp, {"conserve", "min", "max", "allow"}, "composition key")
        for bound in ("min", "max"):
            for el, n in (comp.get(bound) or {}).items():
                if el not in chemical_symbols:
                    report.error(_p(_p(path, "composition"), bound), f"'{el}' is not a chemical element")
                elif not isinstance(n, int) or n < 0:
                    report.error(_p(_p(_p(path, "composition"), bound), el), "must be a non-negative integer")
        lo, hi = comp.get("min") or {}, comp.get("max") or {}
        for el in set(lo) & set(hi):
            if isinstance(lo[el], int) and isinstance(hi[el], int) and lo[el] > hi[el]:
                report.error(_p(path, "composition"), f"min {el}={lo[el]} exceeds max {el}={hi[el]}")
    for key in ("contact_error", "max_matches", "max_attempts"):
        if key in rule and not (_is_number(rule[key]) and rule[key] >= 0):
            report.error(_p(path, key), "must be a non-negative number")
    if "chemical_potential" in rule:
        _check_mu(rule["chemical_potential"], _p(path, "chemical_potential"), report)
    elif mu is None and not (comp.get("conserve")) and any(next(iter(a)) in ("add", "remove", "replace")
                                                           for a in actions if isinstance(a, dict) and a):
        report.warn(path, "changes composition but no chemical_potential is known here; the grand "
                    "potential of candidates is defined by the run's chemical_potential")


def _check_modifier(name, spec, path, report, named, earlier, mu):
    from gg.config import PRESETS, _COMMON, _resolve_class  # pylint: disable=import-outside-toplevel

    if not isinstance(spec, dict):
        report.error(path, "a modifier must be a mapping with 'rule', 'preset' or 'type'")
        return
    kinds = [k for k in ("rule", "rules", "preset", "type", "grammar", "compose") if k in spec]
    if not kinds:
        report.error(path, "needs one of 'rule'/'rules', 'preset', 'compose', 'type' or 'grammar'")
        return
    if "compose" in spec:
        if len(kinds) > 1:
            report.error(path, f"'{kinds[0]}' and '{kinds[1]}' cannot be combined")
            return
        _unknown(report, path, set(spec) - {"compose"}, {"compose", "print_movie", "unique", "weight", "seed", "max_bond",
                                                       "max_bond_ratio", "unique_method", "unique_depth"}, "compose key")
        for k, m in enumerate(spec["compose"] or []):
            if m not in earlier:
                report.error(_p(_p(path, "compose"), k), f"'{m}' must be defined above '{name}'")
        return
    if "grammar" in spec:  # checked when the grammar is built (dry construction)
        _unknown(report, path, set(spec) - {"grammar", "params"} - _COMMON, {"grammar", "params"} | _COMMON,
                 "grammar modifier key")
        return
    if "preset" in kinds and len(kinds) > 1 or "type" in kinds and len(kinds) > 1:
        report.error(path, f"'{kinds[0]}' and '{kinds[1]}' cannot be combined")
        return
    if "weight" in spec and not (_is_number(spec["weight"]) and spec["weight"] >= 0):
        report.error(_p(path, "weight"), "must be a non-negative number")
    if "preset" in spec:
        preset = spec["preset"]
        if preset not in PRESETS:
            _unknown(report, path, [preset], PRESETS, "preset")
            return
        params = inspect.signature(PRESETS[preset]).parameters
        if not any(p.kind == p.VAR_KEYWORD for p in params.values()):
            _unknown(report, path, set(spec) - {"preset"} - _COMMON, params, f"argument of preset '{preset}'")
        missing = [p for p, v in params.items() if v.default is inspect.Parameter.empty
                   and v.kind not in (v.VAR_KEYWORD, v.VAR_POSITIONAL) and p not in spec]
        for p in missing:
            report.error(path, f"preset '{preset}' requires '{p}'")
        for key in ("select", "within"):  # preset argument meanings vary (host may be an element)
            if key in spec:
                check_selection(spec[key], _p(path, key), report, named)
        return
    if "rule" in spec or "rules" in spec:
        _unknown(report, path, spec, {"rule", "rules", "reverse"} | _COMMON, "transformation key")
        rules = [(_p(_p(path, "rules"), k), r) for k, r in enumerate(spec.get("rules") or [])]
        rules += [(_p(path, key), spec[key]) for key in ("rule", "reverse") if key in spec]
        for sub, rule in rules:
            _check_rule(rule, sub, report, named, mu)
        return
    if "reverse" in spec:
        report.error(_p(path, "reverse"), "'reverse' is only valid together with 'rule'")
    try:
        cls = _resolve_class(spec["type"])
    except (ValueError, ImportError, AttributeError) as exc:
        report.error(_p(path, "type"), str(exc))
        return
    params = inspect.signature(cls.__init__).parameters
    accepted = set(params) - {"self"} | _COMMON | {"type", "sites"}
    if not any(p.kind == p.VAR_KEYWORD for p in params.values()):
        _unknown(report, path, spec, accepted, f"argument of {cls.__name__}")
    if "sites" in spec:
        check_selection(spec["sites"], _p(path, "sites"), report, named)


def _check_mu(mu, path, report):
    from gg.reference import parse_chemical_formula  # pylint: disable=import-outside-toplevel

    if not isinstance(mu, dict) or not mu:
        report.error(path, "chemical_potential must map species (e.g. O, H2O) to a number in eV")
        return
    for sp, val in mu.items():
        try:
            parse_chemical_formula(sp)
        except Exception as exc:  # pylint: disable=broad-except
            report.error(_p(path, sp), f"cannot parse species '{sp}': {exc}")
        if not _is_number(val):
            report.error(_p(path, sp), f"chemical potential must be a number (eV), got {val!r}")


def validate_transform_config(
    config: Union[str, dict], report: Optional[Report] = None, path: str = "",
    named: Optional[dict] = None, chemical_potential: Optional[dict] = None, build: bool = True,
) -> Report:
    """Validate a transformation/modifier configuration (:mod:`gg.config` format)."""
    from gg.config import build_modifiers, load_config  # pylint: disable=import-outside-toplevel

    report = report if report is not None else Report()
    try:
        cfg = load_config(config)
    except FileNotFoundError:
        report.error(path, f"file not found: {config}")
        return report
    except Exception as exc:  # pylint: disable=broad-except  (YAML syntax)
        report.error(path, f"cannot read {config}: {exc}")
        return report
    if not isinstance(cfg, dict):
        report.error(path, "the configuration must be a mapping")
        return report
    if "modifiers" not in cfg and cfg and all(isinstance(v, dict) for v in cfg.values()) and not set(cfg) & _TOP:
        cfg = {"modifiers": cfg}  # a bare mapping name -> spec (Gcbh 'modifiers:' inline form)
    _unknown(report, path, cfg, _TOP, "top-level key")
    graph = cfg.get("graph") or {}
    _unknown(report, _p(path, "graph"), graph, _GRAPH, "graph key")
    for k in _GRAPH & set(graph):
        if not (_is_number(graph[k]) and graph[k] >= 0):
            report.error(_p(_p(path, "graph"), k), "must be a non-negative number")
    sel = dict(cfg.get("selections") or {})
    sel.update(named or {})
    for name, spec in (cfg.get("selections") or {}).items():
        check_selection(spec, _p(_p(path, "selections"), name), report, set(sel) - {name})
    mods = cfg.get("modifiers") or {}
    if not mods:
        report.warn(_p(path, "modifiers"), "no modifiers defined")
    earlier = []
    for name, spec in mods.items():
        _check_modifier(name, spec, _p(_p(path, "modifiers"), name), report, set(sel), earlier, chemical_potential)
        earlier.append(name)
    if build and report.ok:  # dry construction: errors raised by the classes themselves
        try:
            build_modifiers(cfg, named=named, base_dir=os.path.dirname(os.path.abspath(config))
                            if isinstance(config, str) else None)
        except Exception as exc:  # pylint: disable=broad-except
            report.error(_p(path, "modifiers"), f"{type(exc).__name__}: {exc}")
    return report


# ============================================================================ GCBH run input
_SUBKEYS = {
    "geometry": {"descriptor", "rcut", "sigma", "normalize", "tol_post", "tol_pre", "require_graph"},
    "stagnation": {"steps", "pool", "min_distance", "temp_boost", "rattle_scale", "restart"},
}
_POSITIVE = {"temp", "fmax", "max_temp", "min_temp", "opt_timeout", "graph_depth"}
_NONNEG_INT = {"stop_steps", "stop_opt", "max_history", "graph_depth"}


def validate_run_config(config: Union[str, dict], base_dir: Optional[str] = None,
                        report: Optional[Report] = None) -> Report:
    """Validate a GCBH input YAML (keys of :data:`gg.gcbh.DEFAULT_CONFIG`) including the
    modifiers file it references. ``base_dir``: directory relative paths are resolved from."""
    import yaml  # pylint: disable=import-outside-toplevel
    from gg.gcbh import DEFAULT_CONFIG, STATE_KEYS  # pylint: disable=import-outside-toplevel
    from gg.policies import POLICIES  # pylint: disable=import-outside-toplevel

    report = report if report is not None else Report()
    if isinstance(config, str):
        base_dir = base_dir or os.path.dirname(os.path.abspath(config))
        try:
            with open(config, encoding="utf-8") as f:
                config = yaml.safe_load(f) or {}
        except FileNotFoundError:
            report.error("", f"file not found: {config}")
            return report
        except yaml.YAMLError as exc:
            report.error("", f"YAML syntax error: {exc}")
            return report
    base_dir = base_dir or os.getcwd()
    if not isinstance(config, dict):
        report.error("", "the run configuration must be a mapping")
        return report
    for key in sorted(set(config) & set(STATE_KEYS) - {"temp", "seed"}):
        report.error(key, "is run state (stored in the checkpoint), not a configuration option")
    # unknown run options are ignored by Gcbh (historical behaviour), hence warnings;
    # ``gg validate --strict`` turns them into errors
    _unknown(report, "", set(config) - set(STATE_KEYS), DEFAULT_CONFIG, "option (ignored)", "warning")
    for key, val in config.items():
        default = DEFAULT_CONFIG.get(key)
        if val is None or key not in DEFAULT_CONFIG:
            continue
        if isinstance(default, bool) and not isinstance(val, bool) and key != "opt_traj":
            report.error(key, f"expected true/false, got {val!r}")
        elif key in _POSITIVE and not (_is_number(val) and val > 0):
            report.error(key, f"must be a positive number, got {val!r}")
        if key in _NONNEG_INT and not (isinstance(val, int) and not isinstance(val, bool) and val >= 0):
            report.error(key, f"must be a non-negative integer, got {val!r}")
    if config.get("max_bond", 1) == 0 and config.get("max_bond_ratio", 0) == 0 and "max_bond" in config:
        report.error("max_bond", "max_bond and max_bond_ratio cannot both be 0 (no bonds)")
    for key in ("max_bond", "max_bond_ratio", "check_contact_error"):
        if key in config and not (_is_number(config[key]) and config[key] >= 0):
            report.error(key, "must be a non-negative number")
    if config.get("min_temp") and config.get("max_temp") and config["min_temp"] > config["max_temp"]:
        report.error("min_temp", "min_temp exceeds max_temp")
    if "seed" in config and config["seed"] is not None and not (isinstance(config["seed"], int) and config["seed"] >= 0):
        report.error("seed", "must be a non-negative integer or null")
    pol = config.get("modifier_policy")
    if pol is not None and pol not in POLICIES:
        _unknown(report, "modifier_policy", [pol], POLICIES, "policy")
    net = config.get("network")
    if net is not None and not isinstance(net, str):
        if isinstance(net, dict):
            _unknown(report, "network", net, {"database", "run", "walker", "equivalence"}, "network key")
            if "database" not in net:
                report.error("network", "needs 'database'")
        else:
            report.error("network", "must be a database path or a mapping")
    for key, known in _SUBKEYS.items():
        if isinstance(config.get(key), dict):
            _unknown(report, key, config[key], known, f"{key} key")
        elif config.get(key) is not None:
            report.error(key, "must be a mapping or null")
    if isinstance(config.get("geometry"), dict) and config["geometry"].get("descriptor", "sorted") not in ("sorted", "rdf"):
        report.error("geometry.descriptor", "must be 'sorted' or 'rdf'")
    gm = config.get("graph_method")
    if gm is not None and gm != "fullgraph":
        from gg.utils_graph import adsorbates  # pylint: disable=import-outside-toplevel
        from ase.collections import g2  # pylint: disable=import-outside-toplevel
        for c in [gm] if isinstance(gm, str) else gm:
            if c not in chemical_symbols and c not in adsorbates and c not in g2.names:
                report.error("graph_method", f"'{c}' is neither 'fullgraph', an element nor a known molecule")
    mu = config.get("chemical_potential")
    if mu is not None:
        _check_mu(mu, "chemical_potential", report)
    for el in config.get("substrate_elements") or []:
        if el not in chemical_symbols:
            report.error("substrate_elements", f"'{el}' is not a chemical element")
    if mu and config.get("substrate_elements"):
        from gg.reference import parse_chemical_formula  # pylint: disable=import-outside-toplevel
        try:
            res = {e for sp in mu for e in parse_chemical_formula(sp)}
            both = res & set(config["substrate_elements"])
            if both:
                report.warn("substrate_elements", f"{sorted(both)} also occur in reservoir species")
        except Exception:  # pylint: disable=broad-except
            pass
    if config.get("calculator") is not None:
        from gg.calculators import check as check_calc  # pylint: disable=import-outside-toplevel
        for msg in check_calc(config["calculator"]):
            report.error("calculator", msg)
        calc = config["calculator"]
        if isinstance(calc, dict) and calc.get("script"):
            for k, f in enumerate([calc["script"]] + list(calc.get("files") or [])):
                if not os.path.isfile(os.path.join(base_dir, f)):
                    report.error("calculator.script" if k == 0 else f"calculator.files[{k - 1}]",
                                 f"referenced file not found: {f}")
    if config.get("structure") is not None:
        st = config["structure"]
        if not isinstance(st, str) or not os.path.isfile(os.path.join(base_dir, st)):
            report.error("structure", f"referenced structure file not found: {st}")
    sels = config.get("selections")
    if sels is not None and not isinstance(sels, dict):
        report.error("selections", "must map names to selections")
        sels = None
    for name, spec in (sels or {}).items():
        check_selection(spec, _p("selections", name), report, set(sels) - {name})
    mods = config.get("modifiers")
    if isinstance(mods, str):
        path = mods if os.path.isabs(mods) else os.path.join(base_dir, mods)
        if not os.path.isfile(path):
            report.error("modifiers", f"referenced file not found: {path}")
        else:
            validate_transform_config(path, report, path=f"modifiers<{mods}>", named=sels,
                                      chemical_potential=mu)
    elif isinstance(mods, dict):
        validate_transform_config({"modifiers": mods, "selections": sels or {}}, report, path="",
                                  chemical_potential=mu)
    elif mods is not None:
        report.error("modifiers", "must be a YAML file name or a mapping name -> specification")
    return report


def validate_file(path: str) -> Report:
    """Validate ``path``: a GCBH run input or a transformation file (detected from its keys)."""
    import yaml  # pylint: disable=import-outside-toplevel

    try:
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
    except FileNotFoundError:
        r = Report()
        r.error("", f"file not found: {path}")
        return r
    except yaml.YAMLError as exc:
        r = Report()
        r.error("", f"YAML syntax error: {exc}")
        return r
    if isinstance(data, dict) and data and set(data) <= _TOP and not isinstance(data.get("modifiers"), str):
        return validate_transform_config(path)
    return validate_run_config(path)
