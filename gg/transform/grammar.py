"""Composable periodic graph grammar built on :class:`gg.transform.engine.Rule`.

A *grammar* is a set of versioned, parameterised rule definitions (usually loaded from rule
libraries) and *composite transformations* built from them with composition operators:

============  ==========================================================================
``sequence``  apply steps in order (labels bound by earlier steps are visible to later ones)
``choice``    try alternatives in (weighted) random order until one applies
``if``        ``then`` when a condition holds on the current structure, else ``else``
``parallel``  independent steps whose touched atoms must be disjoint (conflict detection)
``repeat``    bounded repetition: ``min_count`` .. ``max_count`` applications
``inverse``   the declared inverse of a rule (or a rule that is its own inverse)
``relax``     relaxation boundary: hand the intermediate to the relaxer before continuing
(name)        hierarchical reuse: any rule or composite by name, with optional ``params``
============  ==========================================================================

Semantics
---------
* **Transactional.** Every step works on copies (``Rule.apply`` never modifies its input). A
  failing step raises :class:`~gg.transform.engine.TransformationError` and the composite's
  input structure is unchanged; partial results are discarded.
* **Traced.** :class:`Outcome.trace` lists every elementary event (rule id, version, definition
  hash, match as persistent ids, changed / removed / added ids, composition change, relaxation
  boundaries). Net composition change is accounted from the trace and cross-checked against
  the actual structures (conservation-law validation). Composites may declare
  ``composition_change: {O: 1}`` (expected net change) or ``conserve: [Cu, Zn]``.
* **Bounded.** ``max_applications`` bounds elementary rule applications per execution;
  ``repeat`` requires ``max_count``; recursive definitions are rejected when the grammar is built.
* **Geometric vs. relaxed composition.** Steps between ``relax`` boundaries are composed purely
  geometrically. A ``relax`` boundary calls ``relax(atoms) -> atoms`` (identity-preserving); when
  no relaxer is available (preview) the boundary is recorded as ``deferred`` only if
  ``defer_relax=True``, otherwise execution fails with an explicit error. A relaxed intermediate
  may differ chemically from the intended product; later steps operate on what relaxation gave.

This is a *rewriting system over atomistic structures with graph patterns*, not double-pushout
graph rewriting: matches are found on the periodic connectivity graph, but the rewrite acts on
geometry and the result's graph is recomputed (and checked through ``expect``) afterwards.
"""

from collections import Counter
from dataclasses import dataclass, field
import copy
import os
import re
from itertools import islice
from typing import Callable, Optional
import numpy as np
import yaml
from ase import Atoms
from gg.graph import ConnectivityPolicy
from gg.modifiers.modifiers import ParentModifier
from gg.selection import ensure_ids, index_of_ids
from gg.transform.engine import Rule, TransformationError, definition_hash
from gg.transform.patterns import Pattern

__all__ = ["GrammarError", "Outcome", "RuleDefinition", "Grammar", "GrammarModifier", "load_library",
           "BUNDLED_LIBRARIES"]

#: Directory of the rule libraries shipped with GG (``bundled:<name>`` in configurations).
BUNDLED_LIBRARIES = os.path.join(os.path.dirname(__file__), "libraries")
_OPS = ("rule", "sequence", "choice", "if", "parallel", "repeat", "inverse", "relax", "use")
_MODS = ("params", "bind", "name", "composition_change", "conserve", "weights", "max_count", "min_count",
         "then", "else", "attempts")


class GrammarError(ValueError):
    """Invalid grammar definition (unknown names, recursion, bad parameters ...)."""


def _counts(atoms: Atoms) -> Counter:
    return Counter(atoms.get_chemical_symbols())


def _delta(before: Counter, after: Counter) -> dict:
    return {el: after[el] - before[el] for el in sorted(set(before) | set(after)) if after[el] != before[el]}


@dataclass
class Outcome:
    """Result of a grammar execution: final structure, event trace and bookkeeping."""

    atoms: Atoms
    trace: list = field(default_factory=list)
    labels: dict = field(default_factory=dict)  # label -> persistent id (propagated)
    touched: set = field(default_factory=set)  # persistent ids changed / removed / added

    @property
    def composition_change(self) -> dict:
        total = Counter()
        for ev in self.trace:
            total.update(ev.get("composition_change", {}))
        return {k: v for k, v in sorted(total.items()) if v}

    @property
    def rules(self) -> list:
        return [ev["rule"] for ev in self.trace if ev["op"] == "rule"]

    @property
    def relax_boundaries(self) -> int:
        return sum(ev["op"] == "relax" for ev in self.trace)


class _Env:
    def __init__(self, rng, relax, defer_relax, max_applications):
        self.rng, self.relax, self.defer_relax = rng, relax, defer_relax
        self.max_applications, self.applications = max_applications, 0


# ----------------------------------------------------------------------------- definitions
def _substitute(obj, params: dict):
    """Replace ``${name}`` in strings (a whole-string reference keeps the parameter's type)."""
    if isinstance(obj, str):
        m = re.fullmatch(r"\$\{(\w+)\}", obj)
        if m:
            if m.group(1) not in params:
                raise GrammarError(f"undefined parameter ${{{m.group(1)}}}")
            return params[m.group(1)]

        def rep(mm):
            if mm.group(1) not in params:
                raise GrammarError(f"undefined parameter ${{{mm.group(1)}}}")
            return str(params[mm.group(1)])
        return re.sub(r"\$\{(\w+)\}", rep, obj)
    if isinstance(obj, list):
        return [_substitute(x, params) for x in obj]
    if isinstance(obj, dict):
        return {k: _substitute(v, params) for k, v in obj.items()}
    return obj


@dataclass
class RuleDefinition:
    """A versioned, parameterised rule of a library.

    ``body`` is a rule specification (``rule:``), several (``rules:``, alternatives) or a
    ``preset:`` with its arguments; strings ``${p}`` are replaced by parameter values.
    """

    id: str
    version: str
    body: dict
    parameters: dict = field(default_factory=dict)  # name -> {default, doc}
    doc: str = ""
    inverse: Optional[str] = None  # id of the inverse rule; "self" for self-inverse rules
    provenance: dict = field(default_factory=dict)
    library: str = ""

    @property
    def hash(self) -> str:
        return definition_hash({"body": self.body, "parameters": self.parameters, "version": self.version})

    def resolve_params(self, params: Optional[dict]) -> dict:
        params = dict(params or {})
        unknown = set(params) - set(self.parameters)
        if unknown:
            raise GrammarError(f"rule {self.id}: unknown parameters {sorted(unknown)}")
        out = {}
        for name, pdef in self.parameters.items():
            pdef = pdef if isinstance(pdef, dict) else {"default": pdef}
            if name in params:
                out[name] = params[name]
            elif "default" in pdef:
                out[name] = pdef["default"]
            else:
                raise GrammarError(f"rule {self.id}: parameter {name!r} is required")
        return out

    def specs(self, params: Optional[dict] = None) -> list:
        """Concrete rule specifications (one per alternative) for these parameters."""
        from gg.config import PRESETS  # pylint: disable=import-outside-toplevel

        body = _substitute(copy.deepcopy(self.body), self.resolve_params(params))
        if "preset" in body:
            body = dict(body)
            name = body.pop("preset")
            if name not in PRESETS:
                raise GrammarError(f"rule {self.id}: unknown preset {name!r}")
            out = PRESETS[name](**body)
        elif "rules" in body:
            out = body["rules"]
        elif "rule" in body:
            out = body["rule"]
        else:
            raise GrammarError(f"rule {self.id}: needs rule, rules or preset")
        out = [dict(r) for r in (out if isinstance(out, list) else [out])]
        for k, r in enumerate(out):
            r.setdefault("name", self.id if len(out) == 1 else f"{self.id}[{k}]")
        return out


def load_library(path: str) -> dict:
    """Read a rule library file (``bundled:<name>`` for the libraries shipped with GG)."""
    if path.startswith("bundled:"):
        path = os.path.join(BUNDLED_LIBRARIES, path.split(":", 1)[1] + ".yaml")
    if not os.path.isfile(path):
        raise GrammarError(f"rule library not found: {path}")
    with open(path, encoding="utf-8") as f:
        data = yaml.safe_load(f) or {}
    data.setdefault("library", {}).setdefault("name", os.path.splitext(os.path.basename(path))[0])
    data["_path"] = path
    return data


def _definition(rid: str, spec: dict, library: str, lib_version: str) -> RuleDefinition:
    spec = dict(spec)
    meta = {k: spec.pop(k) for k in ("version", "doc", "parameters", "inverse", "provenance") if k in spec}
    body = spec if any(k in spec for k in ("rule", "rules", "preset")) else {"rule": spec}
    return RuleDefinition(rid, str(meta.get("version", lib_version)), body, meta.get("parameters") or {},
                          meta.get("doc", ""), meta.get("inverse"),
                          {"library": library, **(meta.get("provenance") or {})}, library)


# ----------------------------------------------------------------------------- steps
class Step:
    """Node of a composite transformation."""

    kind = "step"

    def run(self, atoms: Atoms, env: _Env, labels: dict) -> Outcome:
        raise NotImplementedError

    def children(self) -> list:
        return []

    def leaves(self):
        """Elementary rule steps (with repetition / references flattened)."""
        for c in self.children():
            yield from c.leaves()

    @property
    def needs_relax(self) -> bool:
        return any(c.needs_relax for c in self.children())

    def describe(self) -> dict:
        return {self.kind: [c.describe() for c in self.children()]}


class RuleStep(Step):
    """One elementary rule application (alternatives of a definition are tried in random order)."""

    kind = "rule"

    def __init__(self, definition: RuleDefinition, rules: list, params: dict, bind: Optional[dict] = None):
        self.definition, self.rules, self.params, self.bind = definition, rules, params, dict(bind or {})

    def leaves(self):
        yield self

    @property
    def needs_relax(self):
        return False

    def describe(self):
        out = {"rule": self.definition.id, "version": self.definition.version, "hash": self.definition.hash}
        if self.params:
            out["params"] = self.params
        if self.bind:
            out["bind"] = self.bind
        return out

    def candidate_matches(self, rule: Rule, atoms: Atoms, labels: dict, rng):
        """Matches of ``rule`` honouring ``bind`` (pattern label -> earlier label)."""
        matches, lazy = rule.matches(atoms, rng)
        it = islice(matches, rule.max_attempts) if lazy else (
            matches[k] for k in rng.permutation(len(matches)))
        need = {}
        for lab, earlier in self.bind.items():
            if earlier not in labels:
                raise TransformationError(f"{self.definition.id}: label {earlier!r} is not bound by an earlier step")
            found = index_of_ids(atoms, [labels[earlier]])
            if not found:
                raise TransformationError(f"{self.definition.id}: bound atom {earlier!r} no longer exists")
            need[lab] = found[0]
        for m in it:
            if all(m.get(lab) == idx for lab, idx in need.items()):
                yield m

    def run(self, atoms, env, labels):
        reasons = []
        order = env.rng.permutation(len(self.rules))
        for k in order:
            rule = self.rules[k]
            rule.site_cache.clear()
            for n_try, match in enumerate(self.candidate_matches(rule, atoms, labels, env.rng)):
                if n_try >= rule.max_attempts:
                    break
                if env.applications >= env.max_applications:
                    raise TransformationError(f"bound of {env.max_applications} rule applications reached")
                env.applications += 1
                try:
                    new, ch = rule.apply_traced(atoms, match, env.rng)
                except TransformationError as exc:
                    reasons.append(str(exc))
                    continue
                ids = ensure_ids(atoms)
                event = {"op": "rule", "rule": self.definition.id, "alternative": rule.name,
                         "version": self.definition.version, "hash": self.definition.hash,
                         "rule_hash": rule.hash, "params": self.params,
                         "match": {lab: int(ids[i]) for lab, i in match.items()},
                         "changed": ch["changed"], "removed": ch["removed"], "added": ch["added"],
                         "molecular": ch.get("molecular", []),
                         "composition_change": _delta(_counts(atoms), _counts(new))}
                touched = set(ch["changed"]) | set(ch["removed"]) | set(ch["added"])
                new_labels = dict(labels)
                new_labels.update(ch["labels"])
                new_labels.update({f"{self.definition.id}.{k2}": v for k2, v in ch["labels"].items()})
                return Outcome(new, [event], new_labels, touched)
        msg = "; ".join(dict.fromkeys(reasons))[:300] or "pattern not found"
        raise TransformationError(f"{self.definition.id}: {msg}")


class Sequence(Step):
    kind = "sequence"

    def __init__(self, steps):
        self.steps = steps

    def children(self):
        return self.steps

    def run(self, atoms, env, labels):
        out = Outcome(atoms, [], dict(labels), set())
        for s in self.steps:
            o = s.run(out.atoms, env, out.labels)
            out = Outcome(o.atoms, out.trace + o.trace, o.labels, out.touched | o.touched)
        return out


class Choice(Step):
    kind = "choice"

    def __init__(self, steps, weights=None):
        self.steps = steps
        w = np.asarray(weights if weights is not None else [1.0] * len(steps), float)
        if len(w) != len(steps) or (w < 0).any() or w.sum() <= 0:
            raise GrammarError("choice: weights must be non-negative, one per alternative")
        self.weights = w / w.sum()

    def children(self):
        return self.steps

    def run(self, atoms, env, labels):
        reasons = []
        nz = int((self.weights > 0).sum())
        for k in env.rng.choice(len(self.steps), size=nz, replace=False, p=self.weights):
            try:
                return self.steps[k].run(atoms, env, labels)
            except TransformationError as exc:
                reasons.append(str(exc))
        raise TransformationError("choice: no alternative applies (" + "; ".join(reasons)[:300] + ")")


class Conditional(Step):
    """``if`` condition: ``{pattern: ...}`` (a match exists), ``{composition: {min:, max:}}``,
    ``{select: <selection>, min: n, max: m}``; ``not: <condition>``; ``all`` / ``any`` lists."""

    kind = "if"

    def __init__(self, condition, then, else_, grammar):
        self.condition, self.then, self.else_, self.grammar = condition, then, else_, grammar
        self._patterns = {}

    def children(self):
        return [s for s in (self.then, self.else_) if s is not None]

    def describe(self):
        return {"if": self.condition, "then": self.then.describe(),
                "else": self.else_.describe() if self.else_ else None}

    def holds(self, atoms: Atoms, cond=None) -> bool:
        cond = self.condition if cond is None else cond
        if "not" in cond:
            return not self.holds(atoms, cond["not"])
        if "all" in cond:
            return all(self.holds(atoms, c) for c in cond["all"])
        if "any" in cond:
            return any(self.holds(atoms, c) for c in cond["any"])
        ctx = None
        ok = True
        if "pattern" in cond:
            key = repr(cond["pattern"])
            pat = self._patterns.setdefault(key, Pattern(cond["pattern"]))
            ctx = self.grammar.context(atoms)
            ok &= next(iter(pat.iter_matches(ctx)), None) is not None
        if "composition" in cond:
            c = _counts(atoms)
            ok &= all(c[e] >= v for e, v in (cond["composition"].get("min") or {}).items())
            ok &= all(c[e] <= v for e, v in (cond["composition"].get("max") or {}).items())
        if "select" in cond:
            ctx = ctx or self.grammar.context(atoms)
            n = len(ctx.indices(cond["select"]))
            ok &= cond.get("min", 1) <= n <= cond.get("max", 10 ** 9)
        return bool(ok)

    def run(self, atoms, env, labels):
        branch = self.then if self.holds(atoms) else self.else_
        if branch is None:
            return Outcome(atoms, [{"op": "skip", "reason": "condition false"}], dict(labels), set())
        return branch.run(atoms, env, labels)


class Parallel(Step):
    """Independent steps applied to disjoint atoms. A step conflicts if it touches, or its match
    uses, an atom touched by an earlier step; conflicting steps are redrawn up to ``attempts``."""

    kind = "parallel"

    def __init__(self, steps, attempts=10):
        self.steps, self.attempts = steps, int(attempts)

    def children(self):
        return self.steps

    def run(self, atoms, env, labels):
        out = Outcome(atoms, [], dict(labels), set())
        for s in self.steps:
            last = None
            for _ in range(self.attempts):
                o = s.run(out.atoms, env, out.labels)
                used = o.touched | {v for ev in o.trace for v in ev.get("match", {}).values()}
                clash = used & out.touched
                if not clash:
                    out = Outcome(o.atoms, out.trace + o.trace, o.labels, out.touched | o.touched)
                    break
                last = clash
            else:
                raise TransformationError(f"parallel: conflict on atoms {sorted(last)[:10]}")
        return out


class Repeat(Step):
    kind = "repeat"

    def __init__(self, step, max_count, min_count=1):
        if max_count is None or int(max_count) < 1:
            raise GrammarError("repeat needs max_count >= 1 (bounded execution)")
        self.step, self.max_count, self.min_count = step, int(max_count), int(min_count)
        if not 0 <= self.min_count <= self.max_count:
            raise GrammarError("repeat: need 0 <= min_count <= max_count")

    def children(self):
        return [self.step]

    def describe(self):
        return {"repeat": self.step.describe(), "min_count": self.min_count, "max_count": self.max_count}

    def run(self, atoms, env, labels):
        target = int(env.rng.integers(self.min_count, self.max_count + 1))
        out = Outcome(atoms, [], dict(labels), set())
        done = 0
        while done < target:
            try:
                o = self.step.run(out.atoms, env, out.labels)
            except TransformationError as exc:
                if done >= self.min_count:
                    break
                raise TransformationError(f"repeat: only {done} of {self.min_count} applications ({exc})") from exc
            out = Outcome(o.atoms, out.trace + o.trace, o.labels, out.touched | o.touched)
            done += 1
        return out


class Relax(Step):
    kind = "relax"

    @property
    def needs_relax(self):
        return True

    def describe(self):
        return {"relax": True}

    def run(self, atoms, env, labels):
        if env.relax is None:
            if env.defer_relax:
                return Outcome(atoms, [{"op": "relax", "status": "deferred"}], dict(labels), set())
            raise GrammarError("composite has a relax boundary but no relaxer was given")
        relaxed = env.relax(atoms)
        if relaxed is None:
            raise TransformationError("intermediate relaxation failed")
        ev = {"op": "relax", "status": "done", "composition_change": _delta(_counts(atoms), _counts(relaxed))}
        return Outcome(relaxed, [ev], dict(labels), set())


class Checked(Step):
    """Wrapper enforcing a composite's declared composition change / conservation laws."""

    def __init__(self, step, name, composition_change=None, conserve=None):
        self.step, self.name = step, name
        self.expected = {k: int(v) for k, v in (composition_change or {}).items()}
        self.conserve = list(conserve or [])
        self.kind = step.kind

    def children(self):
        return self.step.children()

    def leaves(self):
        yield from self.step.leaves()

    @property
    def needs_relax(self):
        return self.step.needs_relax

    def describe(self):
        d = self.step.describe()
        if self.expected:
            d["composition_change"] = self.expected
        if self.conserve:
            d["conserve"] = self.conserve
        return d

    def run(self, atoms, env, labels):
        out = self.step.run(atoms, env, labels)
        actual = _delta(_counts(atoms), _counts(out.atoms))
        if actual != out.composition_change:  # bookkeeping: trace must account for every change
            raise RuntimeError(f"{self.name}: composition accounting mismatch {actual} vs {out.composition_change}")
        if self.expected and actual != {k: v for k, v in self.expected.items() if v}:
            raise TransformationError(f"{self.name}: composition change {actual}, expected {self.expected}")
        bad = [e for e in self.conserve if actual.get(e, 0)]
        if bad:
            raise TransformationError(f"{self.name}: {bad} not conserved ({actual})")
        return out


# ----------------------------------------------------------------------------- grammar
class Grammar:
    """Rule definitions + composites (see module docstring).

    Args:
        config: mapping with ``libraries`` (paths or ``bundled:<name>``), ``rules`` (local rule
            definitions), ``composites``, ``selections`` and ``graph`` (connectivity policy), or
            the path of such a YAML file.
        base_dir: directory relative to which library paths are resolved.
        max_applications: bound on elementary rule applications per execution.
    """

    def __init__(self, config, base_dir: Optional[str] = None, named: Optional[dict] = None,
                 max_applications: int = 100):
        if isinstance(config, str):
            base_dir = base_dir or os.path.dirname(os.path.abspath(config))
            with open(config, encoding="utf-8") as f:
                config = yaml.safe_load(f) or {}
        config = dict(config or {})
        self.config = config
        self.base_dir = base_dir or os.getcwd()
        self.policy = ConnectivityPolicy.from_any(config.get("graph"))
        self.named = {**(config.get("selections") or {}), **(named or {})}
        self.max_applications = int(max_applications)
        self.definitions: dict = {}
        self.composites: dict = {}
        self.libraries: list = []
        for lib in config.get("libraries") or []:
            path = lib if lib.startswith("bundled:") or os.path.isabs(lib) else os.path.join(self.base_dir, lib)
            self._add_library(load_library(path))
        if config.get("rules") or config.get("composites"):
            self._add_library({"library": {"name": "local", "version": "0"}, "rules": config.get("rules") or {},
                               "composites": config.get("composites") or {}, "_path": "<config>"})
        self._steps = {}
        self._building = []
        for name in self.composites:
            self.step(name)  # validates every composite (unknown names, recursion, operators)

    def _add_library(self, data: dict):
        info = data.get("library", {})
        lname, lver = info.get("name", "library"), str(info.get("version", "0"))
        self.libraries.append({"name": lname, "version": lver, "path": data.get("_path"),
                               "hash": definition_hash({"rules": data.get("rules"), "composites": data.get("composites")})})
        self.named = {**(data.get("selections") or {}), **self.named}
        for rid, spec in (data.get("rules") or {}).items():
            if rid in self.definitions or rid in self.composites:
                raise GrammarError(f"duplicate definition {rid!r} (library {lname})")
            self.definitions[rid] = _definition(rid, spec, lname, lver)
        for cid, spec in (data.get("composites") or {}).items():
            if cid in self.definitions or cid in self.composites:
                raise GrammarError(f"duplicate definition {cid!r} (library {lname})")
            self.composites[cid] = spec

    # ------------------------------------------------------------------ building
    def context(self, atoms):
        from gg.selection import Context  # pylint: disable=import-outside-toplevel

        return Context(atoms, named=self.named, max_bond_ratio=self.policy.max_bond_ratio,
                       max_bond=self.policy.max_bond)

    def rule_step(self, rid: str, params=None, bind=None) -> RuleStep:
        if rid not in self.definitions:
            raise GrammarError(f"unknown rule {rid!r}")
        d = self.definitions[rid]
        resolved = d.resolve_params(params)
        try:
            rules = [Rule(s, self.named, self.policy.max_bond_ratio, self.policy.max_bond) for s in d.specs(params)]
        except (TypeError, ValueError) as exc:
            if isinstance(exc, GrammarError):
                raise
            raise GrammarError(f"rule {rid}: {exc}") from exc
        return RuleStep(d, rules, resolved, bind)

    def step(self, name: str, params=None) -> Step:
        """The executable step for a rule or composite name."""
        if name in self.definitions:
            return self.rule_step(name, params)
        if name not in self.composites:
            raise GrammarError(f"unknown rule or composite {name!r}")
        if params:
            raise GrammarError(f"composite {name!r} takes no params")
        if name in self._building:
            cycle = self._building[self._building.index(name):] + [name]
            raise GrammarError("recursive definition: " + " -> ".join(cycle))
        if name not in self._steps:
            self._building.append(name)
            try:
                self._steps[name] = self.build(self.composites[name], name)
            finally:
                self._building.pop()
        return self._steps[name]

    def build(self, spec, where: str = "") -> Step:
        """Step from a specification (module docstring); strings name rules or composites."""
        if isinstance(spec, str):
            return self.step(spec)
        if isinstance(spec, list):
            return Sequence([self.build(s, where) for s in spec])
        if not isinstance(spec, dict):
            raise GrammarError(f"{where}: cannot build a step from {spec!r}")
        ops = [k for k in spec if k in _OPS]
        unknown = set(spec) - set(_OPS) - set(_MODS)
        if unknown or len(ops) != 1:
            raise GrammarError(f"{where}: a step needs exactly one of {_OPS}; got keys {sorted(spec)}")
        op, arg = ops[0], spec[ops[0]]
        if op in ("rule", "use"):
            if spec.get("bind") and arg in self.definitions:
                step = self.rule_step(arg, spec.get("params"), spec.get("bind"))
            else:
                step = self.step(arg, spec.get("params"))
        elif op == "sequence":
            step = Sequence([self.build(s, where) for s in arg])
        elif op == "choice":
            step = Choice([self.build(s, where) for s in arg], spec.get("weights"))
        elif op == "parallel":
            step = Parallel([self.build(s, where) for s in arg], spec.get("attempts", 10))
        elif op == "repeat":
            if isinstance(arg, dict) and not any(k in arg for k in _OPS):
                raise GrammarError(f"{where}: repeat needs a step")
            inner = dict(arg) if isinstance(arg, dict) else {"use": arg}
            mx = inner.pop("max_count", spec.get("max_count"))
            mn = inner.pop("min_count", spec.get("min_count", 1))
            step = Repeat(self.build(inner, where), mx, mn)
        elif op == "inverse":
            step = self.inverse(arg)
        elif op == "relax":
            if not arg:
                raise GrammarError(f"{where}: 'relax: false' is not a step")
            step = Relax()
        else:  # if
            if "then" not in spec:
                raise GrammarError(f"{where}: 'if' needs 'then'")
            step = Conditional(arg, self.build(spec["then"], where),
                               self.build(spec["else"], where) if spec.get("else") is not None else None, self)
        if spec.get("composition_change") or spec.get("conserve"):
            step = Checked(step, where, spec.get("composition_change"), spec.get("conserve"))
        return step

    def inverse(self, name: str) -> Step:
        """The declared inverse of a rule: ``inverse: <id>`` or ``inverse: self`` (e.g. swaps)."""
        if name not in self.definitions:
            raise GrammarError(f"inverse: unknown rule {name!r} (inverses are defined for rules)")
        inv = self.definitions[name].inverse
        if inv is None:
            raise GrammarError(f"rule {name!r} declares no inverse")
        return self.step(name if inv == "self" else inv)

    # ------------------------------------------------------------------ inspection
    def names(self) -> list:
        return list(self.definitions) + list(self.composites)

    def hash_of(self, name: str) -> str:
        if name in self.definitions:
            return self.definitions[name].hash
        return definition_hash({"composite": self.composites[name],
                                "uses": sorted({(leaf.definition.id, leaf.definition.hash)
                                                for leaf in self.step(name).leaves()})})

    def version_of(self, name: str) -> str:
        return self.definitions[name].version if name in self.definitions else "composite"

    def describe(self, name: str) -> dict:
        if name in self.definitions:
            d = self.definitions[name]
            try:  # parameters without defaults: describe the template only
                step, specs = self.rule_step(name), d.specs()
                det = all(r.deterministic for r in step.rules)
            except GrammarError:
                specs, det = None, None
            return {"id": d.id, "kind": "rule", "version": d.version, "hash": d.hash, "library": d.library,
                    "doc": d.doc, "parameters": d.parameters, "inverse": d.inverse, "provenance": d.provenance,
                    "deterministic": det, "specification": specs, "template": d.body}
        st = self.step(name)
        return {"id": name, "kind": "composite", "hash": self.hash_of(name), "needs_relax": st.needs_relax,
                "rules": sorted({leaf.definition.id for leaf in st.leaves()}), "structure": st.describe()}

    def validate(self) -> list:
        """Problems found when instantiating every rule with its default parameters."""
        problems = []
        for rid, d in self.definitions.items():
            try:
                self.rule_step(rid)
            except GrammarError as exc:
                if "is required" not in str(exc):
                    problems.append(f"{rid}: {exc}")
            if d.inverse not in (None, "self") and d.inverse not in self.definitions:
                problems.append(f"{rid}: inverse {d.inverse!r} is not defined")
        return problems

    # ------------------------------------------------------------------ execution
    def apply(self, name_or_step, atoms: Atoms, rng=None, relax: Optional[Callable] = None,
              defer_relax: bool = False, params=None) -> Outcome:
        """Execute a rule / composite on ``atoms`` (never modified). Raises
        :class:`TransformationError` when it does not apply (nothing is changed)."""
        step = name_or_step if isinstance(name_or_step, Step) else self.step(name_or_step, params)
        rng = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
        ensure_ids(atoms)
        env = _Env(rng, relax, defer_relax, self.max_applications)
        out = step.run(atoms, env, {})
        expected = _delta(_counts(atoms), _counts(out.atoms))
        if expected != out.composition_change:
            raise RuntimeError(f"composition accounting mismatch {expected} vs {out.composition_change}")
        return out


class GrammarModifier(ParentModifier):
    """A grammar rule or composite as a regular GG modifier (GCBH, populations, policies).

    Composites with ``relax`` boundaries need ``relax`` (``atoms -> relaxed atoms``); GCBH relaxes
    the final candidate itself as for every modifier.
    """

    def __init__(self, grammar: Grammar, name: str, weight: float = 1.0, seed=None,
                 relax: Optional[Callable] = None, graph_filter: bool = True, params=None):
        super().__init__(weight, seed)
        self.grammar, self.name, self.relax = grammar, name, relax
        self.step = grammar.step(name, params)
        self.graph_filter = graph_filter
        self.last_proposal = None
        if self.step.needs_relax and relax is None:
            self.relax = None  # set later (e.g. by the caller that owns the calculator)

    def get_modified_atoms(self, atoms: Atoms):
        self.last_proposal = None
        if self.step.needs_relax and self.relax is None:
            raise GrammarError(f"{self.name}: composite needs a relaxer (relax boundaries)")
        out = self.grammar.apply(self.step, atoms, self.rng, relax=self.relax)
        first = next((ev for ev in out.trace if ev["op"] == "rule"), {})
        self.last_proposal = {"rule": self.name, "rule_hash": self.grammar.hash_of(self.name),
                              "match": first.get("match"), "trace": out.trace,
                              "composition_change": out.composition_change}
        return out.atoms
