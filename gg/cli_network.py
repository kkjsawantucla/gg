"""``gg grammar``, ``gg explore`` and ``gg network`` commands (thin wrappers over
:mod:`gg.transform.grammar`, :mod:`gg.explore`, :mod:`gg.network`, :mod:`gg.analysis`).

Exploration input (YAML)::

    structure: slab.extxyz
    calculator: emt                  # optional; without one the unrelaxed (combinatorial) space is explored
    fmax: 0.05
    stop_opt: 200
    graph: {max_bond_ratio: 1.2}     # connectivity policy (grammar, network and fingerprints)
    selections: {...}
    grammar:
      libraries: [bundled:adsorption, my_rules.yaml]
      rules: {...}
      composites: {...}
    network:
      database: configurations.sqlite
      equivalence: {method: periodic_graph_geometry, tol: 0.2}
    exploration:
      run: explore
      strategy: best_first           # bfs | dfs | best_first | energy | grand_potential
      seed: 42
      rules: [oxidation]             # default: every rule definition
      max_depth: 5
      max_states: 1000
      max_candidates_per_rule: 20
      composition: {max: {O: 4}}
      chemical_potential: {O: -4.9}  # for grand_potential ordering
    compute:
      max_force_evaluations: 10000
      max_walltime: 3600
"""

import csv
import html
import json
import os

import yaml

_EXPLORE_TOP = {"structure", "calculator", "fmax", "stop_opt", "graph", "selections", "grammar", "network",
                "exploration", "compute"}
_EXPLORATION = {"run", "strategy", "seed", "rules", "max_depth", "max_states", "max_events",
                "max_candidates_per_rule", "max_matches", "samples_per_match", "composition", "target",
                "stop_on_target", "chemical_potential", "substrate_elements", "relax_initial"}


def _cli():
    from gg import cli  # pylint: disable=import-outside-toplevel

    return cli


def _load_yaml(path):
    if not os.path.isfile(path):
        raise _cli().CliError(f"file not found: {path}")
    with open(path, encoding="utf-8") as f:
        data = yaml.safe_load(f) or {}
    if not isinstance(data, dict):
        raise _cli().CliError(f"{path}: must be a mapping")
    return data


# ============================================================================ grammar
def _grammar(path):
    from gg.transform.grammar import Grammar  # pylint: disable=import-outside-toplevel

    data = _load_yaml(path)
    spec = data.get("grammar", data)
    if "graph" in data and "graph" not in spec:
        spec = {**spec, "graph": data["graph"]}
    if "selections" in data and "selections" not in spec:
        spec = {**spec, "selections": data["selections"]}
    return Grammar(spec, base_dir=os.path.dirname(os.path.abspath(path)))


def cmd_grammar(args):
    cli = _cli()
    from gg.transform.grammar import GrammarError  # pylint: disable=import-outside-toplevel

    try:
        g = _grammar(args.file)
    except GrammarError as exc:
        if args.action == "validate":
            cli._out(args, {"file": args.file, "ok": False, "errors": [str(exc)]}, f"{args.file}: error: {exc}")
            return 1
        raise cli.CliError(str(exc)) from exc
    if args.action == "validate":
        problems = g.validate()
        data = {"file": args.file, "ok": not problems, "errors": problems, "rules": len(g.definitions),
                "composites": len(g.composites), "libraries": g.libraries}
        text = "\n".join([f"{args.file}: {'OK' if not problems else 'errors'} ({len(g.definitions)} rules, "
                          f"{len(g.composites)} composites, {len(g.libraries)} libraries)"] + [f"  error: {p}" for p in problems])
        cli._out(args, data, text)
        return 0 if not problems else 1
    if args.action == "list":
        rows = [{"name": n, "kind": "rule", "version": d.version, "library": d.library, "hash": d.hash,
                 "inverse": d.inverse, "doc": d.doc} for n, d in g.definitions.items()]
        rows += [{"name": n, "kind": "composite", "hash": g.hash_of(n), "needs_relax": g.step(n).needs_relax}
                 for n in g.composites]
        text = "\n".join(f"{r['kind']:9s} {r['name']:28s} {r.get('version') or '':6s} {r['hash']}  "
                         f"{(r.get('doc') or '')[:60]}" for r in rows)
        cli._out(args, rows, text)
        return 0
    if args.action == "inspect":
        names = args.name or g.names()
        data = [g.describe(n) for n in names]
        cli._out(args, data, yaml.safe_dump(data, sort_keys=False, default_flow_style=None))
        return 0
    # preview
    if not args.structure:
        raise cli.CliError("preview needs --structure")
    import numpy as np  # pylint: disable=import-outside-toplevel
    from gg.diff import graph_diff  # pylint: disable=import-outside-toplevel
    from gg.selection import ensure_ids  # pylint: disable=import-outside-toplevel
    from gg.transform.engine import TransformationError  # pylint: disable=import-outside-toplevel

    atoms = cli._read(args.structure)
    ensure_ids(atoms)
    rng = np.random.default_rng(args.seed)
    rows, images = [], []
    for name in args.name or g.names():
        for k in range(args.count):
            try:
                out = g.apply(name, atoms, rng, defer_relax=True, params=None)
            except TransformationError as exc:
                rows.append({"name": name, "attempt": k, "status": "rejected", "reason": str(exc)[:300]})
                continue
            except Exception as exc:  # pylint: disable=broad-except  (e.g. required parameters)
                rows.append({"name": name, "attempt": k, "status": "error", "reason": str(exc)[:300]})
                break
            d = graph_diff(atoms, out.atoms, policy=g.policy)
            rows.append({"name": name, "attempt": k, "status": "valid", "formula": out.atoms.get_chemical_formula(),
                         "rules": out.rules, "composition_change": out.composition_change,
                         "relax_boundaries": out.relax_boundaries, "diff": d.summary()})
            out.atoms.info["gg_rule"] = name
            images.append(out.atoms)
    if args.output and images:
        cli._write(args.output, images)
    text = "\n".join(f"{r['name']:24s} #{r['attempt']} {r['status']:8s} " +
                     (f"{r['formula']} {r['diff']}" if r["status"] == "valid" else r["reason"]) for r in rows)
    cli._out(args, rows, text)
    return 0


# ============================================================================ explore
def _explorer(path, resume: bool):
    cli = _cli()
    from gg.budget import ASEEvaluator, Budget  # pylint: disable=import-outside-toplevel
    from gg.calculators import make_calculator, normalize  # pylint: disable=import-outside-toplevel
    from gg.explore import Explorer  # pylint: disable=import-outside-toplevel
    from gg.network import Network  # pylint: disable=import-outside-toplevel
    from gg.transform.grammar import Grammar  # pylint: disable=import-outside-toplevel

    cfg = _load_yaml(path)
    base = os.path.dirname(os.path.abspath(path))
    unknown = set(cfg) - _EXPLORE_TOP
    if unknown:
        raise cli.CliError(f"{path}: unknown keys {sorted(unknown)}; known: {sorted(_EXPLORE_TOP)}")
    ex_cfg = dict(cfg.get("exploration") or {})
    unknown = set(ex_cfg) - _EXPLORATION
    if unknown:
        raise cli.CliError(f"{path}: unknown exploration keys {sorted(unknown)}; known: {sorted(_EXPLORATION)}")
    gspec = {"graph": cfg.get("graph") or {}, "selections": cfg.get("selections") or {}, **(cfg.get("grammar") or {})}
    grammar = Grammar(gspec, base_dir=base)
    net_cfg = cfg.get("network") or {}
    net_cfg = {"database": net_cfg} if isinstance(net_cfg, str) else dict(net_cfg)
    db = os.path.join(base, net_cfg.get("database", "configurations.sqlite"))
    run = str(ex_cfg.pop("run", "explore"))
    if not resume and os.path.exists(db):
        probe = Network(db, readonly=True)
        known = {r["id"] for r in probe.runs()}
        probe.close()
        if run in known:
            raise cli.CliError(f"run {run!r} already exists in {db}; use 'gg explore resume {path}'")
    if resume and not os.path.exists(db):
        raise cli.CliError(f"nothing to resume: {db} does not exist")
    net = Network(db, policy=grammar.policy, equivalence=net_cfg.get("equivalence"))
    evaluator = None
    if cfg.get("calculator"):
        spec = normalize(cfg["calculator"])
        if "script" in spec:
            raise cli.CliError("exploration needs an in-process calculator (not a script)")
        evaluator = ASEEvaluator(lambda: make_calculator(spec), name=str(spec["name"]),
                                 fmax=float(cfg.get("fmax", 0.05)), steps=int(cfg.get("stop_opt", 200)))
    budget = Budget.from_config(cfg.get("compute"))
    relax_initial = ex_cfg.pop("relax_initial", True)
    mu = ex_cfg.pop("chemical_potential", None)
    fixed = ex_cfg.pop("substrate_elements", None)
    ex = Explorer(net, grammar, evaluator=evaluator, run=run, budget=budget, mu=mu, fixed_elements=fixed, **ex_cfg)
    if not resume:
        if not cfg.get("structure"):
            raise cli.CliError(f"{path}: 'structure' is required")
        ex.add_initial(cli._read(os.path.join(base, cfg["structure"])), relax=relax_initial and evaluator is not None)
    return ex, net


def cmd_explore(args):
    cli = _cli()
    words = list(args.args)
    resume = bool(words) and words[0] == "resume"
    if resume:
        words = words[1:]
    if len(words) != 1:
        raise cli.CliError("usage: gg explore [resume] input.yaml")
    ex, net = _explorer(words[0], resume)
    rep = ex.run(max_expansions=args.max_expansions)
    data = rep.to_dict()
    data["states"] = len(net)
    data["database"] = net.path
    status = "complete (finite space exactly enumerated)" if rep.complete else (
        f"stopped: {rep.stopped}" if rep.stopped else "finished (sampled or truncated: not exhaustive)")
    text = (f"exploration {rep.run}: {status}\n  states {len(net)}, expanded {rep.expanded}, candidates "
            f"{rep.candidates}, new {rep.new_states}, duplicates {rep.duplicates}, cache hits {rep.cache_hits}, "
            f"failures {rep.failures}, open frontier {rep.open_frontier}")
    if rep.truncated:
        text += f"\n  truncated: {rep.truncated}"
    used = rep.budget.get("used", {})
    text += f"\n  force evaluations {used.get('force_evaluations', 0)}, walltime {rep.budget.get('walltime', 0):.1f} s"
    net.close()
    cli._out(args, data, text)
    return 0


# ============================================================================ network
def _net(path):
    from gg.network import Network  # pylint: disable=import-outside-toplevel

    if not os.path.isfile(path):
        raise _cli().CliError(f"no network database {path}")
    return Network(path, readonly=True)


def _mu(text):
    if text is None:
        return None
    mu = _cli()._yaml_arg(text)
    if not isinstance(mu, dict):
        raise _cli().CliError("--mu must be a mapping, e.g. '{O: -4.9}'")
    return mu


def _states(net, args):
    from gg.thermo import rank  # pylint: disable=import-outside-toplevel

    mu = _mu(getattr(args, "mu", None))
    if getattr(args, "lowest", None) or mu:
        rows = rank(net, mu, calculator=getattr(args, "calculator", None), formula=getattr(args, "formula", None))
        if args.lowest:
            rows = rows[: args.lowest]
        out = []
        for r in rows:
            st = net.state(r["id"])
            out.append({**st, "omega": r["omega"]})
        return out
    where, params = [], []
    if getattr(args, "formula", None):
        where.append("formula=?")
        params.append(args.formula)
    if getattr(args, "minima", False):
        where.append("is_minimum=1")
    return net.states("WHERE " + " AND ".join(where) if where else "", params)


def _write_html(path, net, info, states, events):
    rows = "".join(f"<tr><td>{s['id']}</td><td>{html.escape(s['formula'])}</td><td>{s.get('energy')}</td>"
                   f"<td>{s.get('omega', '')}</td><td>{s['n_discoveries']}</td><td>{'min' if s['is_minimum'] else ''}"
                   f"{' cand' if s['is_candidate'] else ''}</td></tr>" for s in states)
    erows = "".join(f"<tr><td>{e['id']}</td><td>{e['kind']}</td><td>{e['parent']}</td><td>{e['candidate']}</td>"
                    f"<td>{e['product']}</td><td>{html.escape(str(e['rule']))}</td><td>{e['accepted']}</td>"
                    f"<td>{html.escape(str(e['message'] or e['relax_status'] or ''))}</td></tr>" for e in events)
    doc = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>GG network report</title>
<style>body{{font-family:sans-serif;margin:2em}}table{{border-collapse:collapse}}td,th{{border:1px solid #ccc;padding:2px 6px}}</style>
</head><body><h1>Configuration-space network</h1><pre>{html.escape(json.dumps(info, indent=1, default=str))}</pre>
<p>Events are observed proposal relationships, not validated reaction pathways.</p>
<h2>States</h2><table><tr><th>id</th><th>formula</th><th>E</th><th>&Omega;</th><th>discoveries</th><th>role</th></tr>{rows}</table>
<h2>Events</h2><table><tr><th>id</th><th>kind</th><th>parent</th><th>candidate</th><th>product</th><th>rule</th><th>accepted</th><th>note</th></tr>{erows}</table>
</body></html>"""
    with open(path, "w", encoding="utf-8") as f:
        f.write(doc)


def cmd_network(args):  # pylint: disable=too-many-branches,too-many-statements
    cli = _cli()
    import gg.analysis as an  # pylint: disable=import-outside-toplevel

    net = _net(args.database)
    act = args.action
    if act == "info":
        data = an.summary(net)
        data["rules"] = an.rule_statistics(net)
        data["components"] = len(an.components(net))
        data["composition"] = an.composition_coverage(net)
        lines = [f"{k}: {v}" for k, v in data.items() if k not in ("rules", "composition")]
        lines += [f"  rule {r['rule']}: " + ", ".join(f"{k}={v}" for k, v in r.items() if k != "rule") for r in data["rules"]]
        cli._out(args, data, "\n".join(lines))
    elif act == "states":
        rows = _states(net, args)
        text = "\n".join(f"{s['id']:6d} {s['formula']:16s} E={s['energy']!s:22s} "
                         f"{'Ω=' + format(s['omega'], '.4f') if 'omega' in s else ''} x{s['n_discoveries']} "
                         f"{'minimum' if s['is_minimum'] else 'candidate'}" for s in rows)
        cli._out(args, rows, text or "no states")
    elif act == "transitions":
        where, params = [], []
        if args.rule:
            where.append("rule=?")
            params.append(args.rule)
        if args.kind:
            where.append("kind=?")
            params.append(args.kind)
        if args.state is not None:
            where.append("(parent=? OR product=? OR candidate=?)")
            params += [args.state] * 3
        evs = net.events(("WHERE " + " AND ".join(where)) if where else "", params)[-args.limit:]
        if not args.full:
            for e in evs:
                for k in ("diff_candidate", "diff_product", "trace", "mapping"):
                    e.pop(k, None)
        text = "\n".join(f"{e['id']:6d} {e['kind']:14s} {e['parent']!s:>5} -> {e['candidate']!s:>5} -> "
                         f"{e['product']!s:>5} {e['rule']!s:24s} acc={e['accepted']} {e['message'] or ''}" for e in evs)
        cli._out(args, evs, text or "no events")
    elif act == "trace":
        if args.state is None:
            raise cli.CliError("trace needs --state ID")
        chain = an.trace(net, args.state)
        text = "\n".join(f"event {c['id']}: {c['parent']} --{c['rule']}--> {c['candidate']} -> {c['product']} "
                         f"(run {c['run']}, walker {c['walker']}, step {c['step']})" for c in chain)
        cli._out(args, chain, text or f"state {args.state}: no recorded origin")
    elif act == "query":
        if args.motif:
            res = an.motif_query(net, cli._yaml_arg(args.motif), minima_only=args.minima)
        else:
            res = [{"id": s["id"], "formula": s["formula"], "energy": s["energy"]} for s in _states(net, args)]
        cli._out(args, res, "\n".join(f"{r['id']:6d} {r['formula']} " + (f"matches={r['matches']}" if "matches" in r else
                                                                         f"E={r.get('energy')}") for r in res) or "no match")
    elif act == "check":
        writable = __import__("gg.network", fromlist=["Network"]).Network(args.database)
        problems = writable.check()
        writable.close()
        cli._out(args, {"database": args.database, "ok": not problems, "problems": problems},
                 "OK" if not problems else "\n".join(problems))
        return 0 if not problems else 1
    elif act == "export":
        if not args.output:
            raise cli.CliError("export needs -o/--output")
        out = args.output
        low = out.lower()
        states = _states(net, args)
        if low.endswith(".graphml"):
            import networkx as nx  # pylint: disable=import-outside-toplevel

            g = net.to_networkx(include_failures=True)
            for _, d in g.nodes(data=True):
                for k, v in list(d.items()):
                    if v is None:
                        d[k] = ""
            for _, _, d in g.edges(data=True):
                for k, v in list(d.items()):
                    d[k] = "" if v is None else (v if isinstance(v, (int, float, str)) else str(v))
            nx.write_graphml(g, out)
        elif low.endswith(".csv"):
            if args.what == "transitions":
                evs = net.events()
                cols = ["id", "kind", "parent", "candidate", "product", "rule", "rule_version", "rule_hash", "accepted",
                        "energy", "omega", "relax_status", "correspondence", "run", "walker", "step", "message"]
                rows = [{c: e.get(c) for c in cols} for e in evs]
            else:
                cols = ["id", "formula", "natoms", "energy", "omega", "is_minimum", "is_candidate", "n_discoveries",
                        "fingerprint", "first_run", "first_walker"]
                rows = [{c: s.get(c) for c in cols} for s in states]
            with open(out, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=cols)
                w.writeheader()
                w.writerows(rows)
        elif low.endswith(".json") or low.endswith(".jsonl"):
            data = net.events() if args.what == "transitions" else states
            with open(out, "w", encoding="utf-8") as f:
                json.dump(data, f, default=cli._json_default, indent=1)
        elif low.endswith(".html"):
            _write_html(out, net, an.summary(net), states, net.events())
        else:  # structures (extxyz, traj, ...)
            images = []
            for s in states:
                a = net.structure(s["id"])
                a.info.update({"gg_state": s["id"], "energy": s.get("energy"), "formula": s["formula"]})
                if s.get("omega") is not None:
                    a.info["omega"] = s["omega"]
                for k in [k for k, v in a.info.items() if v is None]:
                    del a.info[k]
                images.append(a)
            if not images:
                raise cli.CliError("no states to export")
            cli._write(out, images, args.format)
        cli._out(args, {"output": out, "states": len(states)}, f"wrote {out}")
    net.close()
    return 0


def register(add, jsonflag):
    """Add the commands to the ``gg`` parser (called by :func:`gg.cli.build_parser`)."""
    sp = add("grammar", cmd_grammar, "validate, list, inspect or preview a transformation grammar",
             epilog="examples:\n  gg grammar validate grammar.yaml\n  gg grammar list grammar.yaml\n"
                    "  gg grammar inspect grammar.yaml --name oxidation\n"
                    "  gg grammar preview grammar.yaml --structure slab.xyz --count 5 -o cand.extxyz")
    sp.add_argument("action", choices=["validate", "list", "inspect", "preview"])
    sp.add_argument("file", help="grammar YAML (libraries/rules/composites, or a file with a grammar: block)")
    sp.add_argument("--name", nargs="*", help="rules / composites (default: all)")
    sp.add_argument("--structure")
    sp.add_argument("--count", type=int, default=3)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("-o", "--output")
    jsonflag(sp)

    sp = add("explore", cmd_explore, "bounded configuration-space exploration into a network database",
             epilog="usage: gg explore input.yaml | gg explore resume input.yaml")
    sp.add_argument("args", nargs="+", metavar="[resume] input.yaml")
    sp.add_argument("--max-expansions", type=int, help="stop after this many state expansions (resumable)")
    jsonflag(sp)

    sp = add("network", cmd_network, "inspect, query, check and export a configuration-space network",
             epilog="actions: info states transitions trace query export check")
    sp.add_argument("action", choices=["info", "states", "transitions", "trace", "query", "export", "check"])
    sp.add_argument("database")
    sp.add_argument("--state", type=int, help="state id (trace / transitions)")
    sp.add_argument("--formula")
    sp.add_argument("--minima", action="store_true", help="only relaxed minima")
    sp.add_argument("--lowest", type=int, help="the N lowest Omega (or E)")
    sp.add_argument("--mu", help="chemical potentials (YAML mapping) for Omega ranking")
    sp.add_argument("--calculator", help="energy source (needed if several calculators were used)")
    sp.add_argument("--rule")
    sp.add_argument("--kind", choices=["transformation", "failure", "relaxation", "discovery"])
    sp.add_argument("--limit", type=int, default=200)
    sp.add_argument("--full", action="store_true", help="include diffs and traces in transitions")
    sp.add_argument("--motif", help="pattern (YAML) for 'query', e.g. '{atoms: {A: {element: O}, B: {element: H}}, bonds: [[A, B]]}'")
    sp.add_argument("--what", choices=["states", "transitions"], default="states", help="CSV/JSON export content")
    sp.add_argument("-o", "--output", help=".extxyz/.traj (structures), .csv, .json, .graphml, .html")
    sp.add_argument("--format")
    jsonflag(sp)
