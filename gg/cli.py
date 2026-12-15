"""``gg`` command line interface.

Every command is a thin wrapper over the Python API (``gg.validate``, ``gg.prepare``,
``gg.preview``, ``gg.gcbh``, ``gg.archive``, ``gg.phase_diag``; grammar / explore / network commands
in :mod:`gg.cli_network`); nothing here implements
functionality of its own. Everything runs offline.

Exit codes: 0 success, 1 invalid input (configuration errors, missing files, nothing to do),
2 usage error (argparse), 3 run-time failure.
"""

import argparse
import json
import os
import sys
from collections import Counter
from typing import Optional

import numpy as np
import yaml

EXAMPLES = """
examples:
  gg init my_run                         # template input.yaml + transformations.yaml
  gg validate input.yaml                 # check configuration (and the files it references)
  gg generate slab Cu.cif --miller 1 1 1 --layers 4 --size 3 3 --fix 2 -o slab.extxyz
  gg sites slab.extxyz --unique -o sites.extxyz
  gg preview transformations.yaml --structure slab.extxyz --count 5 --seed 42 -o candidates.extxyz
  gg run input.yaml --steps 20           # structure and calculator from input.yaml or options
  gg status                              # progress of the run in the current directory
  gg export -o minima.extxyz --lowest 10
  gg report -o report.html
  gg grammar validate grammar.yaml       # rule libraries + composites
  gg grammar preview grammar.yaml --structure slab.extxyz --count 3
  gg explore explore.yaml                # bounded exploration into a network database
  gg explore resume explore.yaml
  gg network info configurations.sqlite
  gg network states configurations.sqlite --lowest 10 --mu '{O: -4.9}'
  gg network export configurations.sqlite -o network.graphml
"""


class CliError(Exception):
    """User-facing error (exit code 1)."""


# ============================================================================ helpers
def _out(args, data, text: str):
    if getattr(args, "json", False):
        print(json.dumps(data, indent=2, default=_json_default))
    else:
        print(text)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def _yaml_arg(text: Optional[str]):
    """A selection given on the command line as YAML (``'{tag: 1}'``, ``substrate``, ...)."""
    if text is None:
        return None
    try:
        return yaml.safe_load(text)
    except yaml.YAMLError as exc:
        raise CliError(f"cannot parse {text!r} as YAML: {exc}") from exc


def _read(path):
    from gg.prepare import read_structure  # pylint: disable=import-outside-toplevel

    if not os.path.isfile(path):
        raise CliError(f"structure file not found: {path}")
    try:
        return read_structure(path)
    except Exception as exc:  # pylint: disable=broad-except
        raise CliError(f"cannot read {path}: {exc}") from exc


def _write(path, images, fmt=None):
    from ase.io import write  # pylint: disable=import-outside-toplevel

    if fmt is None and path.lower().endswith((".vasp", "poscar", "contcar")):
        fmt = "vasp"
    if fmt == "vasp" and isinstance(images, list):
        if len(images) != 1:
            raise CliError("VASP files hold one structure; use .extxyz or .traj for several")
        images = images[0]
    if fmt == "vasp":
        lost = [k for k in images.arrays if k not in ("numbers", "positions")]
        if images.get_tags().any():
            lost.append("tags")
        if lost:
            print(f"note: {path}: VASP files do not store {sorted(set(lost))}; selections based on them "
                  "(e.g. tag) will not work on this file. Use .extxyz to keep them.", file=sys.stderr)
    write(path, images, format=fmt)


# ============================================================================ init
_INPUT_TEMPLATE = """\
# GG run input (see docs: configuration reference). Validate with: gg validate input.yaml
structure: {structure}           # initial structure (any ASE format)
calculator: emt                  # emt | lj | {{name: "module:factory", kwargs: {{}}}} | {{script: opt.sh}}
temp: 1500                       # Metropolis temperature (K), adapted during the run
seed: 1                          # reproducible and restartable
stop_steps: 50                   # stop after this many steps without improvement
stop_opt: 200                    # max optimizer steps per relaxation
fmax: 0.05
max_bond_ratio: 1.2              # uniqueness graph: d <= 1.2 (r_i + r_j)
max_bond: 0
substrate_elements: [Cu]         # never exchanged with a reservoir
chemical_potential: {{O: -4.6}}  # eV per formula unit of each reservoir species
modifiers: transformations.yaml
"""

_TRANSFORM_TEMPLATE = """\
# Structure transformations (see docs: transformations). Preview with:
#   gg preview transformations.yaml --structure {structure} --count 5
graph: {{max_bond_ratio: 1.2}}
selections:
  substrate: {{tag: {{min: 1}}}}     # slab atoms (gg generate slab tags layers 1, 2, ...)
  adsorbate: {{not: substrate}}
  top: {{surface: substrate}}
modifiers:
  add_O:                         # grand canonical: insert O on a surface site
    rule:
      actions: [{{add: {{element: O, to: {{type: adsorption, surface: top}}}}}}]
  remove_O: {{preset: vacancy, element: O, select: adsorbate}}
  O_hop: {{preset: atom_hop, element: O, select: adsorbate}}
"""


def cmd_init(args):
    os.makedirs(args.directory, exist_ok=True)
    files = {"input.yaml": _INPUT_TEMPLATE, "transformations.yaml": _TRANSFORM_TEMPLATE}
    written = []
    for name, template in files.items():
        path = os.path.join(args.directory, name)
        if os.path.exists(path) and not args.force:
            raise CliError(f"{path} exists (use --force to overwrite)")
        with open(path, "w", encoding="utf-8") as f:
            f.write(template.format(structure=args.structure))
        written.append(path)
    _out(args, {"written": written}, "\n".join(f"wrote {p}" for p in written)
         + "\nnext: edit them, then `gg validate input.yaml` and `gg preview transformations.yaml "
         f"--structure {args.structure}`")
    return 0


# ============================================================================ validate
def cmd_validate(args):
    from gg.validate import validate_file  # pylint: disable=import-outside-toplevel

    results, ok = {}, True
    for path in args.files:
        report = validate_file(path)
        bad = report.errors + (report.warnings if args.strict else [])
        ok &= not bad
        results[path] = report.to_dict()
        if not args.json:
            print(f"{path}: {'ok' if not bad else 'INVALID'}")
            for issue in report.issues:
                print(f"  {issue}")
    if args.json:
        print(json.dumps(results, indent=2))
    return 0 if ok else 1


# ============================================================================ run / resume
def _load_input(path):
    from gg.validate import validate_run_config  # pylint: disable=import-outside-toplevel

    if not os.path.isfile(path):
        raise CliError(f"input file not found: {path}")
    report = validate_run_config(path)
    for issue in report.issues:
        print(f"  {issue}", file=sys.stderr)
    if not report.ok:
        raise CliError(f"{path} is invalid (see above)")
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def _run(args, restart: bool):
    from gg.calculators import make_calculator, normalize  # pylint: disable=import-outside-toplevel

    cfg = _load_input(args.input)
    base = os.path.dirname(os.path.abspath(args.input))
    calc_spec = normalize(args.calculator if args.calculator else cfg.get("calculator"))
    if not calc_spec:
        raise CliError("no calculator: set 'calculator:' in the input or pass --calculator (e.g. emt)")
    structure = args.structure or cfg.get("structure")
    checkpoint = os.path.join(args.workdir or base, "current_status.pkl")
    if structure is None and not (restart and os.path.isfile(checkpoint)):
        raise CliError("no structure: set 'structure:' in the input or pass --structure")
    if restart and not os.path.isfile(checkpoint):
        raise CliError(f"nothing to resume: {checkpoint} not found")
    if structure is not None:
        atoms = _read(structure if os.path.isabs(structure) or os.path.isfile(structure)
                      else os.path.join(base, structure))
    else:  # resume: the checkpoint holds the current structure; any structure works as placeholder
        import pickle  # pylint: disable=import-outside-toplevel
        with open(checkpoint, "rb") as f:
            atoms = pickle.load(f)["atoms"]
    input_path = os.path.abspath(args.input)
    workdir = os.path.abspath(args.workdir or base)
    os.makedirs(workdir, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(workdir)
    try:
        if "script" in calc_spec:
            from ase.calculators.singlepoint import SinglePointCalculator  # pylint: disable=import-outside-toplevel
            from gg.gcbh import GcbhFlexOpt  # pylint: disable=import-outside-toplevel
            for f in [calc_spec["script"]] + list(calc_spec["files"]):
                src = os.path.join(base, f)
                if os.path.abspath(src) != os.path.abspath(f):
                    import shutil  # pylint: disable=import-outside-toplevel
                    shutil.copy(src, f)
            atoms.calc = SinglePointCalculator(atoms, energy=0.0)
            search = GcbhFlexOpt(atoms, config_file=input_path, restart=restart,
                                 optimizer_file=calc_spec["script"], copied_files=list(calc_spec["files"]))
        else:
            from gg.gcbh import Gcbh  # pylint: disable=import-outside-toplevel
            atoms.calc = make_calculator(calc_spec)
            search = Gcbh(atoms, config_file=input_path, restart=restart)
        if not search.structure_modifiers:
            raise CliError("no modifiers configured ('modifiers:' in the input)")
        try:
            search.run(steps=args.steps)
        except RuntimeError as exc:  # Gcbh.run gives up after maximum_trial invalid/visited proposals
            if "does not find a good structure" not in str(exc):
                raise
            print(f"stopped early: {exc} (all modifiers exhausted or every proposal already visited; "
                  "see gcbh.log)", file=sys.stderr)
        print(f"finished {search.c['nsteps']} steps; lowest grand potential {search.c['fe_min']:.4f} eV; "
              f"{len(search.archive)} archived structures in {workdir}")
    finally:
        os.chdir(cwd)
    return 0


def cmd_run(args):
    return _run(args, restart=args.restart)


def cmd_resume(args):
    return _run(args, restart=True)


# ============================================================================ status / export / report
def _archive(path):
    from gg.archive import MinimaArchive  # pylint: disable=import-outside-toplevel

    base = path[:-6] if path.endswith(".jsonl") else path
    if os.path.isdir(base):
        base = os.path.join(base, "minima")
    if not os.path.isfile(base + ".jsonl"):
        raise CliError(f"no minima archive at {base}.jsonl (run directory?)")
    return MinimaArchive.open_readonly(base)


def _minima(archive, kind="minimum", lowest=None, unique=False):
    recs = [r for r in archive.records if r.get("omega") is not None and (kind == "all" or r.get("kind") == kind
                                                                           or (kind == "minimum" and r.get("kind") == "initial"))]
    recs.sort(key=lambda r: r["omega"])
    if unique:
        seen, out = set(), []
        for r in recs:
            key = (r["formula"], json.dumps(r.get("fp"), default=str)) if r.get("fp") is not None else r["id"]
            if key in seen or r.get("new_minimum") is False:
                continue
            seen.add(key)
            out.append(r)
        recs = out
    return recs[:lowest] if lowest else recs


def _status_data(directory):
    import pickle  # pylint: disable=import-outside-toplevel

    data = {"directory": os.path.abspath(directory)}
    ckpt = os.path.join(directory, "current_status.pkl")
    if os.path.isfile(ckpt):
        with open(ckpt, "rb") as f:
            payload = pickle.load(f)
        st = payload.get("state", {})
        data.update({k: st.get(k) for k in ("nsteps", "fe", "fe_min", "temp", "no_impr_step", "n_relax",
                                              "n_failed", "n_prefiltered", "seed", "mod_weights")})
        data["current_formula"] = payload["atoms"].get_chemical_formula()
    if os.path.isfile(os.path.join(directory, "minima.jsonl")):
        arch = _archive(os.path.join(directory, "minima"))
        recs = _minima(arch, "all")
        data["archive"] = {"records": len(arch.records), "with_energy": len(recs),
                           "compositions": dict(Counter(r["formula"] for r in recs)),
                           "lowest": [{k: r.get(k) for k in ("id", "step", "formula", "omega", "energy", "modifier")}
                                      for r in recs[:5]]}
        mods = Counter(r.get("modifier") for r in arch.records if r.get("modifier"))
        acc = Counter(r.get("modifier") for r in arch.records if r.get("modifier") and r.get("accepted"))
        data["modifiers"] = {m: {"proposed_and_relaxed": n, "accepted": acc[m]} for m, n in mods.items()}
    if len(data) == 1:
        raise CliError(f"no GG run in {directory} (no current_status.pkl / minima.jsonl)")
    return data


def cmd_status(args):
    data = _status_data(args.directory)
    lines = [f"run: {data['directory']}"]
    if "nsteps" in data:
        lines.append(f"steps: {data['nsteps']}  current Omega: {data['fe']}  lowest Omega: {data['fe_min']}  "
                     f"T: {data['temp']:.0f} K  steps without improvement: {data['no_impr_step']}")
        lines.append(f"relaxations: {data['n_relax']}  failed: {data['n_failed']}  prefiltered: {data['n_prefiltered']}")
    if "archive" in data:
        a = data["archive"]
        lines.append(f"archive: {a['records']} records, {a['with_energy']} with energy, "
                     f"{len(a['compositions'])} compositions")
        for r in a["lowest"]:
            lines.append(f"  #{r['id']:<5} step {r['step']:<5} {r['formula']:<16} Omega {r['omega']:.4f}  {r.get('modifier') or ''}")
    _out(args, data, "\n".join(lines))
    return 0


def cmd_export(args):
    arch = _archive(args.archive)
    recs = _minima(arch, args.kind, args.lowest, args.unique)
    if not recs:
        raise CliError("no matching structures in the archive")
    images = []
    for r in recs:
        a = arch.structure(r)
        from ase.calculators.singlepoint import SinglePointCalculator  # pylint: disable=import-outside-toplevel
        if r.get("energy") is not None:
            a.calc = SinglePointCalculator(a, energy=r["energy"])
        a.info.update({"gg_record": r["id"], "gg_step": r.get("step"), "gg_omega": r["omega"],
                       "gg_modifier": r.get("modifier") or ""})
        images.append(a)
    if args.output.endswith("/") or os.path.isdir(args.output):
        os.makedirs(args.output, exist_ok=True)
        for k, (a, r) in enumerate(zip(images, recs)):
            _write(os.path.join(args.output, f"{k:03d}_{r['formula']}_{r['id']}.vasp"), a, "vasp")
    else:
        _write(args.output, images, args.format)
    _out(args, {"written": len(images), "output": args.output}, f"wrote {len(images)} structures to {args.output}")
    return 0


def cmd_report(args):
    data = _status_data(args.directory)
    arch_rows = data.get("archive", {}).get("lowest", [])
    if args.output.endswith(".html"):
        import html  # pylint: disable=import-outside-toplevel
        rows = "".join(f"<tr><td>{r['id']}</td><td>{r['step']}</td><td>{html.escape(r['formula'])}</td>"
                       f"<td>{r['omega']:.4f}</td><td>{html.escape(str(r.get('modifier') or ''))}</td></tr>"
                       for r in arch_rows)
        mods = "".join(f"<tr><td>{html.escape(str(m))}</td><td>{v['proposed_and_relaxed']}</td><td>{v['accepted']}</td></tr>"
                       for m, v in data.get("modifiers", {}).items())
        summary = "".join(f"<li>{html.escape(k)}: {html.escape(str(v))}</li>" for k, v in data.items()
                          if k not in ("archive", "modifiers", "mod_weights"))
        doc = ("<!DOCTYPE html><html><head><meta charset='utf-8'><title>GG report</title><style>"
               "body{font-family:sans-serif}td,th{border:1px solid #ccc;padding:4px}table{border-collapse:collapse}"
               f"</style></head><body><h1>GG run report</h1><ul>{summary}</ul><h2>Lowest minima</h2><table>"
               f"<tr><th>record</th><th>step</th><th>formula</th><th>Omega (eV)</th><th>modifier</th></tr>{rows}</table>"
               f"<h2>Modifiers</h2><table><tr><th>modifier</th><th>relaxed</th><th>accepted</th></tr>{mods}</table>"
               "</body></html>")
    else:
        lines = ["# GG run report", ""] + [f"- **{k}**: {v}" for k, v in data.items()
                                            if k not in ("archive", "modifiers", "mod_weights")]
        lines += ["", "## Lowest minima", "", "| record | step | formula | Omega (eV) | modifier |", "|---|---|---|---|---|"]
        lines += [f"| {r['id']} | {r['step']} | {r['formula']} | {r['omega']:.4f} | {r.get('modifier') or ''} |" for r in arch_rows]
        lines += ["", "## Modifiers", "", "| modifier | relaxed | accepted |", "|---|---|---|"]
        lines += [f"| {m} | {v['proposed_and_relaxed']} | {v['accepted']} |" for m, v in data.get("modifiers", {}).items()]
        doc = "\n".join(lines) + "\n"
    with open(args.output, "w", encoding="utf-8") as f:
        f.write(doc)
    print(f"wrote {args.output}")
    return 0


def cmd_phase_diagram(args):
    from gg.phase_diag import (  # pylint: disable=import-outside-toplevel
        get_entries_from_archive, get_phase_domains, phase_diagram_plot, read_chemical_potential, save_entries,
    )
    import matplotlib  # pylint: disable=import-outside-toplevel
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel

    if not os.path.isfile(args.input):
        raise CliError(f"input file not found: {args.input}")
    mu = read_chemical_potential(args.input)
    for n in (args.n1, args.n2):
        if n not in mu:
            raise CliError(f"'{n}' is not a reservoir species in {args.input}: {sorted(mu)}")
    arch = args.archive[:-6] if args.archive.endswith(".jsonl") else args.archive
    entries = get_entries_from_archive(args.n1, args.n2, archive_path=arch, mu_path=args.input,
                                       normalize_by=args.normalize_by)
    if not entries:
        raise CliError("no usable minima in the archive")
    limits = [[args.limits[0], args.limits[1]], [args.limits[2], args.limits[3]]]
    domains = get_phase_domains(entries, limits=limits)
    phase_diagram_plot(domains, limits=limits, xlabel=args.n1, ylabel=args.n2, mu=mu)
    out = args.output or f"{args.n1}_{args.n2}_phase_diag.png"
    plt.savefig(out, dpi=150)
    if args.entries:
        save_entries(entries, args.entries)
    print(f"wrote {out} ({len(entries)} phases considered)")
    return 0


# ============================================================================ structures
def cmd_inspect(args):
    if args.file.endswith(".jsonl") or os.path.isdir(args.file):
        return cmd_status(argparse.Namespace(directory=os.path.dirname(args.file) or ".", json=args.json)) \
            if args.file.endswith(".jsonl") else cmd_status(argparse.Namespace(directory=args.file, json=args.json))
    from gg.graph import connectivity_graph  # pylint: disable=import-outside-toplevel
    from gg.prepare import identify_layers, layer_signature  # pylint: disable=import-outside-toplevel

    atoms = _read(args.file)
    g = connectivity_graph(atoms, max_bond_ratio=args.max_bond_ratio)
    fixed = sorted({int(i) for c in atoms.constraints if hasattr(c, "get_indices") for i in c.get_indices()})
    data = {
        "file": args.file, "formula": atoms.get_chemical_formula(), "n_atoms": len(atoms),
        "composition": dict(Counter(atoms.get_chemical_symbols())),
        "cell": atoms.cell.cellpar().round(4).tolist(), "pbc": atoms.pbc.tolist(),
        "tags": dict(Counter(int(t) for t in atoms.get_tags())), "n_fixed": len(fixed),
        "arrays": sorted(k for k in atoms.arrays if k not in ("numbers", "positions")),
        "bonds": g.number_of_edges(), "components": __import__("networkx").number_connected_components(g),
        "small_cell_periodic_bonds": bool(g.graph.get("periodic_multi")),
        "layers": int(identify_layers(atoms).max(initial=0)),
        "layer_signature": list(layer_signature(atoms)[:6]),
    }
    text = "\n".join(f"{k:>26}: {v}" for k, v in data.items())
    _out(args, data, text)
    return 0


def cmd_sites(args):
    from gg.prepare import (  # pylint: disable=import-outside-toplevel
        find_sites, interstitial_sites, sites_as_atoms, subsurface_sites, vacancy_sites,
    )

    atoms = _read(args.structure)
    sites = []
    if args.kinds:
        sites += find_sites(atoms, kinds=args.kinds, surface=_yaml_arg(args.surface), element=args.element,
                            unique=args.unique)
    if args.subsurface:
        sites += subsurface_sites(atoms, host=_yaml_arg(args.host))
    if args.interstitial:
        sites += interstitial_sites(atoms, host=_yaml_arg(args.host))
    if args.vacancy:
        opts = {}
        if args.reference:
            opts["reference"] = _read(args.reference)
        sites += vacancy_sites(atoms, args.vacancy, method="reference" if args.reference else "geometry", **opts)
    counts = Counter(s.kind for s in sites)
    if args.output:
        _write(args.output, sites_as_atoms(atoms, sites))
    data = {"n_sites": len(sites), "by_kind": dict(counts), "sites": [s.todict() for s in sites]}
    text = f"{len(sites)} sites: " + ", ".join(f"{k} {n}" for k, n in counts.items())
    text += "".join(f"\n  {k:3d} {s.kind:<12} group {s.group:<3} {np.round(s.position, 3)} members {list(s.members)}"
                    for k, s in enumerate(sites[:args.limit]))
    if len(sites) > args.limit:
        text += f"\n  ... {len(sites) - args.limit} more (--limit, --json or --output for all)"
    if args.output:
        text += f"\nwrote {args.output} (sites as X dummy atoms; view with `ase gui {args.output}`)"
    _out(args, data, text)
    return 0 if sites else 1


def cmd_preview(args):
    from gg.preview import preview, preview_selections, write_candidates, write_html  # pylint: disable=import-outside-toplevel
    from gg.validate import validate_transform_config  # pylint: disable=import-outside-toplevel

    report = validate_transform_config(args.config)
    if not report.ok:
        for issue in report.issues:
            print(f"  {issue}", file=sys.stderr)
        raise CliError(f"{args.config} is invalid")
    atoms = _read(args.structure)
    if args.selection is not None:
        sel = preview_selections(args.config, atoms, args.selection or None)
        text = "\n".join(f"{n}: {len(v)} atoms {v}" for n, v in sel.items())
        if args.output:
            out = atoms.copy()
            for n, idx in sel.items():
                m = np.zeros(len(atoms), bool)
                m[idx] = True
                out.new_array(f"sel_{n}", m.astype(int))
            _write(args.output, out)
        _out(args, sel, text)
        return 0
    cands = preview(args.config, atoms, modifiers=args.modifier, count=args.count, seed=args.seed)
    summary = Counter((c.modifier, c.status) for c in cands)
    by_mod = {}
    for (m, st), n in summary.items():
        by_mod.setdefault(m, {})[st] = n
    lines = [f"{'modifier':28s} {'valid':>5s} {'dup':>4s} {'rej':>4s}  example"]
    for m, st in by_mod.items():
        ex = next((c for c in cands if c.modifier == m and c.status == "valid"), None) or \
            next(c for c in cands if c.modifier == m)
        desc = (f"{ex.rule or ''} {ex.match} comp {ex.composition} +bonds {ex.bonds_formed[:3]} "
                f"-bonds {ex.bonds_broken[:3]}") if ex.status != "rejected" else ex.reason[:100]
        lines.append(f"{m:28s} {st.get('valid', 0):5d} {st.get('duplicate', 0):4d} {st.get('rejected', 0):4d}  {desc}")
    if args.output:
        n = write_candidates(cands, args.output, include_duplicates=args.include_duplicates)
        lines.append(f"wrote {n} candidates to {args.output}")
    if args.html:
        write_html(cands, args.html, structure=atoms, images=not args.no_images)
        lines.append(f"wrote {args.html}")
    _out(args, [c.summary() for c in cands], "\n".join(lines))
    return 0 if any(c.status == "valid" for c in cands) else 1


def cmd_generate(args):
    from gg import prepare  # pylint: disable=import-outside-toplevel

    if args.what == "slab":
        bulk = _read(args.input)
        if args.list_terminations:
            terms = prepare.enumerate_terminations(bulk, args.miller, args.layers, args.vacuum)
            data = [{"termination": k, "layers": list(sig), "n_atoms": len(s)} for k, (sig, s) in enumerate(terms)]
            _out(args, data, "\n".join(f"{d['termination']}: {' / '.join(d['layers'][:4])} ... ({d['n_atoms']} atoms)"
                                       for d in data))
            return 0
        slab = prepare.make_slab(bulk, args.miller, layers=args.layers, vacuum=args.vacuum, size=args.size,
                                 termination=args.termination, symmetric=args.symmetric, fix=args.fix,
                                 orthogonal=args.orthogonal)
        images = [slab]
    elif args.what in ("vacancies", "dopants"):
        atoms = _read(args.input)
        sel = _yaml_arg(args.select)
        if sel is None:
            raise CliError("--select is required (e.g. --select '{element: O, layer: 1}')")
        if args.what == "vacancies":
            images = prepare.vacancy_structures(atoms, sel, n=args.n, max_structures=args.max, seed=args.seed)
        else:
            if not args.dopant:
                raise CliError("--dopant is required")
            images = prepare.dopant_structures(atoms, sel, args.dopant, n=args.n, max_structures=args.max, seed=args.seed)
    elif args.what == "coverage":
        atoms = _read(args.input)
        if not args.adsorbate:
            raise CliError("--adsorbate is required")
        images = [prepare.add_coverage(atoms, args.adsorbate, args.n, min_distance=args.min_distance, seed=args.seed + k)
                  for k in range(args.max if args.max > 1 else 1)]
    elif args.what == "particle":
        slab = _read(args.input)
        images = [prepare.add_particle(slab, prepare.make_particle(args.element, args.shape, args.particle_size),
                                       height=args.height)]
    elif args.what == "overlayer":
        if not args.film:
            raise CliError("--film is required")
        images = [prepare.add_overlayer(_read(args.input), _read(args.film), height=args.height,
                                        max_strain=args.max_strain)]
    else:  # pragma: no cover  (argparse choices)
        raise CliError(args.what)
    _write(args.output, images if len(images) > 1 else images[0])
    info = [{"formula": a.get_chemical_formula(), "n_atoms": len(a),
             **{k: v for k, v in a.info.items() if isinstance(v, (int, float, str, bool, list))}} for a in images]
    _out(args, info, f"wrote {len(images)} structure(s) to {args.output}: "
         + ", ".join(sorted({i['formula'] for i in info})))
    return 0


# ============================================================================ parser
def build_parser() -> argparse.ArgumentParser:
    from gg import __version__  # pylint: disable=import-outside-toplevel

    p = argparse.ArgumentParser(prog="gg", description="Graph-based grand canonical basin hopping (GG).",
                                epilog=EXAMPLES, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"gg {__version__}")
    sub = p.add_subparsers(dest="command", metavar="command")

    def add(name, fn, help_, **kw):
        sp = sub.add_parser(name, help=help_, description=help_, formatter_class=argparse.RawDescriptionHelpFormatter, **kw)
        sp.set_defaults(func=fn)
        return sp

    def jsonflag(sp):
        sp.add_argument("--json", action="store_true", help="machine-readable JSON output")

    sp = add("init", cmd_init, "write template input.yaml and transformations.yaml")
    sp.add_argument("directory", nargs="?", default=".")
    sp.add_argument("--structure", default="slab.extxyz", help="structure file named in the templates")
    sp.add_argument("--force", action="store_true", help="overwrite existing files")
    jsonflag(sp)

    sp = add("validate", cmd_validate, "validate run inputs / transformation files",
             epilog="exit code 1 if any file has errors (or warnings with --strict)")
    sp.add_argument("files", nargs="+")
    sp.add_argument("--strict", action="store_true", help="treat warnings (e.g. unknown options) as errors")
    jsonflag(sp)

    for name, fn, h in (("run", cmd_run, "run a Graph-GCBH search from a run input"),
                        ("resume", cmd_resume, "continue a search from its checkpoint")):
        sp = add(name, fn, h)
        sp.add_argument("input", nargs="?", default="input.yaml")
        sp.add_argument("--structure", help="initial structure (overrides 'structure:')")
        sp.add_argument("--calculator", help="calculator name or module:factory (overrides 'calculator:')")
        sp.add_argument("--steps", type=int, default=100, help="maximum number of steps (default 100)")
        sp.add_argument("--workdir", help="directory for run files (default: next to the input)")
        if name == "run":
            sp.add_argument("--restart", action="store_true", help="continue from current_status.pkl if present")

    sp = add("status", cmd_status, "progress of a run (checkpoint and minima archive)")
    sp.add_argument("directory", nargs="?", default=".")
    jsonflag(sp)

    sp = add("inspect", cmd_inspect, "summarise a structure file (or a run directory / minima.jsonl)")
    sp.add_argument("file")
    sp.add_argument("--max-bond-ratio", type=float, default=1.2)
    jsonflag(sp)

    sp = add("sites", cmd_sites, "adsorption, subsurface, interstitial and vacancy sites of a structure")
    sp.add_argument("structure")
    sp.add_argument("--kinds", nargs="*", default=["ontop", "bridge", "hollow"],
                    help="adsorption site kinds (ontop bridge hollow fourfold); empty: none")
    sp.add_argument("--surface", help="selection of surface atoms (YAML), default exposure depth 1")
    sp.add_argument("--element", default="H", help="adsorbate element used for site heights")
    sp.add_argument("--unique", action="store_true", help="one site per environment group")
    sp.add_argument("--subsurface", action="store_true", help="also subsurface voids")
    sp.add_argument("--interstitial", action="store_true", help="also all interstitial voids")
    sp.add_argument("--host", help="selection of void-forming atoms (YAML)")
    sp.add_argument("--vacancy", metavar="ELEMENT", help="also vacant lattice sites of ELEMENT")
    sp.add_argument("--reference", help="reference (pristine) structure for vacancy detection")
    sp.add_argument("-o", "--output", help="structure with sites as X atoms (e.g. sites.extxyz)")
    sp.add_argument("--limit", type=int, default=30, help="sites listed in the text output")
    jsonflag(sp)

    sp = add("preview", cmd_preview, "draw candidate structures without any calculation",
             epilog="example: gg preview transformations.yaml --structure slab.xyz --modifier water_dissociation "
                    "--count 20 --seed 42 --output candidates.extxyz")
    sp.add_argument("config", help="transformation YAML (or run input with inline modifiers)")
    sp.add_argument("--structure", required=True)
    sp.add_argument("--modifier", nargs="*", help="modifier names (default: all)")
    sp.add_argument("--count", type=int, default=5, help="attempts per modifier")
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("-o", "--output", help="write candidates (.extxyz, .traj, ...)")
    sp.add_argument("--include-duplicates", action="store_true")
    sp.add_argument("--html", help="write an HTML report")
    sp.add_argument("--no-images", action="store_true", help="HTML report without thumbnails")
    sp.add_argument("--selection", nargs="*", help="instead: evaluate named selections (all if no name)")
    jsonflag(sp)

    sp = add("generate", cmd_generate, "build structures: slab, vacancies, dopants, coverage, particle, overlayer")
    sp.add_argument("what", choices=["slab", "vacancies", "dopants", "coverage", "particle", "overlayer"])
    sp.add_argument("input", help="bulk crystal (slab) or slab (others); any ASE format")
    sp.add_argument("-o", "--output", default="generated.extxyz")
    sp.add_argument("--miller", type=int, nargs=3, default=[1, 1, 1])
    sp.add_argument("--layers", type=int, default=4)
    sp.add_argument("--vacuum", type=float, default=10.0)
    sp.add_argument("--size", type=int, nargs=2, default=[1, 1])
    sp.add_argument("--termination", type=int, default=0)
    sp.add_argument("--list-terminations", action="store_true")
    sp.add_argument("--symmetric", action="store_true")
    sp.add_argument("--orthogonal", action="store_true")
    sp.add_argument("--fix", type=int, default=0, help="fix this many bottom layers")
    sp.add_argument("--select", help="selection (YAML) for vacancies / dopants")
    sp.add_argument("--dopant")
    sp.add_argument("--adsorbate", help="element or molecule name for coverage")
    sp.add_argument("--n", type=int, default=1)
    sp.add_argument("--max", type=int, default=20, help="maximum number of structures")
    sp.add_argument("--min-distance", type=float, default=2.5)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--element", default="Pt", help="particle element")
    sp.add_argument("--shape", default="octahedron")
    sp.add_argument("--particle-size", type=int, default=3)
    sp.add_argument("--height", type=float, default=2.2)
    sp.add_argument("--film", help="overlayer structure")
    sp.add_argument("--max-strain", type=float, default=0.05)
    jsonflag(sp)

    sp = add("export", cmd_export, "export archived minima to any ASE format or a folder of POSCARs")
    sp.add_argument("archive", nargs="?", default="minima", help="archive base name or run directory")
    sp.add_argument("-o", "--output", default="minima.extxyz", help="file, or directory ending in /")
    sp.add_argument("--kind", default="minimum", choices=["minimum", "proposal", "all"])
    sp.add_argument("--lowest", type=int, help="only the N lowest grand potentials")
    sp.add_argument("--unique", action="store_true", help="one structure per graph fingerprint")
    sp.add_argument("--format", help="ASE format (default from the extension)")
    jsonflag(sp)

    sp = add("phase-diagram", cmd_phase_diagram, "2D surface phase diagram from the minima archive")
    sp.add_argument("n1")
    sp.add_argument("n2")
    sp.add_argument("--archive", default="minima")
    sp.add_argument("--input", default="input.yaml", help="run input with chemical_potential")
    sp.add_argument("--limits", type=float, nargs=4, default=[-3.5, -1.5, -1.0, 0.5], metavar=("X0", "X1", "Y0", "Y1"))
    sp.add_argument("--normalize-by", default="area", choices=["area", "atoms"])
    sp.add_argument("-o", "--output")
    sp.add_argument("--entries", help="also save the entries (JSON)")

    sp = add("report", cmd_report, "Markdown or HTML summary of a run")
    sp.add_argument("directory", nargs="?", default=".")
    sp.add_argument("-o", "--output", default="report.md")

    from gg.cli_network import register  # pylint: disable=import-outside-toplevel

    register(add, jsonflag)
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 2
    try:
        return int(args.func(args) or 0)
    except CliError as exc:
        print(f"gg {args.command}: error: {exc}", file=sys.stderr)
        return 1
    except (FileNotFoundError, KeyError, ValueError) as exc:
        print(f"gg {args.command}: error: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        return 130
    except Exception as exc:  # pylint: disable=broad-except
        if os.environ.get("GG_DEBUG"):
            raise
        print(f"gg {args.command}: failed: {type(exc).__name__}: {exc} (set GG_DEBUG=1 for a traceback)",
              file=sys.stderr)
        return 3


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
