"""Inspect candidate structures before running any calculation.

:func:`preview` draws ``count`` candidates from each configured modifier with a seeded stream and
describes every attempt:

* status: ``valid``, ``duplicate`` (graph-equivalent to an earlier candidate or to the input) or
  ``rejected`` (the modifier raised; the reason is the modifier's own message);
* the matched pattern (rule name and ``label -> gg_id``) for declarative transformations;
* atoms added, removed, replaced (element changed) and moved, by persistent identifier;
* composition change and bonds formed / broken (connectivity of the configuration's ``graph``).

No calculator is involved. Candidates are ordinary :class:`ase.Atoms` (``atoms.info`` holds a
flat summary), so any ASE format or ``ase gui`` can be used to look at them; :func:`write_html`
produces a small self-contained report.
"""

import base64
import html
import io
from collections import Counter
from dataclasses import dataclass, field
from typing import Optional, Union
import numpy as np
from ase import Atoms

from gg.graph import connectivity_graph, structure_graph
from gg.selection import Context, ensure_ids, mic_vectors
from gg.utils_graph import compare_fullgraph_uniqueness, get_graph_hash

__all__ = ["Candidate", "preview", "preview_selections", "write_candidates", "write_html", "diff_structures"]


@dataclass
class Candidate:
    modifier: str
    attempt: int
    status: str  # valid | duplicate | rejected
    reason: str = ""
    atoms: Optional[Atoms] = None
    rule: Optional[str] = None
    match: dict = field(default_factory=dict)
    added: list = field(default_factory=list)
    removed: list = field(default_factory=list)
    replaced: list = field(default_factory=list)
    moved: list = field(default_factory=list)
    composition: dict = field(default_factory=dict)
    bonds_formed: list = field(default_factory=list)
    bonds_broken: list = field(default_factory=list)
    duplicate_of: Optional[int] = None

    def summary(self) -> dict:
        d = {k: v for k, v in self.__dict__.items() if k != "atoms"}
        d["formula"] = self.atoms.get_chemical_formula() if self.atoms is not None else None
        return d


def _bonds_by_id(atoms, graph_params):
    ids = ensure_ids(atoms)
    sym = atoms.get_chemical_symbols()
    g = connectivity_graph(atoms, **graph_params)
    return {frozenset((int(ids[a]), int(ids[b]))): f"{sym[a]}{int(ids[a])}-{sym[b]}{int(ids[b])}"
            for a, b in g.edges}


def diff_structures(before: Atoms, after: Atoms, graph_params: Optional[dict] = None,
                    move_tol: float = 0.05) -> dict:
    """Differences between two structures by persistent identifier (``gg_id``)."""
    graph_params = graph_params or {"max_bond_ratio": 1.2}
    ib, ia = ensure_ids(before), ensure_ids(after)
    pos_b = {int(i): k for k, i in enumerate(ib)}
    pos_a = {int(i): k for k, i in enumerate(ia)}
    added = sorted(set(pos_a) - set(pos_b))
    removed = sorted(set(pos_b) - set(pos_a))
    common = sorted(set(pos_a) & set(pos_b))
    replaced = [f"{i}:{before[pos_b[i]].symbol}->{after[pos_a[i]].symbol}" for i in common
                if before.numbers[pos_b[i]] != after.numbers[pos_a[i]]]
    moved = []
    for i in common:
        d = np.linalg.norm(mic_vectors(after, before.positions[pos_b[i]], after.positions[pos_a[i]][None])[0])
        if d > move_tol:
            moved.append(i)
    cb, ca = Counter(before.get_chemical_symbols()), Counter(after.get_chemical_symbols())
    comp = {el: ca[el] - cb[el] for el in sorted(set(ca) | set(cb)) if ca[el] != cb[el]}
    bb, ba = _bonds_by_id(before, graph_params), _bonds_by_id(after, graph_params)
    return {"added": added, "removed": removed, "replaced": replaced, "moved": moved, "composition": comp,
            "bonds_formed": sorted(ba[k] for k in set(ba) - set(bb)),
            "bonds_broken": sorted(bb[k] for k in set(bb) - set(ba))}


def preview(
    config: Union[str, dict],
    atoms: Atoms,
    modifiers: Optional[list] = None,
    count: int = 10,
    seed: int = 0,
    named: Optional[dict] = None,
    uniqueness: Optional[dict] = None,
) -> list:
    """Candidates of each modifier (all, or the names in ``modifiers``) for ``atoms``.

    Every modifier gets its own stream ``default_rng([seed, k])`` (``k`` = position in the
    configuration), also when it was configured with a private ``seed``, so previews are
    reproducible and independent of which other modifiers are previewed. ``uniqueness``: bond
    criterion of the duplicate test (default: the configuration's ``graph`` with the historical
    cap, i.e. the GCBH uniqueness graph).
    """
    from gg.config import build_modifiers, load_config  # pylint: disable=import-outside-toplevel
    from gg.utils import NoReasonableStructureFound  # pylint: disable=import-outside-toplevel

    cfg = load_config(config)
    built = build_modifiers(cfg, named=named)
    graph_params = {"max_bond_ratio": 1.2, "max_bond": 0.0, **(cfg.get("graph") or {})}
    uniq = uniqueness or graph_params
    names = list(built)
    if modifiers:
        unknown = [m for m in modifiers if m not in built]
        if unknown:
            raise KeyError(f"unknown modifier(s) {unknown}; configured: {names}")
    base = atoms.copy()
    ensure_ids(base)
    g0 = structure_graph(base, **uniq)
    seen = [(get_graph_hash(g0), g0, -1)]
    out = []
    for k, name in enumerate(names):
        if modifiers and name not in modifiers:
            continue
        mod = built[name]
        mod.rng = np.random.default_rng([seed, k])
        for attempt in range(count):
            try:
                result = mod.get_modified_atoms(base.copy())
            except NoReasonableStructureFound as exc:
                lp = getattr(mod, "last_proposal", None) or {}
                out.append(Candidate(name, attempt, "rejected", reason=str(exc)[:500],
                                     match={"rejected": lp.get("rejected", [])[:20]} if lp else {}))
                continue
            for res in result if isinstance(result, list) else [result]:
                lp = getattr(mod, "last_proposal", None) or {}
                cand = Candidate(name, attempt, "valid", atoms=res, rule=lp.get("rule"), match=lp.get("match") or {},
                                 **diff_structures(base, res, graph_params))
                g = structure_graph(res, **uniq)
                fp = get_graph_hash(g)
                for fp2, g2, idx in seen:
                    if fp2 == fp and compare_fullgraph_uniqueness(g, g2):
                        cand.status, cand.duplicate_of = "duplicate", idx
                        cand.reason = "same bond graph as the input" if idx < 0 else f"same bond graph as candidate {idx}"
                        break
                else:
                    seen.append((fp, g, len(out)))
                out.append(cand)
    return out


def preview_selections(config: Union[str, dict], atoms: Atoms, names: Optional[list] = None) -> dict:
    """``{name: [indices]}`` of named selections of a configuration evaluated on ``atoms``."""
    from gg.config import load_config  # pylint: disable=import-outside-toplevel

    cfg = load_config(config)
    sel = cfg.get("selections") or {}
    graph = {"max_bond_ratio": 1.2, "max_bond": 0.0, **(cfg.get("graph") or {})}
    ctx = Context(atoms, named=sel, **graph)
    names = names or list(sel)
    missing = [n for n in names if n not in sel]
    if missing:
        raise KeyError(f"unknown selection(s) {missing}; defined: {list(sel)}")
    return {n: [int(i) for i in ctx.indices(n)] for n in names}


def _flat_info(c: Candidate, index: int) -> dict:
    s = c.summary()
    info = {"gg_candidate": index, "gg_modifier": c.modifier, "gg_status": c.status, "gg_rule": c.rule or "",
            "gg_match": ",".join(f"{k}={v}" for k, v in c.match.items()) if c.match else "",
            "gg_added": ",".join(map(str, s["added"])), "gg_removed": ",".join(map(str, s["removed"])),
            "gg_replaced": ",".join(s["replaced"]), "gg_moved": ",".join(map(str, s["moved"])),
            "gg_composition": ",".join(f"{k}{v:+d}" for k, v in s["composition"].items()),
            "gg_bonds_formed": ";".join(s["bonds_formed"]), "gg_bonds_broken": ";".join(s["bonds_broken"])}
    # extended XYZ cannot parse empty values in its comment line
    return {k: ("-" if v == "" else v) for k, v in info.items()}


def write_candidates(candidates: list, path: str, include_duplicates: bool = False, format: Optional[str] = None) -> int:  # noqa: A002
    """Write candidate structures (any ASE format: ``.extxyz``, ``.traj``, ...); returns the count."""
    from ase.io import write  # pylint: disable=import-outside-toplevel

    images = []
    for k, c in enumerate(candidates):
        if c.atoms is None or (c.status == "duplicate" and not include_duplicates):
            continue
        a = c.atoms.copy()
        a.info = {key: v for key, v in a.info.items() if isinstance(v, (str, int, float, bool))}
        a.info.update(_flat_info(c, k))
        images.append(a)
    if images:
        write(path, images, format=format)
    return len(images)


def _png(atoms: Atoms) -> str:
    from ase.io import write  # pylint: disable=import-outside-toplevel

    buf = io.BytesIO()
    write(buf, atoms, format="png", rotation="-70x", scale=12)
    return base64.b64encode(buf.getvalue()).decode()


def write_html(candidates: list, path: str, structure: Optional[Atoms] = None, images: bool = True):
    """Small self-contained HTML table of the candidates (optional PNG thumbnails)."""
    rows = []
    for k, c in enumerate(candidates):
        s = c.summary()
        img = ""
        if images and c.atoms is not None:
            try:
                img = f'<img src="data:image/png;base64,{_png(c.atoms)}" width="160">'
            except Exception:  # pylint: disable=broad-except  (rendering is best effort)
                img = ""
        cells = [k, c.modifier, c.status, c.rule or "", s["formula"] or "",
                 ", ".join(f"{e}{n:+d}" for e, n in s["composition"].items()),
                 ", ".join(s["bonds_formed"]), ", ".join(s["bonds_broken"]), c.reason]
        rows.append("<tr>" + "".join(f"<td>{html.escape(str(x))}</td>" for x in cells) + f"<td>{img}</td></tr>")
    head = ["#", "modifier", "status", "rule", "formula", "composition", "bonds formed", "bonds broken", "reason", ""]
    title = f"GG preview ({structure.get_chemical_formula()})" if structure is not None else "GG preview"
    doc = (f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>"
           "<style>body{font-family:sans-serif}table{border-collapse:collapse}td,th{border:1px solid #ccc;"
           "padding:4px;font-size:13px;vertical-align:top}</style></head><body>"
           f"<h1>{html.escape(title)}</h1><table><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr>"
           + "".join(rows) + "</table></body></html>")
    with open(path, "w", encoding="utf-8") as f:
        f.write(doc)
