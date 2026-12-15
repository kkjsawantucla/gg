"""Analysis of molecular-transformation provenance stored in a configuration-space network.

Every fragment action (``add_fragment``, ``remove_fragment``, ``move_fragment``, ``reanchor_fragment``)
leaves a *molecular record* in the ``trace`` of the network event that proposed the structure: fragment,
anchor atoms, host site atoms (persistent ids), site sizes and elements, lattice images, denticity,
placement residuals, the proposal method and an assignment key. This module reads those records.

State vocabulary (as stored by :class:`gg.network.Network`):

* **proposed**  - the event has a candidate (the transformation produced a structure);
* **relaxed**   - the event also has a product (``relax_status`` tells how the relaxation ended);
* **accepted**  - ``accepted`` is true (the search kept the relaxed minimum).
* failures (no structure) are ``failure`` events with a message.

Everything is computed from stored events; nothing here evaluates energies. The records are designed to be
used as training examples for descriptor-guided proposals (not implemented in 0.9).
"""

from collections import Counter, defaultdict
import json
from typing import Iterable, Optional
import networkx as nx


def _records(trace) -> list:
    """Molecular records inside a stored ``trace`` (grammar trace list or ``{"molecular": [...]}``)."""
    if not trace:
        return []
    if isinstance(trace, dict):
        return list(trace.get("molecular", []))
    out = []
    for ev in trace:
        if isinstance(ev, dict):
            out += ev.get("molecular", [])
            out += _records(ev.get("events"))
    return out


def molecular_events(net) -> list:
    """Transformation / failure events with their molecular records:
    ``[{event, parent, candidate, product, accepted, relax_status, energy, omega, rule, rule_hash, records,
    message, state}]`` where ``state`` is ``failure|proposed|relaxed|accepted``."""
    out = []
    for ev in net.events():
        recs = _records(ev.get("trace"))
        if ev["kind"] not in ("transformation", "failure") or (not recs and ev["kind"] != "failure"):
            continue
        if ev["kind"] == "failure":
            state = "failure"
        elif ev.get("accepted"):
            state = "accepted"
        elif ev.get("product") is not None:
            state = "relaxed"
        else:
            state = "proposed"
        out.append({"event": ev["id"], "parent": ev.get("parent"), "candidate": ev.get("candidate"),
                    "product": ev.get("product"), "accepted": ev.get("accepted"),
                    "relax_status": ev.get("relax_status"), "energy": ev.get("energy"), "omega": ev.get("omega"),
                    "rule": ev.get("rule"), "rule_hash": ev.get("rule_hash"), "records": recs,
                    "message": ev.get("message"), "state": state})
    return out


def _ev_has_records(e) -> bool:
    return bool(e["records"])


def transformation_success_rates(net) -> dict:
    """Per rule: proposed / failed / relaxed / accepted counts and the fractions of proposals.

    ``{rule: {"events", "failures", "proposed", "relaxed", "accepted", "relax_rate", "accept_rate"}}``"""
    rows = defaultdict(lambda: Counter())
    for e in molecular_events(net):
        c = rows[e["rule"] or "?"]
        c["events"] += 1
        if e["state"] == "failure":
            c["failures"] += 1
            continue
        c["proposed"] += 1
        if e["state"] in ("relaxed", "accepted"):
            c["relaxed"] += 1
        if e["state"] == "accepted":
            c["accepted"] += 1
    out = {}
    for rule, c in rows.items():
        p = c["proposed"] or 1
        out[rule] = {**{k: c[k] for k in ("events", "failures", "proposed", "relaxed", "accepted")},
                     "relax_rate": c["relaxed"] / p, "accept_rate": c["accepted"] / p}
    return out


def _ids_to_state(net, sid):
    return sid


def adsorption_mode_graph(net) -> nx.MultiDiGraph:
    """Directed multigraph over adsorption modes ``(fragment, denticity)``; one edge per recorded
    ``reanchor_fragment`` / ``move_fragment`` event with attributes ``action``, ``count`` aggregated in ``weight``,
    ``accepted``. Nodes carry the number of times the mode was produced."""
    g = nx.MultiDiGraph()
    agg = Counter()
    for e in molecular_events(net):
        for r in e["records"]:
            if r.get("action") not in ("reanchor_fragment", "move_fragment"):
                continue
            prev = len((r.get("previous") or {}).get("anchors", []))
            src, dst = (r["fragment"], prev), (r["fragment"], r["denticity"])
            agg[(src, dst, r["action"], bool(e["accepted"]))] += 1
    for (src, dst, action, acc), n in agg.items():
        for node in (src, dst):
            g.add_node(node, fragment=node[0], denticity=node[1])
        g.add_edge(src, dst, action=action, weight=n, accepted=acc)
    return g


def diffusion_graph(net) -> nx.MultiDiGraph:
    """Graph of *site motifs* connected by ``move_fragment`` events (same fragment, possibly changed denticity)."""
    g = nx.MultiDiGraph()
    agg = Counter()
    for e in molecular_events(net):
        for r in e["records"]:
            if r.get("action") != "move_fragment":
                continue
            new = motif(r)
            old = ("?",) if not r.get("previous") else tuple(sorted(("host", len(a["host_ids"]))
                                                                    for a in r["previous"]["anchors"]))
            agg[(r["fragment"], old, new, bool(e["accepted"]))] += 1
    for (frag, old, new, acc), n in agg.items():
        g.add_edge((frag, old), (frag, new), weight=n, accepted=acc)
    return g


def motif(record: dict) -> tuple:
    """Adsorption motif of a record: sorted ``(anchor atom, site size, host elements)`` tuples."""
    return tuple(sorted((a["atom"], a["site_size"], tuple(a.get("site_elements") or ())) for a in record["anchors"]))


def motif_frequency(net, accepted_only: bool = False) -> Counter:
    """Counts of ``(fragment, motif)`` over placed/moved fragments (``accepted_only``: only accepted states)."""
    c = Counter()
    for e in molecular_events(net):
        if accepted_only and e["state"] != "accepted":
            continue
        for r in e["records"]:
            if r.get("action") in ("add_fragment", "move_fragment", "reanchor_fragment"):
                c[(r["fragment"], motif(r))] += 1
    return c


def assignment_outcomes(net, fragment: Optional[str] = None) -> dict:
    """Outcome statistics per placement assignment key:
    ``{key: {"attempts", "relaxed", "accepted", "relax_failed", "delta_energy": [..]}}``.
    ``delta_energy`` is ``energy(product) - energy(parent)`` where both are stored."""
    out = defaultdict(lambda: {"attempts": 0, "relaxed": 0, "accepted": 0, "relax_failed": 0, "delta_energy": []})
    for e in molecular_events(net):
        for r in e["records"]:
            if r.get("action") not in ("add_fragment", "move_fragment", "reanchor_fragment"):
                continue
            if fragment and r["fragment"] != fragment:
                continue
            key = json.dumps([r["fragment"], r.get("assignment_key")])
            o = out[key]
            o["attempts"] += 1
            if e["state"] in ("relaxed", "accepted"):
                o["relaxed"] += 1
            if e["state"] == "accepted":
                o["accepted"] += 1
            if e["relax_status"] not in (None, "converged", "cached", "not_relaxed") and e["product"] is None:
                o["relax_failed"] += 1
            if e["energy"] is not None and e["parent"] is not None:
                ep = net.energy(e["parent"])
                if ep is not None:
                    o["delta_energy"].append(e["energy"] - ep)
    return dict(out)


def repeated_unsuccessful(net, min_attempts: int = 2) -> list:
    """Assignment keys tried at least ``min_attempts`` times without ever being accepted
    (candidates for suppression by a future guided search)."""
    return sorted((k for k, o in assignment_outcomes(net).items()
                   if o["attempts"] >= min_attempts and o["accepted"] == 0), key=lambda k: k)


def failure_messages(net) -> Counter:
    """Counts of placement failure messages (geometrically impossible / exhausted searches)."""
    return Counter(e["message"] for e in molecular_events(net) if e["state"] == "failure" and e["message"])


def training_examples(net) -> list:
    """Flat list of ``{fragment, denticity, motif, residual_rms, method, state, delta_energy}`` rows - the
    representation intended for future descriptor-guided exploration (no learning is done here)."""
    rows = []
    for e in molecular_events(net):
        for r in e["records"]:
            if r.get("action") in ("add_fragment", "move_fragment", "reanchor_fragment"):
                de = None
                if e["energy"] is not None and e["parent"] is not None:
                    ep = net.energy(e["parent"])
                    de = None if ep is None else e["energy"] - ep
                rows.append({"fragment": r["fragment"], "denticity": r["denticity"], "motif": motif(r),
                             "residual_rms": r["residual_rms"], "method": r["method"], "state": e["state"],
                             "delta_energy": de, "event": e["event"]})
    return rows
