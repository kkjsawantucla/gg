"""Analysis of a configuration-space network (:mod:`gg.network`).

All results describe *what the searches observed*. Transformation events are proposal
relationships: connected components, cycles and shortest paths of the network are statements
about how states were discovered, **not** minimum-energy reaction pathways or kinetic
connectivity unless independently validated (e.g. by NEB / transition-state calculations).
"""

from collections import Counter, defaultdict
from typing import Optional
import networkx as nx
from gg.thermo import families, rank

__all__ = ["summary", "rule_statistics", "components", "cycles", "discovery_paths", "unexplored",
           "composition_coverage", "omega_distribution", "repeated_minima", "motif_query", "redundant_events"]


def summary(net) -> dict:
    """Counts of states, events by kind, runs, walkers and the stored policy/equivalence."""
    kinds = {r[0]: r[1] for r in net.db.execute("SELECT kind, COUNT(*) FROM events GROUP BY kind")}
    walkers = sorted({r[0] for r in net.db.execute("SELECT DISTINCT walker FROM events WHERE walker IS NOT NULL")})
    roles = net.db.execute("SELECT SUM(is_candidate), SUM(is_minimum), SUM(is_initial) FROM structures").fetchone()
    meta = net.meta()
    return {"database": net.path, "states": len(net), "candidates": roles[0] or 0, "minima": roles[1] or 0,
            "initial": roles[2] or 0, "events": kinds, "evaluations": net.db.execute(
                "SELECT COUNT(*) FROM evaluations").fetchone()[0], "runs": [r["id"] for r in net.runs()],
            "walkers": walkers, "policy": meta.get("policy"), "equivalence": meta.get("equivalence"),
            "schema": meta.get("schema"), "gg": meta.get("gg")}


def rule_statistics(net) -> list:
    """Per rule: applications, failures, new vs. known products, acceptance and force evaluations."""
    stats = defaultdict(lambda: Counter())
    for e in net.events("WHERE rule IS NOT NULL"):
        s = stats[e["rule"]]
        s["events"] += 1
        if e["kind"] == "failure":
            s["failures"] += 1
            continue
        s["candidates"] += 1
        if e["product"] is not None:
            s["relaxed"] += 1
        if e["accepted"]:
            s["accepted"] += 1
        if e["product"] is not None and e["candidate"] is not None and e["product"] != e["candidate"]:
            s["relaxed_elsewhere"] += 1  # relaxation left the generated candidate's state
        fe = (e.get("cost") or {}).get("force_evaluations")
        s["force_evaluations"] += fe or 0
        if (e.get("cost") or {}).get("cache_hit"):
            s["cache_hits"] += 1
    first_seen = Counter()
    for r in net.db.execute("SELECT product, MIN(id) FROM events WHERE product IS NOT NULL GROUP BY product"):
        rule = net.db.execute("SELECT rule FROM events WHERE id=?", (r[1],)).fetchone()[0]
        first_seen[rule] += 1
    out = []
    for rule, s in sorted(stats.items()):
        out.append({"rule": rule, **dict(s), "new_minima": first_seen.get(rule, 0)})
    return out


def components(net) -> list:
    """Weakly connected components of the transformation network (lists of state ids)."""
    g = net.to_networkx()
    return sorted((sorted(c) for c in nx.weakly_connected_components(g)), key=len, reverse=True)


def cycles(net, max_length: int = 6, limit: int = 100) -> list:
    """Directed transformation cycles (e.g. forward + inverse rule) up to ``max_length`` states."""
    g = nx.DiGraph(net.to_networkx())
    g.remove_edges_from(list(nx.selfloop_edges(g)))
    out = []
    for c in nx.simple_cycles(g, length_bound=max_length):
        out.append(c)
        if len(out) >= limit:
            break
    return out


def discovery_paths(net, source: int, target: int, max_paths: int = 10, cutoff: int = 8) -> list:
    """Alternative discovery sequences (lists of events) from ``source`` to ``target``. Shortest
    first. Network paths are NOT reaction pathways (module docstring)."""
    g = net.to_networkx()
    out = []
    try:
        for nodes in nx.shortest_simple_paths(nx.DiGraph(g), source, target):
            if len(nodes) - 1 > cutoff:
                break
            steps = []
            for a, b in zip(nodes[:-1], nodes[1:]):
                keys = list(g.get_edge_data(a, b).items())
                steps.append({"from": a, "to": b, "events": [k for k, _ in keys],
                              "rules": sorted({d["rule"] for _, d in keys})})
            out.append(steps)
            if len(out) >= max_paths:
                break
    except (nx.NetworkXNoPath, nx.NodeNotFound):
        return []
    return out


def trace(net, sid: int) -> list:
    """How a state was first reached: the chain of earliest events back to an initial state."""
    chain, seen = [], set()
    cur = int(sid)
    while cur not in seen:
        seen.add(cur)
        row = net.db.execute("SELECT id FROM events WHERE (product=? OR (product IS NULL AND candidate=?)) "
                             "ORDER BY id LIMIT 1", (cur, cur)).fetchone()
        if row is None:
            break
        ev = net.event(row[0])
        chain.append({k: ev[k] for k in ("id", "kind", "parent", "candidate", "product", "rule", "run", "walker",
                                          "step", "accepted", "energy", "relax_status")})
        if ev["parent"] is None:
            break
        cur = ev["parent"]
    return chain[::-1]


def unexplored(net, run: Optional[str] = None) -> list:
    """States never used as a parent (and open frontier entries of ``run``)."""
    parents = {r[0] for r in net.db.execute("SELECT DISTINCT parent FROM events WHERE parent IS NOT NULL")}
    out = [s for s in (r[0] for r in net.db.execute("SELECT id FROM structures WHERE is_minimum=1 OR is_initial=1"))
           if s not in parents]
    if run:
        out = sorted(set(out) | {r["structure"] for r in net.frontier(run, "open")})
    return out


def composition_coverage(net) -> list:
    """Per composition: states, minima, lowest energy."""
    out = []
    for r in net.db.execute("SELECT formula, COUNT(*), SUM(is_minimum) FROM structures GROUP BY formula ORDER BY formula"):
        ids = [x[0] for x in net.db.execute("SELECT id FROM structures WHERE formula=?", (r[0],))]
        energies = [e for e in (net.energy(i) for i in ids) if e is not None]
        out.append({"formula": r[0], "states": r[1], "minima": r[2] or 0,
                    "lowest_energy": min(energies) if energies else None})
    return out


def omega_distribution(net, mu: Optional[dict] = None, bins: int = 20, **kw) -> dict:
    """Histogram of Omega (or E) over minima; relative to the lowest value."""
    import numpy as np  # pylint: disable=import-outside-toplevel

    vals = [r["omega"] for r in rank(net, mu, **kw)]
    if not vals:
        return {"counts": [], "edges": []}
    v = np.asarray(vals) - min(vals)
    counts, edges = np.histogram(v, bins=bins)
    return {"counts": counts.tolist(), "edges": edges.tolist(), "minimum": min(vals), "n": len(vals)}


def repeated_minima(net, min_count: int = 2) -> list:
    """Minima discovered several times (across steps, walkers and runs)."""
    return [dict(r) for r in net.db.execute(
        "SELECT id, formula, n_discoveries FROM structures WHERE is_minimum=1 AND n_discoveries>=? "
        "ORDER BY n_discoveries DESC", (min_count,))]


def redundant_events(net) -> list:
    """Transformation events whose relaxed product was already known when they happened."""
    first = {r[0]: r[1] for r in net.db.execute(
        "SELECT product, MIN(id) FROM events WHERE product IS NOT NULL GROUP BY product")}
    return [r[0] for r in net.db.execute("SELECT id, product FROM events WHERE product IS NOT NULL ORDER BY id")
            if first[r[1]] != r[0]]


def motif_query(net, pattern: dict, named: Optional[dict] = None, minima_only: bool = False, limit: int = 1000) -> list:
    """States containing a chemical motif (a :class:`gg.transform.patterns.Pattern` spec), using the
    network's connectivity policy. Returns ``[{id, formula, matches}]``."""
    from gg.selection import Context  # pylint: disable=import-outside-toplevel
    from gg.transform.patterns import Pattern  # pylint: disable=import-outside-toplevel

    pat = Pattern(pattern)
    out = []
    where = "WHERE is_minimum=1" if minima_only else ""
    for r in net.db.execute(f"SELECT id, formula FROM structures {where} ORDER BY id"):
        ctx = Context(net.structure(r["id"]), named=named or {}, max_bond_ratio=net.policy.max_bond_ratio,
                      max_bond=net.policy.max_bond)
        n = sum(1 for _ in zip(range(limit), pat.iter_matches(ctx)))
        if n:
            out.append({"id": r["id"], "formula": r["formula"], "matches": n})
    return out


__all__ += ["trace", "families"]
