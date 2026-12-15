"""Search memory: a walker's view of the configuration-space network.

Since GG 0.8 the network (:mod:`gg.network`) is the only store of discovered structures. A
:class:`SearchMemory` reads the *records* of one search (a GCBH walker: its run and walker id) or of
a frozen snapshot of many walkers (population sharing), and answers the questions the search asks:

* **visited filter** (:meth:`is_new`): is a proposal equivalent to a structure this search already
  relaxed (minimum or the proposal that led to it)? The criterion is the run's ``graph_method``
  (full graph or centred subgraphs, :mod:`gg.utils_graph`) plus, optionally, the geometric criteria
  ``geometry.tol_pre`` / ``tol_post`` / ``require_graph`` (:mod:`gg.descriptors`). This is a
  *search* criterion and may differ from the network's own deduplication criterion.
* **new minimum / novelty** of a relaxed structure (reward signals of modifier policies);
* **records** (energy, Omega, acceptance, modifier, step, ...) for restarts, populations, the CLI
  and phase diagrams.

Records are network events that carry an ``info.kind`` (``initial``, ``minimum`` or
``candidate``); graphs and descriptors are always computed from the structures *as stored in the
network*, so an uninterrupted run and a restarted run see exactly the same memory. Consistency with
a checkpoint is by count (``n_records``): records written after the checkpoint (a step replayed
after a crash) are ignored on load and found again, idempotently, through their event keys.
"""

import json
from typing import Callable, Optional
import numpy as np
from ase import Atoms
from gg.descriptors import descriptor_distance, rdf_descriptor, sorted_distance_descriptor, sorted_distance_metric
from gg.utils_graph import graph_fingerprint, graphs_equivalent

__all__ = ["SearchMemory", "MEMORY_KINDS"]

MEMORY_KINDS = ("initial", "minimum", "candidate")


def _key(method, depth) -> str:
    return f"{sorted(method) if not isinstance(method, str) else method}|{depth}"


class SearchMemory:
    """See module docstring.

    Args:
        network: :class:`gg.network.Network`.
        make_graph: ``atoms -> networkx.Graph`` with the search's bond definition (``None``: records only).
        graph_params: ``method``, ``depth``, ``check_graphs`` of the search.
        geometry: geometry-aware uniqueness settings (see :class:`gg.gcbh.Gcbh` ``geometry``).
        run, walker: restrict to one search (``None``: every search in the network).
        n_records: keep only the first ``n_records`` matching records (checkpoint count).
        max_event: keep only records with event id <= ``max_event`` (frozen population snapshot).
    """

    def __init__(self, network, make_graph: Optional[Callable] = None, graph_params: Optional[dict] = None,
                 geometry: Optional[dict] = None, run: Optional[str] = None, walker: Optional[str] = None,
                 n_records: Optional[int] = None, max_event: Optional[int] = None):
        self.net, self.make_graph = network, make_graph
        self.params = dict(graph_params or {})
        self.geometry = dict(geometry) if geometry else None
        self.run, self.walker = run, walker
        self._graphs, self._indexes, self._geo = {}, {}, {}
        where, args = ["e.info IS NOT NULL"], []
        if run is not None:
            where.append("e.run = ?")
            args.append(run)
        if walker is not None:
            where.append("e.walker = ?")
            args.append(walker)
        if max_event is not None:
            where.append("e.id <= ?")
            args.append(int(max_event))
        rows = network.db.execute(
            "SELECT e.*, s.formula AS formula FROM events e LEFT JOIN structures s "
            f"ON s.id = COALESCE(e.product, e.candidate) WHERE {' AND '.join(where)} ORDER BY e.id", args).fetchall()
        self.records = [self._record(r) for r in rows]
        if n_records is not None:
            self.records = self.records[: int(n_records)]

    @staticmethod
    def _record(row) -> dict:
        info = json.loads(row["info"]) if row["info"] else {}
        kind = info.pop("kind")
        structure = row["product"] if row["product"] is not None else row["candidate"]
        proposal = row["candidate"] if kind == "minimum" and row["product"] is not None else None
        return {"id": row["id"], "kind": kind, "formula": row["formula"], "structure": structure,
                "proposal": proposal, "energy": row["energy"], "omega": row["omega"],
                "accepted": None if row["accepted"] is None else bool(row["accepted"]), "modifier": row["rule"],
                "step": row["step"], "run": row["run"], "walker": row["walker"], **info}

    def __len__(self):
        return len(self.records)

    def read_structure(self, sid: int) -> Atoms:
        return self.net.structure(sid)

    def structure(self, record: dict, which: str = "structure") -> Atoms:
        return self.read_structure(record[which])

    # ------------------------------------------------------------------ graph criterion
    def _graph(self, sid: int):
        if sid not in self._graphs:
            self._graphs[sid] = self.make_graph(self.read_structure(sid))
        return self._graphs[sid]

    def _index(self, method, depth) -> dict:
        key = _key(method, depth)
        if key not in self._indexes:
            index = {}
            for r in self.records:
                for name in ("structure", "proposal"):
                    sid = r.get(name)
                    if sid is not None:
                        index.setdefault(graph_fingerprint(self._graph(sid), method, depth), set()).add(sid)
            self._indexes[key] = index
        return self._indexes[key]

    # ------------------------------------------------------------------ geometry criterion
    def _describe(self, atoms: Atoms) -> np.ndarray:
        g = self.geometry
        if g.get("descriptor", "sorted") == "rdf":
            return rdf_descriptor(atoms, rcut=g.get("rcut", 5.0), sigma=g.get("sigma", 0.1),
                                  normalize=g.get("normalize", "per_atom")).astype(np.float32)
        return sorted_distance_descriptor(atoms, rcut=g.get("rcut", 4.0))

    def _distance(self, d1, d2) -> float:
        if self.geometry.get("descriptor", "sorted") == "rdf":
            return descriptor_distance(d1, d2)
        return sorted_distance_metric(d1, d2, rcut=self.geometry.get("rcut", 4.0))

    def _bucket(self, kind: str, formula: str) -> list:
        """Descriptors of the stored structures of ``kind`` ("structure": the records' structures,
        "proposal": the proposals that led to minima) with this composition; built on demand."""
        key = (kind, formula)
        if key not in self._geo:
            sids = [r[kind] for r in self.records if r.get(kind) is not None and r.get("formula") == formula]
            self._geo[key] = [(s, self._describe(self.read_structure(s))) for s in sids]
        return self._geo[key]

    def _nearest(self, kind, formula, desc) -> float:
        return min((self._distance(desc, d) for _, d in self._bucket(kind, formula)), default=float("inf"))

    def _geo_match(self, kind, formula, atoms, graph, tol, desc=None) -> bool:
        desc = self._describe(atoms) if desc is None else desc
        method, depth = self.params.get("method", "fullgraph"), self.params.get("depth", 3)
        for sid, d in self._bucket(kind, formula):
            if self._distance(desc, d) <= tol and (
                not self.geometry.get("require_graph", False) or graph is None
                or graphs_equivalent(graph, self._graph(sid), method, depth)):
                return True
        return False

    # ------------------------------------------------------------------ queries
    def is_new(self, graph, method="fullgraph", depth: int = 3, atoms: Optional[Atoms] = None) -> bool:
        """True if no remembered structure is equivalent to the proposal (module docstring)."""
        if self.geometry and self.geometry.get("tol_pre") is not None and atoms is not None:
            return not self._geo_match("proposal", atoms.get_chemical_formula(), atoms, graph, self.geometry["tol_pre"])
        fp = graph_fingerprint(graph, method, depth)
        return not any(graphs_equivalent(graph, self._graph(s), method, depth)
                       for s in sorted(self._index(method, depth).get(fp, ())))

    def assess(self, atoms: Atoms) -> dict:
        """``new_minimum`` / ``novelty`` of a relaxed structure (``geometry.tol_post``), else ``{}``."""
        if not (self.geometry and self.geometry.get("tol_post") is not None):
            return {}
        formula, tol = atoms.get_chemical_formula(), self.geometry["tol_post"]
        desc = self._describe(atoms)
        graph = self.make_graph(atoms) if self.geometry.get("require_graph", False) else None
        new = not self._geo_match("structure", formula, atoms, graph, tol, desc)
        novelty = float(min(self._nearest("structure", formula, desc) / (3.0 * tol), 1.0))
        return {"new_minimum": new, "novelty": novelty}

    # ------------------------------------------------------------------ writing
    def add(self, atoms: Atoms, kind: str = "minimum", proposal: Optional[Atoms] = None, parent: Optional[int] = None,
            energy: Optional[float] = None, omega: Optional[float] = None, accepted: Optional[bool] = None,
            step: Optional[int] = None, calculator: str = "unknown", provenance: Optional[dict] = None,
            n_force_calls: Optional[int] = None, **info) -> dict:
        """Write one record as a network event of this memory's run / walker and return it.

        ``kind``: ``initial`` (a discovery event for the starting structure), ``minimum`` (``atoms``
        is a relaxed structure, ``proposal`` the unrelaxed candidate it came from) or ``candidate``
        (an unrelaxed structure registered as visited). For minima, ``new_minimum`` / ``novelty``
        (:meth:`assess`) are computed *before* the record is added. Event keys are
        ``<run>:<walker>:mem<n>``, so replaying a step after a crash writes nothing new.
        ``provenance``: ``rule``, ``rule_hash``, ``match``, ``trace`` of the proposal."""
        if kind not in MEMORY_KINDS:
            raise ValueError(f"kind must be one of {MEMORY_KINDS}")
        info = {"kind": kind, "calculator": calculator, **info}
        if kind == "minimum":
            info.update(self.assess(atoms))
        key = f"{self.run}:{self.walker}:mem{len(self.records)}"
        net = self.net
        if kind == "initial":
            row = net.db.execute("SELECT id FROM events WHERE key=?", (key,)).fetchone()
            if row is None:
                sid, _, _ = net.add_structure(atoms, "minimum" if energy is not None else "initial", self.run, self.walker)
                if energy is not None:
                    net.add_evaluation(sid, energy, calculator, run=self.run)
                eid, _ = net.add_event("discovery", key=key, product=sid, energy=energy, omega=omega, accepted=accepted,
                                       run=self.run, walker=self.walker, step=step, message="initial structure", info=info)
            else:
                eid = row[0]
        else:
            minimum = kind == "minimum"
            eid = net.record_transformation(
                parent, (proposal if proposal is not None else atoms) if minimum else atoms, atoms if minimum else None, energy=energy, calculator=calculator,
                relax_status="converged" if minimum else "not_relaxed", accepted=accepted, omega=omega, run=self.run,
                walker=self.walker, step=step, key=key, n_force_calls=n_force_calls,
                cost={"force_evaluations": n_force_calls}, info=info, **(provenance or {}))["event"]
        return self._remember(eid)

    def _remember(self, eid: int) -> dict:
        """Append the record of event ``eid`` and keep the open indexes current."""
        row = self.net.db.execute(
            "SELECT e.*, s.formula AS formula FROM events e LEFT JOIN structures s "
            "ON s.id = COALESCE(e.product, e.candidate) WHERE e.id = ?", (eid,)).fetchone()
        record = self._record(row)
        self.records.append(record)
        if self.params.get("check_graphs", True) and self.make_graph is not None:
            for key, index in self._indexes.items():
                method, depth = key.split("|")
                method = method if not method.startswith("[") else json.loads(method.replace("'", '"'))
                for name in ("structure", "proposal"):
                    sid = record.get(name)
                    if sid is not None:
                        index.setdefault(graph_fingerprint(self._graph(sid), method, int(depth)), set()).add(sid)
        for name in ("structure", "proposal"):
            key = (name, record["formula"])
            if record.get(name) is not None and key in self._geo:
                self._geo[key].append((record[name], self._describe(self.read_structure(record[name]))))
        return record
