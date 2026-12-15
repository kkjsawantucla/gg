"""Persistent configuration-space network (SQLite).

The network is a directed multigraph ``K = (V, E)``:

* **states** ``V``: distinct structures (deduplicated, see *Equivalence* below). A state may be a
  generated candidate, a relaxed local minimum, an intermediate, or several of these over time;
  physical energies are stored separately (``evaluations``), never mixed with chemical potentials.
* **events** ``E``: observed relationships, recorded with their full provenance ::

      S_parent --transformation--> S_candidate --relaxation--> S_minimum

  One ``transformation`` event stores parent, candidate, relaxed product (which may differ
  chemically from the intended product), rule id / version / definition hash, match, atom
  correspondence, composition change, graph differences (parent→candidate, candidate→minimum),
  validation and relaxation results, acceptance decision, cost, run, walker and step. Multiple
  events between the same states are retained. ``failure`` events record proposals that produced
  no structure (diagnostics only: they reference no candidate). Events are proposal
  relationships observed during a search, **not** validated elementary reaction steps.

Equivalence (deduplication)
---------------------------
Layered, cheapest first: composition → periodicity and cell (unimodular basis change) →
periodic-graph fingerprint → criterion ``method``:

``periodic_graph_geometry`` (default)  periodic graph equivalence *and* positions within ``tol``
                                       under one correspondence (:func:`gg.periodic.structural_equivalence`)
``periodic_graph_descriptor``          periodic graph equivalence and rotation-invariant
                                       descriptor distance <= ``tol`` (symmetry-aware)
``periodic_graph``                     periodic graph equivalence only (merges fcc/hcp-like
                                       geometric isomers that share labelled connectivity)

Identity metadata (``gg_id``, namespaces) never affects equivalence. When a structure matches an
existing state, the new discovery is still recorded as an event, with the atom mapping onto the
stored state. Uncertain comparisons (search bounds hit) are treated as *different* states.
The criterion, its parameters and version are stored in the database and fixed for its lifetime.

Concurrency
-----------
WAL journal, ``BEGIN IMMEDIATE`` transactions for every write (deduplication is check-and-insert
inside one transaction, so concurrent walkers in separate processes cannot create duplicate
states), and idempotent event insertion by an optional unique event ``key`` (a replayed step
after a crash inserts nothing).
"""

from collections import Counter
from contextlib import contextmanager
import json
import os
import sqlite3
import time
import uuid
from typing import Optional
import numpy as np
from ase import Atoms
from ase.constraints import dict2constraint
from gg import __version__
from gg.descriptors import sorted_distance_descriptor, sorted_distance_metric
from gg.graph import ConnectivityPolicy
from gg.periodic import FINGERPRINT_VERSION, PeriodicGraph, basis_change, fingerprint, periodic_equivalence, \
    structural_equivalence
from gg.selection import ID_ARRAY, NAMESPACE_KEY

SCHEMA_VERSION = 2
EQUIVALENCE_VERSION = "eq-1"
METHODS = ("periodic_graph_geometry", "periodic_graph_descriptor", "periodic_graph")

__all__ = ["Network", "NetworkError", "atoms_to_json", "atoms_from_json", "SCHEMA_VERSION", "METHODS"]

_SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS structures (
    id INTEGER PRIMARY KEY, formula TEXT NOT NULL, composition TEXT NOT NULL, natoms INTEGER,
    pbc TEXT, cell TEXT, fingerprint TEXT, atoms TEXT NOT NULL, identity TEXT,
    is_candidate INTEGER DEFAULT 0, is_minimum INTEGER DEFAULT 0, is_initial INTEGER DEFAULT 0,
    n_discoveries INTEGER DEFAULT 1, first_run TEXT, first_walker TEXT, created REAL);
CREATE INDEX IF NOT EXISTS structures_lookup ON structures (formula, fingerprint);
CREATE TABLE IF NOT EXISTS evaluations (
    id INTEGER PRIMARY KEY, structure INTEGER NOT NULL REFERENCES structures(id), energy REAL,
    calculator TEXT, reference TEXT, fidelity TEXT, status TEXT, fmax REAL, n_force_calls INTEGER,
    cost TEXT, run TEXT, created REAL);
CREATE INDEX IF NOT EXISTS evaluations_structure ON evaluations (structure);
CREATE TABLE IF NOT EXISTS events (
    id INTEGER PRIMARY KEY, key TEXT UNIQUE, kind TEXT NOT NULL,
    parent INTEGER REFERENCES structures(id), candidate INTEGER REFERENCES structures(id),
    product INTEGER REFERENCES structures(id),
    rule TEXT, rule_version TEXT, rule_hash TEXT, match TEXT, correspondence TEXT, mapping TEXT,
    composition_change TEXT, diff_candidate TEXT, diff_product TEXT, validation TEXT, trace TEXT,
    relax_status TEXT, accepted INTEGER, energy REAL, omega REAL, cost TEXT, run TEXT, walker TEXT,
    step INTEGER, message TEXT, info TEXT, created REAL);
CREATE INDEX IF NOT EXISTS events_parent ON events (parent);
CREATE INDEX IF NOT EXISTS events_product ON events (product);
CREATE TABLE IF NOT EXISTS frontier (
    run TEXT NOT NULL, structure INTEGER NOT NULL REFERENCES structures(id), depth INTEGER,
    priority REAL, status TEXT, info TEXT, PRIMARY KEY (run, structure));
CREATE TABLE IF NOT EXISTS runs (id TEXT PRIMARY KEY, kind TEXT, config TEXT, status TEXT, stats TEXT,
    created REAL, updated REAL);
"""


class NetworkError(RuntimeError):
    """Incompatible or corrupt network database."""


def _j(x):
    return None if x is None else json.dumps(x, default=_default)


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.ndarray, set, tuple)):
        return list(o.tolist() if isinstance(o, np.ndarray) else o)
    return str(o)


def atoms_to_json(atoms: Atoms) -> str:
    """Lossless JSON of the structure (positions, cell, pbc, per-atom arrays, constraints and
    identity namespace); calculators and other ``info`` entries are not stored."""
    arrays = {k: np.asarray(v).tolist() for k, v in atoms.arrays.items() if k not in ("numbers", "positions")}
    return json.dumps({"numbers": atoms.numbers.tolist(), "positions": atoms.positions.tolist(),
                       "cell": atoms.cell.array.tolist(), "pbc": atoms.pbc.tolist(), "arrays": arrays,
                       "dtypes": {k: str(atoms.arrays[k].dtype) for k in arrays},
                       "constraints": [c.todict() for c in atoms.constraints],
                       "namespace": atoms.info.get(NAMESPACE_KEY)}, default=_default)


def atoms_from_json(text: str) -> Atoms:
    d = json.loads(text)
    a = Atoms(numbers=d["numbers"], positions=d["positions"], cell=d["cell"], pbc=d["pbc"])
    for k, v in d["arrays"].items():
        arr = np.asarray(v, dtype=d["dtypes"].get(k))
        if k in a.arrays:
            a.arrays[k] = arr
        else:
            a.new_array(k, arr)
    if d["constraints"]:
        a.set_constraint([dict2constraint(c) for c in d["constraints"]])
    if d.get("namespace"):
        a.info[NAMESPACE_KEY] = d["namespace"]
    return a


class Network:
    """Configuration-space network stored in one SQLite file (module docstring).

    Args:
        path: database file (created if missing).
        policy: connectivity policy (:class:`~gg.graph.ConnectivityPolicy` or mapping). Fixed
            at creation; reopening with a different policy raises :class:`NetworkError`
            (``None`` adopts the stored one).
        equivalence: ``{method, tol}`` (module docstring). Fixed at creation like ``policy``.
        readonly: open without writing (queries, CLI inspection).
    """

    def __init__(self, path: str, policy=None, equivalence: Optional[dict] = None, readonly: bool = False,
                 timeout: float = 120.0):
        self.path = path
        exists = os.path.exists(path)
        if readonly and not exists:
            raise FileNotFoundError(f"no network database {path}")
        uri = f"file:{path}?mode=ro" if readonly else f"file:{path}"
        self.db = sqlite3.connect(uri, uri=True, timeout=timeout, isolation_level=None)
        self.db.row_factory = sqlite3.Row
        self.readonly = readonly
        if not readonly:
            self.db.execute("PRAGMA journal_mode=WAL")
            self.db.execute("PRAGMA foreign_keys=ON")
            self.db.executescript(_SCHEMA)
        stored = self.meta()
        if stored:
            if int(stored.get("schema", 0)) != SCHEMA_VERSION:
                raise NetworkError(f"{path}: schema {stored.get('schema')} (this GG writes {SCHEMA_VERSION})")
            self.policy = ConnectivityPolicy.from_any({k: v for k, v in stored["policy"].items() if k != "graph_version"})
            if stored["policy"].get("graph_version") != self.policy.to_dict()["graph_version"]:
                raise NetworkError(f"{path}: written with graph definition {stored['policy'].get('graph_version')}")
            if policy is not None and ConnectivityPolicy.from_any(policy).key != self.policy.key:
                raise NetworkError(f"{path}: stored connectivity policy {self.policy.to_dict()} differs from requested")
            self.equivalence = stored["equivalence"]
            if equivalence is not None and _equivalence(equivalence) != self.equivalence:
                raise NetworkError(f"{path}: stored equivalence {self.equivalence} differs from requested")
        else:
            if readonly:
                raise NetworkError(f"{path} is not a GG network")
            self.policy = ConnectivityPolicy.from_any(policy)
            self.equivalence = _equivalence(equivalence)
            with self.transaction():
                for k, v in {"schema": SCHEMA_VERSION, "gg": __version__, "policy": self.policy.to_dict(),
                             "equivalence": self.equivalence, "fingerprint": FINGERPRINT_VERSION,
                             "created": time.time()}.items():
                    self.db.execute("INSERT OR REPLACE INTO meta VALUES (?, ?)", (k, json.dumps(v)))
        self._graphs = {}
        self._desc = {}

    # ------------------------------------------------------------------ basics
    def meta(self) -> dict:
        try:
            return {r["key"]: json.loads(r["value"]) for r in self.db.execute("SELECT key, value FROM meta")}
        except sqlite3.OperationalError:
            return {}

    @contextmanager
    def transaction(self):
        """``BEGIN IMMEDIATE`` ... ``COMMIT`` (rollback on error). Re-entrant."""
        if self.db.in_transaction:
            yield
            return
        self.db.execute("BEGIN IMMEDIATE")
        try:
            yield
        except BaseException:
            self.db.execute("ROLLBACK")
            raise
        self.db.execute("COMMIT")

    def close(self):
        self.db.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __len__(self):
        return self.db.execute("SELECT COUNT(*) FROM structures").fetchone()[0]

    def n_events(self, kind: Optional[str] = None) -> int:
        if kind:
            return self.db.execute("SELECT COUNT(*) FROM events WHERE kind=?", (kind,)).fetchone()[0]
        return self.db.execute("SELECT COUNT(*) FROM events").fetchone()[0]

    def structure(self, sid: int) -> Atoms:
        row = self.db.execute("SELECT atoms FROM structures WHERE id=?", (int(sid),)).fetchone()
        if row is None:
            raise KeyError(f"no state {sid}")
        return atoms_from_json(row["atoms"])

    def state(self, sid: int) -> dict:
        row = self.db.execute("SELECT * FROM structures WHERE id=?", (int(sid),)).fetchone()
        if row is None:
            raise KeyError(f"no state {sid}")
        d = dict(row)
        d.pop("atoms")
        d["composition"] = json.loads(d["composition"])
        d["identity"] = json.loads(d["identity"]) if d["identity"] else None
        d["energy"] = self.energy(sid)
        return d

    def states(self, where: str = "", args=()) -> list:
        rows = self.db.execute(f"SELECT id FROM structures {where} ORDER BY id", args).fetchall()
        return [self.state(r["id"]) for r in rows]

    def event(self, eid: int) -> dict:
        row = self.db.execute("SELECT * FROM events WHERE id=?", (int(eid),)).fetchone()
        return _event(row)

    def events(self, where: str = "", args=()) -> list:
        return [_event(r) for r in self.db.execute(f"SELECT * FROM events {where} ORDER BY id", args)]

    # ------------------------------------------------------------------ equivalence
    def graph(self, sid: int, atoms: Optional[Atoms] = None) -> PeriodicGraph:
        if sid not in self._graphs:
            self._graphs[sid] = PeriodicGraph.from_atoms(atoms if atoms is not None else self.structure(sid), self.policy)
        return self._graphs[sid]

    def _descriptor(self, sid, atoms):
        if sid not in self._desc:
            self._desc[sid] = sorted_distance_descriptor(atoms, rcut=self.equivalence.get("rcut", 4.0))
        return self._desc[sid]

    def find(self, atoms: Atoms, graph: Optional[PeriodicGraph] = None, fp: Optional[str] = None):
        """``(state id, mapping)`` of an equivalent stored state or ``(None, None)``.

        ``mapping[k]`` is the stored atom corresponding to atom ``k`` of ``atoms``."""
        graph = graph or PeriodicGraph.from_atoms(atoms, self.policy)
        fp = fp or fingerprint(graph)
        method, tol = self.equivalence["method"], self.equivalence["tol"]
        rows = self.db.execute("SELECT id, atoms FROM structures WHERE formula=? AND fingerprint=? ORDER BY id",
                               (atoms.get_chemical_formula(), fp)).fetchall()
        for row in rows:
            other = atoms_from_json(row["atoms"])
            if tuple(other.pbc) != tuple(atoms.pbc) or basis_change(atoms.cell.array, other.cell.array, atoms.pbc,
                                                                      tol=1e-3) is None:
                continue
            g2 = self.graph(row["id"], other)
            if method == "periodic_graph_geometry":
                eq = structural_equivalence(atoms, other, self.policy, tol, graph, g2)
            else:
                eq = periodic_equivalence(graph, g2, atoms.cell.array, other.cell.array)
                if eq and method == "periodic_graph_descriptor":
                    d = sorted_distance_metric(sorted_distance_descriptor(atoms, rcut=self.equivalence.get("rcut", 4.0)),
                                               self._descriptor(row["id"], other), rcut=self.equivalence.get("rcut", 4.0))
                    eq.equivalent = d <= tol
            if eq.equivalent and eq.conclusive:
                return row["id"], eq.perm
        return None, None

    # ------------------------------------------------------------------ writing
    def add_structure(self, atoms: Atoms, role: str = "candidate", run: Optional[str] = None,
                      walker: Optional[str] = None):
        """Insert ``atoms`` or match it to an existing state. Returns ``(id, new, mapping)``;
        ``role``: ``candidate`` | ``minimum`` | ``initial`` | ``intermediate``."""
        if role not in ("candidate", "minimum", "initial", "intermediate"):
            raise ValueError(f"unknown role {role!r}")
        graph = PeriodicGraph.from_atoms(atoms, self.policy)
        fp = fingerprint(graph)
        flag = {"candidate": "is_candidate", "minimum": "is_minimum", "initial": "is_initial"}.get(role)
        with self.transaction():  # check-and-insert is atomic across processes
            sid, mapping = self.find(atoms, graph, fp)
            if sid is not None:
                sets = "n_discoveries = n_discoveries + 1" + (f", {flag} = 1" if flag else "")
                self.db.execute(f"UPDATE structures SET {sets} WHERE id=?", (sid,))
                return sid, False, mapping
            comp = dict(sorted(Counter(atoms.get_chemical_symbols()).items()))
            ident = {"namespace": atoms.info.get(NAMESPACE_KEY), "level": atoms.info.get("gg_identity"),
                     "has_ids": ID_ARRAY in atoms.arrays}
            cur = self.db.execute(
                "INSERT INTO structures (formula, composition, natoms, pbc, cell, fingerprint, atoms, identity, "
                "is_candidate, is_minimum, is_initial, first_run, first_walker, created) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (atoms.get_chemical_formula(), json.dumps(comp), len(atoms), _j(atoms.pbc.tolist()),
                 _j(atoms.cell.array.tolist()), fp, atoms_to_json(atoms), _j(ident), int(role == "candidate"),
                 int(role == "minimum"), int(role == "initial"), run, walker, time.time()))
            sid = cur.lastrowid
            self._graphs[sid] = graph
            return sid, True, list(range(len(atoms)))

    def add_evaluation(self, sid: int, energy: Optional[float], calculator: str = "unknown",
                       reference: Optional[str] = None, fidelity: str = "default", status: str = "converged",
                       fmax: Optional[float] = None, n_force_calls: Optional[int] = None, cost=None,
                       run: Optional[str] = None) -> int:
        """Physical energy of a state from one calculator (no chemical potentials). ``reference``
        names the energy reference / reservoir convention; :mod:`gg.thermo` never mixes different
        ``(calculator, reference)`` pairs."""
        with self.transaction():
            cur = self.db.execute(
                "INSERT INTO evaluations (structure, energy, calculator, reference, fidelity, status, fmax, "
                "n_force_calls, cost, run, created) VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                (int(sid), None if energy is None else float(energy), calculator, reference, fidelity, status,
                 fmax, n_force_calls, _j(cost), run, time.time()))
            return cur.lastrowid

    def energy(self, sid: int, calculator: Optional[str] = None, reference: Optional[str] = None) -> Optional[float]:
        """Lowest converged energy of a state (optionally for one calculator / reference)."""
        q = "SELECT MIN(energy) FROM evaluations WHERE structure=? AND energy IS NOT NULL AND status='converged'"
        args = [int(sid)]
        if calculator is not None:
            q += " AND calculator=?"
            args.append(calculator)
        if reference is not None:
            q += " AND reference IS ?"
            args.append(reference)
        return self.db.execute(q, args).fetchone()[0]

    def evaluations(self, sid: Optional[int] = None) -> list:
        if sid is None:
            return [dict(r) for r in self.db.execute("SELECT * FROM evaluations ORDER BY id")]
        return [dict(r) for r in self.db.execute("SELECT * FROM evaluations WHERE structure=? ORDER BY id", (sid,))]

    def add_event(self, kind: str, key: Optional[str] = None, **fields) -> tuple:
        """Insert an event; returns ``(id, inserted)``. With ``key`` the insert is idempotent:
        an existing event with that key is returned unchanged (``inserted`` False)."""
        if kind not in ("transformation", "failure", "relaxation", "discovery"):
            raise ValueError(f"unknown event kind {kind!r}")
        cols = ["parent", "candidate", "product", "rule", "rule_version", "rule_hash", "match", "correspondence",
                "mapping", "composition_change", "diff_candidate", "diff_product", "validation", "trace",
                "relax_status", "accepted", "energy", "omega", "cost", "run", "walker", "step", "message", "info"]
        unknown = set(fields) - set(cols)
        if unknown:
            raise ValueError(f"unknown event fields {sorted(unknown)}")
        jsonish = {"match", "mapping", "composition_change", "diff_candidate", "diff_product", "validation",
                   "trace", "cost", "info"}
        vals = [(_j(fields.get(c)) if c in jsonish else fields.get(c)) for c in cols]
        if vals[cols.index("accepted")] is not None:
            vals[cols.index("accepted")] = int(bool(vals[cols.index("accepted")]))
        key = key or uuid.uuid4().hex
        with self.transaction():
            cur = self.db.execute(
                f"INSERT OR IGNORE INTO events (key, kind, {', '.join(cols)}, created) "
                f"VALUES (?, ?, {', '.join('?' * len(cols))}, ?)", [key, kind, *vals, time.time()])
            if cur.rowcount == 0:
                return self.db.execute("SELECT id FROM events WHERE key=?", (key,)).fetchone()[0], False
            return cur.lastrowid, True

    def has_event(self, key: str) -> bool:
        return self.db.execute("SELECT 1 FROM events WHERE key=?", (key,)).fetchone() is not None

    # ------------------------------------------------------------------ high level
    def record_transformation(self, parent: Optional[int], candidate: Optional[Atoms], product: Optional[Atoms] = None,
                              rule: Optional[str] = None, rule_version: Optional[str] = None,
                              rule_hash: Optional[str] = None, match=None, trace=None, energy: Optional[float] = None,
                              calculator: str = "unknown", reference: Optional[str] = None, relax_status: Optional[str] = None,
                              accepted: Optional[bool] = None, omega: Optional[float] = None, cost=None,
                              run: Optional[str] = None, walker: Optional[str] = None, step: Optional[int] = None,
                              key: Optional[str] = None, parent_atoms: Optional[Atoms] = None,
                              validation=None, message: Optional[str] = None, n_force_calls=None,
                              info: Optional[dict] = None) -> dict:
        """Record ``parent --rule--> candidate --relaxation--> product`` (module docstring).

        ``candidate`` None records a ``failure`` event (proposal produced no structure). ``product``
        None means the candidate was not relaxed (or relaxation failed: give ``relax_status``).
        ``info``: search-specific record data (see :mod:`gg.memory`). Graph differences use
        persistent atom identifiers when parent, candidate and product share
        an identity namespace; otherwise they are omitted and the correspondence is ``unknown``.
        """
        from gg.diff import graph_diff  # pylint: disable=import-outside-toplevel
        from gg.identity import IdentityError  # pylint: disable=import-outside-toplevel

        if key is not None and self.has_event(key):  # idempotent replay: nothing is re-added
            row = self.db.execute("SELECT * FROM events WHERE key=?", (key,)).fetchone()
            return {**_event(row), "event": row["id"], "replayed": True, "inserted": False,
                    "candidate_new": False, "product_new": False}
        common = dict(rule=rule, rule_version=rule_version, rule_hash=rule_hash, match=match, trace=trace,
                      run=run, walker=walker, step=step, cost=cost, validation=validation, info=info)
        if candidate is None:
            eid, _ = self.add_event("failure", key=key, parent=parent, message=message, **common)
            return {"event": eid, "kind": "failure"}
        with self.transaction():
            cid, cnew, cmap = self.add_structure(candidate, "candidate", run, walker)
            pid = pnew = pmap = None
            if product is not None:
                pid, pnew, pmap = self.add_structure(product, "minimum", run, walker)
                if energy is not None:
                    self.add_evaluation(pid, energy, calculator, reference, status=relax_status or "converged",
                                        n_force_calls=n_force_calls, cost=cost, run=run)
            diffs, level = {}, "unknown"
            pa = parent_atoms if parent_atoms is not None else (self.structure(parent) if parent is not None else None)
            for name, (x, y) in {"diff_candidate": (pa, candidate), "diff_product": (candidate, product)}.items():
                if x is None or y is None:
                    continue
                try:
                    d = graph_diff(x, y, policy=self.policy)
                    diffs[name] = d.to_dict()
                    level = d.correspondence
                except IdentityError:
                    diffs[name] = None
            comp = None
            if pa is not None:
                ca, cb = Counter(pa.get_chemical_symbols()), Counter((product if product is not None else candidate)
                                                                    .get_chemical_symbols())
                comp = {e: cb[e] - ca[e] for e in sorted(set(ca) | set(cb)) if cb[e] != ca[e]}
            eid, inserted = self.add_event(
                "transformation", key=key, parent=parent, candidate=cid, product=pid, correspondence=level,
                mapping={"candidate": cmap, "product": pmap}, composition_change=comp, relax_status=relax_status,
                accepted=accepted, energy=energy, omega=omega, message=message, **diffs, **common)
        return {"event": eid, "inserted": inserted, "candidate": cid, "candidate_new": cnew, "product": pid,
                "product_new": pnew, "kind": "transformation"}

    # ------------------------------------------------------------------ frontier
    def frontier_push(self, run: str, sid: int, depth: int, priority: float = 0.0, info=None):
        with self.transaction():
            self.db.execute("INSERT OR IGNORE INTO frontier VALUES (?,?,?,?,?,?)",
                            (run, int(sid), int(depth), float(priority), "open", _j(info)))

    def frontier(self, run: str, status: Optional[str] = "open") -> list:
        q = "SELECT * FROM frontier WHERE run=?" + (" AND status=?" if status else "")
        args = (run, status) if status else (run,)
        return [dict(r) for r in self.db.execute(q + " ORDER BY rowid", args)]

    def frontier_set(self, run: str, sid: int, status: str, info=None):
        with self.transaction():
            self.db.execute("UPDATE frontier SET status=?, info=COALESCE(?, info) WHERE run=? AND structure=?",
                            (status, _j(info), run, int(sid)))

    def run_record(self, run: str, kind: Optional[str] = None, config=None, status: Optional[str] = None,
                   stats=None) -> dict:
        """Create or update a run record; returns it."""
        with self.transaction():
            row = self.db.execute("SELECT * FROM runs WHERE id=?", (run,)).fetchone()
            now = time.time()
            if row is None:
                self.db.execute("INSERT INTO runs VALUES (?,?,?,?,?,?,?)",
                                (run, kind, _j(config), status or "running", _j(stats), now, now))
            else:
                self.db.execute("UPDATE runs SET status=COALESCE(?, status), stats=COALESCE(?, stats), "
                                "config=COALESCE(?, config), updated=? WHERE id=?",
                                (status, _j(stats), _j(config), now, run))
            row = self.db.execute("SELECT * FROM runs WHERE id=?", (run,)).fetchone()
        d = dict(row)
        for k in ("config", "stats"):
            d[k] = json.loads(d[k]) if d[k] else None
        return d

    def runs(self) -> list:
        out = []
        for r in self.db.execute("SELECT * FROM runs ORDER BY created"):
            d = dict(r)
            for k in ("config", "stats"):
                d[k] = json.loads(d[k]) if d[k] else None
            out.append(d)
        return out

    # ------------------------------------------------------------------ integrity
    def check(self) -> list:
        """Integrity problems (empty list: consistent). Checks SQLite integrity, references,
        stored fingerprints against recomputed ones, and duplicate states."""
        problems = []
        ok = self.db.execute("PRAGMA integrity_check").fetchone()[0]
        if ok != "ok":
            problems.append(f"sqlite integrity: {ok}")
        for col in ("parent", "candidate", "product"):
            n = self.db.execute(f"SELECT COUNT(*) FROM events WHERE {col} IS NOT NULL AND {col} NOT IN "
                                "(SELECT id FROM structures)").fetchone()[0]
            if n:
                problems.append(f"{n} events reference missing {col} states")
        n = self.db.execute("SELECT COUNT(*) FROM events WHERE kind='failure' AND candidate IS NOT NULL").fetchone()[0]
        if n:
            problems.append(f"{n} failure events reference a candidate")
        seen = {}
        for row in self.db.execute("SELECT id, formula, fingerprint, atoms FROM structures ORDER BY id"):
            atoms = atoms_from_json(row["atoms"])
            fp = fingerprint(PeriodicGraph.from_atoms(atoms, self.policy))
            if fp != row["fingerprint"]:
                problems.append(f"state {row['id']}: stored fingerprint differs from recomputed")
            for other in seen.get((row["formula"], fp), []):
                if structural_equivalence(atoms, other[1], self.policy, self.equivalence["tol"]) \
                        and self.equivalence["method"] == "periodic_graph_geometry":
                    problems.append(f"states {other[0]} and {row['id']} are equivalent (duplicate)")
            seen.setdefault((row["formula"], fp), []).append((row["id"], atoms))
        return problems

    def to_networkx(self, include_failures: bool = False):
        """``networkx.MultiDiGraph``: nodes = states, edges = transformation events
        (parent→product, or parent→candidate when not relaxed)."""
        import networkx as nx  # pylint: disable=import-outside-toplevel

        g = nx.MultiDiGraph()
        for r in self.db.execute("SELECT id, formula, is_minimum, is_candidate, n_discoveries FROM structures"):
            g.add_node(r["id"], formula=r["formula"], minimum=bool(r["is_minimum"]), candidate=bool(r["is_candidate"]),
                       discoveries=r["n_discoveries"], energy=self.energy(r["id"]))
        for r in self.db.execute("SELECT * FROM events WHERE parent IS NOT NULL ORDER BY id"):
            if r["kind"] == "failure":
                if include_failures:
                    g.add_node(f"failure:{r['id']}")
                    g.add_edge(r["parent"], f"failure:{r['id']}", key=r["id"], rule=r["rule"], kind="failure")
                continue
            target = r["product"] if r["product"] is not None else r["candidate"]
            if target is not None:
                g.add_edge(r["parent"], target, key=r["id"], rule=r["rule"], kind=r["kind"],
                           accepted=r["accepted"], candidate=r["candidate"])
        return g


def _equivalence(spec) -> dict:
    spec = dict(spec or {})
    method = spec.pop("method", "periodic_graph_geometry")
    if method not in METHODS:
        raise ValueError(f"equivalence method must be one of {METHODS}, got {method!r}")
    tol = float(spec.pop("tol", 0.2 if method == "periodic_graph_geometry" else 0.05))
    out = {"method": method, "tol": tol, "version": EQUIVALENCE_VERSION}
    if "rcut" in spec:
        out["rcut"] = float(spec.pop("rcut"))
    if spec:
        raise ValueError(f"unknown equivalence keys {sorted(spec)}")
    return out


def _event(row) -> dict:
    if row is None:
        return None
    d = dict(row)
    for k in ("match", "mapping", "composition_change", "diff_candidate", "diff_product", "validation", "trace", "cost",
              "info"):
        if d.get(k):
            d[k] = json.loads(d[k])
    if d.get("accepted") is not None:
        d["accepted"] = bool(d["accepted"])
    return d
