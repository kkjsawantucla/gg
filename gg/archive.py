"""Persistent archive of relaxed minima with an indexed graph-fingerprint lookup.

Two files, both append-only:

* ``<name>.jsonl``  one small JSON record per minimum (grand potential, energy, composition,
  graph fingerprints, provenance, ...) after one header line describing the graph definition;
* ``<name>.traj``   the structures (ASE trajectory, random access), referenced by index.

Why: the visited-structure set used to be a Python list of networkx graphs pickled into every
checkpoint and scanned linearly. Here a restart reads only the small records, a lookup compares
the proposal's fingerprint with a dict (graphs are rebuilt lazily, only for the few entries that
share the fingerprint), and phase diagrams can read minima without walking directories.

Consistency with the checkpoint is by count: a structure is written before the record that
references it, and on restart both files are cut back to the counts stored in the checkpoint, so
steps that were replayed after a crash never leave duplicates.
"""

import json
import os
from typing import Callable, Optional
from ase import Atoms
from ase.io.trajectory import Trajectory
import numpy as np
from gg import __version__
from gg.descriptors import (
    descriptor_distance, rdf_descriptor, sorted_distance_descriptor, sorted_distance_metric,
)
from gg.graph import GRAPH_VERSION
from gg.identity import pack, unpack
from gg.utils_graph import graph_fingerprint, graphs_equivalent

FORMAT_VERSION = 1


def _tuple(x):
    return tuple(_tuple(i) for i in x) if isinstance(x, list) else x


def _key(method, depth) -> str:
    return f"{sorted(method) if not isinstance(method, str) else method}|{depth}"


def _cut(path: str, n_keep: int):
    """Keep the first ``n_keep`` images of a trajectory."""
    with Trajectory(path) as traj:
        n = len(traj)
        images = [traj[i] for i in range(n_keep)] if n > n_keep else None
    if images is not None:
        with Trajectory(path, "w") as traj:
            for im in images:
                traj.write(im)


class MinimaArchive:
    """See module docstring.

    Args:
        path (str): base name without extension.
        make_graph (callable): ``atoms -> networkx.Graph`` with the run's bond definition.
        graph_params (dict): everything the graph/fingerprint depends on (bond settings,
            ``method``, ``depth``); stored in the header. If it differs from an existing file the
            stored fingerprints are ignored and recomputed from the structures. ``graph_version``
            (:data:`gg.graph.GRAPH_VERSION`) is added automatically, so archives written by
            gg < 0.7 keep their structures and records but their fingerprints are recomputed.
        n_records, n_structures (int, optional): counts from the checkpoint; the files are cut
            back to them. ``None`` starts a fresh archive (an existing one is moved aside).
        geometry (dict, optional): geometry-aware uniqueness, see :mod:`gg.descriptors`. Keys:
            ``descriptor`` (``"sorted"`` | ``"rdf"``), ``rcut``, ``sigma``/``normalize`` (rdf),
            ``tol_post`` (relaxed structures are *new minima* unless a stored relaxed structure of the
            same composition is within this descriptor distance), ``tol_pre`` (the pre-relaxation
            visited filter also requires geometric closeness to a stored *proposal*; ``None``
            keeps the historical graph-only filter) and ``require_graph`` (also require graph
            equivalence; default False: in ``benchmarks/results/uniqueness.json`` the descriptor
            alone separates symmetry twins from different minima better than the descriptor AND the
            graph, because the graph itself is unstable for bonds near the cutoff). ``None`` (default): graph criterion only, as before.
    """

    def __init__(
        self,
        path: str,
        make_graph: Callable[[Atoms], object],
        graph_params: dict,
        n_records: Optional[int] = None,
        n_structures: Optional[int] = None,
        geometry: Optional[dict] = None,
    ):
        self.geometry = dict(geometry) if geometry else None
        self._geo = {}  # (kind, formula) -> [(structure index, descriptor)], built lazily
        self.meta_path, self.traj_path = f"{path}.jsonl", f"{path}.traj"
        self.make_graph = make_graph
        # The graph-definition version is part of the parameters: fingerprints written by another
        # version are never reused (they are recomputed from the stored structures).
        self.params = {**dict(graph_params), "graph_version": GRAPH_VERSION}
        self.records = []
        self._graphs = {}  # structure index -> graph (lazy cache)
        self._indexes = {}  # method key -> {fingerprint: [structure index]}
        self._stored_fp_valid = True

        exists = os.path.exists(self.meta_path)
        if n_records is None and exists:  # fresh run: never mix with, or delete, an older archive
            for ext in (".jsonl", ".traj"):
                k = 1
                while os.path.exists(f"{path}{ext}.prev{k}"):
                    k += 1
                if os.path.exists(path + ext):
                    os.rename(path + ext, f"{path}{ext}.prev{k}")
            exists = False
        if exists:
            self._load(n_records, n_structures)
        else:
            with open(self.meta_path, "w", encoding="utf-8") as f:
                f.write(json.dumps({"format": "gg-archive", "version": FORMAT_VERSION,
                                    "gg": __version__, "graph": self.params}) + "\n")
            Trajectory(self.traj_path, "w").close()
        with Trajectory(self.traj_path) as traj:
            self.n_structures = len(traj)
        self._writer = Trajectory(self.traj_path, "a")

    @classmethod
    def open_readonly(cls, path: str, make_graph=None, graph_params=None, geometry=None):
        """Read an existing archive (records and structures) without writing to it.

        Without ``make_graph`` only records and structures are available. With ``make_graph``
        (and the ``graph_params`` of the run that will query it, plus optionally ``geometry``)
        the object also answers :meth:`is_new` lookups, which is how walkers of a population
        share a frozen archive of visited structures (:mod:`gg.population`). ``add`` is not
        available (there is no writer).
        """
        if not os.path.exists(f"{path}.jsonl"):
            raise FileNotFoundError(f"No archive {path}.jsonl")
        obj = cls.__new__(cls)
        obj.meta_path, obj.traj_path = f"{path}.jsonl", f"{path}.traj"
        obj.make_graph, obj._graphs, obj._indexes = make_graph, {}, {}
        obj.params = {**dict(graph_params or {}), "graph_version": GRAPH_VERSION}
        obj.geometry, obj._geo = (dict(geometry) if geometry else None), {}
        obj._stored_fp_valid, obj._writer = False, None
        with open(obj.meta_path, "r", encoding="utf-8") as f:
            lines = f.read().splitlines()
        if make_graph is not None:
            obj._stored_fp_valid = json.loads(lines[0]).get("graph") == obj.params
        obj.records = []
        for line in lines[1:]:
            try:
                obj.records.append(json.loads(line))
            except json.JSONDecodeError:
                break
        for r in obj.records:
            for name in ("fp", "fp_proposal"):
                if r.get(name) is not None:
                    r[name] = _tuple(r[name])
        with Trajectory(obj.traj_path) as traj:
            obj.n_structures = len(traj)
        return obj

    # ------------------------------------------------------------------ persistence
    def _load(self, n_records, n_structures):
        with open(self.meta_path, "r", encoding="utf-8") as f:
            lines = f.read().splitlines()
        header = json.loads(lines[0])
        self._stored_fp_valid = header.get("graph") == self.params
        records = []
        for line in lines[1:]:
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError:  # torn last line of a crashed write
                break
        if n_records is not None:
            records = records[:n_records]
        with open(self.meta_path, "w", encoding="utf-8") as f:  # drop replayed / torn records
            f.write(lines[0] + "\n" + "".join(json.dumps(r) + "\n" for r in records))
        if n_structures is not None:
            _cut(self.traj_path, n_structures)
        self.records = records
        for r in records:
            for name in ("fp", "fp_proposal"):
                if r.get(name) is not None:
                    r[name] = _tuple(r[name])

    def __len__(self):
        return len(self.records)

    def _write_structure(self, atoms: Atoms) -> int:
        # plain structure (energy lives in the record) + packed ids / custom arrays (gg.identity)
        a = atoms.copy()
        a.calc = None
        self._writer.write(pack(a))
        self.n_structures += 1
        return self.n_structures - 1

    def read_structure(self, index: int) -> Atoms:
        """The structure with trajectory index ``index``."""
        with Trajectory(self.traj_path) as traj:
            return unpack(traj[index])

    def structure(self, record: dict, which: str = "structure") -> Atoms:
        return self.read_structure(record[which])

    # ------------------------------------------------------------------ lookup
    def _graph(self, struct_index: int):
        if struct_index not in self._graphs:
            self._graphs[struct_index] = self.make_graph(self.read_structure(struct_index))
        return self._graphs[struct_index]

    def _index(self, method, depth) -> dict:
        key = _key(method, depth)
        if key not in self._indexes:
            default = key == _key(self.params.get("method", "fullgraph"), self.params.get("depth", 3))
            index = {}
            for r in self.records:
                for fp_name, s_name in (("fp", "structure"), ("fp_proposal", "proposal")):
                    s = r.get(s_name)
                    if s is None or not r.get(s_name + "_indexed", False):
                        continue
                    fp = r.get(fp_name) if default and self._stored_fp_valid else None
                    if fp is None:
                        fp = graph_fingerprint(self._graph(s), method, depth)
                    index.setdefault(fp, []).append(s)
            self._indexes[key] = index
        return self._indexes[key]

    # ------------------------------------------------------------------ geometry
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
        """Descriptors of the stored structures of ``kind`` ("structure" = relaxed minima,
        "proposal" = unrelaxed candidates) with this composition; computed once, on demand."""
        key = (kind, formula)
        if key not in self._geo:
            name = "structure" if kind == "structure" else "proposal"
            wanted = [r[name] for r in self.records if r.get(name) is not None and r.get("formula") == formula]
            with Trajectory(self.traj_path) as traj:
                self._geo[key] = [(i, self._describe(traj[i])) for i in wanted]
        return self._geo[key]

    def _nearest(self, kind, formula, desc) -> float:
        """Smallest descriptor distance to a stored structure of this composition (``inf`` if
        none: a new composition is maximally novel)."""
        return min((self._distance(desc, d) for _, d in self._bucket(kind, formula)), default=float("inf"))

    def _geo_match(self, kind, formula, atoms, graph, tol, desc=None) -> bool:
        """True if a stored structure of ``kind`` is within ``tol`` (and graph-equivalent)."""
        desc = self._describe(atoms) if desc is None else desc
        method, depth = self.params.get("method", "fullgraph"), self.params.get("depth", 3)
        for idx, d in self._bucket(kind, formula):
            if self._distance(desc, d) <= tol and (
                not self.geometry.get("require_graph", False)
                or graph is None
                or graphs_equivalent(graph, self._graph(idx), method, depth)
            ):
                return True
        return False

    def is_new(self, graph, method="fullgraph", depth: int = 3, atoms: Optional[Atoms] = None) -> bool:
        """True if no archived (relaxed or proposed) structure is equivalent to ``graph``.

        With ``geometry.tol_pre`` set and the candidate's ``atoms`` given, a candidate is only
        a duplicate if it is *also* geometrically close (descriptor distance <= ``tol_pre``) to an
        archived proposal of the same composition: topologically equal but physically different
        candidates (fcc vs hcp site, tilted vs upright adsorbate) are no longer merged."""
        if (self.geometry and self.geometry.get("tol_pre") is not None and atoms is not None):
            return not self._geo_match("proposal", atoms.get_chemical_formula(), atoms, graph,
                                       self.geometry["tol_pre"])
        fp = graph_fingerprint(graph, method, depth)
        return not any(
            graphs_equivalent(graph, self._graph(s), method, depth)
            for s in self._index(method, depth).get(fp, ())
        )

    # ------------------------------------------------------------------ writing
    def add(
        self,
        atoms: Atoms,
        kind: str = "minimum",
        proposal: Optional[Atoms] = None,
        proposal_graph=None,
        **meta,
    ) -> dict:
        """Append one record (``meta``: step, energy, omega, modifier, accepted, ...).

        When the archive has a graph definition (``params['check_graphs']``) the fingerprints
        of the structure and of the proposal that led to it are stored and indexed unless an
        equivalent graph is already known.
        """
        method, depth = self.params.get("method", "fullgraph"), self.params.get("depth", 3)
        record = {"id": len(self.records), "kind": kind, "formula": atoms.get_chemical_formula(), **meta}
        pieces = [("structure", atoms, "fp", None)]
        desc_new = None
        if self.geometry and self.geometry.get("tol_post") is not None:
            # post-relaxation minimum deduplication (does not alter the visited-structure index)
            desc_new = self._describe(atoms)
            graph = self.make_graph(atoms) if self.geometry.get("require_graph", False) else None
            record["new_minimum"] = not self._geo_match(
                "structure", record["formula"], atoms, graph, self.geometry["tol_post"], desc_new)
            # structural/compositional novelty in [0, 1]: distance to the nearest stored minimum in
            # units of 3*tol_post (1 for a new composition or anything >= 3 tolerances away)
            near = self._nearest("structure", record["formula"], desc_new)
            record["novelty"] = float(min(near / (3.0 * self.geometry["tol_post"]), 1.0))
        if proposal is not None:
            pieces.append(("proposal", proposal, "fp_proposal", proposal_graph))
        for name, struct, fp_name, known_graph in pieces:
            record[name] = self._write_structure(struct)
            if self.params.get("check_graphs", True):
                graph = known_graph if known_graph is not None else self.make_graph(struct)
                fp = graph_fingerprint(graph, method, depth)
                new = self.is_new(graph, method, depth)
                record[fp_name] = fp
                record[name + "_indexed"] = new
                self._graphs[record[name]] = graph
                if new:  # keep every open index current
                    key = _key(method, depth)
                    if key in self._indexes:
                        self._indexes[key].setdefault(fp, []).append(record[name])
                    for other in list(self._indexes):
                        if other != key:
                            del self._indexes[other]  # rebuilt on demand
        with open(self.meta_path, "a", encoding="utf-8") as f:
            f.write(json.dumps(record, default=_json_default) + "\n")
            f.flush()
            os.fsync(f.fileno())
        self.records.append(record)
        if self.geometry:  # keep the geometry buckets that are already built current
            for kind, name, struct in [("structure", "structure", atoms)] + (
                [("proposal", "proposal", proposal)] if proposal is not None else []
            ):
                key = (kind, record["formula"])
                if key in self._geo:
                    desc = desc_new if (kind == "structure" and desc_new is not None) else self._describe(struct)
                    self._geo[key].append((record[name], desc))
        return record

    def close(self):
        if self._writer is not None:
            self._writer.close()


def _json_default(obj):
    if hasattr(obj, "item"):  # numpy scalar
        return obj.item()
    if isinstance(obj, tuple):
        return list(obj)
    raise TypeError(f"{type(obj)} is not JSON serializable")
