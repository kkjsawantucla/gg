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
from gg import __version__
from gg.utils_graph import graph_fingerprint, graphs_equivalent, is_unique_graph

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
            stored fingerprints are ignored and recomputed from the structures.
        n_records, n_structures (int, optional): counts from the checkpoint; the files are cut
            back to them. ``None`` starts a fresh archive (an existing one is moved aside).
    """

    def __init__(
        self,
        path: str,
        make_graph: Callable[[Atoms], object],
        graph_params: dict,
        n_records: Optional[int] = None,
        n_structures: Optional[int] = None,
    ):
        self.meta_path, self.traj_path = f"{path}.jsonl", f"{path}.traj"
        self.make_graph = make_graph
        self.params = dict(graph_params)
        self.records = []
        self._graphs = {}  # structure index -> graph (lazy cache)
        self._indexes = {}  # method key -> {fingerprint: [structure index]}
        self._stored_fp_valid = True
        self.legacy_graphs = []  # graphs of pre-archive checkpoints (no structures available)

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
    def open_readonly(cls, path: str):
        """Read an existing archive (records and structures) without a graph definition."""
        if not os.path.exists(f"{path}.jsonl"):
            raise FileNotFoundError(f"No archive {path}.jsonl")
        obj = cls.__new__(cls)
        obj.meta_path, obj.traj_path = f"{path}.jsonl", f"{path}.traj"
        obj.make_graph, obj.params, obj._graphs, obj._indexes = None, {}, {}, {}
        obj.legacy_graphs, obj._stored_fp_valid, obj._writer = [], False, None
        with open(obj.meta_path, "r", encoding="utf-8") as f:
            lines = f.read().splitlines()
        obj.records = []
        for line in lines[1:]:
            try:
                obj.records.append(json.loads(line))
            except json.JSONDecodeError:
                break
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
        self._writer.write(atoms.copy())  # plain structure; energy lives in the record
        self.n_structures += 1
        return self.n_structures - 1

    def read_structure(self, index: int) -> Atoms:
        """The structure with trajectory index ``index``."""
        with Trajectory(self.traj_path) as traj:
            return traj[index]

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

    def is_new(self, graph, method="fullgraph", depth: int = 3) -> bool:
        """True if no archived (relaxed or proposed) structure is equivalent to ``graph``."""
        if self.legacy_graphs and not is_unique_graph(graph, self.legacy_graphs, method, depth):
            return False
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
