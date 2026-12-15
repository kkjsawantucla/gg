"""Periodic graph differences between two structures with a known atom correspondence.

Given structures ``A`` (before) and ``B`` (after) and a correspondence ``m`` (``B`` atom ``k`` is
``A`` atom ``m[k]``, or ``-1`` when it has no partner), :func:`graph_diff` reports

* added / removed atoms and element substitutions; net composition change;
* formed and broken periodic edges ``(i, j, n)`` expressed in ``A``'s atom indices and lattice
  frame, separated from edges to added / removed atoms;
* *image changes*: atom pairs bonded in both structures but through different periodic images
  (a physical change, e.g. a bond across the cell boundary to another neighbour copy);
* coordination changes, region membership changes (optional named selections);
* displacements (wrapping removed, global translation reported separately) and collective
  rearrangements (connected groups of atoms that moved more than a threshold).

Wrapping is factored out exactly: if ``B``'s atom ``k`` sits ``w_k`` cells away from where
``A``'s atom is (``w_k = round(f^B_k - f^A_{m(k)})`` on periodic axes), an edge ``(k, l, n)`` of
``B`` is the edge ``(m(k), m(l), n + w_l - w_k)`` in ``A``'s frame (see :mod:`gg.periodic`). A
structure and its re-wrapped copy therefore have an empty difference.

The output is plain JSON (:meth:`GraphDiff.to_dict`) so it can be stored in the network and later
mined for rule discovery (not implemented in GG 0.8).
"""

from collections import Counter
from dataclasses import dataclass, field
from typing import Optional
import numpy as np
import networkx as nx
from ase import Atoms
from gg.graph import ConnectivityPolicy
from gg.identity import IdentityError, correspondence, validate_mapping
from gg.periodic import PeriodicGraph, canonical_edge
from gg.selection import ID_ARRAY

#: Version of the difference definition (stored with every diff).
DIFF_VERSION = "gd-1"

__all__ = ["DIFF_VERSION", "GraphDiff", "graph_diff", "trajectory_diffs"]


def _ids(atoms: Atoms) -> list:
    if ID_ARRAY in atoms.arrays:
        return [int(x) if x > 0 else None for x in atoms.arrays[ID_ARRAY]]
    return list(range(len(atoms)))


def _frac(atoms: Atoms) -> np.ndarray:
    if abs(np.linalg.det(atoms.cell.array)) < 1e-12:
        return atoms.positions.copy()
    return atoms.positions @ np.linalg.inv(atoms.cell.array)


@dataclass
class GraphDiff:
    """Structured difference (module docstring). Atom references are indices of ``A`` (``a``) or
    of ``B`` (``b``) plus persistent ids (``id``) when available."""

    correspondence: str
    added: list = field(default_factory=list)
    removed: list = field(default_factory=list)
    substituted: list = field(default_factory=list)
    formed: list = field(default_factory=list)
    broken: list = field(default_factory=list)
    formed_new_atoms: list = field(default_factory=list)
    broken_removed_atoms: list = field(default_factory=list)
    image_changes: list = field(default_factory=list)
    coordination: list = field(default_factory=list)
    regions: list = field(default_factory=list)
    displacement: dict = field(default_factory=dict)
    collective: list = field(default_factory=list)
    composition_change: dict = field(default_factory=dict)
    cell_changed: bool = False
    policy: dict = field(default_factory=dict)

    @property
    def connectivity_changed(self) -> bool:
        return bool(self.formed or self.broken or self.formed_new_atoms or self.broken_removed_atoms
                    or self.image_changes)

    @property
    def empty(self) -> bool:
        """No chemical or connectivity change (displacements may remain)."""
        return not (self.connectivity_changed or self.added or self.removed or self.substituted)

    def to_dict(self) -> dict:
        out = {k: v for k, v in self.__dict__.items()}
        out["version"] = DIFF_VERSION
        out["connectivity_changed"] = self.connectivity_changed
        return out

    def summary(self) -> str:
        parts = []
        for k in ("added", "removed", "substituted", "formed", "broken", "image_changes"):
            v = getattr(self, k)
            if v:
                parts.append(f"{k}={len(v)}")
        if self.composition_change:
            parts.append("Δ=" + ",".join(f"{e}{d:+d}" for e, d in self.composition_change.items()))
        d = self.displacement.get("max", 0.0)
        parts.append(f"max_disp={d:.2f}Å")
        return " ".join(parts)


def graph_diff(a: Atoms, b: Atoms, mapping=None, policy=None, threshold: float = 0.5,
               regions: Optional[dict] = None, named: Optional[dict] = None) -> GraphDiff:
    """Difference ``A -> B`` (module docstring).

    Args:
        mapping: ``B`` atom ``k`` -> ``A`` atom ``mapping[k]`` (``-1``: added). Default: persistent
            identifiers (same identity namespace); otherwise :class:`~gg.identity.IdentityError`.
        policy: :class:`~gg.graph.ConnectivityPolicy` (default policy if omitted).
        threshold: displacement (Å) above which an atom counts as moved (collective groups).
        regions: optional ``{name: selection}`` whose membership changes are reported.
    """
    policy = ConnectivityPolicy.from_any(policy)
    level = "verified"
    if mapping is None:
        mapping, level = correspondence(b, a, substitutions=True)
        if mapping is None:
            raise IdentityError("no reliable atom correspondence (different identity namespaces or no gg_id); "
                                "pass an explicit mapping")
    mapping = validate_mapping(mapping, a.numbers, b.numbers, partial=True, elements=False)
    ga, gb = PeriodicGraph.from_atoms(a, policy), PeriodicGraph.from_atoms(b, policy)
    ida, idb = _ids(a), _ids(b)
    inv = {int(m): k for k, m in enumerate(mapping) if m >= 0}
    out = GraphDiff(level, policy=policy.to_dict())
    out.added = [{"b": k, "id": idb[k], "element": b[k].symbol} for k in range(len(b)) if mapping[k] < 0]
    out.removed = [{"a": i, "id": ida[i], "element": a[i].symbol} for i in range(len(a)) if i not in inv]
    out.substituted = [{"a": int(mapping[k]), "b": k, "id": idb[k], "from": a[int(mapping[k])].symbol,
                        "to": b[k].symbol} for k in range(len(b)) if mapping[k] >= 0 and a.numbers[mapping[k]] != b.numbers[k]]
    ca, cb = Counter(a.get_chemical_symbols()), Counter(b.get_chemical_symbols())
    out.composition_change = {e: cb[e] - ca[e] for e in sorted(set(ca) | set(cb)) if cb[e] != ca[e]}
    out.cell_changed = not np.allclose(a.cell.array, b.cell.array, atol=1e-6)

    # wrapping shifts and displacements
    fa, fb = _frac(a), _frac(b)
    pbc = np.asarray(b.pbc, bool)
    w = {}
    disp = {}
    for k, i in enumerate(mapping):
        if i < 0:
            continue
        d = fb[k] - fa[i]
        wk = np.where(pbc, np.rint(d), 0).astype(int)
        w[k] = wk
        cell = b.cell.array if abs(np.linalg.det(b.cell.array)) > 1e-12 else np.eye(3)
        disp[k] = (d - wk) @ cell
    if disp:
        vecs = np.array(list(disp.values()))
        mean = vecs.mean(axis=0)
        norms = np.linalg.norm(vecs, axis=1)
        rel = np.linalg.norm(vecs - mean, axis=1)
        out.displacement = {"max": float(norms.max()), "rms": float(np.sqrt((norms ** 2).mean())),
                            "translation": mean.tolist(), "max_without_translation": float(rel.max()),
                            "moved": [{"b": k, "id": idb[k], "d": float(np.linalg.norm(v))}
                                      for k, v in disp.items() if np.linalg.norm(v) > threshold]}

    # edges in A's frame
    ea = Counter(ga.edges)
    eb, eb_new = Counter(), []
    for k, l, n in gb.edges:
        if mapping[k] < 0 or mapping[l] < 0:
            eb_new.append({"b": [k, l], "ids": [idb[k], idb[l]], "n": list(n)})
            continue
        n2 = np.array(n) + w[l] - w[k]
        eb[canonical_edge(int(mapping[k]), int(mapping[l]), n2)] += 1
    out.formed_new_atoms = eb_new
    kept = set(inv)
    ea_kept = Counter({e: c for e, c in ea.items() if e[0] in kept and e[1] in kept})
    out.broken_removed_atoms = [{"a": [i, j], "ids": [ida[i], ida[j]], "n": list(n)}
                                for (i, j, n), c in ea.items() if not (i in kept and j in kept) for _ in range(c)]

    def ref(i, j, n):
        return {"a": [i, j], "ids": [ida[i], ida[j]], "n": list(n), "elements": [a[i].symbol, a[j].symbol]}

    formed = eb - ea_kept
    broken = ea_kept - eb
    pairs_a = {(i, j) for i, j, _ in ea_kept}
    pairs_b = {(i, j) for i, j, _ in eb}
    both = pairs_a & pairs_b
    for (i, j, n), c in formed.items():
        for _ in range(c):
            (out.image_changes if (i, j) in both else out.formed).append({**ref(i, j, n), "change": "formed"})
    for (i, j, n), c in broken.items():
        for _ in range(c):
            (out.image_changes if (i, j) in both else out.broken).append({**ref(i, j, n), "change": "broken"})

    # coordination
    za, zb = ga.coordination(), gb.coordination()
    out.coordination = [{"a": int(mapping[k]), "b": k, "id": idb[k], "element": b[k].symbol,
                         "before": int(za[mapping[k]]), "after": int(zb[k])}
                        for k in range(len(b)) if mapping[k] >= 0 and za[mapping[k]] != zb[k]]

    # region membership
    if regions:
        from gg.selection import Context  # pylint: disable=import-outside-toplevel

        cta = Context(a, named=named or {}, max_bond_ratio=policy.max_bond_ratio, max_bond=policy.max_bond)
        ctb = Context(b, named=named or {}, max_bond_ratio=policy.max_bond_ratio, max_bond=policy.max_bond)
        for name, sel in regions.items():
            ma, mb = cta.mask(sel), ctb.mask(sel)
            for k, i in enumerate(mapping):
                if i >= 0 and ma[i] != mb[k]:
                    out.regions.append({"region": name, "b": k, "id": idb[k], "entered": bool(mb[k])})

    # collective rearrangements: connected groups (in B) of moved atoms
    moved = {m["b"] for m in out.displacement.get("moved", [])}
    if moved:
        g = nx.Graph()
        g.add_nodes_from(moved)
        g.add_edges_from((k, l) for k, l, _ in gb.edges if k in moved and l in moved and k != l)
        for comp in nx.connected_components(g):
            if len(comp) >= 2:
                comp = sorted(comp)
                out.collective.append({"b": comp, "ids": [idb[k] for k in comp],
                                       "mean_displacement": float(np.mean([np.linalg.norm(disp[k]) for k in comp]))})
    return out


def trajectory_diffs(images, policy=None, threshold: float = 0.5, mapping: str = "ids") -> list:
    """Differences between consecutive frames (MD / SSW / GCBH trajectories).

    ``mapping``: ``"ids"`` (persistent identifiers) or ``"order"`` (frames share the atom order,
    as in an ASE trajectory of one simulation; recorded as ``assumed_order``)."""
    out = []
    for prev, cur in zip(images[:-1], images[1:]):
        if mapping == "order":
            if len(prev) != len(cur):
                raise IdentityError("order mapping needs frames with equal atom counts")
            d = graph_diff(prev, cur, mapping=np.arange(len(cur)), policy=policy, threshold=threshold)
            d.correspondence = "assumed_order"
        else:
            d = graph_diff(prev, cur, policy=policy, threshold=threshold)
        out.append(d)
    return out
