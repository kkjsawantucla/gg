"""First-class molecular fragments: internal geometry, labelled atoms, anchors and symmetry.

A :class:`Fragment` is a rigid template (or an instance cut out of a structure) with

* atom **labels** (``O1``, ``O2``, ``H``...), unique inside the fragment,
* a connectivity **graph** (covalent-radius criterion, same convention as :mod:`gg.graph`),
* **anchor sets**: alternative ordered tuples of atom indices that may bind to the surface
  (``HCOO``: ``(O1, O2)`` bidentate, ``(O1,)``/``(O2,)`` monodentate),
* an optional **orientation vector** (``from`` atom -> ``to`` atom or centroid) that points away from the
  surface in the "up" pose,
* graph **automorphisms** (symmetry-equivalent atoms/anchors), used to reduce anchor alternatives and to
  deduplicate placements,
* an exact **composition** and a **reservoir** identity (what the fragment is exchanged with).

Nothing here assumes organic chemistry: any element combination is accepted. Geometry is not
validated chemically; it is a *template* supplied by the user or by the small bundled table
:data:`TEMPLATES` (H, O, OH, H2O, CO, NO, O2, HCOO, CO3, SiO2, ZnOH, ...). Other names fall back to
:mod:`gg.data` and ``ase.collections.g2``. Nothing requires a name: an ``ase.Atoms`` works.
"""

from collections import Counter
from itertools import combinations, permutations
from typing import Iterable, Optional, Sequence, Union
import numpy as np
import networkx as nx
from networkx.algorithms import isomorphism
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii


class FragmentError(ValueError):
    """Invalid or degenerate fragment definition."""


# Idealised gas-phase templates (Angstrom). Anchors are listed explicitly where the default
# (every non-hydrogen atom of the first element) would be wrong. These are geometric templates, not
# optimised structures: relaxation is the calculator's job.
TEMPLATES = {
    "H": dict(symbols="H", pos=[[0, 0, 0]]),
    "O": dict(symbols="O", pos=[[0, 0, 0]]),
    "C": dict(symbols="C", pos=[[0, 0, 0]]),
    "N": dict(symbols="N", pos=[[0, 0, 0]]),
    "OH": dict(symbols="OH", pos=[[0, 0, 0], [0, 0, 0.97]], anchors=[["O"]]),
    "H2O": dict(symbols="OHH", labels=["O", "H1", "H2"],
                pos=[[0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587]], anchors=[["O"]]),
    "CO": dict(symbols="CO", pos=[[0, 0, 0], [0, 0, 1.15]], anchors=[["C"]]),
    "NO": dict(symbols="NO", pos=[[0, 0, 0], [0, 0, 1.15]], anchors=[["N"], ["O"]]),
    "O2": dict(symbols="OO", labels=["O1", "O2"], pos=[[0, 0, 0], [0, 0, 1.21]],
               anchors=[["O1"], ["O1", "O2"]]),
    "HCOO": dict(symbols="HCOO", labels=["H", "C", "O1", "O2"],
                 pos=[[0, 0, 1.09 + 0.0], [0, 0, 0], [1.10, 0, -0.67], [-1.10, 0, -0.67]],
                 anchors=[["O1", "O2"], ["O1"], ["O2"]]),
    "CO3": dict(symbols="COOO", labels=["C", "O1", "O2", "O3"],
                pos=[[0, 0, 0], [0, 1.29, 0], [1.117, -0.645, 0], [-1.117, -0.645, 0]],
                anchors=[["O1", "O2", "O3"], ["O1", "O2"], ["O1"]]),
    "SiO2": dict(symbols="SiOO", labels=["Si", "O1", "O2"],
                 pos=[[0, 0, 0], [1.54, 0, 0], [-1.54, 0, 0]], anchors=[["O1", "O2"], ["O1"], ["Si"]]),
    "ZnOH": dict(symbols="ZnOH", labels=["Zn", "O", "H"],
                 pos=[[0, 0, 0], [0, 0, 1.85], [0, 0, 2.82]], anchors=[["Zn"], ["Zn", "O"], ["O"]]),
    "ZnO": dict(symbols="ZnO", labels=["Zn", "O"], pos=[[0, 0, 0], [0, 0, 1.72]],
                anchors=[["Zn", "O"], ["Zn"], ["O"]]),
}
ALIASES = {"formate": "HCOO", "carbonate": "CO3", "hydroxyl": "OH", "water": "H2O", "oxygen": "O2",
           "carbon monoxide": "CO", "nitric oxide": "NO", "silica": "SiO2"}


def _graph(atoms: Atoms, max_bond_ratio: float = 1.2, max_bond: float = 0.0) -> nx.Graph:
    """Covalent-radius connectivity of an isolated fragment (no periodicity)."""
    g = nx.Graph()
    for i, s in enumerate(atoms.get_chemical_symbols()):
        g.add_node(i, symbol=s)
    pos, num = atoms.positions, atoms.numbers
    for i, j in combinations(range(len(atoms)), 2):
        d = np.linalg.norm(pos[i] - pos[j])
        if d <= max(max_bond, max_bond_ratio * (covalent_radii[num[i]] + covalent_radii[num[j]])):
            g.add_edge(i, j)
    return g


class Fragment:
    """A molecular fragment (see module docstring).

    Args:
        atoms: internal geometry (positions in a molecular frame; cell/pbc are ignored).
        name: species name / formula label.
        labels: unique label per atom (default ``<symbol><k>`` where needed, bare symbol if unique).
        anchors: alternative anchor assignments, each a sequence of labels or indices
            (``None``: every atom that is not hydrogen, falling back to all atoms, one mono set per atom).
        orientation: ``(from, to)`` labels/indices (``to`` may be ``"rest"``: centroid of non-anchor
            atoms); default: first anchor set -> centroid of the non-anchor atoms.
        reservoir: reservoir label this fragment is exchanged with (default: its formula).
        max_bond_ratio, max_bond: connectivity criterion of the internal graph.
    """

    def __init__(self, atoms: Atoms, name: Optional[str] = None, labels: Optional[Sequence[str]] = None,
                 anchors: Optional[Sequence[Sequence[Union[int, str]]]] = None,
                 orientation: Optional[Sequence] = None, reservoir: Optional[str] = None,
                 max_bond_ratio: float = 1.2, max_bond: float = 0.0):
        if len(atoms) == 0:
            raise FragmentError("empty fragment")
        self.atoms = Atoms(atoms.numbers.copy(), positions=atoms.positions - atoms.positions.mean(axis=0))
        self.name = name or self.atoms.get_chemical_formula()
        self.max_bond_ratio, self.max_bond = max_bond_ratio, max_bond
        self.labels = list(labels) if labels is not None else self._default_labels()
        if len(set(self.labels)) != len(self.labels) or len(self.labels) != len(self.atoms):
            raise FragmentError(f"labels must be unique, one per atom: {self.labels}")
        self.graph = _graph(self.atoms, max_bond_ratio, max_bond)
        self.reservoir = reservoir or self.atoms.get_chemical_formula()
        specs = anchors if anchors is not None else self._default_anchors()
        self.anchor_sets = [tuple(self.index(a) for a in s) for s in specs]
        for s in self.anchor_sets:
            if len(set(s)) != len(s) or not s:
                raise FragmentError(f"anchor sets need distinct atoms: {s}")
        self._orientation = orientation
        self._autos = None
        self.symmetry_tolerance = 0.2

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_name(cls, name: str, **kw) -> "Fragment":
        """Bundled template, else :mod:`gg.data` adsorbate, else ASE g2 molecule, else an element."""
        key = ALIASES.get(name, name)
        if key in TEMPLATES:
            t = TEMPLATES[key]
            atoms = Atoms(_symbols(t["symbols"], t.get("labels")), positions=np.array(t["pos"], float))
            kw.setdefault("labels", t.get("labels"))
            kw.setdefault("anchors", t.get("anchors"))
            return cls(atoms, name=key, **kw)
        from gg.data import adsorbates  # pylint: disable=import-outside-toplevel
        if key in adsorbates:
            return cls(adsorbates[key], name=key, **kw)
        from ase.build import molecule  # pylint: disable=import-outside-toplevel
        from ase.collections import g2  # pylint: disable=import-outside-toplevel
        if key in g2.names:
            return cls(molecule(key), name=key, **kw)
        from ase.data import chemical_symbols  # pylint: disable=import-outside-toplevel
        if key in chemical_symbols[1:]:  # any element is a one-atom fragment
            return cls(Atoms(key, positions=[[0, 0, 0]]), name=key, **kw)
        raise FragmentError(f"unknown fragment '{name}': give an ase.Atoms or one of {sorted(TEMPLATES)}")

    @classmethod
    def coerce(cls, spec, **kw) -> "Fragment":
        """Fragment from a Fragment, name, Atoms, or a mapping ``{species|atoms|file, anchors, labels, ...}``."""
        if isinstance(spec, Fragment):
            return spec
        if isinstance(spec, Atoms):
            return cls(spec, **kw)
        if isinstance(spec, str):
            return cls.from_name(spec, **kw)
        if isinstance(spec, dict):
            spec = dict(spec)
            src = spec.pop("species", None) or spec.pop("name", None)
            if isinstance(src, (dict, Fragment, Atoms)):  # nested definition: {species: {symbols: ..}}
                return cls.coerce(src, **{**spec, **kw}) if not spec and not kw else \
                    cls.coerce(src, **{**kw, **{k: v for k, v in spec.items()}}) if isinstance(src, (dict, Atoms)) else src
            if "atoms" in spec:
                at = spec.pop("atoms")
                if not isinstance(at, Atoms):  # {symbols: .., positions: ..}
                    at = Atoms(at["symbols"], positions=at["positions"])
                return cls(at, name=src, **{**spec, **kw})
            if "positions" in spec:
                at = Atoms(spec.pop("symbols"), positions=spec.pop("positions"))
                return cls(at, name=src, **{**spec, **kw})
            if src is None:
                raise FragmentError("fragment mapping needs species, atoms or positions")
            return cls.from_name(src, **{**spec, **kw})
        raise FragmentError(f"cannot build a fragment from {type(spec).__name__}")

    @classmethod
    def from_instance(cls, atoms: Atoms, indices: Sequence[int], labels: Optional[Sequence[str]] = None,
                      anchors=None, name: Optional[str] = None, **kw) -> "Fragment":
        """Cut an existing molecule out of ``atoms`` keeping its *current* internal geometry
        (unwrapped across periodic boundaries along the shortest connecting vectors)."""
        idx = [int(i) for i in indices]
        sub = Atoms(atoms.numbers[idx], positions=_unwrap(atoms, idx))
        return cls(sub, name=name, labels=labels, anchors=anchors, **kw)

    # ------------------------------------------------------------------ basic properties
    def _default_labels(self) -> list:
        sym = self.atoms.get_chemical_symbols()
        count = Counter(sym)
        seen = Counter()
        out = []
        for s in sym:
            seen[s] += 1
            out.append(s if count[s] == 1 else f"{s}{seen[s]}")
        return out

    def _default_anchors(self) -> list:
        heavy = [i for i, s in enumerate(self.atoms.get_chemical_symbols()) if s != "H"] or list(range(len(self.atoms)))
        return [(i,) for i in heavy]

    def __len__(self):
        return len(self.atoms)

    def index(self, ref: Union[int, str]) -> int:
        """Atom index of a label (or an index)."""
        if isinstance(ref, (int, np.integer)):
            if not 0 <= int(ref) < len(self.atoms):
                raise FragmentError(f"atom index {ref} out of range")
            return int(ref)
        if ref in self.labels:
            return self.labels.index(ref)
        raise FragmentError(f"fragment {self.name} has no atom '{ref}' (labels: {self.labels})")

    @property
    def composition(self) -> dict:
        """Exact element counts (what an adsorption of this fragment adds to the structure)."""
        return dict(Counter(self.atoms.get_chemical_symbols()))

    @property
    def formula(self) -> str:
        return self.atoms.get_chemical_formula()

    def orientation_for(self, anchors: Sequence[int]) -> np.ndarray:
        """Unit vector pointing away from the surface when ``anchors`` bind: anchor centroid -> centroid
        of the other atoms (an explicit ``orientation=(from, to)`` applies to the first anchor set)."""
        pos = self.atoms.positions
        anchors = list(anchors)
        rest = [i for i in range(len(pos)) if i not in anchors]
        if self._orientation is not None and tuple(anchors) == self.anchor_sets[0]:
            a, b = self._orientation
            origin = pos[self.index(a)]
            target = (pos[rest].mean(axis=0) if rest else origin) if b == "rest" else pos[self.index(b)]
            v = target - origin
        else:
            c = pos[anchors].mean(axis=0)
            v = (pos[rest].mean(axis=0) - c) if rest else np.zeros(3)
            if np.linalg.norm(v) < 1e-6 and len(pos) > 1:  # symmetric about the anchors: farthest atom
                v = pos[np.argmax(np.linalg.norm(pos - c, axis=1))] - c
        n = np.linalg.norm(v)
        return v / n if n > 1e-6 else np.array([0.0, 0.0, 1.0])

    @property
    def orientation_vector(self) -> np.ndarray:
        return self.orientation_for(self.anchor_sets[0])

    # ------------------------------------------------------------------ symmetry
    @property
    def automorphisms(self) -> list:
        """Element-preserving graph automorphisms that also preserve the template's interatomic distances
        within ``symmetry_tolerance`` (as dicts, identity first). Purely topological symmetries that are
        not geometric symmetries of the template are excluded so that geometrically different placements
        are never merged."""
        if self._autos is None:
            gm = isomorphism.GraphMatcher(self.graph, self.graph,
                                          node_match=lambda a, b: a["symbol"] == b["symbol"])
            d = self.atoms.get_all_distances()
            # topological automorphisms that are also (approximately) isometries of the template geometry:
            # relabelings that would give a geometrically different placement are NOT symmetry-equivalent
            autos = []
            for m in gm.isomorphisms_iter():
                perm = [m[i] for i in range(len(self.atoms))]
                if np.abs(d[np.ix_(perm, perm)] - d).max() <= self.symmetry_tolerance:
                    autos.append(dict(m))
            autos.sort(key=lambda m: [m[i] != i for i in range(len(self.atoms))])
            self._autos = autos
        return self._autos

    def orbits(self) -> list:
        """Orbit id of every atom under the graph automorphisms."""
        orb = list(range(len(self.atoms)))
        for m in self.automorphisms:
            for i, j in m.items():
                orb[i] = min(orb[i], orb[j])
        # fixpoint (orbits merge transitively)
        changed = True
        while changed:
            changed = False
            for m in self.automorphisms:
                for i, j in m.items():
                    k = min(orb[i], orb[j])
                    if orb[i] != k or orb[j] != k:
                        orb[i] = orb[j] = k
                        changed = True
        return orb

    def anchor_alternatives(self, denticity: Optional[Union[int, Iterable[int]]] = None,
                            anchors: Optional[Sequence] = None, symmetry: bool = True) -> list:
        """Alternative anchor tuples (atom indices).

        ``anchors``: explicit request, each entry a label/index or an element symbol (expanded to every
        atom of that element, all distinct combinations); default: the declared anchor sets, filtered to
        ``denticity`` if given. With ``symmetry`` tuples that map onto each other under an automorphism
        (up to order) are reduced to one representative; ordered correspondences within a tuple are
        kept by the placement search (they are different surface assignments).
        """
        want = None if denticity is None else ({denticity} if isinstance(denticity, int) else set(denticity))
        if anchors is not None:
            pools = []
            for a in anchors:
                if isinstance(a, str) and a not in self.labels:
                    pools.append([i for i, s in enumerate(self.atoms.get_chemical_symbols()) if s == a])
                else:
                    pools.append([self.index(a)])
            alts = []
            for combo in _distinct_product(pools):
                alts.append(tuple(combo))
        else:
            alts = list(self.anchor_sets)
            if want is not None:
                alts = [a for a in alts if len(a) in want]
                if not alts and want:  # derive subsets of the longest declared set
                    longest = max(self.anchor_sets, key=len)
                    alts = [c for n in sorted(want) for c in combinations(longest, n)]
        if want is not None:
            alts = [a for a in alts if len(a) in want]
        if not symmetry:
            return alts
        out, seen = [], set()
        for a in alts:
            key = min(tuple(sorted(m[i] for i in a)) for m in self.automorphisms)
            if key not in seen:
                seen.add(key)
                out.append(a)
        return out

    def anchor_geometry(self, anchors: Sequence[int]) -> dict:
        """Pairwise anchor distances and degeneracy diagnostics for ``anchors``."""
        p = self.atoms.positions[list(anchors)]
        d = np.linalg.norm(p[:, None] - p[None], axis=2)
        rank = anchor_rank(p)
        return {"distances": d, "rank": rank, "collinear": len(anchors) >= 3 and rank < 2,
                "coincident": bool(len(anchors) > 1 and d[np.triu_indices(len(anchors), 1)].min() < 1e-3)}

    # ------------------------------------------------------------------ patterns
    def to_pattern(self, external: Optional[dict] = None, region: Optional[object] = None) -> dict:
        """Graph-pattern specification (see :mod:`gg.transform.patterns`) that matches *instances*
        of this fragment: its atoms and bonds, every non-bond forbidden (induced subgraph), matches
        counted once per atom set, optional ``external`` neighbour restrictions."""
        atoms = {}
        for lab, el in zip(self.labels, self.atoms.get_chemical_symbols()):
            spec = {"element": el}
            if region is not None:
                spec = {"element": el, "select": region}
            atoms[lab] = spec
        bonds = [[self.labels[i], self.labels[j]] for i, j in self.graph.edges]
        absent = [[self.labels[i], self.labels[j]] for i, j in combinations(range(len(self.atoms)), 2)
                  if not self.graph.has_edge(i, j)]
        spec = {"atoms": atoms, "bonds": bonds, "not_bonded": absent, "unique": True}
        if external:
            spec["external"] = dict(external)
        return spec

    def restraints(self) -> dict:
        """Distance restraints that define the template's internal geometry for flexible placement:
        ``bonds`` (graph edges), ``angles`` (1-3 pairs, the bond angles), ``others`` (every remaining pair, keeps
        torsions/shape). Each is ``(i, j, d0)`` arrays from the template distances."""
        if getattr(self, "_restraints", None) is None:
            d = self.atoms.get_all_distances()
            bonds = {tuple(sorted(e)) for e in self.graph.edges}
            angles = set()
            for j in self.graph.nodes:
                nb = sorted(self.graph.neighbors(j))
                for a, b in combinations(nb, 2):
                    if (a, b) not in bonds:
                        angles.add((a, b))
            others = {(i, j) for i, j in combinations(range(len(self.atoms)), 2)} - bonds - angles

            def pack(pairs):
                pairs = sorted(pairs)
                if not pairs:
                    return np.zeros(0, int), np.zeros(0, int), np.zeros(0)
                i, j = np.array(pairs).T
                return i, j, d[i, j]
            self._restraints = {"bonds": pack(bonds), "angles": pack(angles), "others": pack(others)}
        return self._restraints

    def to_spec(self) -> dict:
        """Plain (JSON/YAML-serialisable) definition that :meth:`coerce` turns back into this fragment; this is what
        enters rule hashes when a fragment object is passed to a rule."""
        return {"name": self.name, "symbols": self.atoms.get_chemical_symbols(),
                "positions": np.round(self.atoms.positions, 6).tolist(), "labels": list(self.labels),
                "anchors": [[self.labels[i] for i in a] for a in self.anchor_sets],
                "max_bond_ratio": self.max_bond_ratio, "max_bond": self.max_bond}

    def __repr__(self):
        return f"Fragment({self.name}, {self.formula}, anchors={[tuple(self.labels[i] for i in a) for a in self.anchor_sets]})"


# ----------------------------------------------------------------------------- helpers
def _symbols(symbols, labels):
    if labels is None:
        # "CO" -> ["C","O"], "OHH" etc: parse element symbols from a concatenated string
        return Atoms(symbols).get_chemical_symbols()
    return Atoms(symbols).get_chemical_symbols()


def _distinct_product(pools):
    def rec(k, chosen):
        if k == len(pools):
            yield tuple(chosen)
            return
        for i in pools[k]:
            if i not in chosen:
                yield from rec(k + 1, chosen + [i])
    return rec(0, [])


def anchor_rank(points: np.ndarray, tol: float = 0.05) -> int:
    """Geometric rank of a point set: 0 single point, 1 collinear, 2 planar-or-more (>= 3 non-collinear)."""
    p = np.asarray(points, float)
    if len(p) < 2:
        return 0
    q = p - p.mean(axis=0)
    s = np.linalg.svd(q, compute_uv=False)
    if s[0] < tol:
        return 0
    return 1 if (len(s) < 2 or s[1] < tol) else 2


def _unwrap(atoms: Atoms, idx: Sequence[int]) -> np.ndarray:
    """Positions of ``idx`` made contiguous around the first atom (graph-order breadth first, using
    the shortest connecting vectors; independent of where the cell boundary falls)."""
    pos = atoms.positions[idx].copy()
    if not np.any(atoms.pbc) or len(idx) < 2:
        return pos
    n = len(idx)
    placed = {0}
    out = pos.copy()
    while len(placed) < n:
        best = None
        for s in placed:
            for t in range(n):
                if t in placed:
                    continue
                vec = atoms.get_distance(idx[s], idx[t], mic=True, vector=True)
                dist = np.linalg.norm(vec)
                if best is None or dist < best[0]:
                    best = (dist, s, t, vec)
        _, s, t, vec = best
        out[t] = out[s] + vec
        placed.add(t)
    return out
