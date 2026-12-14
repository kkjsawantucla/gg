"""Graph patterns: labelled atoms with element / environment constraints and connectivity.

Specification::

    atoms:                      # label -> atom specification
      O: O                      # an element symbol ...
      H: {element: H, select: adsorbate}   # ... or any selection (gg.selection), all keys ANDed
      M: {element: [Cu, Zn], surface: substrate, coordination: {max: 9}}
    bonds: [[O, H], [O, M]]     # must be connected in the connectivity graph
    not_bonded: [[O, H2]]       # must NOT be connected
    distances: [[O, H2, 0.0, 3.5]]   # minimum-image distance window (None = open)
    unique: false               # true: matches with the same atom *set* count once

Matching is a subgraph *monomorphism*: required bonds must exist, other bonds may exist (use
``not_bonded`` or ``coordination`` to forbid them). Labels are always mapped to distinct atoms.
"""

from typing import Iterator, Optional
import numpy as np
from ase.data import chemical_symbols
from gg.selection import Context, parse_selection


def _atom_selection(spec):
    if isinstance(spec, str) and spec in chemical_symbols:
        return parse_selection({"element": spec})
    if isinstance(spec, (list, tuple)) and spec and all(s in chemical_symbols for s in spec):
        return parse_selection({"element": list(spec)})
    if isinstance(spec, dict) and "select" in spec:
        rest = {k: v for k, v in spec.items() if k != "select"}
        return parse_selection({"and": [rest, spec["select"]]} if rest else spec["select"])
    return parse_selection(spec)


class Pattern:
    """A labelled graph pattern (see module docstring)."""

    def __init__(self, spec: dict):
        if "atoms" not in spec or not spec["atoms"]:
            raise ValueError("A pattern needs at least one labelled atom under 'atoms'")
        known = {"atoms", "bonds", "not_bonded", "distances", "unique"}
        if set(spec) - known:
            raise ValueError(f"Unknown pattern keys {sorted(set(spec) - known)}")
        self.spec = spec
        self.labels = list(spec["atoms"])
        self.selections = {k: _atom_selection(v) for k, v in spec["atoms"].items()}
        self.bonds = [tuple(b) for b in spec.get("bonds", [])]
        self.not_bonded = [tuple(b) for b in spec.get("not_bonded", [])]
        self.distances = [(d[0], d[1], d[2], d[3]) for d in spec.get("distances", [])]
        self.unique = bool(spec.get("unique", False))
        for pair in self.bonds + self.not_bonded + [d[:2] for d in self.distances]:
            for lab in pair:
                if lab not in self.labels:
                    raise ValueError(f"Pattern refers to undefined label '{lab}'")

    def _related(self, lab, assigned):
        bonded = [b for a, b in self.bonds if a == lab and b in assigned] + [
            a for a, b in self.bonds if b == lab and a in assigned]
        return bonded

    def _order(self, candidates: dict) -> list:
        """Search order: fewest candidates first, then labels connected to assigned ones."""
        order, left = [], set(self.labels)
        while left:
            linked = [lab for lab in left if self._related(lab, order)
                      or any((d[0] == lab and d[1] in order) or (d[1] == lab and d[0] in order)
                             for d in self.distances)]
            pool = linked or list(left)
            nxt = min(pool, key=lambda lab: (len(candidates[lab]), self.labels.index(lab)))
            order.append(nxt)
            left.remove(nxt)
        return order

    def iter_matches(self, ctx: Context, rng: Optional[np.random.Generator] = None) -> Iterator[dict]:
        """Yield matches ``{label: atom index}``; with ``rng`` the search order is randomised
        (used to draw a match lazily when there are too many to enumerate)."""
        candidates = {lab: np.flatnonzero(sel.mask(ctx)) for lab, sel in self.selections.items()}
        if any(len(c) == 0 for c in candidates.values()):
            return
        cand_sets = {lab: set(int(i) for i in c) for lab, c in candidates.items()}
        order = self._order(candidates)
        g = ctx.graph
        seen = set()

        def dist_ok(lab, idx, assign):
            for a, b, lo, hi in self.distances:
                other = b if a == lab else a if b == lab else None
                if other is None or other not in assign:
                    continue
                d = ctx.distances[idx, assign[other]]
                if (lo is not None and d < lo) or (hi is not None and d > hi):
                    return False
            return True

        def ok(lab, idx, assign):
            if idx in assign.values():
                return False
            for a, b in self.bonds:
                other = b if a == lab else a if b == lab else None
                if other in assign and not g.has_edge(idx, assign[other]):
                    return False
            for a, b in self.not_bonded:
                other = b if a == lab else a if b == lab else None
                if other in assign and g.has_edge(idx, assign[other]):
                    return False
            return dist_ok(lab, idx, assign)

        def options(lab, assign):
            bonded = self._related(lab, assign)
            if bonded:
                opts = set(g.neighbors(assign[bonded[0]])) & cand_sets[lab]
                opts = sorted(opts)
            else:
                opts = [int(i) for i in candidates[lab]]
            if rng is not None:
                opts = list(rng.permutation(opts))
            return opts

        def search(k, assign):
            if k == len(order):
                yield dict(assign)
                return
            lab = order[k]
            for idx in options(lab, assign):
                idx = int(idx)
                if ok(lab, idx, assign):
                    assign[lab] = idx
                    yield from search(k + 1, assign)
                    del assign[lab]

        for match in search(0, {}):
            if self.unique:
                key = frozenset(match.values())
                if key in seen:
                    continue
                seen.add(key)
            yield {lab: match[lab] for lab in self.labels}
