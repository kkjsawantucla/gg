Structure uniqueness
====================

The visited-structure filter and the archive use two kinds of criteria.

Graph criterion (default)
-------------------------
Bond graph with element-coloured nodes; indexed by a Weisfeiler-Lehman fingerprint and compared exactly (VF2++).
Proposals whose graph equals that of an already relaxed structure are discarded *before relaxation* (``check_graphs``);
``Rattle`` and ``Translate`` are exempt (``graph_filter = False``) because they keep the graph by construction.

Its weaknesses, measured on 1491 relaxed EMT Cu(111)+O/H minima: it merges 5.8 % of pairs whose energies differ by at least
20 meV, and it splits 1.6 % of true duplicates (15 % of symmetry-equivalent *candidates* before relaxation) because bonds
near the cutoff appear and disappear.

Geometry criterion (optional)
-----------------------------
.. code-block:: yaml

    geometry: {descriptor: sorted, rcut: 4.0, tol_pre: 0.2, tol_post: 0.3}

The descriptor (:mod:`gg.descriptors`) is the sorted list of pair distances shorter than ``rcut`` for every species pair
(minimum image, so invariant to translation, rotation, permutation and periodic wrapping); the distance between two structures
is the largest difference of sorted distances, in angstrom. Equal composition is required.

* ``tol_post``: a relaxed structure is flagged ``new_minimum`` unless a stored relaxed structure is within the tolerance. The
  flag feeds the modifier reward and duplicate statistics; it never removes a structure from the search.
* ``tol_pre``: the pre-relaxation filter discards a candidate only if a stored *proposal* is within the tolerance (needs ``check_graphs: true``).
* ``require_graph: true`` additionally requires graph equivalence (worse in the benchmark).

On the labelled benchmark (``benchmarks/uniqueness.py``) the post-relaxation false merge and false split rates drop to 0.0 % and 0.1 %
(tol 0.3 A); before relaxation to about 1 % and 0.0 % (tol 0.2 A). Cost: 0.4 ms (27 atoms) to 8 ms (180 atoms) per descriptor,
about 2 us per comparison with a linear scan inside one composition. Tolerances were calibrated on one EMT system with
``fmax = 0.02``; re-check them for another system or a looser relaxation threshold.
