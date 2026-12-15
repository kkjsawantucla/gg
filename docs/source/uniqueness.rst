Structure uniqueness
====================

The visited-structure filter and the search memory (:mod:`gg.memory`) use two kinds of criteria.

Graph criterion (default)
-------------------------
Bond graph with element-coloured nodes; indexed by a Weisfeiler-Lehman fingerprint and compared exactly (VF2++).
Proposals whose graph equals that of an already relaxed structure are discarded *before relaxation* (``check_graphs``);
``Rattle`` and ``Translate`` are exempt (``graph_filter = False``) because they keep the graph by construction.

Being purely topological, it can merge structures with the same bonds but different geometry, and it can split equivalent
structures when bonds near the cutoff appear or disappear.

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
* ``require_graph: true`` additionally requires graph equivalence.

Cost: the descriptor is O(N^2) in the number of atoms and the lookup is a linear scan inside one composition. The tolerances
depend on the system and on the relaxation threshold; ``benchmarks/uniqueness.py`` provides the labelled symmetry-twin
benchmark to check them.
