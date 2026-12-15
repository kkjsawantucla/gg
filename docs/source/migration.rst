Migration and compatibility notes (0.7)
=======================================

Python workflows, input files and the ``add_mono`` / ``add_bi`` scripts keep working. Changes in
behaviour are listed here.

Graph construction (:mod:`gg.graph`)
-------------------------------------

* One implementation builds every bond graph. ``gg.utils_graph.atoms_to_graph(atoms, nl, ...)`` keeps
  its signature; the ``nl`` argument is ignored. Its edges are identical to gg 0.6 on every structure
  0.6 could handle; this is checked against a frozen copy of the old algorithm in
  ``tests/test_graph_infrastructure.py``. The historical ceiling of the uniqueness graph
  (``d < r_i + r_j + 0.6``, a side effect of the ``NeighborList`` skin that silently overrode larger
  ``max_bond`` values) is kept and now explicit (``bond_cap``).
* ``gg.selection.connectivity_graph`` now comes from :mod:`gg.graph` (same edges, extra attributes).
* **Small periodic cells** (an atom bonded to several images of one neighbour, or to its own image):
  gg 0.6 raised ``RuntimeError`` (uniqueness) or silently kept one image (selections, sites). Now
  edges carry ``images`` / ``vectors`` and nodes ``self_images``; coordination numbers, site normals,
  fingerprints and isomorphism tests count every image. Results for such cells differ from 0.6 by
  design; ordinary cells are unaffected.
* Adsorption-site enumeration (``type: adsorption`` and :func:`gg.prepare.find_sites`) uses periodic
  images, so small cells get all their bridge/hollow sites, and four-membered rings that only close
  by wrapping around the cell are no longer reported as fourfold hollows (a 2x2 conventional
  fcc(100) slab previously gave 36 "fourfold" sites instead of 8). Site order in ordinary cells is
  unchanged.

Fingerprints and archives
-------------------------

Archive headers now store ``graph_version`` (:data:`gg.graph.GRAPH_VERSION` = 2). An archive written
by gg 0.6 or earlier has no version, so its stored fingerprints are **not reused**: they are
recomputed from the stored structures the first time they are needed (existing mechanism for a
changed graph definition). Records and structures are read unchanged; restarts work. Checkpoints do
not contain graphs and are unaffected.

Atom identities and metadata (:mod:`gg.identity`)
-------------------------------------------------

* Structures written to the minima archive and to ``final.traj`` / ``input.traj`` carry their
  per-atom arrays (``gg_id`` and custom arrays) and constraints in ``atoms.info["gg_atom_metadata"]``;
  archives written by 0.6 simply lack it.
* External optimizer scripts (``GcbhFlexOpt``): the relaxed ``opt.traj`` gets the input's ids, tags,
  constraints, initial magnetic moments/charges and custom arrays back, by ``gg_id`` if the script
  kept them, by ``ase-sort.dat`` if present, or by unchanged atom order. If none applies (the
  script reordered atoms without a record), the step **fails** with "atom identities lost" instead of
  silently assigning wrong identities.
* ``GcbhAll`` folders get a ``gg_atoms.json`` sidecar next to each POSCAR; ``update_lowest_energy``
  restores metadata from it.
* Crossover offspring keep the tags, magnetic moments and custom arrays of the atoms taken from the
  second parent (gg 0.6 reset them to defaults).

Configuration
-------------

* ``Gcbh`` validates its input (:doc:`configuration`) and raises :class:`gg.validate.ConfigError`
  for errors that 0.6 only discovered later (or never): invalid values, unknown modifier/preset/action
  names, undefined labels or selections, missing referenced files. Unknown run options remain
  warnings.
* New optional run-input keys ``structure`` and ``calculator`` (used by ``gg run``; ignored by
  ``Gcbh``).
* New rule key ``max_search``; :class:`~gg.transform.engine.TransformModifier` records
  ``last_proposal`` (rule, match, rejection reasons).
