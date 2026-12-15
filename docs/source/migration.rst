Migration notes (0.9)
=====================

* New: ``gg.transform.fragments`` / ``multianchor`` / ``molecular``, ``gg.molecular_network``, ``bundled:fragments``
  (see :doc:`molecular_placement`). Rule hashes of existing rules are unchanged; the bundled ``desorption`` rule is
  version 1.1 (it now enforces the documented "no bond to the same element" restriction).
* ``Gcbh.add_delete_gas`` no longer builds ``Remove`` modifiers: ``Gcbh.remove_gas_inst`` holds
  ``{fragment, external, max_bond}`` entries and deletion goes through fragment matching. Overlapping matches are not
  merged any more (a disjoint subset is deleted and the rest logged); previously their union was deleted.
* ``Rule.apply_traced`` change records have a ``molecular`` list; grammar events carry ``molecular``.
* **Retired:** ``gg.modifiers.Add``, ``AddBi`` and ``Remove`` (module ``gg.modifiers.add`` is gone; ``gg.utils_add``
  keeps only ``generate_surf_sites``, ``draw_one`` and ``minimum_image_distance``). Replacements: ``gg.transform.adsorb`` /
  ``desorb`` (Python), ``preset: add_fragment`` / ``remove_fragment`` (YAML, replaces ``type: Add`` / ``Remove``), the
  ``add_fragment`` / ``remove_fragment`` actions, and the ``add_mono`` / ``add_bi`` scripts (same flags except
  ``-norm_meth``, ``-un_meth``, ``-un_deg``, ``-ads_err`` now a relative site-distance tolerance). Argument table in
  :doc:`modifiers`. ``lazy`` / ``unique_method`` / ``normal_method`` / ``ads_dist`` / ``ads_rotate`` have no equivalent:
  sampling is lazy by construction, heights follow ``site.height`` / the bond rule, orientation is ``placement.orientation``.
  Candidate sets differ from 0.8 where 0.8 was wrong (see :doc:`molecular_placement`).
* **The ``gg.modifiers`` package is gone.** ``ParentModifier`` lives in :mod:`gg.transform.proposal`; ``Replace``, ``Swap``,
  ``Rattle``, ``Translate``, ``ClusterRotate``, ``ClusterTranslate`` and ``ModifierAdder`` are the ``TransformModifier``
  factories ``replace``, ``swap``, ``rattle``, ``translate``, ``cluster_rotate``, ``cluster_translate`` and ``compose``
  (:class:`~gg.transform.proposal.Compose`) in :mod:`gg.transform`; YAML: the presets of the same names and ``compose: [names]``
  instead of ``type: ModifierAdder``. ``Sites`` objects are replaced by ``select`` (a selection; default: all free atoms).
  Differences: ``Swap`` selects atoms through the selection (``com`` filters have no equivalent; ``{depth: 1}`` is the exposed
  layer) and accommodates the larger atom along its free normal as before; ``Replace`` of one atom by one atom changes the
  element in place (same atom id), molecule replacement is centred on the old molecule; ``lazy`` / ``unique_method`` /
  ``unique_depth`` on the individual moves are gone (a random match is drawn and only it is built;
  ``compose`` and ``print_movie`` keep ``unique_method``). Counts of ``print_movie`` candidates therefore differ from 0.8
  (e.g. the Au/Cu swap example: 5 -> 4 unique structures).
* ``TransformModifier`` of a rattle rule has ``stdev`` (``stagnation.rattle_scale`` still works; scaling does not change the
  rule hash).
* ``TransformModifier(print_movie=True)`` now enumerates every placement of a fragment action (not one random draw per
  match); ``max_variants`` bounds it.

Migration notes (0.8)
=====================

0.8 does not preserve historical behaviour where it conflicted with a coherent architecture.

Breaking changes
----------------

* **Connectivity.** ``bond_cap`` / ``LEGACY_BOND_CAP`` are removed: the uniqueness graph of ``Gcbh``,
  ``atoms_to_graph`` and ``structure_graph`` use exactly the selection/transformation criterion
  (:class:`gg.graph.ConnectivityPolicy`). With large ``max_bond``/``max_bond_ratio`` values the
  uniqueness graph of a run can now have more edges than in 0.7. ``atoms_to_graph`` no longer accepts
  the ignored ``nl`` argument; ``structure_graph`` defaults to ``max_bond_ratio=1.2``.
  :data:`gg.graph.GRAPH_VERSION` is 3, so archive fingerprints written by 0.7 are recomputed.
* **Identity.** ``transfer`` records the correspondence level in ``atoms.info["gg_identity"]``
  (``verified``, ``persistent_id``, ``calculator_order``, ``assumed_order`` or ``unknown``;
  ``"unmapped"`` is now ``"unknown"``). New ``order=`` argument (``guaranteed`` / ``assumed`` /
  ``never``). Structures receive an identity namespace (``atoms.info["gg_namespace"]``); ``gg_id`` of
  atoms added later are hashed values in ``[2^24, 2^31)`` instead of ``max + 1``.
* ``Gcbh.optimize`` overrides must return an :class:`~gg.gcbh.OptResult`; the ``(atoms, energy)``
  tuple form and ``OptResult`` tuple unpacking are removed. Checkpoints are restored only when their
  ``version`` equals ``CHECKPOINT_VERSION``.
* Removed unused arguments ``self_interaction`` / ``bothways`` of ``get_surface_sites_by_coordination``,
  ``Sites.get_graph`` and ``SurfaceSites.get_sites``, and the alias
  ``extract_lowest_energy_from_outlog`` (use ``extract_final_energy_from_outlog``).
* **No minima archive.** ``gg.archive`` / ``MinimaArchive`` and the ``minima.jsonl`` / ``minima.traj``
  files are removed. Every run stores structures and records in a network (``network.sqlite`` by
  default); ``Gcbh.archive`` is ``Gcbh.memory`` (:class:`gg.memory.SearchMemory`, same ``records`` /
  ``is_new`` / ``read_structure``), checkpoint keys ``n_archive`` / ``n_struct`` became ``n_memory`` /
  ``net_run``. ``get_entries_from_archive(archive_path=...)`` is ``get_entries_from_network(network_path=...)``,
  ``plot_phase_diagram_from_run(archive=...)`` takes ``network=``, ``gg export`` takes a network or run
  directory and ``gg phase-diagram`` ``--network``. Populations: ``PopulationWalker(shared_path=...)`` is
  ``shared_upto`` (an event id) and ``PopulationConfig.network`` defaults to ``network.sqlite``;
  ``shared.*`` files are gone. Network schema version 2 (events carry ``info``). ``Gcbh`` assigns
  persistent atom ids (``gg_id``) to its structures and to every modifier output.
* ``Rule.apply_traced`` returns the change record; ``Rule.hash`` / ``Rule.deterministic`` added.
* New run key ``network`` (GCBH) and ``PopulationConfig.network``; modifier files accept a top-level
  ``grammar:`` block and ``{grammar: name}`` modifiers.

Migration and compatibility notes (0.7)
---------------------------------------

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
