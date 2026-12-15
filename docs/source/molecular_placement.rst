Molecular fragments and multi-anchor placement (0.9)
====================================================

GG 0.9 generalises the original ``Add`` (one anchor) and ``AddBi`` (two anchors) adsorption algorithms into
one engine for **rigid molecular fragments with an arbitrary number of anchoring atoms on periodic structures**,
and exposes it through the declarative graph grammar (:doc:`grammar`). This page is both the user guide and the
methodological description.

.. contents::
   :local:
   :depth: 2

Audit of the legacy implementation
----------------------------------

What the legacy modifiers did (``gg/modifiers/add.py``, ``gg/utils_add.py``, ``gg/modifiers/modifiers.py``), and
where it lives now:

.. list-table::
   :header-rows: 1
   :widths: 28 36 36

   * - Capability
     - Legacy
     - Unified engine
   * - Surface sites and coordination
     - ``generate_surf_sites``: cliques of size 1/2/3 of a one-edge-per-pair graph over the free atoms
     - :func:`gg.transform.placement.periodic_surface_cliques` (periodic multigraph; sizes 1-4) cached in :class:`~gg.transform.multianchor.SiteSet`
   * - Anchor selection
     - monodentate: ``ads_id`` symbols; bidentate: all index pairs with those symbols
     - :meth:`Fragment.anchor_alternatives`: declared sets, explicit labels/elements, symmetry reduced
   * - Adsorption distance
     - numeric ``ads_dist`` (height above the site reference) or covalent-radius rule (``get_offset``)
     - ``height`` / bond-length rule ``h = sqrt(bond^2 - rho^2)`` per anchor
   * - Pair compatibility
     - ``add_ads_error``: relative window on the minimum-image distance of site reference points
     - ``pair_tolerance`` (same default 0.5), windows on centres or targets, image-consistent (below)
   * - Orientation
     - ``rotate_mono`` / ``rotate_bi`` + z->normal rotation (one pose)
     - ``orientation: up`` (same intent: one pose pointing away from the surface), ``sampled`` or ``random``
   * - Periodic images
     - ``minimum_image_distance`` per pair
     - lattice image is part of every candidate node; all pairs are tested with the chosen images
   * - Contact rejection
     - ``AppendedContactChecker`` (``(1-error)(r_i+r_j)``)
     - same criterion, vectorised, incl. an atom's own image
   * - Lazy sampling
     - ``draw_one``: draw from the raw pool, build, redraw if invalid (uniform over valid)
     - ``sampling: uniform`` (same distribution) or ``dfs`` (see *Proposal distributions*)
   * - Exhaustive enumeration / uniqueness
     - ``print_movie`` + ``get_unique_atoms``
     - ``enumerate()`` / ``enumerate(unique=True)`` (assignment key), ``TransformModifier(print_movie=True)``
   * - Removal
     - ``Remove``: induced subgraph isomorphism, ``allow_external_symbols``, ``max_external_neighbors``, free atoms only; GCBH deleted the **union** of all matches
     - ``pattern: {fragment: ..., external: ...}`` + ``remove_fragment``; overlaps are explicit

Legacy defects found during the audit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Differences from legacy behaviour are deliberate and each is pinned by a test in
``tests/test_fragment_legacy_parity.py`` against ``tests/data/legacy_reference.json`` (generated from gg 0.8.0 before
the legacy modifiers were removed):

1. **"Minimum image" in oblique cells.** ``utils_add.minimum_image_distance`` rounds fractional coordinates
   component-wise, which is not the minimum image for non-orthogonal cells (all ``fcc111`` slabs). On a 3x3
   Cu(111) cell the legacy bidentate search misses 78 of the 540 formate site pairs, every one of which satisfies the window with the true
   minimum-image distance of the legacy reference points (the naive value is outside it for all 78). The engine finds all 462
   legacy pairs plus those 78 (verified exhaustively in the test).
2. **Spurious hollow sites in small cells.** Three atoms bonded pairwise *through different images* pass
   the legacy clique test although the triangle does not close (minimum-image vectors sum to a full lattice
   vector, 7.66 A in the 3x3 case): 2 of 56 legacy "hollows" in the 3x3 Cu(111) cell. Conversely, sites with
   identical member atoms but different images (2x2 cell: 24 sites, legacy 14) cannot be represented.
3. **Bridge reference point.** ``get_average_cycle_position`` divides by 3 for every site size, so with a
   numeric ``ads_dist`` the anchor above a bridge sits 1/3 along the bond instead of at the midpoint.
4. **``AddBi`` with integer ``ads_id``** leaves ``ads_dist_list`` unset (AttributeError).
5. **Union deletion.** ``Gcbh.identify_and_delete_gas`` deleted the union of all (possibly overlapping)
   matches, e.g. all three atoms of H2O when the species was ``"OH"``.

Fragments
---------

:class:`gg.transform.fragments.Fragment` is the molecular template/instance abstraction::

    Fragment.from_name("HCOO")                        # bundled templates: H O OH H2O CO NO O2 HCOO CO3 SiO2 ZnOH ZnO
    Fragment(atoms, anchors=[["O1", "O2"], ["O1"]], labels=["H", "C", "O1", "O2"])
    Fragment.coerce({"symbols": "AuCl", "positions": [[0,0,0],[0,0,2.2]], "anchors": [["Au"]]})
    Fragment.from_instance(structure, indices)         # an adsorbed molecule, current geometry, unwrapped

It carries unique atom labels, a covalent-radius connectivity graph, alternative anchor sets, an orientation
vector, element-exact composition, a reservoir label and the **geometric graph automorphisms** (topological
automorphisms that also preserve the template's distances within 0.2 A) used for symmetry reduction. No
organic-chemistry assumption is made; any element combination works and any element name is a one-atom fragment.
Bundled geometries are idealised gas-phase templates, not optimised structures.

Placement algorithm
-------------------

A placement is an injective map from anchors to *nodes* ``(site, lattice image)`` plus a rigid pose. The
target of anchor ``k`` at a node is ``T_k = center(site) + L . cell + h_k . normal(site)``.

1. **Cached site geometry** (:class:`~gg.transform.multianchor.SiteSet`): centres, normals (away from the neighbours),
   sizes, in-plane radius and an identity signature that distinguishes sites with identical atoms but different
   images. Keyed on geometry, cell, selection, sizes.
2. **Compatibility search.** Root anchor = smallest domain, fixed to image 0 (removes translational duplicates
   exactly). Candidates for the next anchor come from a KD-tree annulus query around the root node over the
   image-expanded target cloud, ``d_kl (1-e) <= |T_l - T_k| <= d_kl (1+e)``; every further anchor is checked
   against *all* assigned anchors (forward checking). The image range of the cloud is
   ``ceil(r_max / h_k + spread_k) + 1`` per periodic axis (``h_k`` the perpendicular cell height), exact for
   oblique cells and partial periodicity. Symmetric anchor permutations are filtered to one canonical
   representative.
3. **Pose.** One anchor: rotate the orientation vector onto the site normal (``up``), or sample azimuth/tilt.
   Two (or collinear) anchors: rotate the anchor axis onto the target axis, match midpoints (the least-squares
   translation), and scan the roll about the axis (``up``: the plane that points the fragment away from the
   surface; ``sampled``: ``n_orient`` angles). Three or more non-collinear anchors: Kabsch SVD alignment
   (proper rotations only; reflections are never produced).
4. **Rejection** by RMS anchor residual (``max_residual``; default none for <= 2 anchors where the pair window
   governs, 0.75 A for >= 3), by orientation into the surface (``allow_inward``), and by atomic contacts.

Degenerate cases are detected, not hidden: coincident anchors raise, collinear anchor triples are treated as an
axis problem (reported in ``stats['degenerate']``), impossible requests return no placement, and geometry
other than ``rigid`` / ``flexible`` raises ``ValueError``.

Flexible placement
~~~~~~~~~~~~~~~~~~

Rigid placement is the default and the only mode that preserves the template exactly. ``geometry: flexible`` is
justified where the anchor spacing of the template and the site spacing differ by more than a rigid fit can absorb
(formate on two top sites: 2.2 vs 2.55 A) and a tight ``max_residual`` is wanted. It is a *constrained refinement of the
rigid pose*, not a separate search:

1. the rigid pose is built as usual (axis alignment or Kabsch);
2. if its anchor RMS is above ``flex.refine_above`` (0.02 A) the positions are minimised with L-BFGS on
   ``E = sum_bonds (d-d0)^2 + 0.5 sum_angles (d13-d013)^2 + 0.05 sum_other (d-d0)^2 + w_a sum_anchors |x_a - T_a|^2``
   (restraints from the template or, for moves, from the current geometry of the instance; ``w_a`` = ``flex.anchor_weight``);
3. the result is kept only if every bond changed by at most ``flex.max_bond_strain`` (0.08, relative), every 1-3 distance
   (bond angle) by ``flex.max_angle_strain`` (0.12) and the final anchor RMS is ``<= flex.max_residual`` (0.15 A);
4. inward and contact checks run on the refined positions. Single-anchor placements stay rigid.

Placements record ``strain: {bond, angle, refined}`` and ``method: flex``. The strain limits are hard limits and the
refinement is bounded (200 iterations per candidate, so it multiplies the cost of every candidate that passes the
pre-selection by that of one small optimisation). It does not sample torsions, so conformers must be given as separate
fragments, and the energy above is a geometric restraint, not a force field: relaxation decides what is favourable.
Tested: lower residuals than rigid, strain limits respected, acceptance of placements a rigid fit rejects at the same
residual limit (27 formate placements on top-site pairs at 0.1 A), determinism, and moves with preserved atom ids.

Operating modes and budgets
~~~~~~~~~~~~~~~~~~~~~~~~~~~

====================  ==========================================  ==========================================
Mode                  API                                         Notes
====================  ==========================================  ==========================================
sample one            ``FragmentPlacer.sample_one(rng)``          returns ``None`` if nothing is valid
lazy stream           ``iter_placements(rng)``                    generator, work proportional to what is consumed
all valid             ``enumerate()``                             deterministic order
all unique            ``enumerate(unique=True)``                  one per assignment key (translation + symmetry)
bounded batch         ``batch(k, rng)``                           at most ``k``
====================  ==========================================  ==========================================

:class:`~gg.transform.multianchor.SearchBudget` bounds the search (``max_nodes`` default 200000,
``max_candidates``, ``max_seconds``); ``stats`` reports ``nodes``, ``pruned_pair``, ``assignments``,
``rejected_residual``, ``rejected_inward``, ``rejected_contact``, ``valid``, ``truncated`` (and why),
``time_first``, ``time_total``.

Proposal distributions
~~~~~~~~~~~~~~~~~~~~~~

* ``sampling: uniform`` (default for <= 2 anchors, and what legacy lazy ``Add``/``AddBi`` did): all valid
  assignments are enumerated (no geometry), one is drawn uniformly, then built; invalid ones are discarded and
  the draw continues. Uniform over assignments that have at least one valid pose; a single pose is returned per
  assignment (uniform among poses only if ``orientation: sampled`` generates them from the rng). Tested
  against the enumeration.
* ``sampling: dfs`` (default for >= 3 anchors): randomised depth-first search. Root uniform; each next anchor
  uniform among the compatible nodes. **Not uniform**: an assignment's probability depends on the branching
  along its path and on dead ends. It is bounded by the budget and avoids enumerating everything. Only its
  support is tested (it equals the enumeration); the bias has not been quantified for general systems, so do not
  use ``dfs`` where unbiased sampling matters, or enumerate.
* Orientation sampling (``sampled``) is a uniform azimuth grid with a random offset; ``random`` draws tilt
  uniformly in ``cos(theta)`` inside the cone; neither is a Boltzmann distribution.

Periodic geometry
~~~~~~~~~~~~~~~~~

Images belong to nodes, never to pairs: anchors on distinct images are consistent with each other because
every pair window is evaluated on the actual node positions. Tested for the oblique 2x2 Cu(111) cell
(placements spanning the boundary exist, the molecule is not torn), translated/wrapped structures
(identical candidate sets), a rod periodic in one direction, and the legacy coverage above.

Complexity
~~~~~~~~~~

With ``S`` sites, ``n`` anchors and ``b`` the number of nodes inside the annulus of a node: site generation
O(S); exhaustive search O(S * b^(n-1)) in the worst case but with ``b`` independent of the surface size for
local molecules, so *linear in S* in practice (measured below); naive Cartesian enumeration is O(S^n). Memory is
O(S x images). Sampling with ``uniform`` is O(assignments) per draw (cheap, no geometry); ``dfs`` is O(budget).

Removal, relocation, mode changes
---------------------------------

Fragment actions of the grammar::

    rules:
      formate_adsorption:
        inverse: formate_desorption
        actions:
          - add_fragment:
              species: HCOO
              denticity: 2
              site: {coordination: [1, 2], surface: {element: Cu, depth: 1}}
              placement: {geometry: rigid, orientation: sampled, n_orient: 8}
      formate_desorption:
        pattern: {fragment: {species: HCOO, external: {allow: [Cu], max: 2}}}
        actions: [{remove_fragment: {select: one}}]       # or select: all
      formate_to_monodentate:
        pattern: {fragment: {species: HCOO}}
        actions: [{reanchor_fragment: {denticity: 1, retain: [O1], site: {coordination: [1, 2]}}}]

* ``add_fragment`` places a new fragment; its atoms get persistent ids and are registered under their labels
  (``as: F`` gives ``F.O1``) for later steps of a sequence.
* ``pattern.fragment`` matches *instances*: induced subgraph (atoms, bonds and every non-bond of the template),
  one match per atom set (automorphic duplicates collapse), ``external: {allow, forbid, max}`` restricting the
  bonded atoms outside the match (the legacy ``allow_external_symbols`` / ``max_external_neighbors``),
  ``region:`` restricting the atoms, ``protect`` (constrained atoms by default).
* ``remove_fragment``: ``select: one`` removes the matched instance (random match via the modifier; every
  single removal is enumerated by ``print_movie=True``); ``select: all`` removes every instance, built from a
  *disjoint* set: ``overlap: error`` (default) raises if two matches share an atom, ``overlap: exclusive`` keeps
  a greedy disjoint subset. ``kind: adsorbate`` (default) refuses to delete atoms of a named ``substrate``
  selection; ``kind: vacancy`` creates a substrate vacancy deliberately.
* ``move_fragment`` relocates the existing molecule (current internal geometry, persistent ids) to a different
  assignment of the same denticity (the identical assignment is excluded).
* ``reanchor_fragment`` changes the binding: mono<->bi<->tri through ``denticity``; **anchor exchange** with
  ``retain`` (retained anchors stay on the site found from their host atoms). No atom is deleted or recreated.

Composition changes are exact (element counts of the fragment) and are checked by the existing bookkeeping of
``Grammar`` (``composition_change``, ``conserve``). The operations compose with ``sequence``, ``choice``,
``if``, ``parallel``, ``repeat``, ``relax`` boundaries, rule hashing and versioning. A proposal is a
structure generator, **not** a verified reaction path or transition state; ``inverse`` declarations are
formal (they undo the composition and graph change), not a claim of geometric reversibility.

Bundled library ``bundled:fragments``: ``fragment_adsorption``, ``fragment_desorption``, ``monodentate_adsorption``,
``bidentate_adsorption``, ``multidentate_adsorption``, ``fragment_diffusion``, ``anchor_exchange``,
``adsorption_mode_change``, ``fragment_deposition``, ``cluster_growth``: one parameterised rule per kind
of transformation (``species`` is a parameter). Atomic adsorption is ``monodentate_adsorption`` with an element
(or the 0.8 ``adsorption`` rule). The 0.8 ``desorption`` rule (now 1.1) documented but did not enforce "not bonded
to an atom of the same element"; it does now. The existing ``dissociation``/``association``/``proton_transfer``
rules of ``bundled:molecular`` compose with the fragment rules in sequences.

Configuration-space network
---------------------------

Every fragment action appends a record to the ``trace`` of the proposing event: fragment, action, atom
ids, per-anchor ``site_atoms`` (persistent ids), ``site_size``, ``site_elements``, ``image``, ``denticity``,
``residual_rms/max``, ``method``, ``proposal`` (``uniform``/``dfs``), ``assignment_key``, search counters, and
for moves the previous binding. ``Gcbh`` stores it automatically for ``TransformModifier`` rules, the
explorer through the grammar trace. Rule identity/version/hash, composition change, relaxation status, energy,
grand potential and acceptance are already event columns. :mod:`gg.molecular_network` reads them:
``molecular_events`` (states ``failure/proposed/relaxed/accepted``), ``transformation_success_rates``,
``adsorption_mode_graph``, ``diffusion_graph``, ``motif_frequency``, ``assignment_outcomes``,
``repeated_unsuccessful`` and ``training_examples`` (flat rows intended for future descriptor-guided
exploration; nothing is learned in 0.9).

Validation
----------

``tests/test_fragments.py``, ``test_molecular_transform.py``, ``test_fragment_legacy_parity.py`` and
``test_molecular_network.py`` cover: all listed species; OH, H2O, CO on Cu(111)/Pt(111) (site coverage equals
legacy for coordination 1, 2, [1,2]); formate bidentate (legacy pair set is a subset, extras explained);
O2 modes; carbonate on MgO and Cu with 1-3 anchors; ZnOH/ZnO on Cu; SiO2 on the amorphous silica-alumina
structure; buckled/irregular surfaces with four anchors; impossible, degenerate and collinear anchors; periodic
equivalence; seeds; atomic contacts; removal overlap/protection/external restrictions; similar substrate
motifs; mode changes and anchor exchange with id preservation; and an EMT GCBH run mixing fragment
adsorption and removal with network provenance.

Benchmarks
----------

``python benchmarks/molecular_placement.py`` (CPU, ASE only; the legacy rows were measured with gg 0.8.0 before retirement and are stored in ``benchmarks/results/molecular_placement.json``; Cu(111) n x n x 3, same fragment and site
definition for both implementations; legacy exists for <= 2 anchors; engine denticity 3 is carbonate on top
sites with ``pair_tolerance=0.3``; times from one run on the development container, single thread; raw data in
``benchmarks/results/molecular_placement.json``):

| n | dent | impl | enumerate s | peak MiB | first s | batch(10) s | candidates | unique | nodes | pruned |
|--|--|--|--|--|--|--|--|--|--|--|
| 3 | 1 | legacy | 0.14 | 0.5 | 0.036 | 0.324 | 36 | 36 | - | - |
| 3 | 1 | engine | 0.09 | 1.1 | 0.001 | 0.051 | 36 | 36 | 36 | 0 |
| 3 | 2 | legacy | 1.60 | 1.9 | 0.053 | 0.635 | 462 | 462 | - | - |
| 3 | 2 | engine | 1.07 | 1.2 | 0.014 | 0.018 | 540 | 540 | 1116 | 0 |
| 3 | 3 | engine | 0.09 | 1.1 | 0.002 | 0.007 | 18 | 18 | 387 | 216 |
| 4 | 1 | legacy | 0.20 | 1.1 | 0.050 | 0.370 | 64 | 64 | - | - |
| 4 | 1 | engine | 0.18 | 3.4 | 0.002 | 0.005 | 64 | 64 | 64 | 0 |
| 4 | 2 | legacy | 4.25 | 4.6 | 0.134 | 1.286 | 960 | 960 | - | - |
| 4 | 2 | engine | 2.47 | 1.8 | 0.026 | 0.035 | 960 | 960 | 1984 | 0 |
| 4 | 3 | engine | 0.19 | 3.4 | 0.003 | 0.013 | 32 | 32 | 688 | 384 |
| 5 | 1 | legacy | 0.36 | 1.4 | 0.053 | 0.447 | 100 | 100 | - | - |
| 5 | 1 | engine | 0.18 | 2.1 | 0.002 | 0.004 | 100 | 100 | 100 | 0 |
| 5 | 2 | legacy | 5.54 | 9.0 | 0.201 | 2.132 | 1500 | 1500 | - | - |
| 5 | 2 | engine | 4.23 | 2.7 | 0.064 | 0.075 | 1500 | 1500 | 3100 | 0 |
| 5 | 3 | engine | 0.29 | 2.1 | 0.004 | 0.015 | 50 | 50 | 1075 | 600 |
| 6 | 1 | legacy | 0.54 | 1.7 | 0.083 | 0.780 | 144 | 144 | - | - |
| 6 | 1 | engine | 0.29 | 4.3 | 0.002 | 0.005 | 144 | 144 | 144 | 0 |
| 6 | 2 | legacy | 11.09 | 16.0 | 0.391 | 3.991 | 2160 | 2160 | - | - |
| 6 | 2 | engine | 4.75 | 3.9 | 0.054 | 0.075 | 2160 | 2160 | 4464 | 0 |
| 6 | 3 | engine | 0.41 | 4.3 | 0.004 | 0.014 | 72 | 72 | 1548 | 864 |

Reading the table. (i) Candidate sets agree for bidentate adsorption from 4x4 on (960/1500/2160); at 3x3 the engine finds
540 against 462 for the reasons in *Legacy defects*. Nothing is hidden behind a smaller candidate set. (ii)
Time to the first candidate is 3-36x and to a batch of ten 6-74x lower (the legacy lazy call rebuilds the full site pool every time).
(iii) Exhaustive bidentate enumeration is 1.3-2.3x faster; monodentate enumeration is on par (0.09-0.29 s
vs 0.14-0.54 s). (iv) **Regression:** monodentate peak memory is higher (e.g. 4.3 vs 1.7 MiB at 6x6), the price of the cached
site arrays and image cloud. (v) ``nodes`` counts anchor nodes examined, including the root; legacy considers
all ``S(S-1)/2`` site pairs (10296 at 6x6) while the engine examines 4464 nodes, i.e. linear in ``S``;
``pruned`` are nodes that passed the first annulus but failed another anchor's window (none for two anchors:
the annulus is already exact).

Limitations and open items
--------------------------

* Flexible placement is a bounded refinement, not a conformer search (see below): it changes bond lengths and bond angles
  within limits, never torsions or the connectivity, and it cannot make a placement chemically sensible by itself.
* ``dfs`` sampling is biased and unquantified; ``uniform`` is only uniform over assignments.
* Heights follow the covalent-radius bond rule, so large-radius anchors (Zn) always sit above small ones (O) and
  anchor sets that would need the opposite order are rejected as pointing into the surface (see the ZnOH test).
* Site normals use the free-direction of the site atoms; strongly corrugated or concave surfaces may need
  ``orientation: sampled`` and a larger ``contact_error`` tolerance.
* The whole ``gg.modifiers`` package is retired (:doc:`migration`); ``Replace``/``Swap``/``Rattle``/``Translate``/cluster moves/
  ``ModifierAdder`` are factories on the same engine (:doc:`modifiers`).
