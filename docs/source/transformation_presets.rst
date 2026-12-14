Transformation presets and site types
=====================================

.. contents::
    :local:

Presets are named templates that *generate rule specifications* for the common transformation
engine (:doc:`transformations`); they contain no candidate-generation code of their own. Use them in
YAML with ``preset: <name>`` and the parameters below, and inspect the generated rule with
``gg.config.PRESETS[name](**params)``. Every preset accepts ``select`` (a selection the targeted
atoms must also satisfy) and ``extra`` (a dict merged into the rule, e.g. ``composition``,
``protect``, ``repeat``, ``contact_error``).

Site types
----------

==============  ==================================================================================
``adsorption``  top / bridge / hollow sites from cliques of surface atoms (:doc:`transformations`)
``custom``      user-defined Cartesian or fractional positions
``void``        interstitial voids from a periodic Delaunay tessellation of the ``host`` atoms
``vacancy``     empty lattice sites (voids + sublattice completion, filtered by neighbour shell)
==============  ==================================================================================

Voids are circumcentres of Delaunay tetrahedra of the host atoms (periodic images included), merged
within ``merge_tol``; for each void gg records the clearance (distance to the nearest host atom), the
coordination (host atoms within ``clearance * (1 + shell_tol)``: 4 tetrahedral, 6 octahedral ...),
the enclosure (offset of the coordinating atoms' centroid; open faces are excluded) and whether it
is exposed (no host atom inside a 75 degree cone above it). No lattice type is assumed, so distorted,
reconstructed, alloyed and oxide hosts work.

.. code-block:: yaml

    to:
      type: void
      kind: octahedral            # or tetrahedral / any; or coordination: [4, 6]
      host: substrate             # atoms that form voids
      within: {layer: {value: [1, 2], within: substrate}}   # all coordinating atoms in the top two layers
      exposed: false              # subsurface / bulk only
      min_clearance: 0.0          # tolerances (Angstrom)
      max_clearance: 3.5
      merge_tol: 0.6
      fit: null                   # require clearance >= fit * (r_new + r_host)

Vacancies (``type: vacancy``) are voids and *sublattice-completion* positions (``p_i - v`` for the
nearest like-like vectors ``v``, which also finds missing atoms in the outermost layer) in which the
inserted atom fits (``fit: 0.85``) and whose first neighbour shell matches that of an existing atom
of ``like`` (default: the inserted element; tolerances ``like_tol`` atoms and ``like_dist_tol``
Angstrom). This distinguishes an oxygen vacancy in CeO2 from the empty fluorite cubes of the same
size. Completion positions outside the host's extent along non-periodic directions are discarded (that
would be an adsorption site, not a vacancy).

Defects
-------

===============================================================================  ===================================================  ===============================
Preset                                                                           Parameters                                           Composition
===============================================================================  ===================================================  ===============================
``vacancy``                                                                      ``element``, ``select``                              grand canonical (-1 atom)
``fill_vacancy``                                                                 ``element``, ``host``, ``within``, ``like``          grand canonical (+1 atom)
``interstitial``                                                                 ``element``, ``kind``, ``host``, ``within``,         grand canonical (+1 atom)
                                                                                 ``exposed`` (default false), ``coordination``
``substitution``                                                                 ``element``, ``new_element``, ``select``             grand canonical (exchange)
``antisite``                                                                     ``element_a``, ``element_b``, ``select``,            conserved
                                                                                 ``bonded``, ``max_distance``
``vacancy_migration``                                                            ``element``, ``select``, ``max_distance``, ``host``  conserved
``interstitial_migration`` ``element``, ``select``, ``kind``, ``max_distance``,  conserved
                                                                                 ``within``, ``exposed``
``frenkel``                                                                      ``element``, ``select``, ``kind``, ``max_distance``  conserved
``schottky``                                                                     ``cation``, ``anion``, ``n_cations``, ``n_anions``,  grand canonical (stoichiometric
                                                                                 ``bonded``, ``max_distance``                         unit removed)
===============================================================================  ===================================================  ===============================

Interstitial *removal* is ``vacancy`` with a ``select`` that identifies interstitial atoms (e.g.
``{and: [{element: O}, {coordination: {min: 5}}]}`` or atoms that are not exposed).
Correlated multi-defect moves use ``extra: {repeat: [1, 3]}`` (each repetition re-matches the
updated structure) or a hand-written rule with several labelled atoms.

Example (CeO2 / TiO2):

.. code-block:: yaml

    selections:
      substrate: all
      mobile: {not: {constrained: true}}
    modifiers:
      O_vacancy:   {preset: vacancy, element: O, select: {and: [mobile, {surface: all}]}}
      O_refill:    {preset: fill_vacancy, element: O, host: all}
      O_hop:       {preset: vacancy_migration, element: O, select: mobile, host: all}
      O_frenkel:   {preset: frenkel, element: O, select: mobile, host: all, exposed: false}
      Ce_schottky: {preset: schottky, cation: Ce, anion: O, select: mobile}

Molecules: dissociation, association, proton transfer
-----------------------------------------------------

===================  =======================================================  =======================
Preset               Parameters                                               Checks
===================  =======================================================  =======================
``dissociate``       ``bond: [A, B]``, ``select``, ``select_moving``,         A-B broken, composition
                     ``max_distance`` (4.0), ``min_distance``, ``surface``,
                     ``fragment`` (true)
``associate``        ``pair: [A, B]``, ``select``, ``select_moving``,         A-B formed, composition
                     ``max_distance`` (4.0), ``fragment``, ``direction``
``hydrogenate``      ``acceptor``, ``select``, ``select_hydrogen``,           acceptor-H formed
                     ``max_distance``
``dehydrogenate``    ``donor``, ``select``, ``max_distance``                  donor-H broken
``transfer``         ``element``, ``donor``, ``acceptor``, ``max_distance``   acceptor-X formed,
                     (donor-acceptor), ``direction`` (``toward:@D``)          donor-X broken
``proton_transfer``  ``donor`` (O), ``acceptor`` (O), ``max_distance`` (3.2)  as ``transfer`` with H
===================  =======================================================  =======================

Typical uses (``select: adsorbate`` keeps substrate atoms out of the pattern):

.. code-block:: yaml

    modifiers:
      H2O_split:  {preset: dissociate, bond: [O, H], select: adsorbate}      # H2O -> OH + H
      O2_split:   {preset: dissociate, bond: [O, O], select: adsorbate}      # O2  -> 2 O
      CO2_split:  {preset: dissociate, bond: [C, O], select: adsorbate}      # CO2 -> CO + O
      OH_H:       {preset: associate,  pair: [O, H], select: adsorbate}      # OH + H -> H2O
      H_hop:      {preset: proton_transfer, donor: O, acceptor: O, max_distance: 3.2}

Dissociation moves the fragment containing B (``fragment: true``) to an adsorption site within
``max_distance`` of A and verifies that A-B is no longer connected; association places B (and its
fragment) at bonding distance from A and verifies the new connection. Both conserve composition and
never assume which products are favourable. Concerted transformations (several bonds changing at
once) are ordinary rules with several actions, e.g. ``[{move: ...}, {bond: ...}]`` on one pattern.

Alloys, segregation and subsurface species
------------------------------------------

==========================  =============================================================  ===============
Preset                      Parameters                                                     Composition
==========================  =============================================================  ===============
``exchange``                ``element_a``, ``element_b``, ``region_a``, ``region_b``,      conserved
                            ``bonded``, ``max_distance``, ``min_distance``, ``pairs``,
                            ``both_directions``
``segregation``             ``element``, ``host``, ``within`` (substrate),                 conserved
                            ``depth: [1, 2]`` (surface-subsurface) or
                            ``[1, {min: 3}]`` (surface-bulk), ``bonded``
``chemical_ordering``       ``elements``, ``select``, ``bonded`` (true), ``max_distance``  conserved
``dopant_redistribution``   ``dopant``, ``host``, ``select``, ``min_distance``,            conserved
                            ``max_distance``
``composition_change``      ``elements``, ``select``                                       grand canonical
``surface_to_subsurface``   ``element``, ``select``, ``kind``, ``host``,                   conserved
                            ``max_distance``, ``within``
``subsurface_to_surface``   ``element``, ``select``, ``max_distance``, ``surface``         conserved
``interstitial_migration``  see Defects (interstitial diffusion, any depth)                conserved
==========================  =============================================================  ===============

Mobile species and mobile regions are configured independently: ``region_a`` / ``region_b`` /
``select`` restrict *where* atoms may move (layers, exposure depth, coordinates, distance to a
dopant ...), the element arguments restrict *which* atoms. Regions are recomputed on every
structure, so segregation keeps working while the surface reconstructs. Exchanges swap positions,
so tags, ids and per-atom data travel with the atoms; use geometric regions (``depth``, ``layer``,
coordinates) rather than tags to define layers in alloys.

.. code-block:: yaml

    selections:
      substrate: {element: [Cu, Zn]}
      mobile: {not: {constrained: true}}
    modifiers:
      Zn_seg:      {preset: segregation, element: Zn, host: Cu, depth: [1, 2]}
      Zn_bulk:     {preset: segregation, element: Zn, host: Cu, depth: [1, {min: 3}], select: mobile}
      order:       {preset: chemical_ordering, elements: [Cu, Zn], select: mobile}
      Zn_dope:     {preset: composition_change, elements: [Cu, Zn], select: {surface: substrate}}
      O_down:      {preset: surface_to_subsurface, element: O, select: adsorbate, host: substrate}
      O_up:        {preset: subsurface_to_surface, element: O, select: adsorbate}

The population crossover (``gg.crossover.CutSplice``) also accepts ``substrate: <selection>`` so that
a substrate sharing elements with the adsorbates can be recombined.

Collective transformations and reconstructions
----------------------------------------------

Collective moves are a handful of geometric operations (``translate``, ``rotate``, ``rattle``,
``move``) applied to *selections*, not one modifier per reconstruction type.

========================  ============================================================================
Preset                    What it does
========================  ============================================================================
``group_translate``       rigid shift of a region (``select``; ``vector`` or in-plane ``max_shift``),
                          optionally with ``include_attached`` atoms: surface-layer translation,
                          oxide overlayer or supported-cluster translation
``group_rotate``          rigid rotation of a region (``axis``, ``angle``, ``center``)
``fragment_move``         pick one connected fragment of ``select`` (cluster, island, molecule),
                          translate (``translate``) and rotate (``angle``) it
``region_rattle``         collective rattling of a region (``stdev``, ``axes``)
``row_shift``             shift one atomic row (through a random atom, along ``direction``, ``width``)
``atom_hop``              move one atom to a nearby adsorption site (step-edge rearrangement,
                          coordination changes via the site ``coordination``)
``adatom_extraction``     lift an exposed substrate atom onto a neighbouring site (adatom + vacancy)
``adatom_incorporation``  move an adatom into a nearby empty lattice site of its element
``island_growth``         move an atom next to another one of the same kind (island formation)
``vacancy_migration``     (Defects) also rearranges vacancy clusters
========================  ============================================================================

The historical ``ClusterRotate`` / ``ClusterTranslate`` modifiers remain available from YAML
(``type: ClusterRotate``, ``sites: <selection>``) and are still the right choice when their contact
adjustment is wanted.

.. code-block:: yaml

    selections:
      substrate: {element: Cu}
      overlayer: {element: [Zn, O]}
      adsorbate: {not: substrate}
    modifiers:
      overlayer_shift:  {preset: group_translate, select: overlayer, max_shift: 1.0}
      overlayer_turn:   {preset: group_rotate, select: overlayer, angle: 30}
      layer_shift:      {preset: group_translate, select: {surface: substrate}, include_attached: adsorbate}
      row:              {preset: row_shift, select: {surface: substrate}, direction: a}
      extract:          {preset: adatom_extraction, element: Cu}
      zno_hop:          {preset: atom_hop, element: Zn, select: overlayer, coordination: [2, 3]}
      shake_interface:  {preset: region_rattle, select: {distance: {from: overlayer, max: 3.0}}, stdev: 0.1}
