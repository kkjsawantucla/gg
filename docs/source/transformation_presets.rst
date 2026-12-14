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

=================  ==================================================================================
``adsorption``     top / bridge / hollow sites from cliques of surface atoms (:doc:`transformations`)
``custom``         user-defined Cartesian or fractional positions
``void``           interstitial voids from a periodic Delaunay tessellation of the ``host`` atoms
``vacancy``        empty lattice sites (voids + sublattice completion, filtered by neighbour shell)
=================  ==================================================================================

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

=========================  ===================================================  ===============================
Preset                     Parameters                                           Composition
=========================  ===================================================  ===============================
``vacancy``                ``element``, ``select``                              grand canonical (-1 atom)
``fill_vacancy``           ``element``, ``host``, ``within``, ``like``          grand canonical (+1 atom)
``interstitial``           ``element``, ``kind``, ``host``, ``within``,          grand canonical (+1 atom)
                           ``exposed`` (default false), ``coordination``
``substitution``           ``element``, ``new_element``, ``select``             grand canonical (exchange)
``antisite``               ``element_a``, ``element_b``, ``select``,            conserved
                           ``bonded``, ``max_distance``
``vacancy_migration``      ``element``, ``select``, ``max_distance``, ``host``   conserved
``interstitial_migration`` ``element``, ``select``, ``kind``, ``max_distance``,  conserved
                           ``within``, ``exposed``
``frenkel``                ``element``, ``select``, ``kind``, ``max_distance``   conserved
``schottky``               ``cation``, ``anion``, ``n_cations``, ``n_anions``,   grand canonical (stoichiometric
                           ``bonded``, ``max_distance``                         unit removed)
=========================  ===================================================  ===============================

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
