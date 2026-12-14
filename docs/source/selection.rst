Atom selection and structural regions
=====================================

.. contents::
    :local:

``gg.selection`` provides one declarative selection language that every modifier can use. A
selection is a plain dictionary (Python or YAML); it is evaluated on the *current* structure, so
regions such as "surface" or "subsurface" are recomputed after every reconstruction.

Selections never assume that substrate and adsorbate differ by element. Define the substrate
explicitly (tags, persistent ids, constraints, coordinates ...) and the same element may occur in
the substrate and in mobile species.

Quick start
-----------

.. code-block:: python

    from gg.selection import select, SelectionSites

    named = {
        "substrate": {"tag": {"min": 1}},        # ASE slab tags layers 1, 2, ...
        "adsorbate": {"not": "substrate"},
        "top": {"surface": "substrate"},          # exposed substrate atoms
    }
    select(atoms, {"and": ["top", {"element": ["Cu", "Zn"]}]}, named)

    # any historical modifier accepts it through SelectionSites
    from gg.modifiers import Rattle
    rattle = Rattle(SelectionSites("top", named=named), stdev=0.1)

Specification reference
-----------------------

A dictionary with several keys means *all of them* (AND); a list means *any of them* (OR).

====================================================  =====================================================
Key                                                   Meaning
====================================================  =====================================================
``"all"`` / ``"none"``                                every / no atom
``"name"``                                            a named selection (``named`` / YAML ``selections:``)
``"@X"``                                              atom matched by pattern label ``X`` (transformations)
``element: [Cu, Zn]``                                 chemical elements
``index: [0, -1]``                                    current indices
``id: [5, 9]``                                        persistent identifiers (``gg_id`` array)
``tag: -1`` / ``tag: {min: 1}``                       ASE tags (value, list or range)
``constrained: true``                                 atoms fixed by ``FixAtoms``
``position: {z: [10, null]}``                         Cartesian ranges (``null`` = open)
``fractional: {c: [0.5, 1]}``                         fractional-coordinate ranges
``layer: {value: [1, 2], within: S, tol: 0.7}``       layers along ``axis`` (1 = top; ``from: bottom``)
``depth: {value: 1, within: S}``                      exposure depth (1 = surface, 2 = subsurface ...)
``surface / subsurface / bulk: S``                    depth 1 / 2 / >= 3 inside selection ``S``
``coordination: {min, max, element, select}``         number of graph neighbours (optionally filtered)
``neighbors: {of: S, hops: 1}``                       graph neighbourhood of ``S``
``distance: {from: S, min, max}``                     minimum-image distance to the nearest atom of ``S``
``line: {through: S, direction: a, width}``           atoms on a row through ``S`` (lattice-row moves)
``fragment: {of: S, within: T}``                      atoms connected to ``S`` through atoms of ``T``
``component: {within: S, min_size, max_size}``        connected fragments (molecules) inside ``S``
``com: 0.5``                                          historical ``FlexibleSites`` centre-of-mass filter
``and: [..]`` / ``or: [..]`` / ``not: S``             Boolean combinations
====================================================  =====================================================

A :class:`gg.sites.Sites` object or a function ``atoms -> indices`` is also accepted wherever a
selection is expected.

Structural regions
------------------

*Layers* cluster the coordinates of the reference atoms (``within``, default: the ``substrate``
selection if defined, else all atoms) along an axis; a new layer starts after a gap larger than
``tol``. Layers are adequate for flat or mildly corrugated slabs.

*Depth* does not need layers: an atom is exposed if no other reference atom lies within
``cover_ratio * (r_i + r_j)`` inside a cone (``cone`` degrees, default 50) around the outward
direction. Exposed atoms have depth 1 and are peeled off; the remaining atoms are tested again
(depth 2, ...). ``direction`` is an axis (``z``, ``-z``) or ``radial`` for nanoparticles. This
works for stepped, reconstructed and distorted surfaces and for clusters.

Connectivity
------------

The connectivity graph links atoms with ``d <= max(max_bond, max_bond_ratio * (r_i + r_j))``
(covalent radii, periodic images included). It is a structural representation, not a statement of
bond order or valence.

Persistent identifiers
----------------------

:func:`gg.selection.ensure_ids` stores a persistent integer per atom in ``atoms.arrays["gg_id"]``.
ASE carries it through copies, deletions and sorting (``Gcbh`` re-sorts atoms every step), so
``{id: [...]}`` selects the same physical atoms throughout a run. Atoms appended without an id
receive fresh ones. Calculators that re-read structures from files (e.g. VASP CONTCAR) drop
per-atom arrays; ids are then re-assigned.

API
---

.. automodule:: gg.selection
    :members: select, parse_selection, SelectionSites, Context, ensure_ids, index_of_ids,
              connectivity_graph, exposure_depth, layer_indices
