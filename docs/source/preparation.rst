Structure and surface preparation
=================================

:mod:`gg.prepare` builds starting structures from bulk crystals with ASE and GG's selection and
site code. Every function is also available from the command line (``gg generate``, ``gg sites``).

Reading structures
------------------

:func:`gg.prepare.read_structure` reads any ASE format (CIF, POSCAR/CONTCAR, XYZ, extended XYZ,
trajectories, ...). Write intermediate structures as extended XYZ to keep tags, constraints and
per-atom arrays.

Slabs
-----

.. code-block:: python

   from gg.prepare import read_structure, make_slab, enumerate_terminations
   bulk = read_structure("TiO2.cif")
   for k, (layers, slab) in enumerate(enumerate_terminations(bulk, (1, 1, 0), layers=3)):
       print(k, layers[:3])                     # top-down layer compositions
   slab = make_slab(bulk, (1, 1, 0), layers=3, vacuum=10, size=(2, 1), termination=0,
                    symmetric=True, fix=2)

* ``miller``: any indices, **relative to the cell of the input structure** (the convention of
  ``ase.build.surface``): use the conventional cell for conventional indices.
* ``layers``: repeat units of the oriented cell; ``vacuum`` on each side; ``size``: lateral repeat.
* ``termination``: index into :func:`~gg.prepare.enumerate_terminations`, which tries every basis
  atom as cutting origin and keeps slabs with distinct top-down layer-composition sequences.
* ``symmetric``: removes top layers until the layer sequence reads the same from both sides; the
  slab may then be non-stoichiometric (``slab.info["stoichiometric"]``).
* ``fix``: ``FixAtoms`` on the bottom ``n`` layers (:func:`~gg.prepare.fix_layers`).
* Tags are layer numbers (1 = top), as in ASE's slab builders, so ``substrate: {tag: {min: 1}}``
  selects the slab; added adsorbates get tag ``-1``. Layers are identified by height gaps
  (:func:`~gg.prepare.identify_layers`, ``tol`` 0.7 Angstrom).

Site identification
-------------------

.. code-block:: python

   from gg.prepare import find_sites, subsurface_sites, interstitial_sites, vacancy_sites, sites_as_atoms
   sites = find_sites(slab, kinds=["ontop", "bridge", "hollow", "fourfold"], unique=True)
   sub = subsurface_sites(slab, host={"tag": {"min": 1}})
   vac = vacancy_sites(defective, "O", method="reference", reference=pristine)
   sites_as_atoms(slab, sites + sub).write("sites.extxyz")   # X dummy atoms, view with ase gui

* Adsorption sites are graph cliques of surface atoms (exposure depth 1 by default, or ``surface``
  selection): ontop, bridge, threefold hollow (labelled ``hollow-fcc`` / ``hollow-hcp`` when an
  atom of the first / second layer below sits under the site) and fourfold. Periodic images are
  taken into account, so a 1x1 fcc(111) cell has 1 ontop, 3 bridge, 1 fcc and 1 hcp site.
* Sites are grouped by **local environment**: same kind and per-element nearest distances within
  ``env_tol`` (0.1 Angstrom). For ideal surfaces this coincides with symmetry equivalence; it is a
  geometric criterion, no space-group analysis is made and no symmetry package is required.
* Subsurface and interstitial sites are the Delaunay voids of :mod:`gg.transform.voids`; vacancies
  use the vacancy methods of :doc:`transformations`
  (geometry, reference structure, user lattice).
* User-defined sites: ``{type: custom, positions: [...]}`` in transformations.

Initial configurations
----------------------

.. list-table::
   :widths: 45 55

   * - :func:`~gg.prepare.vacancy_structures` ``(atoms, select)``
     - remove ``n`` atoms of a selection (graph-unique set)
   * - :func:`~gg.prepare.dopant_structures` ``(atoms, select, X)``
     - substitute ``n`` atoms (alloys, dopants)
   * - :func:`~gg.prepare.add_coverage` ``(atoms, "CO", n)``
     - ``n`` adsorbates on random sites, ``min_distance`` apart
   * - :func:`~gg.prepare.make_particle`, :func:`~gg.prepare.add_particle`
     - ``ase.cluster`` particle supported on a slab
   * - :func:`~gg.prepare.add_overlayer` ``(slab, film)``
     - commensurate overlayer (e.g. an oxide film), strain-checked

All are seeded and give every atom a persistent ``gg_id``.

Command line
------------

.. code-block:: bash

   gg generate slab bulk.cif --miller 1 1 1 --list-terminations
   gg generate slab bulk.cif --miller 1 1 1 --layers 4 --size 3 3 --fix 2 -o slab.extxyz
   gg sites slab.extxyz --kinds ontop bridge hollow --unique --subsurface -o sites.extxyz
   gg generate vacancies slab.extxyz --select '{element: O, layer: 1}' -o vac.extxyz
   gg generate dopants slab.extxyz --select '{layer: 1}' --dopant Au --n 2 -o doped.extxyz
   gg generate coverage slab.extxyz --adsorbate CO --n 3 -o co.extxyz
   gg generate particle slab.extxyz --element Pt --shape octahedron --particle-size 3 -o pt.extxyz
   gg generate overlayer slab.extxyz --film film.extxyz --height 2.2 -o film_on_slab.extxyz
