Quick start: from a bulk crystal to minima
==========================================

This workflow needs no Python code. It is in ``examples/tutorial/run_tutorial.sh`` and runs offline
in about a minute with ASE's EMT calculator (a toy model for Cu-O; use a real calculator for
production).

1. Import a bulk crystal
------------------------

.. code-block:: bash

   python -c "from ase.build import bulk; bulk('Cu', 'fcc', a=3.61).write('Cu.cif')"
   gg inspect Cu.cif

2. Generate a surface slab
--------------------------

.. code-block:: bash

   gg generate slab Cu.cif --miller 1 1 1 --list-terminations
   gg generate slab Cu.cif --miller 1 1 1 --layers 4 --size 3 3 --fix 2 --vacuum 10 -o slab.extxyz

Layers are tagged 1 (top) to 4; the bottom two are fixed. See :doc:`preparation`.

3. Identify adsorption and subsurface sites
-------------------------------------------

.. code-block:: bash

   gg sites slab.extxyz --unique --subsurface -o sites.extxyz
   ase gui sites.extxyz            # sites shown as X atoms

4. Configure chemical transformations
-------------------------------------

``gg init . --structure slab.extxyz`` writes templates. The tutorial uses

.. literalinclude:: ../../examples/tutorial/transformations.yaml
   :language: yaml

.. literalinclude:: ../../examples/tutorial/input.yaml
   :language: yaml

5. Validate the configuration
-----------------------------

.. code-block:: bash

   gg validate input.yaml          # also checks transformations.yaml; exit code 1 on errors

6. Preview candidate structures
-------------------------------

.. code-block:: bash

   gg preview transformations.yaml --structure slab.extxyz --count 4 --seed 42 \
      --output candidates.extxyz --html candidates.html

The table lists, per modifier, valid / duplicate / rejected candidates with composition and bond
changes; rejected moves say why (e.g. ``pattern not found`` for ``remove_O`` on a clean slab).

7. Run a short GCBH optimization
--------------------------------

.. code-block:: bash

   gg run input.yaml --steps 8
   gg status

8. Inspect and export the minima
--------------------------------

.. code-block:: bash

   gg export -o minima.extxyz --lowest 5     # any ASE format, or -o poscars/ for POSCAR files
   gg report -o report.html
   gg phase-diagram O H --input input.yaml   # needs two reservoir species

The same steps in Python use :mod:`gg.prepare`, :func:`gg.validate.validate_file`,
:func:`gg.preview.preview` and :class:`gg.gcbh.Gcbh`.
