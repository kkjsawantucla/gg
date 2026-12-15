The ``gg`` command
==================

Installing the package installs one command, ``gg``. Every subcommand wraps the Python API
(nothing is implemented only in the CLI), runs offline and needs no API key. ``gg --help`` and
``gg <command> --help`` list all options.

Exit codes: ``0`` success, ``1`` invalid input (configuration errors, missing files, nothing
produced), ``2`` command-line usage error, ``3`` run-time failure (``GG_DEBUG=1`` prints the
traceback). Commands with ``--json`` print machine-readable output.

The historical scripts ``add_mono`` and ``add_bi`` (:doc:`command_line`) are unchanged.

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Command
     - Purpose
   * - ``gg init [DIR]``
     - write template ``input.yaml`` and ``transformations.yaml`` (``--structure``, ``--force``)
   * - ``gg validate FILE...``
     - validate run inputs and transformation files, including the files they reference
       (:doc:`configuration`); ``--strict`` makes warnings fatal
   * - ``gg run [input.yaml]``
     - run Graph-GCBH; structure and calculator from ``structure:`` / ``calculator:`` or
       ``--structure`` / ``--calculator``; ``--steps``, ``--workdir``, ``--restart``
   * - ``gg resume [input.yaml]``
     - continue from ``current_status.pkl`` (same options)
   * - ``gg status [DIR]``
     - steps, current and lowest grand potential, relaxations, search-record summary, per-modifier counts
   * - ``gg inspect FILE``
     - composition, cell, periodicity, tags, constraints, per-atom arrays, bonds, layers of a
       structure (or a run directory)
   * - ``gg sites FILE``
     - adsorption sites (``--kinds ontop bridge hollow fourfold``, ``--unique``), ``--subsurface``,
       ``--interstitial``, ``--vacancy EL [--reference pristine]``; ``-o sites.extxyz`` writes the
       sites as ``X`` dummy atoms for ``ase gui``
   * - ``gg preview CONFIG --structure FILE``
     - draw candidates without calculations (:ref:`preview`); ``--selection [NAME...]`` evaluates
       named selections instead
   * - ``gg generate slab BULK``
     - slab from a bulk crystal: ``--miller``, ``--layers``, ``--vacuum``, ``--size``,
       ``--termination`` / ``--list-terminations``, ``--symmetric``, ``--fix``, ``--orthogonal``
   * - ``gg generate vacancies|dopants|coverage|particle|overlayer FILE``
     - initial configurations (:doc:`preparation`)
   * - ``gg export [NETWORK]``
     - minima of a run (network database or run directory) to any ASE format, or a folder of POSCARs (``-o dir/``); ``--lowest N``,
       ``--unique``, ``--kind``
   * - ``gg phase-diagram N1 N2``
     - 2D phase diagram from the minima in ``network.sqlite`` (``--network``) (``--input`` with the chemical potentials, ``--limits``)
   * - ``gg report [DIR]``
     - Markdown (``-o report.md``) or HTML (``-o report.html``) summary of a run

.. _preview:

Previewing candidates
---------------------

.. code-block:: bash

   gg preview transformations.yaml \
     --structure slab.extxyz \
     --modifier water_dissociation \
     --count 20 --seed 42 \
     --output candidates.extxyz --html candidates.html

For every attempt the preview records the status (``valid``, ``duplicate``, ``rejected``), the
rule and matched atoms (``label -> gg_id``), atoms added / removed / replaced / moved, the
composition change, bonds formed and broken and, for rejections, the modifier's own reason. Every
modifier gets its own stream ``(seed, position)``, so results are reproducible. Candidate files
carry the summary in ``atoms.info`` (``gg_status``, ``gg_rule``, ``gg_bonds_formed``, ...); open
them with ``ase gui candidates.extxyz``. Exit code 1 means no valid candidate was produced.

Structure files and metadata
----------------------------

Selections often use tags (``substrate: {tag: {min: 1}}``) or persistent ids. Extended XYZ
(``.extxyz``) and ASE trajectories keep tags, constraints and per-atom arrays; VASP files do not
(``gg`` prints a note when a VASP write drops them). Use ``.extxyz`` between ``gg`` commands.
