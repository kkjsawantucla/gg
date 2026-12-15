Run input and validation
========================

GG reads two kinds of YAML files:

* the **run input** (``Gcbh(atoms, config_file="input.yaml")`` or ``gg run input.yaml``);
* the **transformation file** (``modifiers: transformations.yaml`` in the run input, or
  :func:`gg.config.build_modifiers`); its format is described in :doc:`transformations`.

Validation
----------

``gg validate input.yaml`` (or :func:`gg.validate.validate_file`) checks a file and every file it
references and prints one line per problem, with the configuration path:

.. code-block:: text

   input.yaml: INVALID
     error: temp: must be a positive number, got -1
     error: modifier_policy.ucbb: unknown policy 'ucbb'; did you mean 'ucb'?
     error: modifiers<transformations.yaml>.modifiers.m1.rule.actions[0].mvoe: unknown action 'mvoe'; did you mean 'move'?
     error: modifiers<transformations.yaml>.modifiers.m1.rule.pattern.bonds[0]: undefined label 'Hx'; defined: ['H', 'O']
     warning: fmaxx: unknown option (ignored) 'fmaxx'; did you mean 'fmax'?

Checked: required/unknown keys with spelling suggestions; types and ranges; modifier policy names;
``geometry`` and ``stagnation`` keys; chemical potentials (parsable species, numeric values);
substrate elements; referenced files (``modifiers``, ``structure``, calculator script); calculator
specification (importable, without instantiating it); in transformation files: top-level and
``graph`` keys, named selections and references to them, selection keys, chemical elements, pattern
labels in ``bonds`` / ``not_bonded`` / ``distances`` / ``expect`` / actions (labels created by ``add``
included), action names, preset names and their arguments, modifier class names and constructor
arguments, ``ModifierAdder`` references, composition windows, incompatible combinations (``rule``
with ``preset`` ...). Finally every modifier is built once (dry run) so errors raised by the classes
themselves are reported too. Nothing is relaxed and no candidate is generated.

``Gcbh`` runs the same validation when it reads its input and raises
:class:`gg.validate.ConfigError` (listing all errors) before generating any structure. Unknown run
options are warnings, because ``Gcbh`` has always ignored them; ``gg validate --strict`` turns
warnings into errors. The accepted keys come from the code that uses them
(:data:`gg.gcbh.DEFAULT_CONFIG`, the selection primitives, actions, presets and constructor
signatures), so validation cannot drift from the implementation. No schema library is used.

Run input
---------

.. list-table::
   :header-rows: 1
   :widths: 25 12 63

   * - Key
     - Default
     - Meaning
   * - ``structure``
     - none
     - initial structure file (``gg run`` only)
   * - ``calculator``
     - none
     - ``emt`` | ``lj`` | ``{name: "module:factory", kwargs: {...}}`` | ``{name: "ase.calculators.vasp.Vasp", kwargs: {...}}`` | ``{script: opt.sh, files: [opt.py]}`` (external optimizer, ``GcbhFlexOpt``); ``gg run`` only, see :mod:`gg.calculators`
   * - ``temp``
     - 1500
     - Metropolis temperature (K)
   * - ``adapt_temp``
     - true
     - adapt the temperature between ``min_temp`` and ``max_temp``
   * - ``min_temp``, ``max_temp``
     - derived
     - bounds of the adaptive temperature
   * - ``seed``
     - none
     - integer seed of the single random stream (reproducible restarts)
   * - ``stop_steps``
     - 40
     - stop after this many steps without improvement
   * - ``stop_opt``
     - 500
     - maximum optimizer steps per relaxation
   * - ``fmax``
     - 0.05
     - force convergence (eV/Angstrom)
   * - ``opt_timeout``
     - none
     - seconds, external optimizer scripts
   * - ``vasp_opt``
     - false
     - the calculator relaxes internally
   * - ``chemical_potential``
     - none
     - ``{species: mu}`` in eV per formula unit (e.g. ``{O: -4.6, H2O: -14.2}``)
   * - ``substrate_elements``
     - none
     - elements never exchanged with a reservoir
   * - ``max_bond``
     - 2
     - uniqueness graph: absolute cutoff (Angstrom)
   * - ``max_bond_ratio``
     - 0
     - uniqueness graph: cutoff relative to covalent radii
   * - ``check_graphs``
     - true
     - graph-based visited-structure filter
   * - ``graph_method``
     - fullgraph
     - ``fullgraph`` or centre elements / molecules (local subgraphs)
   * - ``graph_depth``
     - 3
     - local subgraph radius
   * - ``geometry``
     - none
     - geometry-aware uniqueness (:doc:`uniqueness`)
   * - ``modifier_policy``
     - heuristic
     - :doc:`policies`
   * - ``stagnation``
     - none
     - restarts and temperature boosts (``steps``, ``pool``, ``min_distance``, ``temp_boost``, ``rattle_scale``, ``restart``)
   * - ``modifiers``
     - none
     - transformation file name or inline mapping (:doc:`transformations`)
   * - ``selections``
     - none
     - named selections available to the modifiers
   * - ``check_contact_error``
     - 0.5
     - overlap tolerance for relaxed structures
   * - ``detect_gas``, ``delete_gas``
     - none
     - gas-phase detection / removal
   * - ``area``, ``vib_correction``, ``initialize``, ``max_history``, ``opt_traj``, ``physical_temperature``
     -  
     - see :doc:`GCBH`

Bond criteria
-------------

All bond graphs use one implementation (:mod:`gg.graph`): atoms ``i`` and ``j`` (any periodic image)
are bonded when ``d <= max(max_bond, max_bond_ratio * (r_i + r_j))``. The two numbers form one
:class:`gg.graph.ConnectivityPolicy` shared by selections, sites, patterns, rule validation,
fingerprints, graph differences and the configuration-space network (:doc:`periodic_graphs`). Since
0.8 there is no separate uniqueness ceiling (gg <= 0.7 capped the uniqueness graph at
``r_i + r_j + 0.6`` Angstrom). Small periodic cells
are handled exactly: bonds to several images of the same neighbour and to an atom's own image are
kept and enter fingerprints and isomorphism tests (:doc:`migration`).
