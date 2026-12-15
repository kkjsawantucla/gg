GCBH
====

.. contents::
    :local:

Calculator
----------
The ``Gcbh`` calculator extends ASE Dynamics to run a grand-canonical basin-hopping workflow for
surface/cluster structure search. At each step it applies a structure modifier, performs local
optimization, evaluates grand-canonical free energy using user-provided chemical potentials, and
accepts/rejects moves with a Metropolis criterion.

The run writes standard outputs such as ``gcbh.log`` (run history), ``gcbh.traj`` (trial
structures), ``local_minima.traj`` (accepted minima), and ``current_status.pkl`` (restart state),
with optimization artifacts in ``opt_folder/``.

Most runtime functionality is controlled through ``input.yaml`` (loaded via ``config_file``),
including temperature schedule, stopping rules, optimization behavior, uniqueness checks, and
accept/reject safety checks.

For examples, see the `gg/examples/ <https://github.com/kkjsawantucla/gg/blob/main/examples/>`_
folder or the detailed explanation in :ref:`Examples`.

.. autoclass:: gg.gcbh.Gcbh
    :members: run
    :undoc-members:
    :show-inheritance:

.. autoclass:: gg.gcbh.GcbhFlexOpt
    :members: run
    :undoc-members:
    :show-inheritance:

Attaching an ASE calculator (MACE, FAIR-Chem, NequIP)
-----------------------------------------------------

``Gcbh`` requires ``atoms.calc`` to be set before initialization. Any ASE-compatible calculator
can be used. Below are common ML calculator setups.

.. code-block:: python

    from ase.io import read
    from mace.calculators import mace_mp

    atoms = read("POSCAR")
    calc = mace_mp(model="medium-mpa-0", device="cuda")  # or device="cpu"
    atoms.calc = calc

After attaching the calculator, create ``Gcbh(atoms, config_file="input.yaml")`` and add
modifiers before calling ``run(...)``.


Attaching modifiers to GCBH
---------------------------

``Gcbh`` needs at least one structure modifier before ``run(...)`` can sample new structures.
Attach modifiers with ``add_modifier(instance, name)`` where:

* ``instance`` is a modifier object (for example ``adsorb(...)`` / ``desorb(...)`` fragment modifiers, ``replace``, ``swap``, ``rattle`` ... or ``compose``).
* ``name`` is a unique label used in logs and for adaptive modifier weighting.

If a duplicate ``name`` is provided, ``Gcbh`` raises an error.

.. code-block:: python

    from gg.gcbh import Gcbh
    from gg.transform import adsorb, desorb

    G = Gcbh(atoms, config_file="input.yaml")

    add_o = adsorb("O", 1, [2, 3], {"element": "Cu", "depth": 1})
    rem_o = desorb("O")

    G.add_modifier(add_o, "Add O")
    G.add_modifier(rem_o, "Remove O")

    # Optional: remove detached gas fragments during acceptance
    G.add_delete_gas(gas_species=["H2"])

    G.run(steps=1000)

input.yaml configuration reference
----------------------------------

The ``config_file`` argument in ``Gcbh(...)`` loads key/value pairs from ``input.yaml`` and
updates the internal ``self.c`` dictionary. Keys below are the primary runtime controls and
their defaults in :class:`gg.gcbh.Gcbh`.

.. code-block:: yaml

    temp: 1500
    adapt_temp: true
    physical_temperature: null
    seed: null
    substrate_elements: null
    graph_depth: 3
    opt_timeout: null
    max_temp: null
    min_temp: null
    stop_steps: 40
    stop_opt: 500
    vasp_opt: false
    chemical_potential: null
    max_history: 25
    max_bond: 2
    max_bond_ratio: 0
    check_graphs: true
    area: false
    fmax: 0.05
    opt_traj: false
    vib_correction: false
    initialize: true
    detect_gas: null
    graph_method: fullgraph
    check_contact_error: 0.5
    modifier_policy: heuristic
    modifier_policy_params: {}
    geometry: null
    stagnation: null
    modifiers: null      # e.g. transformations.yaml (see Declarative transformations)
    selections: null

Outcome of a relaxation
^^^^^^^^^^^^^^^^^^^^^^^

``Gcbh.optimize`` returns an :class:`gg.gcbh.OptResult` with ``status`` ``converged``,
``not_converged``, ``invalid`` (non-finite energy, broken geometry, touching atoms) or ``failed``
(exception, timeout, nonzero exit code of an external job). Only ``converged`` results have an energy and can enter the
search. Every calculation folder ``opt_folder/opt_N`` gets a ``gg_status.json`` (status, message, energy,
fmax, traceback); a converged one also gets ``CONTCAR`` and ``final.traj``, a failed one only
``CONTCAR_failed``. :mod:`gg.phase_diag` skips folders that are not ``converged``.

Network and search memory
^^^^^^^^^^^^^^^^^^^^^^^^^

Every structure and event of a run is stored in a configuration-space network (``network.sqlite`` in
the run directory, or the database named by ``network:``; see :doc:`network`). Each successfully relaxed
minimum (accepted or not) is a transformation event parent → proposal → minimum carrying the search
record (step, total grand potential ``omega``, ``energy``, modifier, accepted flag, calculator, seed,
folder, ``new_minimum`` / ``novelty``). Failed relaxations and failed proposals are recorded as
diagnostics but are not search records. The walker's :class:`~gg.memory.SearchMemory` (its run and
walker id in the network) answers the visited-structure filter (``check_graphs``: fingerprint index,
graphs rebuilt only for the few structures that share a fingerprint), so the checkpoint does not grow
with the number of minima. A new (non-restart) run whose run id already exists in the network gets a
fresh id (``gcbh-<seed>-2`` ...), never mixing with old records. Phase diagrams read it directly:
``plot_phase_diagram_from_run(..., network="network.sqlite")`` or
:func:`gg.phase_diag.get_entries_from_network`.

Restarting
^^^^^^^^^^

``current_status.pkl`` is written atomically once per completed step and contains counters, the
network run id and the number of search-memory records, modifier weights, temperature,
random-generator states and the current structure (records written after the checkpoint are ignored on
restart and rewritten idempotently through their event keys). With a
``seed``, ``Gcbh(..., restart=True)`` reproduces an uninterrupted run exactly, also after a crash during a
relaxation or between the trajectory write and the checkpoint (trajectory files are cut back to the
checkpoint and the interrupted step is repeated). A calculation folder of an interrupted attempt is moved to
``opt_N.prevK``; ``GcbhFlexOpt`` reuses a converged calculation with identical input instead of repeating it.

Only checkpoints of the current checkpoint version can be restored; others raise an error on
``restart=True``.

Defining ``chemical_potential``:

Set ``chemical_potential`` to a dictionary mapping each species exchanged with a reservoir (an element or a formula such as ``H2O``) to the energy of one formula unit in the reservoir (eV, same zero as your calculator). For example, use ``{"Cu": -4.10, "O": -7.50, "H": -3.40}`` if those species can be added/removed by your modifiers. Include every species that may change during GCBH moves; missing entries can make free-energy comparisons inconsistent because ``Gcbh`` evaluates ``F = E - sum(mu_i * n_i)`` for acceptance decisions.

Parameter details:

* ``chemical_potential`` (dict): Required mapping like ``{"Cu": -4.1, "O": -7.5}`` used to compute grand-canonical free energy ``F = E - sum(mu_i * n_i)``.
* ``temp`` (float): **Optimization** temperature in K of the Metropolis walker (used with ``kB``). It is adapted to keep the acceptance ratio reasonable unless ``adapt_temp`` is ``false``; it is not the physical temperature (see :doc:`science`).
* ``adapt_temp`` (bool): Adapt ``temp`` within ``[min_temp, max_temp]`` from the acceptance history. Default ``true``.
* ``physical_temperature`` (float or null): Metadata only (logged); never enters the acceptance rule. The physical temperature enters through the chemical potentials you supply.
* ``seed`` (int or null): Seed of the single random stream shared by the walker and all modifiers. ``null`` draws one and logs it, so every run can be reproduced. Restarts continue the stream exactly.
* ``substrate_elements`` (list or null): Elements that are never exchanged with a reservoir (e.g. ``[Pt]``). If given, an element that is in neither a reservoir nor this list is an error.
* ``graph_depth`` (int): Radius of centered subgraphs when ``graph_method`` is a symbol list.
* ``opt_timeout`` (float or null): Wall-clock limit in seconds of one external optimization job (``GcbhFlexOpt``).
* ``max_temp`` (float or null): Upper bound for adaptive temperature. If ``null``, set to ``1.5 * temp`` at startup.
* ``min_temp`` (float or null): Lower bound for adaptive temperature. If ``null``, set to ``temp / 1.5`` at startup.
* ``stop_steps`` (int): Stop basin-hopping after this many **consecutive** non-improving accepted/rejected steps.
* ``stop_opt`` (int): Maximum geometry-optimization steps per trial move.
* ``vasp_opt`` (bool): If ``true``, skip ASE optimizer and only evaluate potential energy/contact checks (useful with external workflows).
* ``max_history`` (int): Length of acceptance history window used to adapt temperature.
* ``max_bond`` (float): Bond-length scaling factor used in graph construction/removal-site logic.
* ``max_bond_ratio`` (float): Additional bond tolerance used by graph/modifier connectivity checks.
* ``check_graphs`` (bool): If ``true``, a proposal whose graph equals that of an already *relaxed* structure is discarded before relaxation. Modifiers with ``graph_filter = False`` (``Rattle``, ``Translate``) are exempt. Failed relaxations are never recorded, so they never exclude a structural class.
* ``area`` (bool): If ``true``, additionally *report* the grand potential per surface area. The walker always stores and compares **total** grand potentials; the Metropolis exponent uses the total difference.
* ``fmax`` (float): Force convergence criterion for ASE optimizer.
* ``opt_traj`` (bool or int): If truthy, write ``opt.traj`` during optimization; integer values are used as write interval.
* ``vib_correction`` (bool): Enable optional vibrational correction hooks added via ``add_vib_correction(...)``.
* ``initialize`` (bool): If ``false``, skip initial optimization and start from current structure with placeholder thermodynamics.
* ``detect_gas`` (null/list): Reserved key in current implementation; gas removal is typically controlled via ``add_delete_gas(...)``.
* ``graph_method`` (str): Graph-comparison strategy passed to uniqueness checks. Use ``"fullgraph"`` for whole-structure matching, or provide an atom symbol (for example ``"O"`` or ``"Cu"``) to build centered subgraphs from that species when checking uniqueness.
* ``check_contact_error`` (float): Contact threshold passed to ``check_contact(...)``; structures with touching atoms are rejected.
* ``modifier_policy`` (str): How the next modifier is chosen (:mod:`gg.policies`). ``heuristic`` (default) is the historical rule: sample by weight, weight x1.05 after a downhill move and /1.05 otherwise. ``static`` and ``uniform`` learn nothing. ``ucb``, ``thompson``, ``ctx_thompson``, ``exp3`` and ``novelty_eps`` are **experimental** selectors whose reward (parameters in ``modifier_policy_params``: ``reward_weights``, ``cost_aware``, ``gamma``, ``c``/``prior``) is a weighted sum of *new minimum*, *downhill* and *new best*, so that a modifier is not rewarded for downhill moves alone. Modifier statistics and bandit state are stored in the checkpoint; restarts continue exactly.
* ``stagnation`` (dict or null): opt-in stagnation handling, e.g. ``{steps: 12, pool: 8, min_distance: 0.3, temp_boost: 1.0}``. After ``steps`` steps without a new best, the walker restarts from one of the ``pool`` lowest-Omega archived minima whose geometry differs from the current structure by more than ``min_distance`` A (a different composition always qualifies). It is a heuristic search move that deliberately breaks detailed balance (see :doc:`science`); restarts are counted in ``n_restarts`` and are reproducible and checkpointed. Optional keys: ``restart`` (false: no jump, only the options below), ``temp_boost`` (temperature factor at each trigger, capped by ``max_temp``) and ``rattle_scale`` (factor on the ``stdev`` of ``Rattle`` modifiers while stagnating; counted in ``n_perturbed``). Remember that ``stop_steps`` still ends the run after that many non-improving steps.
* ``geometry`` (dict or null): geometry-aware uniqueness (:mod:`gg.descriptors`). ``null`` (default): graph criterion only, as before. Example: ``{descriptor: sorted, rcut: 4.0, tol_pre: 0.2, tol_post: 0.3}``. ``tol_post`` (A) marks a relaxed structure as a *new minimum* only if no stored relaxed structure of the same composition has a sorted-pair-distance descriptor within the tolerance (the flag feeds the bandit reward and the duplicate statistics; it never removes a structure from the search). ``tol_pre`` additionally makes the pre-relaxation visited filter require geometric closeness to a stored *proposal* before discarding a candidate, instead of graph equality alone (needs ``check_graphs: true``). Tolerances were calibrated on EMT Cu(111)+O/H (``benchmarks/results/uniqueness.json``); re-check them for another system or relaxation threshold.
* ``modifiers`` (str, dict or null): declarative modifiers added at start-up (:doc:`transformations`). A YAML file name (resolved next to the input file), a full configuration (``selections`` / ``graph`` / ``modifiers``) or directly a mapping ``name -> modifier specification``. Equivalent to ``Gcbh.add_modifiers_from_config(...)``; modifiers added in Python afterwards are kept. Restarts rebuild the same modifiers from the configuration, so checkpoints need no extra state.
* ``selections`` (dict or null): named atom selections (:doc:`selection`) available to ``modifiers`` in addition to those defined in the modifiers file.
