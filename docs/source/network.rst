Configuration-space networks and exploration
============================================

GG 0.8 stores what searches discover in a persistent **configuration-space network**: a directed
multigraph :math:`\mathcal K = (\mathcal V, \mathcal E)` of distinct structures (states) and the
transformation events that connected them. GCBH, population walkers and the systematic exploration
engine all write to the same SQLite file. Modules: :mod:`gg.network` (storage),
:mod:`gg.explore` (exploration), :mod:`gg.thermo` (thermodynamics), :mod:`gg.budget` (compute
budgets), :mod:`gg.analysis` (queries).

Architecture
------------

Storage, exploration policy, candidate generation (:doc:`grammar`), relaxation
(:class:`gg.budget.Evaluator`) and thermodynamic ranking are separate components:

.. code-block:: text

   Grammar ──candidates──▶ Explorer / Gcbh ──relax──▶ Evaluator (calculator, budget)
                                │                              │
                                └──────── record ──────────────┘
                                             ▼
                                Network (SQLite: states, evaluations, events, frontier, runs)
                                             ▼
                              thermo (Ω re-ranking)   analysis (families, paths, motifs)

SQLite (standard library, single file, transactional, concurrent readers, serialised writers) is
sufficient for local and multi-process use; no graph database or server is involved.

Tables: ``structures`` (geometry, cell, composition, fingerprint, identity metadata, roles,
discovery count, first run/walker), ``evaluations`` (physical energies per calculator, reference
and fidelity, with status and cost — never chemical potentials), ``events`` (provenance below),
``frontier`` (per exploration run), ``runs`` and ``meta`` (schema, GG version, connectivity
policy, equivalence criterion and version).

Events
------

A ``transformation`` event records

.. math::

   S_\text{parent} \xrightarrow{\text{rule}} S_\text{candidate} \xrightarrow{\text{relaxation}} S_\text{minimum}

with the rule id, version and definition hash, the match (persistent ids), the full grammar
trace, the correspondence level, the atom mapping onto the stored states, the composition change,
graph differences parent→candidate and candidate→minimum (:doc:`periodic_graphs`), validation and
relaxation status, energy and Ω at acceptance, the acceptance decision, cost, run, walker and step.
The relaxed minimum may be a different chemical configuration from the generated candidate; both
are kept. Rejected minima are recorded like accepted ones. Proposals that produced no structure
are ``failure`` events (no candidate is referenced). Repeated discoveries of the same states are
separate events. Events are **observed proposal relationships, not validated elementary
reaction steps**: shortest paths in the network are not minimum-energy pathways.

Deduplication
-------------

Layered: composition → periodicity and cell (unimodular basis change) → periodic-graph
fingerprint → criterion (fixed per database, stored with its version ``eq-1``):

``periodic_graph_geometry`` (default)
   periodic graph equivalence and geometric agreement (``tol``, Å) under one correspondence;
``periodic_graph_descriptor``
   periodic graph equivalence and a rotation-invariant descriptor distance (symmetry-aware);
``periodic_graph``
   graph only (merges geometric isomers; use deliberately).

Identical connectivity or energy alone never merges states; identity metadata never matters.
Comparisons that hit a search bound count as *different* (an uncertain duplicate is kept rather
than risking a wrong merge). Every write is a ``BEGIN IMMEDIATE`` transaction, so the
check-and-insert of deduplication is atomic across processes; event keys make replays after a
crash idempotent. ``gg network check`` verifies SQLite integrity, references, stored fingerprints
and the absence of duplicate states.

Systematic exploration
----------------------

:class:`gg.explore.Explorer` repeats: select a frontier state → apply allowed rules/composites →
enumerate matches (bounded) → build candidates → deduplicate → relax (or reuse the relaxation of an
equivalent earlier candidate: a cache hit) → record → push new states.

Strategies: ``bfs``, ``dfs``, ``best_first``/``energy``, ``grand_potential`` (Ω at ``mu``).
Restrictions: ``rules``, ``composition`` window, ``target`` motif (``stop_on_target``).
Limits: ``max_depth``, ``max_states``, ``max_events``, ``max_candidates_per_rule``, ``max_matches``
and a :class:`~gg.budget.Budget`. Every truncation is reported.

**Exhaustive vs. sampled.** Rules whose actions are discrete relabellings (``remove``,
``replace``, ``swap``) give one candidate per match. With only such rules, no truncation and an
empty frontier, the report says ``complete``: the finite configuration space reachable within
``max_depth`` (under the equivalence criterion) has been enumerated exactly
(``examples/networks/00_synthetic_ring.py`` reproduces the necklace count). Rules that place atoms
continuously or composites with random choices *sample* candidates; such runs are never reported
complete.

**Resume.** Frontier, run configuration and budget counters live in the database; event keys are
deterministic and stochastic choices are seeded from ``(seed, state, rule)``, so
``gg explore resume`` continues without duplicating events.

Configuration (``gg explore input.yaml``) — see :mod:`gg.cli_network` for all keys:

.. code-block:: yaml

   structure: slab.extxyz
   calculator: emt
   graph: {max_bond_ratio: 1.2}
   grammar: {libraries: [bundled:adsorption, bundled:defects], composites: {...}}
   network: {database: configurations.sqlite, equivalence: {method: periodic_graph_geometry, tol: 0.2}}
   exploration: {strategy: best_first, seed: 42, max_depth: 5, max_states: 1000, max_candidates_per_rule: 20}
   compute: {max_force_evaluations: 10000, max_walltime: 3600}

Shared memory for GCBH and populations
--------------------------------------

Every GCBH run stores its structures in a network (default ``network.sqlite``; ``network:
configurations.sqlite`` or ``{database, run, walker, equivalence}`` to share one database; populations
use ``PopulationConfig(network=...)``, default ``network.sqlite`` in the pool directory). There is no
separate minima archive: a walker's :class:`~gg.memory.SearchMemory` is the subset of network events
written by its run and walker. It provides the pre-relaxation visited filter (with the run's
``graph_method`` and ``geometry`` criteria, which are search criteria independent of the network's own
deduplication), ``new_minimum`` / ``novelty`` rewards, stagnation restarts, ``gg status`` / ``gg export``
and phase diagrams. Population walkers sharing visited structures read the pool's records up to the
event id of the last barrier. The walker's current state follows accepted moves; restarts are cut
back to the checkpoint's record count and replay idempotently.

Thermodynamics
--------------

Energies are stored per calculator; chemical potentials are applied on demand with GG's
reservoir convention (:mod:`gg.reference`):

.. math::

   \Omega(\mathcal S;\boldsymbol\mu) = E(\mathcal S) - \sum_s n_s(\mathcal S)\,\mu_s .

:func:`gg.thermo.rank` re-ranks all states at new potentials without new calculations;
:func:`~gg.thermo.families` groups states by composition and periodic-graph fingerprint;
:func:`~gg.thermo.phase_diagram` gives the lowest-Ω discovered state on a 1D/2D μ grid (a
statement about the explored set only); :func:`~gg.thermo.best_states` is the anytime query.
Energies from different ``(calculator, reference)`` pairs are never compared silently
(:class:`~gg.thermo.IncompatibleEnergies`). Thermodynamic ranking is independent of network
connectivity.

Computational budgets
---------------------

:class:`gg.budget.Budget` counts calculator calls, force evaluations, candidate attempts,
relaxations, optional cost units and wall-clock time, with optional limits; cache hits are counted
separately and not charged. Several searches may share one budget; the exploration stores its
budget snapshot so a resumed run continues counting. Stopping at any point leaves all results
queryable (anytime optimization).

:class:`gg.budget.Evaluator` (``relax(atoms, budget) -> Evaluation`` with ``fidelity`` and optional
``uncertainty``) and the explorer's priority function are the interfaces future work plugs into:
Monte Carlo tree search, progressive widening, network-guided and uncertainty-aware search,
adaptive allocation, multi-fidelity verification, MLIP ensembles and DFT refinement. None of these
policies is implemented in 0.8.

Analysis and CLI
----------------

:mod:`gg.analysis`: summaries, rule statistics (applications, failures, new minima, force
evaluations, cache hits, relaxations that left the generated state), connected components, cycles,
alternative discovery paths, discovery traces, unexplored states, composition coverage, Ω
distributions, repeatedly discovered minima, redundant events, motif queries.

.. code-block:: bash

   gg grammar validate grammar.yaml
   gg grammar preview grammar.yaml --structure slab.xyz --count 5 -o candidates.extxyz
   gg explore input.yaml            # or: gg explore resume input.yaml
   gg network info configurations.sqlite
   gg network states configurations.sqlite --lowest 10 --mu '{O: -4.9}'
   gg network transitions configurations.sqlite --rule oxidation
   gg network trace configurations.sqlite --state 42
   gg network query configurations.sqlite --motif '{atoms: {O: {element: O}, H: {element: H}}, bonds: [[O, H]]}'
   gg network export configurations.sqlite -o states.extxyz   # .csv .json .graphml .html
   gg network check configurations.sqlite

All commands accept ``--json``.

Limitations and interpretation
------------------------------

* Network edges are proposals observed by a search. Paths, cycles and components describe the
  search, not kinetics; no barrier, transition state or rate is computed.
* Geometric equivalence searches translations and lattice wrapping, not rotations or reflections;
  point-group-related variants are separate states unless ``periodic_graph_descriptor`` is chosen.
  Supercell equivalence is excluded by design.
* The default bond criterion is a distance cutoff; bonds near the cutoff can flip under small
  displacements. The geometric criterion limits the effect on deduplication but graph differences
  report such flips as formed/broken bonds.
* ``complete`` refers to the discrete model defined by the grammar, the depth limit and the
  equivalence criterion, never to the continuous configuration space.
* The examples use EMT or a synthetic bond model; their energies are not physical predictions.
