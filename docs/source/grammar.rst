Transformation grammar and rule libraries
=========================================

:mod:`gg.transform.grammar` composes the declarative :class:`~gg.transform.engine.Rule` of
:doc:`transformations` into reusable, versioned, parameterised transformations. There is one
transformation engine: a grammar only orchestrates rules.

Rules as library entries
------------------------

A rule definition adds identity and documentation to a rule specification (or a preset):

.. code-block:: yaml

   library: {name: molecular, version: "1.0"}
   rules:
     dissociation:
       version: "1.0"
       doc: Break the bond A-B; the fragment containing B moves near A.
       parameters:
         a: {doc: element that stays}
         b: {doc: element that moves}
         max_distance: {default: 4.0}
       inverse: association           # or "self"
       provenance: {source: "GG 0.8 bundled library"}
       preset: dissociate             # or rule: {pattern, actions, expect, composition, ...}
       bond: ["${a}", "${b}"]
       max_distance: "${max_distance}"

Each definition has a stable id, a version, parameters (``${name}`` substitution; a whole-string
reference keeps the parameter's type), applicability conditions (pattern, ``expect``,
``composition``, ``protect``), composition accounting, an optional inverse, documentation,
provenance and a **definition hash** (SHA-256 of the canonical definition). Hashes and versions
are stored with every network event, so results can always be traced to the exact rule.

Bundled libraries (``bundled:<name>``): ``adsorption`` (adsorption/desorption), ``molecular``
(dissociation, association, proton transfer), ``defects`` (vacancy formation/filling/migration,
interstitials, substitutions), ``alloy`` (antisite exchange, segregation, subsurface migration and
emergence), ``reconstruction`` (row shifts, island growth, adatom extraction/incorporation,
region rattle). Several libraries plus local ``rules`` and ``composites`` form a material-specific
grammar; duplicate ids are rejected.

Composition operators
---------------------

.. code-block:: yaml

   grammar:
     libraries: [bundled:adsorption, bundled:alloy, my_rules.yaml]
     composites:
       interface_oxidation:
         sequence:
           - {rule: adsorption, params: {element: O, surface: metal}}
           - relax: true
           - {rule: segregation, params: {element: Zn, host: Cu}}
           - {rule: hydroxyl_formation, bind: {A: X}}      # A must be the atom labelled X before
           - relax: true
         composition_change: {O: 1}       # validated net change (or conserve: [Cu, Zn])
       repeated_oxidation:
         repeat: {use: oxygen_insertion, max_count: 3, min_count: 1}
       either: {choice: [a, b], weights: [2, 1]}
       guarded: {if: {composition: {max: {O: 3}}}, then: a, else: b}
       independent: {parallel: [a, b]}
       undo: {inverse: oxygen_insertion}

.. list-table::
   :header-rows: 1

   * - Operator
     - Semantics
   * - ``sequence``
     - steps in order; labels bound by earlier steps (pattern labels, added atoms, also as
       ``<rule>.<label>``) can be required by later steps through ``bind``
   * - ``choice``
     - alternatives in weighted random order until one applies
   * - ``if``
     - ``then``/``else`` on a condition: ``pattern`` (a match exists), ``composition`` window,
       ``select`` count; combinable with ``not``/``all``/``any``
   * - ``parallel``
     - independent steps; a step that touches, or whose match uses, an atom touched by an earlier
       step is a **conflict** (redrawn up to ``attempts`` times, then the composite fails)
   * - ``repeat``
     - bounded repetition (``max_count`` is mandatory)
   * - ``inverse``
     - the declared inverse of a rule (explicit only; ``inverse: self`` for self-inverse rules such
       as swaps). GG does not derive inverses automatically.
   * - ``relax``
     - relaxation boundary (below)
   * - names
     - hierarchical reuse of any rule or composite (recursive definitions are rejected at build time)

Execution semantics
-------------------

* **Transactional**: rules never modify their input; a failing composite raises
  ``TransformationError`` and its parent structure is unchanged.
* **Traced**: :class:`~gg.transform.grammar.Outcome` holds the event trace (rule id, version, hash,
  parameters, match as persistent ids, changed/removed/added ids, composition change, relaxation
  boundaries).
* **Conservation**: the net composition change accumulated over the trace must equal the actual
  change (bookkeeping check), and declared ``composition_change``/``conserve`` constraints are
  enforced.
* **Bounded**: at most ``max_applications`` elementary rule applications per execution.

Geometric vs. relaxed composition
---------------------------------

Steps between ``relax`` boundaries are composed purely geometrically. At a boundary the
intermediate is handed to a relaxer (``relax(atoms) -> atoms``, identity preserving). Later steps
act on what the relaxation produced, which may differ chemically from the intended intermediate.
Without a relaxer, execution fails explicitly, or (``defer_relax=True``, used by ``gg grammar
preview``) records the boundary as ``deferred``.

Using a grammar
---------------

* Python: ``Grammar(config).apply(name, atoms, rng)``.
* GCBH / populations: in a modifier file, a top-level ``grammar:`` block and modifiers
  ``{grammar: <name>, params: {...}, weight: 1}`` (:class:`~gg.transform.grammar.GrammarModifier`).
* Exploration: ``gg explore`` (:doc:`network`).
* CLI: ``gg grammar validate | list | inspect | preview``.

What this is not
----------------

Patterns are matched on the periodic connectivity graph, but rewriting acts on atomic geometry and
the product graph is recomputed (and checked through ``expect``). This is a rewriting system over
atomistic structures with graph patterns; it does **not** implement double-pushout graph rewriting
semantics (as in MØD [AFMS16]_), and no such claim is made.

.. [AFMS16] J. L. Andersen, C. Flamm, D. Merkle, P. F. Stadler, "A software package for chemically
   inspired graph transformation", *Graph Transformation (ICGT 2016)*, LNCS 9761, 73–88.
