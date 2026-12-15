Population-based exploration (experimental)
===========================================

:mod:`gg.population` and :mod:`gg.crossover` add population management on top of :class:`gg.gcbh.Gcbh`. This is a **heuristic
optimization** layer: walkers use adapted Metropolis temperatures, novelty filters, restarts and crossover, so it is not a
grand-canonical sampler. The defaults of ``Gcbh`` are unchanged, and a :class:`~gg.population.PopulationWalker` without shared visited structures is
bit-identical to ``Gcbh`` (tested).

.. code-block:: python

    from gg.population import Population, PopulationConfig, PopulationWalker
    from gg.crossover import CutSplice

    def factory(ctx):                     # runs inside the walker's own directory
        ...                               # write input.yaml with seed: ctx.seed, build atoms + calculator
        bh = PopulationWalker(atoms, logfile=None, config_file="input.yaml", **ctx.walker_kwargs())
        ...                               # add the usual modifiers
        bh.add_modifier(CutSplice(ctx.elite_file, ["Cu"], chemical_potential), "crossover")   # optional
        return bh

    cfg = PopulationConfig(n_walkers=4, epoch_evals=50, seed=1, share_visited=True, elite_size=8, stagnation_steps=6, processes=1)
    pool = Population(factory, "pool_dir", cfg)
    pool.run(budget_evals=3000)           # all walkers' force evaluations, initial relaxations included; resumable

Design: synchronous epochs. Every walker is rebuilt from its checkpoint, spends ``epoch_evals`` force evaluations, and is closed; the pool then merges
the new minima (read from the shared ``network.sqlite`` every walker writes to) into the elite set and ``pool_events.jsonl``, and moves the
shared snapshot (an event id) to the end of the network. Walkers read only the snapshot of the last barrier, so running them in-process or in worker processes (``processes > 1``) gives identical results. ``pool_state.json``
allows a resume at epoch boundaries.

Elite set
    The lowest-Omega relaxed minima; two structures of the same composition are the same if their sorted-pair-distance
    distance (:mod:`gg.descriptors`) is <= ``elite_tol``. A walker with ``stagnation_steps`` steps without a new own best is
    re-seeded from an elite member that no walker occupies.

Crossover (:class:`~gg.crossover.CutSplice`)
    Parent A is the walker's current structure, B an elite member aligned by a substrate lattice translation. A periodic window along a cell vector decides
    which adsorbate *fragments* (connected components of the adsorbate bond graph, so molecules are never cut) come from A and which from B.
    Offspring are validated (composition representable by the reservoirs, no contacts, substrate and constraints unchanged, different from both parents).
    Requires a periodic direction, a common substrate and substrate elements that do not occur among the adsorbates.

Status
    Measured results, including negative ones, are in ``docs/research/phase_c.md``; no improvement over conventional GCBH is established.
