Modifier-selection policies
===========================

Which modifier proposes the next structure is decided by a *policy* (:mod:`gg.policies`), separate from the
modifiers themselves, so the same graph modifiers can be reused by any search strategy. Choose it in the input file:

.. code-block:: yaml

    modifier_policy: heuristic        # default
    modifier_policy_params: {}        # e.g. {gamma: 0.99, cost_aware: false}

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Policy
     - Rule
   * - ``heuristic`` (default)
     - Sample by modifier weight; the weight is multiplied by 1.05 after a downhill move and divided by 1.05 otherwise
       (clipped to [w0/2, 2 w0]). Bit-identical to earlier releases for a given seed.
   * - ``static``
     - Sample by the initial weights; nothing is learned.
   * - ``uniform``
     - Uniform over modifiers with positive weight.
   * - ``ucb`` (experimental)
     - UCB1 on rewards in [0, 1]; optional discount ``gamma < 1`` for non-stationary rewards.
   * - ``thompson`` (experimental)
     - Beta-Bernoulli Thompson sampling with fractional rewards; optional ``gamma``.
   * - ``ctx_thompson`` (experimental)
     - Thompson sampling with a discrete context (adsorbate-count bucket, stagnation flag); posteriors are shrunk
       towards the modifier's context-free statistics.

   * - ``exp3`` (experimental)
     - EXP3 (exponential weights on importance-weighted rewards, exploration rate ``gamma``): valid for non-stationary
       / adversarial rewards, at the price of slower learning.
   * - ``novelty_eps`` (experimental)
     - Epsilon-greedy toward the modifier whose proposals have the highest (discounted) mean *novelty*; needs ``geometry``.
       A selector driven by novelty alone, as opposed to a reward that contains a novelty term.

Reward
------
For the learning policies the reward of a proposal that was relaxed is a weighted sum (default 0.5 / 0.25 / 0.25; an optional
fourth term ``novelty`` weights the distance, in units of 3 ``tol_post``, to the nearest stored minimum of the same
composition, 1 for a new composition; it needs ``geometry``) of *new minimum* (post-relaxation, geometry-aware if ``geometry`` is set), *downhill* relative to the current structure,
and *new best*; a failed relaxation earns 0. Downhill moves alone are deliberately capped at 0.25 so that a modifier that
only re-finds known minima cannot dominate. ``cost_aware: true`` divides the reward by the relaxation's force evaluations
relative to the running mean.

Modifiers that found no structure in a step (for example ``Remove`` on a clean surface) are hidden from the learning policies
for the rest of that step; otherwise a deterministic selector would ask the same unavailable modifier forever.

Reproducibility and bookkeeping
-------------------------------
Policy statistics and bandit state are stored in ``current_status.pkl``; a restarted run continues bit for bit when ``seed`` is set.
``Gcbh.c["n_evals"]`` counts force evaluations (relaxation steps + 1 per relaxation), ``n_relax`` the relaxations sent to the
calculator and ``n_prefiltered`` the proposals discarded before relaxation.

Measured behaviour (read before switching policy)
-------------------------------------------------
On a small test system (Cu(111) 3x3x2 + O/H, EMT, six modifiers, 4000 force evaluations, paired by seed):

* ``ucb``, ``thompson`` and ``ctx_thompson`` **without** ``geometry`` were not distinguishable from the default (12 seeds);
  a cost-aware Thompson variant was significantly worse.
* ``ucb`` **together with** ``geometry`` (so that the *new minimum* reward is geometry-aware) lowered the final grand
  potential: -0.41 eV (20 seeds, p = 0.01) in the exploratory run and -0.63 eV [-0.83, -0.44] (19 of 20 seeds better, p < 1e-4)
  on 20 fresh seeds. ``heuristic`` + ``geometry`` alone did nothing, so the gain needs both parts.
* Reward variants (new-minimum only, with a novelty term) were also better than the default heuristic on both seed sets;
  their ranking among themselves was not stable. A downhill-only reward was not significantly better than the default.

**Second-system check (Phase B, continued):** on two analytic lattice-gas systems with an exactly known global minimum (O/Cu(111) 3x3 and 4x4), ``ucb`` + ``geometry``, ``thompson`` + ``geometry`` and ``ctx_thompson`` + ``geometry`` did **not** reach the known minimum faster or more often than the default (30 and 19 paired seeds); a third EMT replicate gave -0.30 eV (18 seeds, p = 0.07, not significant after correction). ``exp3`` and ``novelty_eps`` were no better. Treat the EMT gain as unconfirmed; see ``docs/research/phase_b.md``.

This is **one** EMT system, with EMT (not a validated model of O/H on Cu), far from convergence, and the configurations were
chosen after a first look at data; the fresh-seed run confirms the direction on this system only. ``heuristic`` therefore
remains the default; ``modifier_policy: ucb`` with ``geometry`` is the recommended thing to try, and to validate on your system.
Tables, figures and scripts: ``benchmarks/`` and ``docs/research/phase_a.md`` in the repository.
