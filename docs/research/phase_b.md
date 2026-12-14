# Phase B (continued): second-system validation, reward ablation, stagnation, novelty

All numbers come from `benchmarks/policies.py` (raw files are git-ignored) and `benchmarks/report.py`
(committed summaries in `benchmarks/results/`). Paired tests are Wilcoxon signed-rank on per-seed differences with a
bootstrap 95 % CI of the mean difference; families of comparisons are corrected with Holm-Bonferroni.

## Pre-registration (written and committed BEFORE the runs it governs)

**Seeds.** All runs below use seeds 100-129 (30 paired seeds). Seeds 0-39 were used for the Phase A/B tuning on EMT and are not reused.
**Budget.** 4000 force evaluations (EMT), 2000 (lattice 3x3), 3000 (lattice 4x4). Same structure, constraints, calculator,
chemical potentials, temperature as the baseline `heuristic` in every pair.
**Primary endpoint.** Final best Omega at the budget (EMT); evaluations to reach the known global minimum + 5 meV, censored at the
budget (lattice). Secondary: success probability (Wilson CI), unique minima, duplicate / failed rates, overhead.

**Task 1 (second system).** H1: `ucb+geometry` reaches the known global minimum with fewer evaluations than `heuristic`
(and a higher success probability). `thompson+geometry` and `ctx_thompson+geometry` are exploratory comparisons.
Family: 3 comparisons against `heuristic`. *The 3x3 lattice-gas run (seeds 100-129, 2000 evaluations) was executed before this
file existed; its result is reported as obtained. The 4x4 run below is pre-registered.*

**Task 2 (reward).** Baseline = `ucb+geometry` with the default reward (0.5 new-minimum, 0.25 downhill, 0.25 best).
Family of 6 (Holm): new-minimum only, downhill only, best only, novelty only, new-minimum + best, default + novelty (equal weights).
H2a new-minimum-only is equivalent to the default (the B2/B3 ranking reversed, so no real difference is expected);
H2b downhill-only is worse (it rewards exploitation; B2: duplicate rate 0.35); H2c best-only is worse (sparse signal);
H2d novelty-only is not better than the default; H2e new-minimum + best is equivalent to the default.
Also re-tested: every `ucb+geometry` variant vs `heuristic` (third replicate of the Phase B effect; seeds 100-129 are new).

**Task 3 (stagnation, trigger after 5 steps without a new best).** Baseline `heuristic`; family of 6 (Holm): restart (pool 8,
min_distance 0.3), `rattle_scale` 3, `temp_boost` 1.5, all three, and `ucb+geometry` with restart / with rattle_scale (compared
with `ucb+geometry`, separate family of 2). H3: the trigger fires at least once per run on average (otherwise the test is again
inconclusive); each option lowers the final best Omega. Expectation recorded honestly: no effect for any single option.

**Task 4 (novelty-driven selection).** `novelty_eps+geometry`, `thompson+geometry` with novelty-only reward, `ucb+geometry`
with novelty-only reward vs `heuristic` and vs `ucb+geometry` (default reward). H4: novelty-driven selection does not beat the
reward-term version.

**Task 6 (EXP3).** `exp3`, `exp3+geometry` vs `heuristic`. H6: no improvement (EXP3 is a worst-case-optimal learner and learns slowly
with 6 arms and a few hundred pulls).

**Decision rule (task 7).** `ucb`+`geometry` becomes a documented *recommended* configuration only if the effect replicates on
the second system with the Holm-corrected p < 0.05 and the CI excludes 0; otherwise it stays experimental, and the default
never changes in this PR.

## Results (runs stopped early: fewer seeds than pre-registered)

**Deviation from the pre-registration.** Runs were stopped by the user before completion. Only seeds completed for *all* configurations
are analysed: **18 seeds (100-117) on EMT** and **19 seeds (100-118) on the 4x4 lattice**, not 30. The 3x3 lattice run has all 30 seeds (100-129).
Power is therefore lower than planned (paired differences below ~0.3 eV on EMT are not resolvable). Tasks 2-4 and 6 were run on EMT only;
the reward ablation on the second system, the tolerance-transfer test (`benchmarks/uniqueness_lattice.py` is written but was **not run**)
and task 5 (site-level context; conditional on the bandit machinery proving worthwhile, which it did not) were **not done**.
Summaries: `benchmarks/results/lattice_main_summary.*`, `lattice4_main_summary.*`, `emt_b2_*_summary.*`.

### Task 1 - second systems (known global minimum)
Reference minima by exact enumeration of the rigid lattice followed by relaxation (a systematic reference, not a proof): 3x3 (18 hollows, 2^18 states)
Omega = -1.0323 eV, 3 O; 4x4 (32 hollows, 2^31 + 2^16 states after translation symmetry) Omega = -1.2321 eV, 8 O (`lattice4_reference.json`).
Success = within 5 meV (3x3) / 50 meV (4x4) of the reference; Holm over 3 comparisons.

| system (seeds, budget) | config | final best Omega (mean [95% CI]) | P(success) [Wilson 95%] | evals to target (median, censored) | duplicate rate | vs heuristic (Holm p) |
|---|---|---|---|---|---|---|
| 3x3 lattice (30, 2000) | heuristic | -1.007 [-1.032, -0.966] | 0.87 [0.70, 0.95] | 566 | 0.85 | - |
| | ucb+geometry | -1.012 [-1.031, -0.977] | 0.80 [0.63, 0.90] | 690 | 0.81 | +185 evals [-227, +587] (1.0) |
| | thompson+geometry | -1.027 [-1.030, -1.024] | 0.73 [0.56, 0.86] | 810 | 0.82 | +198 [-87, +462] (0.29) |
| | ctx_thompson+geometry | -1.025 [-1.028, -1.022] | 0.63 [0.46, 0.78] | 452 | 0.86 | +142 [-182, +472] (0.83) |
| 4x4 lattice (19, 3000) | heuristic | -1.109 [-1.150, -1.071] | 0.32 [0.15, 0.54] | 3000 (6/19 reached) | 0.71 | - |
| | ucb+geometry | -1.095 [-1.134, -1.059] | 0.26 [0.12, 0.49] | 3000 (5/19) | 0.58 | +0.015 eV [-0.027, +0.059] (0.93) |
| | thompson+geometry | -1.050 [-1.085, -1.021] | 0.11 [0.03, 0.31] | 3000 (2/19) | 0.59 | +0.059 [+0.006, +0.108] (0.12) |
| | ctx_thompson+geometry | -1.095 [-1.142, -1.055] | 0.32 [0.15, 0.54] | 3000 (6/19) | 0.61 | +0.014 [-0.053, +0.077] (0.93) |

**H1 is not supported on either lattice system**: no difference in Omega, probability of reaching the known minimum, or evaluations to target.
The geometry-aware flag does lower the duplicate rate on the 4x4 system (0.58-0.61 vs 0.71) without improving the search.
Algorithmic overhead (non-calculator wall time) is 25 % (heuristic) vs 33-34 % (bandit + geometry) of a run on the very cheap lattice calculator; 16-20 % on EMT.

### EMT replication (18 fresh seeds 100-117, 4000 evaluations; the third replicate of the Phase B effect)
`ucb+geometry` 3.334 vs `heuristic` 3.636: -0.30 eV [-0.62, -0.002], 12/6 wins, Wilcoxon p = 0.074 (Holm over 7: 0.52). The direction and size agree with B2/B3 (-0.41, -0.63) but this replicate is **not significant**.
Duplicate rate 0.09 vs 0.21 (consistent with B2/B3). `thompson+geometry` -0.17 (p 0.28), `ctx_thompson+geometry` -0.26 (p 0.18), `exp3` +0.18 (p 0.11), `exp3+geometry` +0.23 (p 0.15); none survives correction.

### Task 2 - reward ablation (EMT, 18 seeds, vs `ucb+geometry` default reward; Holm over 6)
new-minimum only +0.06 (p_holm 1.0); downhill only +0.44 (0.65); **best only +0.50 [+0.22, +0.80], 3/15, p_holm = 0.017**; new-minimum + best +0.19 (0.91); novelty only -0.003 (1.0); default + novelty +0.04 (1.0).
Of the pre-registered hypotheses: H2a (new-minimum-only equivalent) and H2d/H2e hold within resolution; H2c (best-only worse) is confirmed and survives correction; H2b (downhill-only worse) has the predicted sign (and duplicate rate 0.35) but does not survive correction.
The reward-ranking reversal between B2 and B3 is thus consistent with the new-minimum, novelty and default rewards being indistinguishable; only the sparse "best only" reward is demonstrably worse. Not done on the lattice systems.

### Task 3 - stagnation (EMT, 18 seeds, trigger after 5 steps, vs `heuristic`; Holm over 4)
Firing rates per run: restart 3.5 (heuristic) / 2.2 (ucb+geometry); temperature boost 2.9; rattle_scale steps 7.1 (heuristic) / 4.9 (ucb+geometry). The trigger now fires, so this is no longer inconclusive.
Results: restart +0.03 (p 0.83); rattle_scale 3: -0.12 [-0.32, +0.07], 7/2 wins (p_holm 0.56); temp_boost 1.5: -0.07 [-0.16, +0.03] (p_holm 0.56); all three +/-0: -0.02. **No option has a demonstrable effect**; rattle_scale and temp_boost have the right sign and are the cheapest to test again with more seeds. `ucb+geometry+restart5/rattle3` were run but are not summarised here (raw data only).

### Task 4 / 6 - novelty-driven selection and EXP3 (EMT, 18 seeds)
`novelty_eps+geometry` -0.02 (p 0.58): nothing; `thompson+geometry` with a novelty-only reward -0.16 (p 0.30); `ucb+geometry` novelty-only -0.003 vs default UCB: the novelty term is equivalent to the default reward, not better. EXP3 is non-significantly *worse* than the heuristic (+0.18/+0.23), as expected for a worst-case learner with 6 arms. H4 and H6 hold (no improvement). All five are kept experimental.

### Task 7 - decision
The pre-registered rule is not met: the Phase B effect did **not** replicate on two independent lattice systems with a known minimum, and the third EMT replicate is not significant after correction. **`ucb`+`geometry` is not promoted to a recommended configuration and the default is unchanged.** What is supported: on EMT its direction is consistently favourable (three replicates, -0.30 to -0.63 eV) and it lowers the duplicate rate; it is neither supported nor refuted as a general improvement. Descriptor tolerances (`tol_pre`/`tol_post` = 0.2/0.3 A, calibrated on EMT O/H) were used unchanged on the lattice systems; whether they transfer was **not tested**.
