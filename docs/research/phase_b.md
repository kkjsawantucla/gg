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
