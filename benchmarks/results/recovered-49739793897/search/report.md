# gg MLIP benchmark report: `pilot` campaign

Calculator: `{"model": "mace-mp-0-small", "dtype": "float32"}`; relaxation `{"fmax": 0.05, "steps": 300, "optimizer": "bfgs"}`; seeds [0, 1, 2, 3, 4].
Jobs: 20/20 completed, 0 failed (see `failed_jobs.json`). Cost: `{"campaign": "pilot", "cap_usd": 5.0, "committed_usd": 1.053136973994858, "reserved_outstanding_usd": 0, "estimated_settled_usd": 1.053136973994858, "remaining_usd": 3.946863026005142, "attempts": {"failed": 2, "completed": 10, "cancelled": 1}, "provider_invocations": 10, "verified_provider_usd": null, "billing_entries": [], "n_events": 68, "note": "committed = outstanding reservations + settled estimates (failed/cancelled keep the reservation). Estimates from configurable rates; only verified provider billing is authoritative."}`.

## Chemical potentials

mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.

- `formate-cu111`: mu = `{"H": -3.5788, "O": -5.9484, "C": -12.9332}`, E_ref = `{"H": -3.2788, "O": -4.9484, "C": -12.9332}`

## Fixed-composition global optimization: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **5** of 5. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|
| formate-cu111/conventional_bh | 5 | -100.646 [-100.648, -100.643] | -100.646 [-100.648, -100.643] | 3.0 [1.0, 4.0] | 400 [400, 400] | 0 | {"converged": 48} |
| formate-cu111/graph_fixed | 5 | -100.645 [-100.648, -100.594] | -100.645 [-100.648, -100.594] | 4.0 [2.0, 6.0] | 400 [400, 400] | 0 | {"converged": 47} |

Paired differences against `conventional_bh` (best valid Omega, method - baseline):

| comparison | pairs | median difference [95 % CI] | Wilcoxon p |
|---|---|---|---|
| formate-cu111/graph_fixed-vs-conventional_bh | 5 | 0.001 [0.000, 0.052] | - |

## Grand-canonical (variable-composition) search: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **5** of 5. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|
| formate-cu111/random_gcbh | 5 | -102.132 [-102.132, -102.132] | -102.132 [-102.132, -102.132] | 3.0 [3.0, 4.0] | 400 [400, 400] | 0 | {"converged": 59} |
| formate-cu111/grammar_gcbh | 5 | -102.132 [-102.132, -102.132] | -102.132 [-102.132, -102.132] | 4.0 [3.0, 7.0] | 400 [400, 400] | 0 | {"converged": 45} |

Paired differences against `random_gcbh` (best valid Omega, method - baseline):

| comparison | pairs | median difference [95 % CI] | Wilcoxon p |
|---|---|---|---|
| formate-cu111/grammar_gcbh-vs-random_gcbh | 5 | 0.000 [0.000, 0.000] | - |

## All search trajectories (per method, unpaired, both ensembles; see the paired sections above for comparisons)

| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |
|---|---|---|---|---|---|---|
| formate-cu111/conventional_bh | 5 | 400 | -100.646 [-100.648, -100.643] | -100.646 [-100.648, -100.643] | 3.0 [1.0, 4.0] | 133.3 [100.0, 400.0] |
| formate-cu111/grammar_gcbh | 5 | 400 | -102.132 [-102.132, -102.132] | -102.132 [-102.132, -102.132] | 4.0 [3.0, 7.0] | 100.0 [57.1, 133.3] |
| formate-cu111/graph_fixed | 5 | 400 | -100.645 [-100.648, -100.594] | -100.645 [-100.648, -100.594] | 4.0 [2.0, 6.0] | 100.0 [66.7, 200.0] |
| formate-cu111/random_gcbh | 5 | 400 | -102.132 [-102.132, -102.132] | -102.132 [-102.132, -102.132] | 3.0 [3.0, 4.0] | 133.3 [100.0, 133.3] |

## Figures

![best_vs_evals_formate-cu111.png](plots/best_vs_evals_formate-cu111.png)
![unique_vs_evals_formate-cu111.png](plots/unique_vs_evals_formate-cu111.png)
![unique_vs_wall_formate-cu111.png](plots/unique_vs_wall_formate-cu111.png)

Deduplication: same composition, |dE| <= 0.01 eV and sorted-distance descriptor distance <= 0.3 A. Unique anchor assignments are proposal identities, not minima.
