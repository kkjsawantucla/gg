# gg MLIP benchmark report: `pilot` campaign

Calculator: `{"model": "mace-mp-0-small", "dtype": "float32"}`; relaxation `{"fmax": 0.05, "steps": 300, "optimizer": "bfgs"}`; seeds [0, 1, 2, 3, 4].
Jobs: 6/6 completed, 0 failed (see `failed_jobs.json`). Cost: `{"campaign": "pilot", "cap_usd": 5.0, "committed_usd": 1.053136973994858, "reserved_outstanding_usd": 0, "estimated_settled_usd": 1.053136973994858, "remaining_usd": 3.946863026005142, "attempts": {"failed": 2, "completed": 10, "cancelled": 1}, "provider_invocations": 10, "verified_provider_usd": null, "billing_entries": [], "n_events": 68, "note": "committed = outstanding reservations + settled estimates (failed/cancelled keep the reservation). Estimates from configurable rates; only verified provider billing is authoritative."}`.

## Chemical potentials

mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.

- `formate-cu111`: mu = `{"H": -3.5788, "O": -5.9484, "C": -12.9332}`, E_ref = `{"H": -3.2788, "O": -4.9484, "C": -12.9332}`
- `oh-cu111`: mu = `{"H": -3.5788, "O": -5.9484}`, E_ref = `{"H": -3.2788, "O": -4.9484}`

## Molecular placement

| system/method | n | converged (95 % CI) | median force evals | median Omega final (95 % CI) | best Omega | unique minima | evals / unique min | dissociated | mode changed | cold first (s) | cached first (s) | gen. rate (/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| formate-cu111/flexible | 24 | 1.00 [0.86, 1.00] | 23 | -100.582 [-100.583, -100.389] | -100.648 | 5 | 114.6 | 0.00 | 0.54 | 0.0839 | 0.0616 | 68.8 |
| formate-cu111/legacy | 24 | 1.00 [0.86, 1.00] | 24 | -100.589 [-100.642, -100.391] | -100.646 | 5 | 144.6 | 0.00 | 0.79 | 6.5637 | - | 2.7 |
| formate-cu111/random_geometric | 24 | 1.00 [0.86, 1.00] | 56 | -100.635 [-100.640, -100.614] | -100.648 | 5 | 300.0 | 0.00 | 0.92 | - | - | 189.5 |
| formate-cu111/rigid | 24 | 1.00 [0.86, 1.00] | 44 | -100.625 [-100.643, -100.598] | -100.648 | 5 | 189.8 | 0.00 | 0.67 | 0.0656 | 0.0375 | 170.8 |
| oh-cu111/flexible | 24 | 1.00 [0.86, 1.00] | 30 | -103.421 [-103.422, -103.383] | -103.422 | 3 | 237.3 | 0.00 | 0.00 | 0.0379 | 0.0030 | 892.8 |
| oh-cu111/legacy | 12 | 1.00 [0.76, 1.00] | 23 | -103.402 [-103.422, -102.762] | -103.422 | 3 | 116.3 | 0.00 | 0.00 | 2.7982 | - | 7.1 |
| oh-cu111/random_geometric | 24 | 1.00 [0.86, 1.00] | 55 | -103.401 [-103.421, -103.383] | -103.422 | 3 | 414.0 | 0.00 | 0.50 | - | - | 687.3 |
| oh-cu111/rigid | 24 | 1.00 [0.86, 1.00] | 30 | -103.421 [-103.422, -103.383] | -103.422 | 3 | 236.7 | 0.00 | 0.00 | 0.0387 | 0.0031 | 883.0 |

## Fixed-composition global optimization: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **0** of 0. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|

## Grand-canonical (variable-composition) search: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **0** of 0. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|

## Figures

![placement_convergence.png](plots/placement_convergence.png)
![placement_cost_per_minimum.png](plots/placement_cost_per_minimum.png)
![placement_outcomes.png](plots/placement_outcomes.png)

Deduplication: same composition, |dE| <= 0.01 eV and sorted-distance descriptor distance <= 0.3 A. Unique anchor assignments are proposal identities, not minima.
