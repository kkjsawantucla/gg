# gg MLIP benchmark report: `pilot` campaign

Calculator: `{"model": "mace-mp-0-small", "dtype": "float32"}`; relaxation `{"fmax": 0.05, "steps": 300, "optimizer": "bfgs"}`; seeds [0, 1, 2, 3, 4].
Jobs: 2/2 completed, 0 failed (see `failed_jobs.json`). Cost: `{"campaign": "pilot", "cap_usd": 5.0, "committed_usd": 1.053136973994858, "reserved_outstanding_usd": 0, "estimated_settled_usd": 1.053136973994858, "remaining_usd": 3.946863026005142, "attempts": {"failed": 2, "completed": 10, "cancelled": 1}, "provider_invocations": 10, "verified_provider_usd": null, "billing_entries": [], "n_events": 68, "note": "committed = outstanding reservations + settled estimates (failed/cancelled keep the reservation). Estimates from configurable rates; only verified provider billing is authoritative."}`.

## Chemical potentials

mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.

- `formate-cu111`: mu = `{"H": -3.5788, "O": -5.9484, "C": -12.9332}`, E_ref = `{"H": -3.2788, "O": -4.9484, "C": -12.9332}`
- `oh-cu111`: mu = `{"H": -3.5788, "O": -5.9484}`, E_ref = `{"H": -3.2788, "O": -4.9484}`

## Fixed-composition global optimization: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **0** of 0. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|

## Grand-canonical (variable-composition) search: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **0** of 0. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|

## Throughput

| system/device | s per force eval | force evals | atoms |
|---|---|---|---|
| formate-cu111/cuda | 0.03274 | 536 | 31 |
| oh-cu111/cuda | 0.03140 | 256 | 29 |

## Figures

![throughput.png](plots/throughput.png)

Deduplication: same composition, |dE| <= 0.01 eV and sorted-distance descriptor distance <= 0.3 A. Unique anchor assignments are proposal identities, not minima.
