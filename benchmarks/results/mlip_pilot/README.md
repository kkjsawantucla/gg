# $5 pilot: dry-run manifests (nothing submitted)

Generated offline with `benchmarks.cloud.manifest.plan_from_inputs` (MACE-MP-0 small, float32, L4). Campaign cap $5.00 = stage 1 $0.50 + stage 2 $2.00 + stage 3 $1.50 + reserve $1.00 (`configs/pilot.yaml`).

| stage | throughput used | seeds kept (of 5) | blocks | jobs | batches | max force evals | estimated | reserved (retry + timeouts) | minimum complete plan | allocation |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 calibration | assumed 0.08 s/eval (L4) | - | 0 | 2 | 1 | 6020 | $0.168 | $0.336 | $0.336 | $0.50 |
| 2 placement | hypothetical 0.05 s/eval x1.5 | 2 | 4 | 4 | 4 | 38528 | $0.928 | $1.856 | $1.856 | $2.00 |
| 3 search | hypothetical 0.05 s/eval x1.5 | 5 | 10 | 20 | 1 | 15620 | $0.351 | $0.703 | $0.329 | $1.50 |

Refusal example (placement with $0.50): `no complete experimental block set fits $0.50: the minimum (2 paired seed(s), all methods) reserves $1.8562`

* Stage 1 is executable as planned only at the commit recorded in it (`git_commit`); re-plan with the *Bench 1* workflow at the current `main` before executing.
* Stages 2 and 3 are **illustrative**: they use a hypothetical GPU throughput. The planner refuses to size them without the measured `throughput.json` from stage 1 (assumed GPU performance is never used for sizing).
* Reserved amounts assume every relaxation runs to its 300-step limit and one paid provider retry per batch. On CPU, MACE-MP-0 small relaxations of the start structures took 9 (OH) and 44 (formate) steps, so actual cost is expected well below the reservation. Rates: `benchmarks/cloud/budget.py` (verify at modal.com/pricing).
