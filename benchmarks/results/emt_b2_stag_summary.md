Budget 4000 force evaluations; best-known Omega 2.5306 eV (best found by any run, not proven global); success = within 0.05 eV; 90 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 18 | 3.636 [3.421, 3.859] | 0.00 [0.00, 0.18] | 4000 (0/18) | 77 | 0.21 | 0.01 | 17% | - |
| heuristic+restart5 | 18 | 3.670 [3.473, 3.856] | 0.00 [0.00, 0.18] | 4000 (0/18) | 80 | 0.19 | 0.02 | 17% | +0.034 [-0.211, +0.286], 8/9, p=0.831 (1.000) |
| heuristic+rattle3 | 18 | 3.516 [3.315, 3.725] | 0.00 [0.00, 0.18] | 4000 (0/18) | 79 | 0.19 | 0.01 | 16% | -0.120 [-0.315, +0.069], 7/2, p=0.139 (0.555) |
| heuristic+boost | 18 | 3.564 [3.384, 3.741] | 0.00 [0.00, 0.18] | 4000 (0/18) | 78 | 0.19 | 0.01 | 16% | -0.072 [-0.163, +0.026], 9/5, p=0.158 (0.555) |
| heuristic+restart5+rattle3+boost | 18 | 3.613 [3.422, 3.798] | 0.00 [0.00, 0.18] | 4000 (0/18) | 78 | 0.19 | 0.01 | 17% | -0.023 [-0.318, +0.264], 8/9, p=0.906 (1.000) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| heuristic+restart5 | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| heuristic+rattle3 | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| heuristic+boost | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| heuristic+restart5+rattle3+boost | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
