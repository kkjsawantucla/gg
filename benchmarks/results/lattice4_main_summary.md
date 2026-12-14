Budget 3000 force evaluations; best-known Omega -1.2321 eV (best found by any run, not proven global); success = within 0.05 eV; 76 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 19 | -1.109 [-1.150, -1.071] | 0.32 [0.15, 0.54] | 3000 (6/19) | 48 | 0.71 | 0.01 | 24% | - |
| ucb+geometry | 19 | -1.095 [-1.134, -1.059] | 0.26 [0.12, 0.49] | 3000 (5/19) | 64 | 0.58 | 0.02 | 35% | +0.015 [-0.027, +0.059], 9/10, p=0.709 (0.931) |
| thompson+geometry | 19 | -1.050 [-1.085, -1.021] | 0.11 [0.03, 0.31] | 3000 (2/19) | 62 | 0.59 | 0.02 | 33% | +0.059 [+0.006, +0.108], 6/13, p=0.040 (0.120) |
| ctx_thompson+geometry | 19 | -1.095 [-1.142, -1.055] | 0.32 [0.15, 0.54] | 3000 (6/19) | 60 | 0.61 | 0.02 | 30% | +0.014 [-0.053, +0.077], 8/11, p=0.465 (0.931) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| ucb+geometry | -83 [-416, +193] | 3/5 | 1.000 (1.000) |
| thompson+geometry | +72 [-295, +431] | 2/6 | 0.575 (1.000) |
| ctx_thompson+geometry | +146 [-134, +450] | 6/6 | 0.433 (1.000) |
