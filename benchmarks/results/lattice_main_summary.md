Budget 2000 force evaluations; best-known Omega -1.0323 eV (best found by any run, not proven global); success = within 0.005 eV; 120 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 30 | -1.007 [-1.032, -0.966] | 0.87 [0.70, 0.95] | 566 (26/30) | 18 | 0.85 | 0.00 | 25% | - |
| ctx_thompson+geometry | 30 | -1.025 [-1.028, -1.022] | 0.63 [0.46, 0.78] | 452 (19/30) | 16 | 0.86 | 0.00 | 33% | -0.018 [-0.058, +0.007], 10/20, p=0.088 (0.264) |
| ucb+geometry | 30 | -1.012 [-1.031, -0.977] | 0.80 [0.63, 0.90] | 690 (24/30) | 21 | 0.81 | 0.00 | 34% | -0.005 [-0.055, +0.044], 18/12, p=0.887 (1.000) |
| thompson+geometry | 30 | -1.027 [-1.030, -1.024] | 0.73 [0.56, 0.86] | 810 (22/30) | 20 | 0.82 | 0.00 | 33% | -0.020 [-0.061, +0.005], 14/16, p=0.655 (1.000) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| ctx_thompson+geometry | +142 [-182, +472] | 12/15 | 0.564 (0.832) |
| ucb+geometry | +185 [-227, +587] | 16/14 | 0.416 (0.832) |
| thompson+geometry | +198 [-87, +462] | 9/18 | 0.097 (0.292) |
