Budget 4000 force evaluations; best-known Omega 2.5306 eV (best found by any run, not proven global); success = within 0.05 eV; 144 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 18 | 3.636 [3.421, 3.859] | 0.00 [0.00, 0.18] | 4000 (0/18) | 77 | 0.21 | 0.01 | 17% | - |
| thompson+geometry | 18 | 3.464 [3.201, 3.766] | 0.00 [0.00, 0.18] | 4000 (0/18) | 64 | 0.14 | 0.02 | 17% | -0.172 [-0.472, +0.139], 11/7, p=0.284 (0.851) |
| ucb+geometry | 18 | 3.334 [3.092, 3.573] | 0.11 [0.03, 0.33] | 4000 (2/18) | 65 | 0.09 | 0.02 | 16% | -0.303 [-0.622, -0.002], 12/6, p=0.074 (0.516) |
| ctx_thompson+geometry | 18 | 3.381 [3.150, 3.645] | 0.00 [0.00, 0.18] | 4000 (0/18) | 60 | 0.13 | 0.02 | 17% | -0.255 [-0.594, +0.101], 12/6, p=0.181 (0.770) |
| novelty_eps+geometry | 18 | 3.615 [3.356, 3.870] | 0.00 [0.00, 0.18] | 4000 (0/18) | 70 | 0.20 | 0.01 | 20% | -0.022 [-0.395, +0.300], 7/11, p=0.580 (0.851) |
| thompson+geometry:reward=novelty | 18 | 3.475 [3.224, 3.748] | 0.00 [0.00, 0.18] | 4000 (0/18) | 68 | 0.12 | 0.02 | 18% | -0.161 [-0.475, +0.156], 11/7, p=0.304 (0.851) |
| exp3 | 18 | 3.821 [3.636, 4.004] | 0.00 [0.00, 0.18] | 4000 (0/18) | 85 | 0.23 | 0.00 | 17% | +0.184 [-0.065, +0.436], 4/14, p=0.108 (0.650) |
| exp3+geometry | 18 | 3.865 [3.689, 4.031] | 0.00 [0.00, 0.18] | 4000 (0/18) | 92 | 0.18 | 0.01 | 19% | +0.228 [-0.082, +0.512], 6/12, p=0.154 (0.770) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| thompson+geometry | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| ucb+geometry | -25 [-68, +0] | 2/0 | 0.180 (1.000) |
| ctx_thompson+geometry | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| novelty_eps+geometry | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| thompson+geometry:reward=novelty | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| exp3 | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| exp3+geometry | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
