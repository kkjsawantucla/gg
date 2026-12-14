Budget 4000 force evaluations; best-known Omega 2.6810 eV (best found by any run, not proven global); success = within 0.05 eV; 60 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 20 | 3.856 [3.720, 3.989] | 0.00 [-0.00, 0.16] | 4000 (0/20) | 78 | 0.22 | 0.01 | 16% | - |
| ucb+geometry:reward=new_minimum | 20 | 3.390 [3.201, 3.596] | 0.05 [0.01, 0.24] | 4000 (1/20) | 87 | 0.06 | 0.01 | 17% | -0.465 [-0.681, -0.227], 18/2, p=0.00 |
| ucb+geometry | 20 | 3.222 [3.061, 3.404] | 0.05 [0.01, 0.24] | 4000 (1/20) | 62 | 0.08 | 0.03 | 15% | -0.634 [-0.825, -0.435], 19/1, p=0.00 |
