Budget 4000 force evaluations; best-known Omega 2.5306 eV (best found by any run, not proven global); success = within 0.05 eV; 144 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| heuristic | 18 | 3.636 [3.421, 3.859] | 0.00 [0.00, 0.18] | 4000 (0/18) | 77 | 0.21 | 0.01 | 17% | - |
| ucb+geometry | 18 | 3.334 [3.092, 3.573] | 0.11 [0.03, 0.33] | 4000 (2/18) | 65 | 0.09 | 0.02 | 16% | -0.303 [-0.622, -0.002], 12/6, p=0.074 (0.516) |
| ucb+geometry:reward=new_minimum | 18 | 3.393 [3.186, 3.611] | 0.00 [0.00, 0.18] | 4000 (0/18) | 86 | 0.07 | 0.01 | 17% | -0.244 [-0.533, +0.036], 12/6, p=0.181 (0.907) |
| ucb+geometry:reward=downhill | 18 | 3.774 [3.436, 4.090] | 0.06 [0.01, 0.26] | 4000 (1/18) | 54 | 0.35 | 0.02 | 20% | +0.137 [-0.203, +0.485], 7/11, p=0.442 (0.911) |
| ucb+geometry:reward=best | 18 | 3.829 [3.520, 4.129] | 0.00 [0.00, 0.18] | 4000 (0/18) | 60 | 0.22 | 0.02 | 18% | +0.193 [-0.129, +0.512], 6/12, p=0.304 (0.911) |
| ucb+geometry:reward=nm+best | 18 | 3.522 [3.266, 3.776] | 0.00 [0.00, 0.18] | 4000 (0/18) | 64 | 0.09 | 0.02 | 17% | -0.115 [-0.435, +0.193], 11/7, p=0.523 (0.911) |
| ucb+geometry:reward=novelty | 18 | 3.331 [3.117, 3.564] | 0.00 [0.00, 0.18] | 4000 (0/18) | 82 | 0.06 | 0.01 | 17% | -0.305 [-0.614, +0.009], 12/6, p=0.130 (0.778) |
| ucb+geometry:reward=+novelty | 18 | 3.369 [3.144, 3.601] | 0.06 [0.01, 0.26] | 4000 (1/18) | 62 | 0.15 | 0.02 | 17% | -0.267 [-0.611, +0.068], 11/7, p=0.181 (0.907) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| ucb+geometry | -25 [-68, +0] | 2/0 | 0.180 (1.000) |
| ucb+geometry:reward=new_minimum | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| ucb+geometry:reward=downhill | +5 [+0, +16] | 0/1 | 0.317 (1.000) |
| ucb+geometry:reward=best | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| ucb+geometry:reward=nm+best | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| ucb+geometry:reward=novelty | +0 [+0, +0] | 0/0 | 1.000 (1.000) |
| ucb+geometry:reward=+novelty | -18 [-55, +0] | 1/0 | 0.317 (1.000) |
