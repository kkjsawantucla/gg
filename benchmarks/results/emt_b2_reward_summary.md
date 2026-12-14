Budget 4000 force evaluations; best-known Omega 2.5306 eV (best found by any run, not proven global); success = within 0.05 eV; 126 runs.

| config | seeds | final best (mean [95% CI]) | P(success) [95% CI] | evals to target (median, censored) | unique minima | duplicate rate | failed rate | overhead | vs baseline: mean diff [CI], wins/losses, p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| ucb+geometry | 18 | 3.334 [3.092, 3.573] | 0.11 [0.03, 0.33] | 4000 (2/18) | 65 | 0.09 | 0.02 | 16% | - |
| ucb+geometry:reward=new_minimum | 18 | 3.393 [3.186, 3.611] | 0.00 [0.00, 0.18] | 4000 (0/18) | 86 | 0.07 | 0.01 | 17% | +0.059 [-0.171, +0.300], 7/11, p=0.580 (1.000) |
| ucb+geometry:reward=downhill | 18 | 3.774 [3.436, 4.090] | 0.06 [0.01, 0.26] | 4000 (1/18) | 54 | 0.35 | 0.02 | 20% | +0.440 [+0.018, +0.892], 8/10, p=0.130 (0.649) |
| ucb+geometry:reward=best | 18 | 3.829 [3.520, 4.129] | 0.00 [0.00, 0.18] | 4000 (0/18) | 60 | 0.22 | 0.02 | 18% | +0.495 [+0.218, +0.798], 3/15, p=0.003 (0.017) |
| ucb+geometry:reward=nm+best | 18 | 3.522 [3.266, 3.776] | 0.00 [0.00, 0.18] | 4000 (0/18) | 64 | 0.09 | 0.02 | 17% | +0.188 [-0.015, +0.427], 8/9, p=0.227 (0.910) |
| ucb+geometry:reward=novelty | 18 | 3.331 [3.117, 3.564] | 0.00 [0.00, 0.18] | 4000 (0/18) | 82 | 0.06 | 0.01 | 17% | -0.003 [-0.273, +0.280], 10/8, p=0.966 (1.000) |
| ucb+geometry:reward=+novelty | 18 | 3.369 [3.144, 3.601] | 0.06 [0.01, 0.26] | 4000 (1/18) | 62 | 0.15 | 0.02 | 17% | +0.035 [-0.185, +0.280], 7/9, p=0.877 (1.000) |

Evaluations to target (censored at the budget), paired by seed against the baseline:

| config | mean diff [95% bootstrap CI] | wins/losses | Wilcoxon p (Holm) |
|---|---|---|---|
| ucb+geometry:reward=new_minimum | +25 [+0, +68] | 0/2 | 0.180 (0.899) |
| ucb+geometry:reward=downhill | +31 [+0, +74] | 0/3 | 0.109 (0.653) |
| ucb+geometry:reward=best | +25 [+0, +68] | 0/2 | 0.180 (0.899) |
| ucb+geometry:reward=nm+best | +25 [+0, +68] | 0/2 | 0.180 (0.899) |
| ucb+geometry:reward=novelty | +25 [+0, +68] | 0/2 | 0.180 (0.899) |
| ucb+geometry:reward=+novelty | +7 [+0, +21] | 0/1 | 0.317 (0.899) |
