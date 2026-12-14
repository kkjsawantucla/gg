System `lattice`, budget 1200 force evaluations (all walkers, initial relaxations included); best-known Omega -1.0323 eV (reference -1.0323; best found, not proven global); success = within 0.02 eV; 160 runs.

| arm | seeds | final best, mean [95% CI] | P(success) [Wilson 95%] | evals to target, median (reached) | unique minima | unique low (<0.1 eV) | duplicate rate | failed | prefiltered/relax | wall s / 1000 evals |
|---|---|---|---|---|---|---|---|---|---|---|
| walkers | 20 | -0.858 [-0.948, -0.757] | 0.60 [0.39, 0.78] | 899 (12/20) | 30 | 0.7 | 0.75 | 0.00 | 0.62 | 12 |
| gcbh | 20 | -0.881 [-0.982, -0.780] | 0.70 [0.48, 0.85] | 612 (14/20) | 19 | 0.7 | 0.82 | 0.00 | 1.35 | 12 |
| gcbh+geometry | 20 | -0.804 [-0.906, -0.702] | 0.50 [0.30, 0.70] | 1158 (10/20) | 20 | 0.6 | 0.80 | 0.00 | 1.34 | 13 |
| gcbh+ucb+geometry | 20 | -0.902 [-0.999, -0.801] | 0.55 [0.34, 0.74] | 569 (11/20) | 20 | 0.8 | 0.80 | 0.00 | 1.54 | 14 |
| +elite | 20 | -0.847 [-0.937, -0.746] | 0.55 [0.34, 0.74] | 1100 (11/20) | 32 | 0.8 | 0.71 | 0.00 | 0.64 | 12 |
| walkers+shared | 20 | -0.860 [-0.948, -0.762] | 0.50 [0.30, 0.70] | 1115 (10/20) | 30 | 0.7 | 0.73 | 0.00 | 0.73 | 13 |
| +crossover | 20 | -1.009 [-1.032, -0.975] | 0.85 [0.64, 0.95] | 720 (17/20) | 39 | 1.1 | 0.66 | 0.00 | 0.81 | 13 |
| shared+cross | 20 | -0.973 [-1.021, -0.909] | 0.80 [0.58, 0.92] | 701 (16/20) | 37 | 0.8 | 0.68 | 0.00 | 0.92 | 13 |

Paired against `gcbh` (same seed index; negative = lower Omega = better):

| arm | mean diff [bootstrap 95% CI] (eV) | wins / losses / ties | Wilcoxon p |
|---|---|---|---|
| walkers | +0.023 [-0.126, +0.160] | 8 / 9 / 3 | 0.678 |
| gcbh+geometry | +0.077 [-0.025, +0.179] | 4 / 11 / 5 | 0.030 |
| gcbh+ucb+geometry | -0.021 [-0.173, +0.129] | 8 / 12 / 0 | 0.729 |
| +elite | +0.034 [-0.104, +0.171] | 11 / 9 / 0 | 0.927 |
| walkers+shared | +0.021 [-0.118, +0.155] | 9 / 11 / 0 | 0.596 |
| +crossover | -0.128 [-0.230, -0.031] | 12 / 8 / 0 | 0.294 |
| shared+cross | -0.093 [-0.205, +0.008] | 12 / 8 / 0 | 0.571 |

Paired against `walkers+shared` (same seed index; negative = lower Omega = better):

| arm | mean diff [bootstrap 95% CI] (eV) | wins / losses / ties | Wilcoxon p |
|---|---|---|---|
| walkers | +0.002 [-0.110, +0.113] | 7 / 8 / 5 | 0.934 |
| gcbh | -0.021 [-0.155, +0.118] | 11 / 9 / 0 | 0.596 |
| gcbh+geometry | +0.056 [-0.060, +0.178] | 11 / 9 / 0 | 0.898 |
| gcbh+ucb+geometry | -0.042 [-0.181, +0.095] | 13 / 7 / 0 | 0.475 |
| +elite | +0.012 [-0.113, +0.134] | 7 / 6 / 7 | 0.946 |
| +crossover | -0.149 [-0.257, -0.048] | 12 / 8 / 0 | 0.036 |
| shared+cross | -0.114 [-0.207, -0.014] | 14 / 6 / 0 | 0.036 |
