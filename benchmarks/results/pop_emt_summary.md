System `emt`, budget 3000 force evaluations (all walkers, initial relaxations included); best-known Omega 3.1217 eV (reference n/a; best found, not proven global); success = within 0.05 eV; 96 runs.

| arm | seeds | final best, mean [95% CI] | P(success) [Wilson 95%] | evals to target, median (reached) | unique minima | unique low (<0.1 eV) | duplicate rate | failed | prefiltered/relax | wall s / 1000 evals |
|---|---|---|---|---|---|---|---|---|---|---|
| walkers | 12 | 5.331 [5.216, 5.439] | 0.00 [0.00, 0.24] | 3000 (0/12) | 104 | 0.0 | 0.23 | 0.00 | 0.18 | 6 |
| gcbh | 12 | 4.055 [3.930, 4.188] | 0.00 [0.00, 0.24] | 3000 (0/12) | 65 | 0.0 | 0.20 | 0.01 | 0.08 | 7 |
| gcbh+ucb+geometry | 12 | 3.834 [3.585, 4.088] | 0.00 [0.00, 0.24] | 3000 (0/12) | 51 | 0.3 | 0.08 | 0.03 | 0.06 | 7 |
| gcbh+geometry | 12 | 4.089 [3.960, 4.208] | 0.00 [0.00, 0.24] | 3000 (0/12) | 73 | 0.0 | 0.19 | 0.00 | 0.04 | 7 |
| walkers+shared | 12 | 5.252 [5.135, 5.366] | 0.00 [0.00, 0.24] | 3000 (0/12) | 106 | 0.0 | 0.22 | 0.00 | 0.19 | 6 |
| +elite | 12 | 5.250 [5.134, 5.355] | 0.00 [0.00, 0.24] | 3000 (0/12) | 107 | 0.0 | 0.21 | 0.00 | 0.18 | 7 |
| shared+cross | 12 | 5.302 [5.191, 5.412] | 0.00 [0.00, 0.24] | 3000 (0/12) | 109 | 0.0 | 0.22 | 0.00 | 0.20 | 6 |
| +crossover | 12 | 5.304 [5.199, 5.409] | 0.00 [0.00, 0.24] | 3000 (0/12) | 109 | 0.0 | 0.23 | 0.00 | 0.19 | 6 |

Paired against `gcbh` (same seed index; negative = lower Omega = better):

| arm | mean diff [bootstrap 95% CI] (eV) | wins / losses / ties | Wilcoxon p |
|---|---|---|---|
| walkers | +1.277 [+1.101, +1.443] | 0 / 12 / 0 | 0.000 |
| gcbh+ucb+geometry | -0.221 [-0.501, +0.042] | 6 / 6 / 0 | 0.301 |
| gcbh+geometry | +0.035 [-0.159, +0.210] | 5 / 7 / 0 | 0.733 |
| walkers+shared | +1.197 [+1.035, +1.372] | 0 / 12 / 0 | 0.000 |
| +elite | +1.196 [+1.051, +1.353] | 0 / 12 / 0 | 0.000 |
| shared+cross | +1.248 [+1.036, +1.442] | 0 / 12 / 0 | 0.000 |
| +crossover | +1.249 [+1.059, +1.432] | 0 / 12 / 0 | 0.000 |

Paired against `walkers+shared` (same seed index; negative = lower Omega = better):

| arm | mean diff [bootstrap 95% CI] (eV) | wins / losses / ties | Wilcoxon p |
|---|---|---|---|
| walkers | +0.079 [+0.001, +0.188] | 1 / 6 / 5 | 0.109 |
| gcbh | -1.197 [-1.372, -1.035] | 12 / 0 / 0 | 0.000 |
| gcbh+ucb+geometry | -1.418 [-1.689, -1.115] | 12 / 0 / 0 | 0.000 |
| gcbh+geometry | -1.162 [-1.378, -0.956] | 12 / 0 / 0 | 0.000 |
| +elite | -0.002 [-0.045, +0.051] | 3 / 1 / 8 | 0.875 |
| shared+cross | +0.050 [-0.116, +0.236] | 8 / 4 / 0 | 0.733 |
| +crossover | +0.052 [-0.112, +0.236] | 9 / 3 / 0 | 0.677 |
