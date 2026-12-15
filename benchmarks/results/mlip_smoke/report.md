# gg MLIP benchmark report: `smoke` campaign

Calculator: `{"model": "emt"}`; relaxation `{"fmax": 0.1, "steps": 150, "optimizer": "bfgs"}`; seeds [0, 1].
Jobs: 40/40 completed, 0 failed (see `failed_jobs.json`). Cost: `{"estimated_usd_local": 0.0, "note": "local execution: no cloud expenditure"}`.

> **Calculator caveat.** EMT/LJ are software-test potentials, not validated for these chemistries. These numbers verify the pipeline and show qualitative algorithm behaviour; they are not physical adsorption energies and must not be read as MLIP results.

## Chemical potentials

mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.

- `formate-cu111`: mu = `{"H": 0.2353, "O": -0.6876, "C": 0.2076}`, E_ref = `{"H": 0.5353, "O": 0.3124, "C": 0.2076}`
- `oh-cu111`: mu = `{"H": 0.2353, "O": -0.6876}`, E_ref = `{"H": 0.5353, "O": 0.3124}`
- `o-cu111`: mu = `{"O": -0.6876}`, E_ref = `{"O": 0.3124}`

## Molecular placement

| system/method | n | converged (95 % CI) | median force evals | median Omega final (95 % CI) | best Omega | unique minima | evals / unique min | dissociated | mode changed | cold first (s) | cached first (s) | gen. rate (/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| formate-cu111/dfs | 8 | 1.00 [0.68, 1.00] | 45 | 7.288 [7.243, 7.405] | 7.227 | 7 | 54.1 | 1.00 | 0.25 | 0.0129 | 0.0020 | 1077.3 |
| formate-cu111/flexible | 8 | 1.00 [0.68, 1.00] | 39 | 7.405 [7.313, 7.405] | 7.293 | 4 | 75.5 | 0.88 | 0.50 | 0.1007 | 0.0425 | 107.6 |
| formate-cu111/legacy | 8 | 1.00 [0.68, 1.00] | 44 | 7.314 [7.286, 7.399] | 7.248 | 5 | 67.8 | 1.00 | 0.00 | 3.6045 | - | 4.9 |
| formate-cu111/random_geometric | 8 | 1.00 [0.68, 1.00] | 49 | 7.266 [7.216, 7.317] | 7.211 | 7 | 56.3 | 1.00 | 0.38 | - | - | 308.0 |
| formate-cu111/rigid | 8 | 1.00 [0.68, 1.00] | 44 | 7.263 [7.245, 7.374] | 7.227 | 5 | 75.2 | 1.00 | 0.25 | 0.0345 | 0.0189 | 164.3 |
| formate-cu111/uniform | 8 | 1.00 [0.68, 1.00] | 40 | 7.294 [7.271, 7.527] | 7.258 | 5 | 62.4 | 0.88 | 0.25 | 0.0302 | 0.0166 | 214.4 |
| oh-cu111/dfs | 8 | 1.00 [0.68, 1.00] | 14 | 7.022 [7.022, 7.121] | 7.022 | 3 | 35.0 | 1.00 | 0.00 | 0.0189 | 0.0017 | 1307.9 |
| oh-cu111/flexible | 8 | 1.00 [0.68, 1.00] | 15 | 7.051 [7.051, 7.191] | 7.022 | 3 | 36.3 | 1.00 | 0.00 | 0.0211 | 0.0023 | 1275.8 |
| oh-cu111/legacy | 8 | 1.00 [0.68, 1.00] | 16 | 7.037 [7.021, 7.190] | 7.021 | 3 | 38.7 | 1.00 | 0.00 | 1.4282 | - | 12.6 |
| oh-cu111/random_geometric | 8 | 1.00 [0.68, 1.00] | 24 | 6.914 [6.902, 6.933] | 6.877 | 6 | 34.0 | 1.00 | 0.50 | - | - | 1179.2 |
| oh-cu111/rigid | 8 | 1.00 [0.68, 1.00] | 14 | 7.037 [7.022, 7.051] | 7.022 | 3 | 37.0 | 1.00 | 0.00 | 0.0206 | 0.0019 | 1211.4 |
| oh-cu111/uniform | 8 | 1.00 [0.68, 1.00] | 14 | 7.037 [7.022, 7.051] | 7.022 | 2 | 58.0 | 1.00 | 0.00 | 0.0191 | 0.0018 | 1135.7 |

## Assignment sampling bias (exhaustively enumerated systems)

| case | mode | support | samples | coverage | entropy / max | TV | TV noise floor (95 %) | KL | chi2 p | s/sample | nodes/sample |
|---|---|---|---|---|---|---|---|---|---|---|---|
| co3-tridentate-cu111-3x3 | uniform | 18 | 300 | 1.000 | 2.871 / 2.890 | 0.079 | 0.122 | 0.019 | 0.842 | 0.0071 | 387.0 |
| co3-tridentate-cu111-3x3 | dfs | 18 | 300 | 1.000 | 2.655 / 2.890 | 0.278 | 0.122 | 0.235 | 0.000 | 0.0028 | 31.2 |

Interpretation: a TV above the 95 % noise floor (or chi2 p < 0.05) is evidence of bias. A TV *below* the noise floor or a non-significant chi2 test only means that no bias was detected at this sample size; it is not proof of exact uniformity (the detectable bias shrinks with ~1/sqrt(samples)). Sampling efficiency (s/sample, nodes/sample) is reported separately from the downstream effect on relaxed energies below. These are proposal distributions of an optimization heuristic; no detailed-balance claim is made.

### Downstream relaxed-energy distributions: uniform vs DFS samplers

| system | n uniform | n DFS | median Omega uniform | median Omega DFS | KS statistic | KS p |
|---|---|---|---|---|---|---|
| oh-cu111 | 8 | 8 | 7.037 | 7.022 | 0.250 | 0.980 |
| formate-cu111 | 8 | 8 | 7.294 | 7.288 | 0.250 | 0.980 |

A large KS p-value means no difference was detected, not that the distributions are equal.

## Fixed-composition global optimization: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **2** of 2. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|
| o-cu111/conventional_bh | 2 | 7.087 [7.079, 7.094] | 7.087 [7.079, 7.094] | 3.0 [3.0, 3.0] | 150 [150, 150] | 0 | {"converged": 14} |
| o-cu111/graph_fixed | 2 | 7.080 [7.079, 7.080] | 7.080 [7.079, 7.080] | 3.0 [3.0, 3.0] | 150 [150, 150] | 0 | {"converged": 25} |

Paired differences against `conventional_bh` (best valid Omega, method - baseline):

| comparison | pairs | median difference [95 % CI] | Wilcoxon p |
|---|---|---|---|
| o-cu111/graph_fixed-vs-conventional_bh | 2 | -0.007 [-0.014, 0.000] | - |

## Grand-canonical (variable-composition) search: paired, matched force-evaluation budgets

Complete blocks (same system, seed, start structure, checkpoint, relaxation settings and budget; every method finished): **2** of 2. Incomplete blocks are excluded from every comparison: none. Budgets are strict (the model is never run past the budget); minima are converged (optimizer verdict and stored fmax). This ensemble is never ranked against the other one.

| system/method | seeds | best Omega | best valid Omega | unique converged minima | force evals | max overshoot | flags |
|---|---|---|---|---|---|---|---|
| o-cu111/random_gcbh | 2 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 150 [150, 150] | 0 | {"converged": 25} |
| o-cu111/grammar_gcbh | 2 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 4.0 [4.0, 4.0] | 150 [150, 150] | 0 | {"converged": 29} |
| o-cu111/grammar_ucb | 2 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 4.0 [4.0, 4.0] | 150 [150, 150] | 0 | {"converged": 28} |
| o-cu111/grammar_thompson | 2 | 6.408 [6.407, 6.408] | 6.408 [6.407, 6.408] | 3.5 [3.0, 4.0] | 150 [150, 150] | 0 | {"converged": 27} |
| o-cu111/network_explore | 2 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 14.5 [14.0, 15.0] | 150 [150, 150] | 0 | {"converged": 37, "fragment_dissociation": 1} |
| o-cu111/population | 2 | 6.407 [6.407, 6.407] | 6.407 [6.407, 6.407] | 6.0 [6.0, 6.0] | 150 [150, 150] | 0 | {"converged": 28} |
| o-cu111/descriptor_novelty | 2 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 150 [150, 150] | 0 | {"converged": 29} |

Paired differences against `random_gcbh` (best valid Omega, method - baseline):

| comparison | pairs | median difference [95 % CI] | Wilcoxon p |
|---|---|---|---|
| o-cu111/grammar_gcbh-vs-random_gcbh | 2 | -0.001 [-0.002, -0.001] | - |
| o-cu111/grammar_ucb-vs-random_gcbh | 2 | -0.001 [-0.001, -0.001] | - |
| o-cu111/grammar_thompson-vs-random_gcbh | 2 | -0.001 [-0.001, 0.000] | - |
| o-cu111/network_explore-vs-random_gcbh | 2 | 0.000 [0.000, 0.000] | - |
| o-cu111/population-vs-random_gcbh | 2 | -0.001 [-0.002, -0.001] | - |
| o-cu111/descriptor_novelty-vs-random_gcbh | 2 | -0.000 [-0.000, 0.000] | - |

## All search trajectories (per method, unpaired, both ensembles; see the paired sections above for comparisons)

| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |
|---|---|---|---|---|---|---|
| o-cu111/conventional_bh | 2 | 150 | 7.087 [7.079, 7.094] | 7.087 [7.079, 7.094] | 3.0 [3.0, 3.0] | 50.0 [50.0, 50.0] |
| o-cu111/descriptor_novelty | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 43.8 [37.5, 50.0] |
| o-cu111/grammar_gcbh | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 4.0 [4.0, 4.0] | 37.5 [37.5, 37.5] |
| o-cu111/grammar_thompson | 2 | 150 | 6.408 [6.407, 6.408] | 6.408 [6.407, 6.408] | 3.5 [3.0, 4.0] | 43.8 [37.5, 50.0] |
| o-cu111/grammar_ucb | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 4.0 [4.0, 4.0] | 37.5 [37.5, 37.5] |
| o-cu111/graph_fixed | 2 | 150 | 7.080 [7.079, 7.080] | 7.080 [7.079, 7.080] | 3.0 [3.0, 3.0] | 50.0 [50.0, 50.0] |
| o-cu111/network_explore | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 14.5 [14.0, 15.0] | 10.4 [10.0, 10.7] |
| o-cu111/population | 2 | 150 | 6.407 [6.407, 6.407] | 6.407 [6.407, 6.407] | 6.0 [6.0, 6.0] | 25.0 [25.0, 25.0] |
| o-cu111/random_gcbh | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 43.8 [37.5, 50.0] |
| o-cu111/legacy_gcbh | not run: gg 0.8.0 GCBH harness not ported; not substituted | | | | | |
| o-cu111/stochastic_walk | not run: no separate stochastic configuration-space walker in gg 0.9.0 | | | | | |
| o-cu111/mlip_local_descriptor | not run: no local-environment descriptor proposals in gg 0.9.0 | | | | | |
| o-cu111/activation_memory | not run: no persistent activation memory in gg 0.9.0 | | | | | |

## Descriptor-guided ablation

| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |
|---|---|---|---|---|---|---|
| o-cu111/bandit | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 4.0 [4.0, 4.0] | 37.5 [37.5, 37.5] |
| o-cu111/bandit+descriptor | 2 | 150 | 6.409 [6.408, 6.409] | 6.409 [6.408, 6.409] | 4.0 [4.0, 4.0] | 37.5 [37.5, 37.5] |
| o-cu111/novelty | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 43.8 [37.5, 50.0] |
| o-cu111/random | 2 | 150 | 6.408 [6.407, 6.408] | 6.408 [6.407, 6.408] | 3.5 [3.0, 4.0] | 43.8 [37.5, 50.0] |

## Throughput

| system/device | s per force eval | force evals | atoms |
|---|---|---|---|
| formate-cu111/cpu | 0.00315 | 137 | 31 |

Descriptor extraction overhead (s per structure, median): sorted_distance 0.46 ms, rdf 0.56 ms

## Figures

![best_vs_evals_o-cu111.png](plots/best_vs_evals_o-cu111.png)
![unique_vs_evals_o-cu111.png](plots/unique_vs_evals_o-cu111.png)
![unique_vs_wall_o-cu111.png](plots/unique_vs_wall_o-cu111.png)
![descriptor_best_vs_evals_o-cu111.png](plots/descriptor_best_vs_evals_o-cu111.png)
![placement_convergence.png](plots/placement_convergence.png)
![placement_cost_per_minimum.png](plots/placement_cost_per_minimum.png)
![placement_outcomes.png](plots/placement_outcomes.png)
![sampling_co3-tridentate-cu111-3x3.png](plots/sampling_co3-tridentate-cu111-3x3.png)
![throughput.png](plots/throughput.png)

Deduplication: same composition, |dE| <= 0.01 eV and sorted-distance descriptor distance <= 0.3 A. Unique anchor assignments are proposal identities, not minima.
