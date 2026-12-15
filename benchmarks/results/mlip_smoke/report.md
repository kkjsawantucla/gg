# gg MLIP benchmark report: `smoke` campaign

Calculator: `{"model": "emt"}`; relaxation `{"fmax": 0.1, "steps": 150, "optimizer": "bfgs"}`; seeds [0, 1].
Jobs: 36/36 completed, 0 failed (see `failed_jobs.json`). Cost: `{"estimated_usd_local": 0.0, "note": "local execution: no cloud expenditure"}`.

> **Calculator caveat.** EMT/LJ are software-test potentials, not validated for these chemistries. These numbers verify the pipeline and show qualitative algorithm behaviour; they are not physical adsorption energies and must not be read as MLIP results.

## Chemical potentials

mu_i = E_ref,i (same calculator) + dmu_i; Omega = E - sum mu_i N_i.

- `formate-cu111`: mu = `{"H": 0.2353, "O": -0.6876, "C": 0.2076}`, E_ref = `{"H": 0.5353, "O": 0.3124, "C": 0.2076}`
- `oh-cu111`: mu = `{"H": 0.2353, "O": -0.6876}`, E_ref = `{"H": 0.5353, "O": 0.3124}`
- `o-cu111`: mu = `{"O": -0.6876}`, E_ref = `{"O": 0.3124}`

## Molecular placement

| system/method | n | converged (95 % CI) | median force evals | median Omega final (95 % CI) | best Omega | unique minima | evals / unique min | dissociated | mode changed | cold first (s) | cached first (s) | gen. rate (/s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| formate-cu111/dfs | 8 | 1.00 [0.68, 1.00] | 45 | 7.288 [7.243, 7.405] | 7.227 | 7 | 54.1 | 1.00 | 0.25 | 0.0147 | 0.0022 | 968.6 |
| formate-cu111/flexible | 8 | 1.00 [0.68, 1.00] | 39 | 7.405 [7.313, 7.405] | 7.293 | 4 | 75.5 | 0.88 | 0.50 | 0.1049 | 0.0433 | 101.0 |
| formate-cu111/legacy | 8 | 1.00 [0.68, 1.00] | 44 | 7.314 [7.286, 7.399] | 7.248 | 5 | 67.8 | 1.00 | 0.00 | 3.3086 | - | 5.4 |
| formate-cu111/random_geometric | 8 | 1.00 [0.68, 1.00] | 49 | 7.266 [7.216, 7.317] | 7.211 | 7 | 56.3 | 1.00 | 0.38 | - | - | 340.9 |
| formate-cu111/rigid | 8 | 1.00 [0.68, 1.00] | 44 | 7.263 [7.245, 7.374] | 7.227 | 5 | 75.2 | 1.00 | 0.25 | 0.0325 | 0.0177 | 171.9 |
| formate-cu111/uniform | 8 | 1.00 [0.68, 1.00] | 40 | 7.294 [7.271, 7.527] | 7.258 | 5 | 62.4 | 0.88 | 0.25 | 0.0306 | 0.0190 | 228.7 |
| oh-cu111/dfs | 8 | 1.00 [0.68, 1.00] | 14 | 7.022 [7.022, 7.121] | 7.022 | 3 | 35.0 | 1.00 | 0.00 | 0.0209 | 0.0019 | 1158.5 |
| oh-cu111/flexible | 8 | 1.00 [0.68, 1.00] | 15 | 7.051 [7.051, 7.191] | 7.022 | 3 | 36.3 | 1.00 | 0.00 | 0.0212 | 0.0019 | 1232.8 |
| oh-cu111/legacy | 8 | 1.00 [0.68, 1.00] | 16 | 7.037 [7.021, 7.190] | 7.021 | 3 | 38.7 | 1.00 | 0.00 | 1.3910 | - | 12.6 |
| oh-cu111/random_geometric | 8 | 1.00 [0.68, 1.00] | 24 | 6.914 [6.902, 6.933] | 6.877 | 6 | 34.0 | 1.00 | 0.50 | - | - | 946.6 |
| oh-cu111/rigid | 8 | 1.00 [0.68, 1.00] | 14 | 7.037 [7.022, 7.051] | 7.022 | 3 | 37.0 | 1.00 | 0.00 | 0.0195 | 0.0018 | 1179.6 |
| oh-cu111/uniform | 8 | 1.00 [0.68, 1.00] | 14 | 7.037 [7.022, 7.051] | 7.022 | 2 | 58.0 | 1.00 | 0.00 | 0.0226 | 0.0026 | 1138.6 |

## Assignment sampling bias (exhaustively enumerated systems)

| case | mode | support | samples | coverage | entropy / max | TV | TV noise floor (95 %) | KL | chi2 p | s/sample | nodes/sample |
|---|---|---|---|---|---|---|---|---|---|---|---|
| co3-tridentate-cu111-3x3 | uniform | 18 | 300 | 1.000 | 2.871 / 2.890 | 0.079 | 0.122 | 0.019 | 0.842 | 0.0069 | 387.0 |
| co3-tridentate-cu111-3x3 | dfs | 18 | 300 | 1.000 | 2.655 / 2.890 | 0.278 | 0.122 | 0.235 | 0.000 | 0.0023 | 31.2 |

A TV below the noise floor is indistinguishable from an exact uniform sampler at this sample size. These are proposal distributions of an optimization heuristic; no detailed-balance claim is made.

## Global optimization (matched force-evaluation budgets)

| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |
|---|---|---|---|---|---|---|
| o-cu111/conventional_bh | 2 | 150 | 7.083 [7.079, 7.087] | 7.083 [7.079, 7.087] | 3.0 [3.0, 3.0] | 54.5 [54.0, 55.0] |
| o-cu111/descriptor_novelty | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 45.1 [40.2, 50.0] |
| o-cu111/grammar_gcbh | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 3.0 [3.0, 3.0] | 52.2 [51.3, 53.0] |
| o-cu111/grammar_thompson | 2 | 150 | 6.408 [6.407, 6.408] | 6.408 [6.407, 6.408] | 3.0 [2.0, 4.0] | 57.9 [37.8, 78.0] |
| o-cu111/grammar_ucb | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 3.5 [3.0, 4.0] | 45.1 [38.2, 52.0] |
| o-cu111/network_explore | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 14.5 [14.0, 15.0] | 10.6 [10.5, 10.8] |
| o-cu111/population | 2 | 150 | 6.407 [6.407, 6.407] | 6.407 [6.407, 6.407] | 7.0 [7.0, 7.0] | 25.5 [25.0, 26.0] |
| o-cu111/legacy_gcbh | not run: gg 0.8.0 GCBH harness not ported; not substituted | | | | | |
| o-cu111/stochastic_walk | not run: no separate stochastic configuration-space walker in gg 0.9.0 | | | | | |
| o-cu111/mlip_local_descriptor | not run: no local-environment descriptor proposals in gg 0.9.0 | | | | | |
| o-cu111/activation_memory | not run: no persistent activation memory in gg 0.9.0 | | | | | |

## Descriptor-guided ablation

| system/method | seeds | budget | best Omega median [95 % CI] | best valid Omega | unique minima | evals / unique minimum |
|---|---|---|---|---|---|---|
| o-cu111/bandit | 2 | 150 | 6.407 [6.407, 6.408] | 6.407 [6.407, 6.408] | 3.5 [3.0, 4.0] | 45.1 [38.2, 52.0] |
| o-cu111/bandit+descriptor | 2 | 150 | 6.409 [6.408, 6.409] | 6.409 [6.408, 6.409] | 4.0 [4.0, 4.0] | 38.8 [38.2, 39.2] |
| o-cu111/novelty | 2 | 150 | 6.408 [6.408, 6.408] | 6.408 [6.408, 6.408] | 3.5 [3.0, 4.0] | 45.1 [40.2, 50.0] |
| o-cu111/random | 2 | 150 | 6.408 [6.407, 6.408] | 6.408 [6.407, 6.408] | 3.0 [2.0, 4.0] | 59.8 [40.5, 79.0] |

## Throughput

| system/device | s per force eval | force evals | atoms |
|---|---|---|---|
| formate-cu111/cpu | 0.00290 | 137 | 31 |

Descriptor extraction overhead (s per structure, median): sorted_distance 0.51 ms, rdf 0.67 ms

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
