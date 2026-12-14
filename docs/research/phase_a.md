# Phase A research log

All numbers are produced by the scripts in `benchmarks/` and stored in `benchmarks/results/`. Calculator: EMT, which is
a software-test model, not a validated description of O/H on Cu. "Best known" is the best value found by any run.

## A1 Geometry-aware uniqueness
* **Hypothesis**: the bond-graph criterion merges physically different minima (false merge) and splits equivalent ones
  (false split, because bonds near the cutoff flip); a tolerance-based geometric descriptor does better.
* **Formulation**: sorted pair distances (< r_cut = 4 A, per species pair, minimum image); distance = max |difference| (A).
  Two structures of equal composition are duplicates if the distance <= tol. Pre-relaxation: compared with stored *proposals*
  (`tol_pre`); post-relaxation: with stored *relaxed minima* (`tol_post`). Related: GOCIA sorted-distance comparator, Galoop
  cascade; Oganov & Valle fingerprints.
* **Data**: 1491 relaxed Cu(111) 3x3x3 + O/H structures; 36517 pairs with |dE| >= 20 meV (different); 1433 / 1352
  symmetry twins (translation, C3 rotation, permutation, displacement, re-relaxation; |dE| <= 5 meV verified) as duplicates.
  Equal energies were *not* used as "same": at 3 adsorbates unrelated minima coincide within 5 meV by chance (first attempt, discarded).
* **Result** (`uniqueness.json`, figure `uniqueness_rates.png`): graph only: post false merge 5.8 %, false split 1.6 %; pre false merge 1.6 %,
  false split 15.4 %. Sorted distances, tol 0.3 A post: 0.0 % / 0.1 %; tol 0.2 A pre: ~1 % / 0.0 %. RDF descriptor is
  worse (false merge 14 % at the tolerance where its false split vanishes). Graph AND descriptor is worse than the descriptor alone.
* **Cost**: 0.4 ms (27 atoms) to 8 ms (180 atoms) per descriptor, 2 us per comparison, 0.8-5.6 kB per structure; lookup is a linear scan within a composition.
* **Failure modes**: tolerances calibrated on one EMT system with fmax = 0.02; looser relaxations need larger tol_post; O(N^2) descriptor; mirror images and
  homometric structures are not distinguished; linear scan beyond ~1e5 minima per composition.
* **Novelty/publication value**: modest (sorted distances are known); the value is the labelled, symmetry-twin benchmark and the pre/post separation inside a graph-move GCBH.

## A2 Modifier-selection policies
* **Hypothesis**: bandits (UCB, Thompson) with a reward that includes new minima and new bests reach lower Omega per force evaluation than the x1.05 heuristic.
* **Setup**: Cu(111) 3x3x2, six modifiers, 12 seeds per configuration, same seeds/structure/mu/T, budget 4000 force evaluations (`policies.py`, `report.py`).
* **Result** (`policies_summary.md`, figure `policies_convergence.png`): final best Omega (mean, lower is better): heuristic 3.71; UCB 3.69; Thompson 3.80;
  uniform 4.01; static 3.97; UCB+geometry 3.43; Thompson+geometry 3.80; Thompson+geometry+cost-aware 4.70. Paired against the heuristic, only the cost-aware variant is
  significantly different (worse, p < 0.01); uniform is marginally worse (p = 0.08); UCB+geometry wins 9 of 12 seeds but the CI includes 0 (p = 0.18).
  **No improvement over the heuristic is established.** The target (best known + 0.05 eV) was reached by 1 of 108 runs, so success probability and evaluations-to-target are not informative at this budget.
* **Observation worth following up** (not a claim): geometry-aware flags lower the post-hoc duplicate rate of bandit runs from 0.23 to 0.08-0.10; the cost-aware reward drives selection to cheap moves (189 unique minima, poor Omega): cost normalisation as defined is harmful here.
* **Limits**: one small system, EMT, 12 seeds, budget far from convergence (20000-evaluation reference runs still vary between 0.008 and 2.6 eV), chemical potentials chosen for ruggedness; descriptor and policy tests are CPU-only.
* **Decision**: the default stays `heuristic`; UCB/Thompson remain experimental.

## B1 Contextual Thompson sampling (experimental; same 12 seeds, budget and system; summary table now has 11 configurations)
* **Hypothesis**: conditioning the modifier choice on (adsorbate-count bucket, stagnation flag) helps because the useful move differs with coverage.
* **Result**: `ctx_thompson` 3.93 (vs heuristic 3.71; +0.22 [-0.11, +0.57], 4 wins/8 losses, p = 0.20); `ctx_thompson+geometry` 3.47 (-0.24 [-0.53, +0.05], 7/5, p = 0.27).
  Neither is distinguishable from the heuristic. Context alone did not help; the geometry-aware variants look slightly better (UCB+geometry 3.43, ctx+geometry 3.47, both with CIs including 0) and have much lower duplicate rates (0.08-0.10 vs 0.22-0.29), which is consistent across three policies but remains unproven for Omega.
* **Next experiment**: add the geometry flags to the *heuristic* with more seeds (heuristic+geometry was 3.80, so the effect is not simply geometry) and ablate the reward weights; with 12 seeds the detectable paired difference is ~0.3-0.5 eV.

## B2 Reward ablation, stagnation restarts, more seeds (20 seeds; seeds 0-19; `policies_summary.*`)
Paired against `heuristic` (final best Omega 3.834), 20 seeds: `ucb+geometry` 3.420 (-0.41 [-0.70, -0.13], 16/4 wins, p = 0.011); `ucb+geometry` with reward new-minimum only 3.175 (-0.66, 16/4, p = 0.0002);
with a novelty term 3.443 (-0.39, 15/5, p = 0.008); downhill only 3.572 (-0.26, p = 0.14); `heuristic+geometry` 3.791 (p = 0.70); `ucb+geometry+restart` 3.407.
Duplicate rate (post hoc) 0.06-0.08 for UCB+geometry variants vs 0.22 for the heuristic; downhill-only reward 0.35. **Caveat**: ~10 configurations were compared and the best reward was picked after seeing the data, so these p-values are optimistic (Bonferroni over ~10 tests: only the new-minimum-only variant survives).
**Stagnation restarts** (`steps: 12`) fired 0.15-0.95 times per run because the best Omega kept improving within 4000 evaluations: this ablation is **inconclusive**, not negative.

## B3 Confirmation on fresh seeds (20-39; `policies_confirm_summary.*`)
Hypothesis fixed before the run: UCB with geometry-aware new-minimum flags beats the heuristic. Heuristic 3.856; `ucb+geometry` 3.222 (-0.63 [-0.83, -0.44], 19/1, Wilcoxon p = 2.7e-5); `ucb+geometry:reward=new_minimum` 3.390 (-0.47 [-0.68, -0.23], 18/2, p = 0.0012).
Note the ranking of the two rewards reversed between B2 and B3, so the reward choice is not resolved; the UCB + geometry effect is.
**Scientific reading**: bandit selection by itself did not help (B1/Phase A); the benefit appears when the "new minimum" signal is reliable (geometry-aware). Plausible mechanism, **not yet tested**: with the graph-only flag the heuristic and plain bandits cannot tell a re-found minimum from a new one (duplicate rate 0.22 vs 0.06-0.08).
**Limits**: one small EMT system; 4000 evaluations (far from converged); no test on a landscape with a known global minimum; descriptor tolerances calibrated on the same chemistry. A second system is required before changing any default.
