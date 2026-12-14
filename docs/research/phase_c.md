# Phase C research log: population-based exploration

Scope: a *heuristic optimization* layer on top of `Gcbh`. It does not sample the grand-canonical ensemble (walkers use
adapted Metropolis temperatures, novelty filters, restarts and crossover). Phase B is not finished (see ROADMAP); Phase C was started
on the owner's explicit instruction. All numbers are produced by `benchmarks/population.py` / `population_report.py`
and stored in `benchmarks/results/`. Literature page numbers are from memory and must be verified before they appear in a paper.

## C1 Independent walkers with a shared archive
* **Hypothesis**: N seeded walkers that only share a frozen archive of visited structures (a) are embarrassingly parallel and
  (b) waste fewer force evaluations than N unrelated walkers because a walker discards proposals another walker already relaxed.
  At *equal total* force evaluations they are not expected to beat one long walker unless the landscape has many funnels.
* **Formulation**: synchronous epochs. Each walker runs `epoch_evals` force evaluations from its own checkpoint, then the pool merges
  the new relaxed minima and proposals into `shared.*` (a `MinimaArchive`). Walkers read the snapshot of the previous barrier only,
  so the result is independent of in-process vs multi-process execution (tested).
* **Literature**: parallel basin hopping and population approaches (Wales & Doye 1997; Grosso, Locatelli, Schoen, Math. Programming 2007, dissimilarity-based populations).
* **Complexity**: O(W) walkers x (relaxation + graph/fingerprint per proposal); barrier cost O(new records) archive writes + one `open_readonly` per walker per epoch (O(records) JSON parse). Memory O(records).
* **Failure modes**: a frozen snapshot means two walkers can relax the same structure within one epoch (counted as duplicates); with `share_visited` a walker can run out of unvisited proposals (it stops; the pool reports it); epochs that are too long reduce sharing, too short add restart overhead.
* **Novelty**: low; the contribution is the accounting (every walker's initial relaxation counted) and the exact in-process/multi-process equivalence.

## C2 Elite set with diversity constraint and stagnation restarts
* **Hypothesis**: restarting a stagnated walker from a *geometrically distinct* low-Omega structure that no walker occupies explores more basins than letting it continue (cf. minima hopping, Goedecker 2004; diversity preservation in USPEX, Oganov & Glass 2006; Lyakhov et al. 2010).
* **Formulation**: `EliteSet(size, tol)`: a structure is a duplicate of a member of the same composition if the sorted-pair-distance distance (`gg.descriptors`) is <= tol; it replaces the member only if its Omega is lower; the highest-Omega member is dropped when full. A walker with `no_impr_step >= stagnation_steps` is re-seeded from a random elite member not within tol of any walker's current structure (best/energy/stagnation reset, temperature and weights kept).
* **Complexity**: add O(K N^2) (K elite members, N atoms; descriptor O(N^2) once per structure). Restart O(K).
* **Failure modes**: the elite set can fill with one funnel's variants when `tol` is small; restarting loses the walker's own momentum; diversity is geometric within a composition only (different compositions are always distinct); single-walker stagnation handling of Phase B (`stagnation:` config) is a different mechanism and is not combined here.
* **Novelty**: modest; the combination with a graph-move walker and grand-canonical compositions is the point.

## C3 Graph-fragment cut-and-splice crossover (`gg.crossover.CutSplice`)
* **Hypothesis**: splicing adsorbate arrangements of two low-Omega structures (periodic window cut, molecules kept whole) creates proposals that single-site graph moves rarely produce (several coordinated changes at once) and so reaches low-Omega orderings faster on frustrated landscapes.
* **Formulation**: parent A = the walker's current structure, B = an elite structure aligned to A by a substrate lattice translation. Fragments = connected components of the adsorbate bond graph. Keep A's fragments inside a random periodic window along a cell vector, add B's fragments outside it that do not overlap (`contact_error`), validate (composition representable by the reservoirs, no contacts, offspring differs from both parents, substrate and constraints identical to A). Composition is free (grand-canonical).
* **Literature**: Deaven & Ho, PRL 75, 288 (1995) cut-and-splice; slab/adsorbate GA operators in ASE-GA/ACAT-type codes (ideas only; no code used, GPL/LGPL code was not read for this module).
* **Complexity**: O(N^2) per draw (substrate matching, contact checks); up to `max_tries` draws.
* **Failure modes**: needs a periodic direction and a common substrate; substrate elements must not occur among adsorbates; a constraint on adsorbate atoms is rejected; the alignment uses translations only (no rotations/mirrors); offspring may be duplicates of known minima (then pre-filtered).
* **Novelty**: the operator is conventional; its embedding as an ordinary modifier of a Metropolis walker (so the visited filter, relaxation, acceptance, accounting and bandit policies apply unchanged) is the design contribution.

## C4 Hybrid: basin-hopping walkers + population management
Walkers (C1) + shared filter + elite restarts (C2) + crossover as a modifier (C3). Ablation arms in the benchmark: `walkers`, `walkers+shared`, `+elite`, `shared+cross` (crossover without restarts), `+crossover` (everything), against `gcbh` (conventional, default policy, graph-only uniqueness) and the controls `gcbh+geometry` and `gcbh+ucb+geometry` (Phase B's best experimental single-walker setting).

## Protocol
Identical for all arms: initial structure, calculator, constraints, chemical potentials, relaxation settings, seed index. Budget = force evaluations of ALL walkers (steps + 1 per relaxation, initial relaxations included). `best Omega at budget` uses events with pool clock g <= budget. Report: best Omega vs evaluations, probability of reaching the best known (Wilson CI), evaluations to target (censored), unique low-Omega minima, duplicate/failed/prefiltered rates, wall time per 1000 evaluations, paired Wilcoxon + bootstrap CI against `gcbh` and `walkers+shared`.

## Results

### Lattice gas, O/Cu(111) 3x3 (analytic, exact reference) — `pop_lattice_summary.md`, figure `pop_lattice_convergence.png`
System (`benchmarks/lattice_gas.py`): frozen Cu(111) 3x3x2 slab, O on the 18 three-fold hollows, short-range shifted-force Morse O-Cu plus a pair potential (NN repulsion, attraction at the sqrt(3) distance); a toy, not a model of O on Cu.
Reference: all 2^18 occupations enumerated rigidly, the lowest 600 relaxed: best relaxed Omega = -1.0323 eV (3 O, 6 degenerate states), nearest competitor 6 O at -1.012 eV
(`lattice_reference.json`). It is the best structure found by a systematic procedure, not a proof; no run went below it. 20 seeds per arm, budget 1200 force evaluations
(all walkers, initial relaxations included), 4 walkers for population arms, success = within 0.02 eV of the reference.

| arm | P(success) [Wilson 95%] | final best mean [95% CI] | paired vs `gcbh`: mean diff, wins/losses, Wilcoxon p | paired vs `walkers+shared`: mean diff, wins/losses, p |
|---|---|---|---|---|
| gcbh (conventional) | 0.70 [0.48, 0.85] | -0.881 | - | -0.021, 11/9, 0.60 |
| gcbh+geometry | 0.50 [0.30, 0.70] | -0.804 | +0.077, 4/11, 0.030 | +0.056, 11/9, 0.90 |
| gcbh+ucb+geometry | 0.55 [0.34, 0.74] | -0.902 | -0.021, 8/12, 0.73 | -0.042, 13/7, 0.48 |
| walkers | 0.60 [0.39, 0.78] | -0.858 | +0.023, 8/9, 0.68 | +0.002, 7/8, 0.93 |
| walkers+shared | 0.50 [0.30, 0.70] | -0.860 | +0.021, 9/11, 0.60 | - |
| +elite (restarts) | 0.55 [0.34, 0.74] | -0.847 | +0.034, 11/9, 0.93 | +0.012, 7/6, 0.95 |
| shared+cross | 0.80 [0.58, 0.92] | -0.973 | -0.093 [-0.205, +0.008], 12/8, 0.57 | -0.114 [-0.207, -0.014], 14/6, 0.036 |
| +crossover (all) | 0.85 [0.64, 0.95] | -1.009 | -0.128 [-0.230, -0.031], 12/8, 0.29 | -0.149 [-0.257, -0.048], 12/8, 0.036 |

**Reading (conservative).**
* Independent walkers, the shared visited filter and elite restarts, alone, are **not** better than one conventional walker at equal evaluations (all paired differences within noise).
* Adding crossover is the only change that moves the numbers: P(success) 0.80-0.85 vs 0.70 (conventional) and 0.50-0.60 (walkers). Against `gcbh` the bootstrap CI of the paired mean difference excludes 0 for `+crossover`, but the Wilcoxon test does not (p = 0.29; 12 wins, 8 losses) and the Wilson intervals overlap heavily. Against `walkers+shared` both tests give p = 0.036. With 16 comparisons uncorrected, this is **suggestive, not established**; it would not survive a Bonferroni correction.
* `gcbh+geometry` is *worse* than `gcbh` (p = 0.030 uncorrected, 4 wins/11 losses); `gcbh+ucb+geometry` is indistinguishable from `gcbh`. Phase B's UCB+geometry advantage on the EMT slab is **not** reproduced on this second system.
* Overheads: wall time per 1000 evaluations is 12-14 s for every arm (calculator is trivial, so this is the framework overhead; it does not grow with W); failed relaxations 0 %.
* Duplicate rate (cluster-based, all relaxations) 0.66-0.82; the 3x3 system has few distinct low minima (about 0.6-1.1 per run within 0.1 eV), so "unique low minima" cannot discriminate arms here.

**Limits**: one small system with a 6-fold degenerate optimum (a 4x4 cell has no exact enumeration here and Add only supports 1-3-fold sites, so fcc(100) 4-fold hollows are unreachable); 20 seeds detect only paired differences of roughly 0.1-0.15 eV; the budget (1200) was chosen after a pilot in which conventional GCBH reached the reference in 3 of 4 seeds at 2000 evaluations, i.e. it was set to avoid a ceiling, which is a design choice that affects every number; Lennard-Jones clusters were not run (single-species grand-canonical LJ has no finite optimum without an artificial bound).
Two earlier parametrisations of the toy calculator had unintended off-lattice minima (substrate reconstruction, subsurface and stacked O) that made the enumeration not the true minimum; they were discovered by running walkers against the reference and fixed in the calculator, and their results are not reported.

### EMT slab, Cu(111) 3x3x2 + O/H (the Phase A/B system) — `pop_emt_summary.md`, figure `pop_emt_convergence.png`
Same six-modifier set as `benchmarks/policies.py` (+ Replace O->H, + CutSplice in the crossover arms), mu_O = 0.05, mu_H = 0.06 eV (rugged, not physical), EMT is a software-test model, 12 paired seeds,
budget 3000 force evaluations counting all walkers and initial relaxations. No reference minimum exists; best known = 3.1217 eV (best found by any run, not proven). The run was
interrupted once after 64/96 jobs (seeds 0-7); seeds 8-11 were run afterwards with `--seed-start 8` and concatenated (`pop_emt_all.jsonl`, 96 runs). No run reached within 0.05 eV of the best known, so success probabilities are 0 for all arms and uninformative.

| arm (12 seeds) | final best Omega, mean [95% CI] | paired vs `gcbh`: mean diff, wins/losses, Wilcoxon p |
|---|---|---|
| gcbh (conventional) | 4.055 [3.930, 4.188] | - |
| gcbh+geometry | 4.089 | +0.035, 5/7, 0.73 |
| gcbh+ucb+geometry | 3.834 [3.585, 4.088] | -0.221 [-0.501, +0.042], 6/6, 0.30 |
| 4 independent walkers | 5.331 | +1.277 [+1.101, +1.443], 0/12, <0.001 |
| walkers + shared filter | 5.252 | +1.197, 0/12, <0.001 |
| + elite restarts | 5.250 | +1.196, 0/12, <0.001 |
| shared + crossover | 5.302 | +1.248, 0/12, <0.001 |
| + crossover (all) | 5.304 | +1.249, 0/12, <0.001 |

**Reading.** Every four-walker arm is ~1.2 eV *worse* than one conventional walker at the same total evaluations, in 12 of 12 seeds. Accounting was checked (mean total evaluations 3084 vs 3037; the four-walker arms perform more, cheaper relaxations: ~131 vs ~80), so this is a property of the protocol, not a counting error. Within the four-walker family, shared filter, elite restarts and crossover are indistinguishable from plain walkers (paired p >= 0.68).
`gcbh+ucb+geometry` is the best arm (3.83) but not significantly better than `gcbh` here (p = 0.30; Phase B reported an advantage with 20 seeds on the same system and settings but a different budget/reward configuration, so the two are not directly comparable).
**Hypothesis (untested)**: on this system the optimum is reached by *depth* - a single walker must accumulate many successive adsorbate additions - and splitting the budget over four walkers leaves each with ~750 evaluations (~35 steps), too few to descend. Crossover cannot help while the elite partners are shallow. A test would be fewer walkers (2), a larger budget, or seeding all walkers from a deeper common start; not done.
**Limits**: 12 seeds, one system, one budget, EMT, an arbitrary choice of 4 walkers and of epoch length (50 evaluations per walker), and no independent best-known reference.
