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
