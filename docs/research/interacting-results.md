# Interacting wells — does pooling two association observations help?

**Decision.** Do not escalate this rule to paid evaluation. It ties nearest aligned exemplar retrieval in three families and shows no clear advantage over retrieval in the fourth. A static move tuned on disjoint seeds outperforms it when the alternative well is deeper.

The [protocol](interacting-plan.md) was committed at 69142e2 before running the comparison. See the [runner](../../benchmarks/interacting.py), [all blocks](../../benchmarks/results/interacting/blocks.jsonl), [summary and tuning scores](../../benchmarks/results/interacting/summary.json) and [checks](../../tests/test_interacting.py). These are synthetic development data. No physical structures or mechanisms are inferred.

## Results

Primary measure is the mean of best-so-far energy minus the exact minimum after each of 22 search steps. Smaller is better. Parentheses give the number of seeds reaching the exact optimum out of 30.

| Family | Fixed x kick | Tuned matched site | Learned rewrite | Aligned nearest | Swapped donor |
|---|---:|---:|---:|---:|---:|
| Aligned | .07323 (10) | .01860 (30) | .01915 (30) | .01915 (30) | .01915 (30) |
| Rotated | .15336 (0) | .01860 (30) | .01915 (30) | .01915 (30) | .01915 (30) |
| Higher decoy | .14390 (0) | .02302 (16) | .01915 (30) | .01915 (30) | .01915 (30) |
| Deeper alternative | .14863 (0) | .02533 (8) | .02802 (4) | .02866 (1) | .02463 (10) |

Paired differences below are **rewrite minus control**, in units of 0.001. Brackets give descriptive 95% percentile intervals from 10,000 resamples of 30 entire seed blocks, RNG seed 1234. These are marginal intervals without multiplicity adjustment. Families share geometry draws and are not independent replications.

| Family | Versus tuned static | Versus nearest |
|---|---:|---:|
| Aligned | +0.545 [−0.164, +1.800] | 0 [0, 0] |
| Rotated | +0.545 [−0.164, +1.800] | 0 [0, 0] |
| Higher decoy | −3.879 [−5.110, −2.667] | 0 [0, 0] |
| Deeper alternative | +2.686 [+0.892, +4.470] | −0.640 [−2.744, +1.513] |

A zero-width interval here records identical observed curves. It cannot establish universal equivalence. In the deeper alternative family, replay beat nearest on 17 seeds, tied 3 and lost 10 by mean incumbent gap. The swapped assignment did better than replay by 0.003384 on average. That comparison is diagnostic and should not be treated as a tuned recommendation.

### Matched interventions

Each cell gives the number of lower / tied / higher final energies for replay at the **same parent and site**. Each row uses 720 paired probes, 24 per seed. Tied energies also had the same destination in these comparisons. Probes weight spectator masks equally, including configurations rarely visited during search.

| Family | Versus tuned static | Versus nearest |
|---|---:|---:|
| Aligned | 3 / 682 / 35 | 0 / 720 / 0 |
| Rotated | 3 / 682 / 35 | 0 / 720 / 0 |
| Higher decoy | 252 / 468 / 0 | 0 / 720 / 0 |
| Deeper alternative | 96 / 408 / 216 | 222 / 342 / 156 |

The weak fixed-axis kick is orientation-sensitive by construction. The matched arms operate on a radial coordinate, so their agreement across aligned and rotated cases is expected. Strong association can also hurt. Closing a site with two occupied neighbors changes the normal-well energy by −0.084 + 2 × 0.075 = +0.066. Staying open then wins the single-step comparison.

## Why the apparent advantage changes sign

Call the normal center b, the alternative center b + σd with σ = ±1 and d = 0.09. At fixed occupancy the interaction term cancels. The alternative beats the normal center at a proposed radius r when

    σ(r − b) > (d² + ΔE) / (2d).

For the higher decoy the threshold is 0.08056 Å. The donor radii differ by 0.04 Å, so even the swapped donor stays on the normal side. For the deeper alternative the threshold is only 0.00944 Å. A very accurate reconstruction of the normal geometry can miss a better nearby basin. The ordering inversion is a consequence of the constructed basins. It does not imply that poorer geometry is generally preferable.

## Construction and checks

For discrete labels s on a four-cycle, let c(s) be the vector of local radial centers. The potential on nonnegative radii is

    V(x) = min_s [ E(s) + ||x − c(s)||² ],
    E(s) = Σ_i e(s_i) + 0.075 Σ_i 1[s_i ≠ 0 and s_(i+1 mod 4) ≠ 0].

Open has cost zero, normal −0.084, decoy −0.0776 or deeper alternative −0.0904. Each pair of equal-curvature quadratics has an affine score difference. Thus an active region is convex, and the segment to its own center stays in that region if the center is stable. The runner checks strict stability against all other branches for all 16 or 81 centers per landscape. Ties select the first lexicographic state. This is an exact descent for a piecewise quadratic energy, with no force evaluations or assumed transition rates.

Enumeration and an independent min-sum recursion agree. The latter conditions on each first state, propagates the minimum chain cost by last state and adds the closing edge. An analytic check gives the same result. Two opposite sites in the better short-range well cost −0.168 or −0.1808. Adding a third creates two penalties exceeding the largest single-site benefit. Four occupied sites are worse still. There are two symmetry-related optima. The interaction affects basin thresholds and energies, but the optimal occupancy pattern is simple.

### What was learned

Per seed, two isolated donor pairs start at 1.56 and 1.90 Å. The static donor intervention places each at 1.24 Å. Exact isolated descent produces two association observations. The original GG network, graph differencing, persistent IDs and association-v1 support gate recover one median radius from these events. Each block starts a new in-memory database. The archived evidence includes the donor product radii, source event IDs and rule key. Source IDs are local to each block. The raw in-memory donor databases are regenerated by the runner.

The donor center midpoint is uniform on [0.94, 1.04] Å, with offsets ±0.02 in random order. Target open radii are uniform between the two donor open radii. Their normal centers interpolate donor lengths linearly. The side of the competing center is sampled per site. The nearest control minimizes absolute open-radius difference and aligns the observed product to the local ray. Swapping reverses that assignment. This is a one-dimensional geometry retrieval task. The design deliberately correlates local geometry with the normal center.

This experiment freezes the donor rule during evaluation. It measures the placement part of the existing learner using an analytic reduction for isolated sites. It does not rerun atomistic graph matching at each step, learn interactions online or test general graph induction. Spatial neighbors interact by an explicit occupancy penalty, with no shared atoms. Rotations affect the projected lab kick, and angular relaxation is absent. The static amplitude grid selected 0.45, 0.45, 0.60 and 0.90 Å respectively on five separate tuning seeds. The grid score uses empty rings, so it may understate a context-aware static competitor. On occupied sites every search arm gets the same exact return to the open radius. This simplifies escape and makes the search a heuristic.

## Reproduction and cost

Run from a checkout containing PR 77 and this follow-up, using a fresh directory.

```sh
python -m benchmarks.interacting new-directory
python -m pytest tests/test_interacting.py tests/test_replay.py
```

For the recorded run, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS were 1. Python 3.11.11, NumPy 1.26.4, ASE 3.29.0. The JSONL file orders blocks by family and seed, with lexicographic state indices (site zero most significant). Each record contains donor evidence, matched parents and sites, outcomes, sequential site draws, proposed relaxed states before acceptance and incumbent gaps. Verify LF-normalized SHA-256 against summary.json. Recreate geometry and energy labels via Ring(family, seed).

All 120 blocks completed. Evaluation consumed 14,400 matched probes, 13,200 search descents, 240 shared donor relaxations and 400 tuning descents. Total 28,240, or 29,200 charging donor observations to every arm. The interacting tests add 244 verification descents including one replayed block and 12 analytic boundary checks. The runner recorded 5.44 process CPU seconds including tuning and analysis, excluding imports and final report serialization. This aggregate timing is not an arm-level speed comparison. No Modal invocation or billable work.

## Next question

Can a context-conditioned choice between two observed geometries predict which basin is useful **before** seeing the outcome? Start with a finite model where the favored conformer depends on observable neighboring occupancy and a matched null with those labels permuted. Compare a lookup table, adaptive static amplitudes, nearest exemplars and an explicitly guarded rewrite using the same observations. Keep whole interaction patterns out of fitting. Require improvement over the lookup and static controls before considering a more expressive grammar or a paid model.
