# What transferred to unseen occupancy patterns?

**Decision.** Keep the simple context selector as a control. The experiment provides no reason to promote learned geometry or to spend on Modal. The selector learned an adjacency threshold that beat the fitted linear policy. Executing that same threshold with fixed placements produced identical trajectories. Count lookup beat the learned rule on parity.

The [protocol](conditional-plan.md) was committed as b0a5fb6 before evaluation. See the [runner](../../benchmarks/conditional.py), [observations and trajectories](../../benchmarks/results/conditional/blocks.jsonl), [summary](../../benchmarks/results/conditional/summary.json) and [verification tests](../../tests/test_conditional.py). These are synthetic development results.

## Primary outcome

Mean final energy above the exact optimum, in thousandths of the toy energy unit. Lower is better. Each entry averages 30 seed blocks of two rings. Parentheses give exact optimum counts out of 60 rings.

| Method | Density | Adjacency | Parity | Shuffled |
|---|---:|---:|---:|---:|
| Conditional rewrite | 1.87 (11) | 1.47 (16) | 19.40 (0) | 17.63 (0) |
| Same guard, fixed radius | 1.87 (11) | 1.47 (16) | 20.10 (0) | 17.87 (0) |
| Adaptive static, ridge | 1.87 (11) | 12.07 (6) | 21.30 (0) | 19.00 (2) |
| Aligned exemplar | 7.50 (6) | 11.73 (7) | 30.60 (0) | 16.57 (3) |
| Exact lookup | 19.40 (0) | 23.60 (0) | 27.10 (0) | 27.40 (0) |
| Count lookup | 6.73 (7) | 16.93 (1) | 8.63 (11) | 19.27 (0) |

Paired mean differences below are rewrite minus control, same units. Brackets give marginal 95% percentile bootstrap intervals based on 10,000 paired resamples of seeds with RNG seed 1234. The split is fixed. Uncertainty reflects geometry, label orientation, null permutation, layout and order variation across seeds, without uncertainty over alternative splits. The two rings in a seed share a fit. The 300 individual predictions per family are not independent test systems.

| Control | Density | Adjacency | Parity | Shuffled |
|---|---:|---:|---:|---:|
| Same guard | 0 [0, 0] | 0 [0, 0] | −0.70 [−1.41, 0] | −0.23 [−0.70, 0] |
| Adaptive static | 0 [0, 0] | −10.60 [−12.20, −9.13] | −1.90 [−3.10, −0.77] | −1.37 [−3.80, 1.10] |
| Exemplar | −5.63 [−7.33, −4.03] | −10.27 [−12.67, −7.93] | −11.20 [−12.53, −9.80] | +1.07 [−1.33, 3.30] |
| Exact lookup | −17.53 [−18.60, −16.47] | −22.13 [−23.07, −21.33] | −7.70 [−8.41, −7.00] | −9.77 [−11.67, −7.93] |
| Count lookup | −4.87 [−5.67, −3.93] | −15.47 [−16.80, −14.13] | +10.77 [+9.63, +11.80] | −1.63 [−4.03, 0.67] |

These intervals are descriptive, without multiplicity adjustment. Zero width records agreement for these seeds. The predefined advancement criterion fails on the density tie with adaptive static and the parity loss to count lookup.

## Isolated best-product selections out of 300

| Method | Density | Adjacency | Parity | Shuffled |
|---|---:|---:|---:|---:|
| Conditional rewrite | 300 | 300 | 180 | 145 |
| Same guard, fixed radius | 300 | 300 | 180 | 145 |
| Adaptive static | 300 | 210 | 120 | 139 |
| Aligned exemplar | 231 | 196 | 6 | 143 |
| Exact lookup | 210 | 180 | 150 | 139 |
| Count lookup | 270 | 180 | 240 | 147 |

* **Thresholds.** All 30 fits per family chose the generating threshold at the root, four occupied vertices or two occupied edges respectively. Those features were explicitly supplied. Even perfect isolated decisions missed most ring optima because two equal-neighbor costs can exceed the local preference. The threshold result concerns the supplied hypothesis class.
* **Geometry.** Across 240 rings the learned and fixed versions of the same guard differed on only four trajectories, three parity and one shuffled. Both radii usually land in the same basin. The experiment does not establish a useful effect of learning the embedding.
* **Parity.** A one-bit change reverses the favored label. Nearest Hamming retrieval is consequently a poor default. A count table can repeat observed parity decisions whenever that count occurred in training. The shallow tree cannot represent all alternating count thresholds with its limited splits on count alone.
* **Null audit.** Shuffling preserves overall prevalence. Every exact lookup misses by design, so it applies one global label throughout a ring. On the 60 null rings, exact lookup incurred 300 equal-label edges and 161 local misses. Replay incurred 164 edges and 154 misses. The observed gap reduction is exactly (136 × 0.004 + 7 × 0.006) / 60 = 0.0097667. The edge term accounts for about 93%. Exemplar retrieval had 148 such edges and 154 misses. No evidence of predictive transfer follows from beating the constant fallback. A test also flips every held-out reward preference while preserving training and verifies unchanged placement choices in all six arms.

## Design and limits

Index the 256 eight-bit spectator patterns by the lexicographically least representative under rotations and reflections, obtaining 30 orbits. Hold out zero-based indices 1, 4, 7, 10, 13, 16, 19, 22, 25 and 28 for all seeds. Each orbit receives equal weight regardless of multiplicity. Train on the remaining 20 with two isolated interventions each. A seed defines open radii uniform on [1.58, 1.90] Å and local product radii (0.915, 1.065) Å shifted together by a uniform draw in [−0.035, 0.035] Å. The four label functions use occupancy, adjacent occupied edges, odd count or a permutation of the adjacency labels. A random common bit swaps the two product identities.

The tree minimizes training misclassifications over thresholds of vertex count and pair counts at separations one through four. Ties favor fewer splits then enumeration order. At application, a leaf selects a short or long product and uses the median observed radius among examples supporting that decision. The matched arm uses 0.90 or 1.08 Å. Ridge accumulates paired energy differences using the same standardized features. Exemplar alignment minimizes Hamming distance over rotations and reflections, breaking ties by open-radius distance then ID. It copies the better observed product radius. Both tables choose a training majority with global fallback. All predictions are frozen before scoring. This compares learned guards and radii in a predefined radial rewrite family, without mining new topology changes or running full GG atomistic matching. Adaptation happens during fitting only.

The ring has five active sites with fixed local spectator contexts. For each label vector, sum site energies (0 open, −0.084 favored, −0.078 other) plus 0.004 per adjacent pair sharing a nonzero label. Add the squared radial distance to that vector's center. The surface is the minimum over the 243 branches. Exact descent goes to the active center. Pairwise branch differences are affine, so the descent segment stays inside the winning region if its center is stable. Changing a bound label saves at most 0.014 including two edges, less than the 0.0225 squared radial separation. Opening or closing also satisfies the checked stability inequality. Summing single-site bounds certifies multi-site stability.

The runner verifies the enumerated optimum with min-sum dynamic programming including the closing edge. Tests independently enumerate filled assignments for all 32 preference strings. Filling a vacancy always improves energy, since even the disfavored product gains at least 0.078 before at most 0.008 of added penalties. Thus each prefix improves, and final and incumbent energies coincide. The per-step mean incumbent gap is retained as 'prefix' in the summary. Each method gets one named placement per site in a common order, with no later revision. This is a construction test with interactions between products, not a search with repeated optimization or a model of chemistry.

## Reproduce

```sh
python -m benchmarks.conditional new-directory
python -m pytest tests/test_conditional.py tests/test_interacting.py tests/test_replay.py
```

Python 3.11.11, NumPy 1.26.4, single-thread settings OPENBLAS_NUM_THREADS=1 and MKL_NUM_THREADS=1. The 120 blocks used 4,800 shared training descents, 7,200 isolated tests and 7,200 ring placements. Each method had access to 40 training observations and spent 20 evaluation calls per block. Repeating identical training separately would cost 43,200 total calls. The actual shared run used 19,200, with 5.36 process CPU seconds measured inside the runner before writing the summary. Tests are separate. No paid resources.

The JSONL records include training observations by orbit ID, guards with supporting IDs, two layouts and site orders, radii and isolated hits in test-index order, and ring state traces as base-three integers with site zero most significant. Geometry regenerates from the seed. The split, canonical patterns and paired statistics are in summary.json.

**Next test.** Give every selector access to the same already placed neighbors and compare a simple estimated pair-cost correction against guarded actions and a count table. Include a control that shuffles the coupling and hold out complete ring layouts. The immediate bottleneck is choosing compatible products jointly. Increasing geometric complexity is not justified by these results.
