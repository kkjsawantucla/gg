# Does replay change which basins are accessible?

## Reproduce the experiment

Baseline [eeb5d934](https://github.com/kkjsawantucla/gg/tree/eeb5d93411a74b067b3653d845dc826d2b08964b) is unchanged. Run from the checkout with GG and test dependencies installed.

```sh
python -m pytest tests/test_replay.py
python -m benchmarks.replay new-directory
```

The second command requires a fresh directory. Each arm and seed has its own SQLite network. Inspect runs for versions and parameters, transformation events for ordered raw frames, both diffs and outcomes, and discovery events for source IDs. Read the [30 local runs](../../benchmarks/results/replay.jsonl) as engineering checks. These are development data. No validation set was opened.

Each of four indexed OH pairs has a fixed O and radial energy in arbitrary units

    V(r) = min((r - 1.7)², (r - 0.98)² - 0.16).

Rows are separated by 5 Å. There are no cross terms. The exact minimizer within the active quadratic lies inside its own branch. Thus the independent lower bounds sum to −0.64 and are attained simultaneously. The initial minimum is zero. The toy dynamics keep the pairs on the positive x ray. The evaluator uses indexed pairs, while the learner receives only ASE structures with IDs. This is an intentionally easy separable test, with artificial labels and no realistic OH potential.

All arms allow six exact relaxations, zero force calls, with equal-or-better acceptance. Random streams are indexed by seed and step. The GG grammar translates a random H by −0.30 Å along x. An open pair goes from 1.70 to 1.40 Å, still unbonded, then descends to 0.98 Å. An already bound pair returns to its previous well. The static control pays for repeated visits. Replay chooses uniformly among valid learned embeddings when available, falling back to the same grammar. The site control uses exactly the same matcher, including its geometry validation, but executes the original translation at the chosen H. It isolates the effect of executing the learned geometry, not the cost of detecting useful sites.

| Arm | Target by six, seeds 0–9 | Learned site uses | Mean elapsed seconds/run |
|---|---:|---:|---:|
| Random static | 3/10 | 0 | 0.254 |
| Replay | 10/10 | 20 | 0.461 |
| Matched static translation | 10/10 | 20 | 0.488 |

All 20 replay placements passed the toy domain check and relaxed into the intended well. Every replay curve coincided with its matched control. This follows analytically because both placements lie below the crossing at approximately 1.451 Å. Even the random baseline can reach every subset of closed pairs. In six draws its exact success probability is (4⁶ − 4·3⁶ + 6·2⁶ − 4)/4⁶ = 0.380859375. Replay succeeds if at least two different sites appear in the first four draws, probability 63/64. The algorithm need not learn a displacement to do this. A hand-coded unbound-site filter can solve it in four moves.

The site control was added after inspecting the initial comparison. Wall times include initialization, learning, matching and network writes through statistics collection, excluding interpreter startup and final close. Single Windows machine with Python 3.11.11, ASE 3.29.0, NumPy 1.26.4 and NetworkX 3.6.1, fixed arm order, no timing inference. All 30 SQLite databases passed integrity checks and all 180 event energies reproduced the recorded curves. Larger runtime despite fewer wasted queries is a negative result. No evidence here supports increased reachability, physical validity or transfer.

## Formal scope

Use row cell H, periodic axes P, positions x, element and constraint attributes z, identity namespace and an edge multiset. Each edge (i,j,n) has displacement x_j − x_i + nH. Reverse orientation negates n. Integer image labels vanish off P. Rewrapping by t_iH changes n to n+t_i−t_j. Rotate positions and cell together and translate all positions without changing distances. Relabeling vertices must transport attributes, edges and atom maps. IDs establish correspondence within a trajectory only.

Write the process as relaxed X → proposed action a and embedding m → candidate Y → relaxation under model f → Z. Retain failed attempts too. The induced edit is the multiset difference of Y and Z under the verified map and common gauge. X to Y measures the intervention. X to Z alone confounds the two. The observation is conditional on the proposal, optimizer, model and stopping criterion. Neither direction establishes a barrier, transition state or reversible mechanism.

A future general rule is a span L ← K → R with injective maps, guard g, conditional geometric kernel q, composition change ΔN, policy version and evidence set. K contains preserved identities and context. Delete L outside K then glue R along K. Double pushout requires a valid complement, in particular no external incident edge dangling after deletion. Prefer explicit incident edges for chemical deletion. Single pushout can remove incident edges implicitly, risking unintended chemistry. Recheck the geometric realization against the full graph, constraints and ΔN before evaluating. Relaxation may leave the intended topology. Estimate that frequency separately.

For larger patches, start at changed endpoints, expand shells until identities, conserved boundary attachments and image cycles are specified. Compare colored before/after union graphs by exact isomorphism after gauge normalization on a spanning forest. Keep cycle voltages. Minimize serialization over allowed permutations and compatible basis choices, then quotient matches by rule automorphisms preserving the geometric kernel. Site multiplicity remains a policy choice. Preserve chirality where relevant. Compare embeddings by proper rotation and residuals, retaining multimodal lengths and torsions. Connectivity alone never identifies a minimum.

### Implemented restriction

* L and K are two isolated, unlike vertices distinguished by stationary and mobile roles. R adds exactly one edge. ΔN = 0. The canonical key uses ordered roles and the policy hash. No homonuclear automorphism is admitted. Images come from the observed diff and the unique nearby copy at application, never a copied absolute image label.
* Require complete persistent ID correspondence, unchanged cell and PBC, no other edits, and reconstruction of all final coordinates within 10⁻⁶ Å modulo images. The raw frames must share a Cartesian frame. Independent drift between endpoints is rejected. This intentionally excludes real collective relaxation.
* With cutoff c from GG, require a single image within 1.7c and separation above c+0.05 Å. Require a target between 0.8 times the sum of covalent radii and c−0.05 Å. Place the mobile atom along the current minimum-image ray at the learned length. Recompute the entire diff. Reject constrained targets. These guards are heuristics, not chemical validation.
* Group observations across positions, IDs and spectator layouts. Require two distinct converged source events and length range at most 0.05 Å, then use the median. Support is neither statistically independent nor calibrated uncertainty. Conflicting lengths suspend the rule. No negative examples are learned. This is induction inside a predefined schema. It cannot invent new edit families.
* Run-local queries reconstruct the library from versioned discovery events. Raw frames prevent deduplication from hiding the actual displacement. Discovery is idempotent by source. Only ordinary kicks supply training evidence. A fresh file prevents replicate contamination. A crash may leave an incomplete experiment. No resumption or distributed writers are assumed.

The exhaustive matcher recomputes neighbors per pair and scans past discovery events. It is deliberately unsuitable for large systems. Before scaling, cache neighbors once per structure, profile and index run-local evidence, retain rejection reasons per embedding and compare sampled proposals with exhaustive enumeration on small cells.
