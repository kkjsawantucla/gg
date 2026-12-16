# Recovering a graph edit absent from the proposal library

The [protocol](induction-plan.md) at d10bad1 specified a deterministic reachability check. See [induction](../../gg/induction.py), [experiment](../../benchmarks/induction.py), [recorded outcomes](../../benchmarks/results/induction.json) and [tests](../../tests/test_induction.py).

## Result

A static 0.12 Å translation left the candidate bond graph unchanged in both discovery episodes. During each relaxation one edge disappeared and another appeared. Given the candidate and product frames alone the learner recovered the following ordered patch.

| Field | Value |
|---|---|
| Elements | O, H, O |
| Candidate edges | (0, 1) |
| Product edges | (1, 2) |
| Fixed roles | 0 and 2 |
| Learned coordinate of role 1 | −0.98 Å relative to role 2 along the ordered axis |
| Supporting network events | 1 and 2 |

The code did not receive a transfer preset, a list of allowed changes, or a designated mobile element. It infers these roles from correspondence and motion. The benchmark author supplied collinearity, the initial kick and the potential that makes the change possible.

| Intervention | Candidates with exchange | Relaxed to second center | Mean final gap | Mean best gap including parent |
|---|---:|---:|---:|---:|
| Original kick | 0/9 | 3/9 | 0.10409 | 0.10409 |
| Strong fixed kick | 6/9 | 9/9 | 0.09191 | 0 |
| Nearest aligned product | 9/9 | 9/9 | 0.09191 | 0 |
| Induced edit | 9/9 | 9/9 | 0.09191 | 0 |

All placements were evaluated. There were no abstentions. Energies are in arbitrary units. At b = 0.60 the parent is optimal at every tested separation. All three stronger interventions made the final energy worse there. Keeping the incumbent removes this penalty from the best gap, but cannot recover the cost of the attempt. The stronger kick also shows that candidate graph agreement is unnecessary for reaching the desired relaxed basin.

**The missing edit was recovered. No advantage over the stronger controls was observed.** Only three geometries were tested, each under three crossings. They differ from the discovery pair in spacing, orientation, atom order, wrapping and a distant carbon spectator. Local chemical roles remain unchanged. This is a mechanics check without new-material evidence or kinetic interpretation.

## What the learner does

1. Read converged transformation events for one run from Network. Decode the original frames preserved before deduplication. Require complete namespace-based correspondence, common cell and PBC, and unchanged elements. Compare unrelaxed and relaxed frames using graph_diff.
2. Take the union of changed-edge endpoints. Require two to four isolated collinear roles with at least one mobile and one stationary atom. Reject unexplained spectator motion, ambiguous images, constrained frames, ordering changes, near-cutoff edges and contacts below 75% of the sum of covalent radii. The patch must fit within 4 Å and periodic cell heights must exceed 8 Å.
3. Enumerate line orderings. For each, extract the two induced edge sets from PeriodicGraph. Reject incident edges to outside atoms. Place each mobile role relative to the nearest stationary product role by a signed axial offset. Choose the least encoding over the admissible orderings. Translation, permutation, common rotation and wrapping preserve the template in the tested regime.
4. Group by policy, ordered elements, before and after edges, and anchor assignment. Store per-source evidence under versioned discovery event keys. Pool at least two distinct source IDs with at most 0.05 Å spread per offset. Use median offsets and candidate coordinates. Reopening and mining the same network regenerates the template without duplicating evidence. Support counts do not establish statistical independence.
5. Match compatible labeled positions in the parent within 0.35 Å per axial coordinate of the observed candidate median. Reconstruct mobile positions using the target's anchors. Check ordering, contacts and exact incident edges before emitting a proposal. Evaluate independently of the training run. The benchmark stores each energy surface under a separate calculator identifier.

Tests cover association, cleavage, exchange and a simultaneous pair of cleavages with one formation. Only exchange was evaluated in the closed loop. The current matcher scales as permutations of the host atom count up to order four. It is unsuitable for slabs. Symmetric roles, noncollinear embeddings, relaxed substrate motion, overlapping patches, mixed support modes, external attachments and changes in stoichiometry require further work.

## Reproduce

```sh
python -m benchmarks.induction new-directory
python -m pytest tests/test_induction.py
```

Use a fresh directory. The runner writes trace.db and summary.json, with 2 training and 36 evaluation descents and zero force calls. It uses deterministic ASE frames and seed 0 for the grammar. The SQLite file contains the exact parent, candidate and product coordinates, ID namespaces, graph differences, rule evidence and evaluations. Only the compact JSON is checked in.

The next informative extension is to learn preserved boundary context on a supported motif. Compare literal spectator matching, context abstraction and a site-matched displacement with the same evidence. Include cases where a boundary attachment forbids the exchange. Keep noncollinear or ambiguous inputs as explicit abstentions until their embeddings can be validated.
