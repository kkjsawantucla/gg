# Roadmap

## GG 0.9 — multi-anchor molecular fragments (in progress; stages 1-5 of 6 implemented)

Done: fragment abstraction, N-anchor placement with image-consistent compatibility search, fragment actions in the
grammar (add / remove / move / reanchor), `bundled:fragments`, GCBH gas deletion through fragment matching, molecular
provenance and analysis in the network, parity tests and benchmarks against legacy `Add`/`AddBi`/`Remove`.
Open (stage 6): retire the legacy `Add`, `AddBi`, `Remove` modifiers and migrate `Replace`, `Swap`, `Rattle`,
`Translate`, `ClusterTranslate`, `ClusterRotate`, `ModifierAdder` (and the CLI / AI-tool entry points that construct
them) onto `TransformModifier`; flexible placement; a quantified bias of `dfs` sampling; mono/bidentate integration
with the existing dissociation/association presets beyond sequencing.

## GG 0.8 — composable periodic graph grammar and configuration-space networks (done)

Implemented: unified connectivity policy; periodic graph equivalence (quotient / periodic-graph / geometric);
atom-identity levels and namespaces; composable grammar with versioned rule libraries; SQLite configuration-space
network shared by GCBH, populations and exploration; periodic graph differences; bounded resumable exploration;
thermodynamic re-ranking; computational budgets; analysis and CLI. The minima archive is merged into the
network: each walker's search memory (`gg.memory`) is a view of the network. See `docs/source/network.rst`.

Next (not started):

* Search policies on the network: MCTS / progressive widening, network-guided and uncertainty-aware
  selection, adaptive effort allocation; multi-fidelity verification, MLIP ensembles, DFT refinement
  through the `Evaluator` interface.
* Rule discovery from graph differences of MD / SSW / GCBH trajectories (`gg.diff` output is designed for it).
* SSW and minima hopping recording into the network; optional point-group-aware equivalence.
* Transition-state validation of selected network edges (kinetics stays out of scope until then).

## Status of the next-generation programme (Graph-GCBH)

* **Phase A (done, PR #48)**: geometry-aware uniqueness (`gg.descriptors`, `geometry:` config), modifier-policy interface
  (`gg.policies`, default unchanged and bit-identical), evaluation counters, benchmarks (`benchmarks/`), competitor audit
  (`docs/research/competitors.md`), results in `docs/research/phase_a.md`.
* **Phase B (mostly done)**: UCB + geometry-aware new-minimum reward beats the heuristic on the EMT Cu(111)+O/H benchmark
  (-0.41 eV, 20 seeds; confirmed -0.63 eV on 20 fresh seeds); UCB/Thompson/contextual without `geometry` and `heuristic+geometry`
  alone do not. Default stays `heuristic`. Stagnation restarts and a novelty reward term are implemented (restarts fired too
  rarely to be tested). **Open**: a purely novelty-driven selector, site-level context, validation on a second system (Lennard-Jones/lattice gas) before any default change.
* **Phase C (started on the owner's instruction, draft PRs #51-#53)**: independent walkers with a shared archive, an elite set with a
  geometric diversity constraint, stagnation restarts from the elite, and a graph-fragment cut-and-splice crossover modifier
  (`gg.population`, `gg.crossover`; heuristic optimization, not a sampler). First measured result (analytic Cu(111) lattice gas with an exact
  reference, 20 seeds, equal evaluations): walkers/sharing/restarts alone are not better than conventional GCBH; adding crossover is
  suggestive (P(success) 0.85 vs 0.70, paired p = 0.29 vs `gcbh`, 0.036 vs `walkers+shared`, uncorrected) but not established. The Phase B UCB+geometry advantage was **not** reproduced on this second system
  (`docs/research/phase_c.md`). On the EMT Cu(111)+O/H slab (12 seeds, 3000 evaluations) every four-walker arm, crossover included, was ~1.2 eV *worse* than one conventional walker (0/12 wins); the likely cause (budget split vs descent depth) is untested. Open: more systems and seeds, Lennard-Jones, multiple comparisons.
* Phases D-E (surrogate, shared chemical-potential search) are not started.

## Chemical transformation framework (implemented, opt-in)

Functional capability expansion, not an optimization-performance claim: `gg.selection` (atom selection
and reconstruction-aware regions), `gg.transform` (declarative graph transformations, site generators
including interstitial voids and vacancies, presets for defects, molecules, alloys and collective
moves), `gg.config` (YAML modifiers, `modifiers:` input key). Existing modifiers and inputs are
unchanged. Open items:

* `lazy` enumeration for transformations with very many matches is a randomised depth-first search,
  not exactly uniform over matches (now documented and bounded by `max_search`); measure the bias
  before relying on it in sampling-type studies.
* Done in 0.7: one graph implementation (`gg.graph`, small cells supported), persistent identities
  (`gg.identity`), configuration validation (`gg.validate`), the `gg` CLI, structure preparation
  (`gg.prepare`), candidate preview (`gg.preview`), reference/lattice vacancy methods.
* Open after 0.7: symmetry-based (space-group) site equivalence as an optional plugin (sites are grouped
  by local environment today); slab terminations that differ only in registry are merged; enumeration
  of fourfold-or-higher sites in cells with multi-image bonds; `gg run` for population walkers
  (`gg.population` remains Python-only); fully uniform match sampling.
* Policies that use rule-level context (which preset / which region) are not implemented; any claim
  that they help needs the evaluation protocol below.

Phase 1 (this release, 0.2.0) made `gg` correct and reproducible: explicit relaxation outcomes, total-Ω Metropolis,
seeded and restartable runs, consistent graph uniqueness, validated reservoirs and phase diagrams.
The items below are **not implemented**. Every direction states a hypothesis, a baseline, metrics and the
smallest experiment that can falsify it. All experiments use `seed`-controlled runs and the Phase 1 regression
tests as a safety net; "cheap" means EMT/LJ/MLIP on CPU or a toy lattice model.

Common evaluation protocol: ≥10 seeds per configuration, report median and interquartile range of
(a) best Ω found vs. number of **calculator calls** (not steps), (b) number of distinct low-Ω minima within 0.1 eV of the best,
(c) wall-clock and calls to first reach the best known Ω, (d) fraction of calculator calls wasted (failed, duplicate).

## Phase 2 — Performance

Starting points measured in Phase 1 (110-atom Pt slab + O): atoms→graph ≈ 15 ms; one WL fingerprint ≈ 1 ms; an exact
isomorphism between *symmetric* slab graphs can take seconds (VF2), the old degree-sequence hash sent most
candidates there. The graph archive is a Python list inside a pickle written at every step.

### P2.1 Indexed graph fingerprints and geometry-aware uniqueness — index done in 0.3.0, geometry-aware part done in 0.5.0 (opt-in)
* **Result (0.5.0)**: sorted-pair-distance descriptor, labelled benchmark with symmetry twins: post-relaxation false merge 5.8 % -> 0.0 %, false split 1.6 % -> 0.1 %; see `docs/research/phase_a.md`. Still open: other systems/calculators, SOAP comparison, making it the default.
* **Status**: fingerprints are indexed (dict lookup, lazy graph rebuild). Measured: no speedup below ~10³ minima because per-query cost is computing the proposal's own WL hash; a cheaper first-level fingerprint and the geometric signature remain to be tried.
* **Hypothesis**: a dict from WL-fingerprint to graphs, plus a cheap geometric signature (sorted bond lengths / adsorption-site
  descriptors) to split topologically identical but physically distinct structures (fcc vs. hcp, tilted vs. upright), removes
  nearly all VF2 calls and reduces false "visited" rejections.
* **Baseline**: Phase 1 linear scan with cached fingerprints.
* **Metrics**: ms per uniqueness query vs. archive size (10²–10⁵); false-merge rate = pairs the graph calls equal whose relaxed Ω differ by > 20 meV
  on a labelled set; VF2 calls per query.
* **Minimum experiment**: relax 2 000 random O/H decorations of Cu(111) 4×4 with EMT, label equal-graph pairs by relaxed energy, compare scan vs. index and graph vs. graph+geometry.

### P2.2 In-memory MLIP relaxation — hypothesis tested and **not supported**; real bottleneck fixed in 0.4.1
* **Result**: on a local disk a step spends ~1 % in file writes (POSCAR/CONTCAR/final.traj/status: 0.08 s per 10 steps on 108 atoms), 0.1 % in the checkpoint and ~0 in fsync; the calculator object is already created once and reused. A "no files" mode would buy < 2 %, so none was added. (It could matter on a slow network filesystem; measure there before building it.)
* **What actually dominated**: the exact isomorphism check of the visited-structure filter. VF2 needs > 1 s to refute two 112-atom slab graphs that share a WL fingerprint (regular lattices), 54 % of a 108-atom step. Replaced by VF2++ (exact, 3 ms; true duplicates 16 vs 4 ms). 75-atom seeded run: 8.2 s → 4.9 s, `is_new` 3.1 s → 0.17 s, identical energies; 108 atoms: 1.65 s → 0.80 s per step. Relaxation is now 40–45 % of a step, i.e. the search is calculator-bound as intended.
* **Original hypothesis, for the record**: keeping calculator/atoms in memory makes MLIP search calculator-bound rather than I/O-bound — it already was I/O-light; it was graph-check-bound.
* **Hypothesis**: keeping the calculator, neighbor lists and atoms in memory (no POSCAR/CONTCAR round trip, no per-step directory) makes
  MLIP-driven search calculator-bound rather than I/O-bound.
* **Baseline**: current `Gcbh.optimize` (writes POSCAR/CONTCAR/final.traj/status per step).
* **Metrics**: wall-clock per step, share of time outside the calculator, identical Ω trajectories (same seed) with and without disk output.
* **Minimum experiment**: 200 steps with a small MLIP (or EMT with an artificial 20 ms delay) comparing `opt_files: full | minimal`.

### P2.3 Lightweight persistent structure archive — **done in 0.3.0**
* **Result** (Pt(111) 4×4 + O/H/C decorations, ~1.2k unique minima): pickled-graph checkpoint 21 MB / 1.8 s per step and 635 ms to load, now constant-size and 13 ms (records only, graphs built lazily). Phase-diagram entries from the archive equal the folder walk (tested). Lookup latency is unchanged at this size (~3–8 ms, dominated by the WL fingerprint of the *proposal*, not by the scan).
* **Hypothesis**: an append-only file (one record per minimum: Ω, composition, fingerprint, input hash, status, provenance) replaces the pickled
  graph list, makes restarts O(1) and lets phase diagrams read minima without walking directories.
* **Baseline**: `current_status.pkl` + `opt_folder` walk.
* **Metrics**: checkpoint time and size vs. number of minima; restart time; lossless reproduction of `plot_phase_diagram_from_run` entries.
* **Minimum experiment**: synthetic 10⁵ minima; compare checkpoint cost; verify identical phase-diagram entries from archive vs. folder walk.

### P2.4 Profiling and optimization of candidate generation — first round done in 0.3.1
* **Result**: candidate generation was 95 % of a step (EMT relaxation 2 %). One `Add` proposal on the 206-atom ZnO/Cu example: 18.9 s → 0.79 s; `ClusterRotate` 2.5 s → 0.12 s; a 12-step seeded EMT run on a 48-atom Cu(111) slab: 55 s → 8.8 s with identical `fe`, `fe_min` and archive energies. Causes: a full neighbor list + Python loop per candidate in `check_contact` (84 %), `networkx.find_cycle` on every 3-atom combination, scalar double loop in `check_and_adjust`. All fixes are exact (proven against the old code on randomized inputs, kept as tests).
* **Second round (0.4.0)**: `lazy=True` on `Add`/`AddBi`/`Swap` draws one candidate and builds only that one (opt-in, different random stream, uniform over valid candidates — tested with chi-square against the full enumeration). 206-atom ZnO/Cu: `Add` 383/358/1289 ms → 35/40/38 ms; proposals fall from 69 % to 13 % of a 48-atom EMT step. `AddBi` pair enumeration additionally computes each site's reference position once instead of once per pair (exact).
* **Still open**: make `lazy` the default after a release of field use; apply the same idea to `Replace`/`Remove` (cheap already) and cache the surface graph across modifiers within a step. Earlier note: the profile was flat (thousands of small numpy calls in `get_normals`, `closest_periodic_image`, `cross`). The big remaining lever is that `print_movie=False` builds *all* ~200 candidate placements and then keeps one. Drawing the site first and building only that candidate (rejection-sampling on contact) is statistically equivalent but changes the random stream, so it needs an opt-in flag and a distribution test, not a silent change.
* **Hypothesis**: ≥50 % of non-calculator time sits in site detection, subgraph isomorphism in `Remove` and contact checks, and can be cut by caching
  the neighbor list/graph of the current structure across modifiers.
* **Baseline**: `cProfile` of 500 proposals per modifier on the ZnO/Cu example structure.
* **Metrics**: proposals/s per modifier; accepted-proposal rate unchanged.
* **Minimum experiment**: profile first, then cache `Sites.get_graph` per structure and re-measure.

## Phase 3 — Modern MLIP workflows

### P3.1 Foundation MLIPs through ASE
* **Hypothesis**: off-the-shelf universal MLIPs (MACE-MP, Orb, ...) rank adsorbate/oxide configurations well enough that the *search*
  (not the final energies) is unchanged versus DFT-quality ordering.
* **Baseline**: EMT/analytic search where ground truth is cheap; a published DFT-derived ranking for a small system.
* **Metrics**: rank correlation (Spearman) of Ω between MLIP and reference on the minima set; overlap of the top-10 minima; failed-relaxation rate.
* **Minimum experiment**: relax the 100 lowest minima of one existing run with two MLIPs and compare ordering; no new search needed.

### P3.2 Independent parallel walkers
* **Hypothesis**: N independent seeded walkers sharing nothing but a read-only archive reach the best Ω in ~1/N of the wall-clock with no loss of quality, because
  basin hopping is embarrassingly parallel across seeds.
* **Baseline**: one walker, N× the steps.
* **Metrics**: time-to-best, best Ω, duplicate-minimum rate across walkers.
* **Minimum experiment**: 8 processes, EMT system, separate directories and seeds, merge archives post hoc.

### P3.3 Multi-fidelity MLIP→DFT refinement
* **Hypothesis**: re-relaxing only minima within δ of the MLIP best with DFT recovers the DFT ranking at a fraction of the DFT calls.
* **Baseline**: DFT on all minima (or random subset of equal size).
* **Metrics**: DFT calls needed to recover the DFT-best structure; regret in Ω.
* **Minimum experiment**: replay with a cheap "DFT" (EMT) vs. a deliberately perturbed "MLIP" (EMT + smooth bias) to calibrate δ before any real DFT.

### P3.4 Calculator provenance and model uncertainty
* **Hypothesis**: recording the calculator identity/version in every `gg_status.json` and an ensemble spread per minimum identifies minima that
  are artefacts of model error.
* **Baseline**: no provenance, single model.
* **Metrics**: correlation between ensemble spread and |Ω_MLIP − Ω_ref|; fraction of top minima flagged.
* **Minimum experiment**: 3-model EMT-with-parameter-noise ensemble on a Cu(111) system with a known reference.

## Phase 4 — Original research

### P4.1 Adaptive modifier selection (multi-armed bandits) — implemented as experimental policies in 0.5.0; no improvement shown yet
* **Result (0.5.x)**: with the geometry-aware new-minimum reward UCB beats the x1.05 heuristic (see `docs/research/phase_a.md`, B2/B3); without geometry, and for Thompson/contextual variants, no significant difference; cost-aware reward significantly worse. Phase B continued (`docs/research/phase_b.md`): no effect on two lattice-gas systems with a known minimum (3x3, 4x4), EMT replicate -0.30 eV (p=0.07, not significant after correction); EXP3 and novelty-driven selection no better; default unchanged. Open: tolerance transfer, reward ablation on the lattice, site-level context, more seeds.
* **Hypothesis**: replacing the heuristic ×1.05 weight update by a bandit (Thompson sampling / EXP3) with reward = Ω improvement or novelty per calculator call
  reduces calls to reach the best Ω.
* **Baseline**: fixed uniform weights and the current `update_modifier_weights`.
* **Metrics**: calls to best Ω, entropy of modifier use, regret vs. best fixed mixture.
* **Minimum experiment**: Cu(111)+O/H EMT system with six modifiers, 20 seeds, three policies.

### P4.2 Context-aware structural transformations
* **Hypothesis**: conditioning the move (site type, local coordination, composition) on the current structure raises the acceptance of useful moves above
  context-free random placement.
* **Baseline**: context-free `Add`/`Remove`/`Replace`.
* **Metrics**: fraction of proposals that relax to a new minimum below the current Ω; calls per new low-Ω minimum.
* **Minimum experiment**: log (context, outcome) from Phase 1 runs, fit a simple classifier, use it to bias site choice in one modifier.

### P4.3 Novelty-driven exploration
* **Hypothesis**: biasing acceptance or restarts toward structures with novel descriptors (not only novel graphs) escapes funnels faster on rough landscapes.
* **Baseline**: Metropolis on Ω with graph-novelty pre-filter.
* **Metrics**: number of distinct basins found per call; time-to-best on a multi-funnel benchmark.
* **Minimum experiment**: Lennard-Jones cluster / lattice-gas toy with known funnels, SOAP (or simpler radial histograms) as novelty measure; SOAP is deliberately not a dependency before this is shown to help.

### P4.4 Shared structure discovery across chemical potentials
* **Hypothesis**: minima found at one (μ₁, μ₂) are good starting points at neighbouring μ, so one archive evaluated at many μ replaces separate searches.
* **Baseline**: independent GCBH run per μ grid point.
* **Metrics**: calls to recover the phase diagram (set of stable phases and boundaries) within 20 meV; calls per grid point.
* **Minimum experiment**: lattice-gas/EMT system with analytic phase boundaries (like `tests/test_phase_diagram.py`); compare recovered diagrams.

### P4.5 Adaptive surface phase diagram construction
* **Hypothesis**: refining the search where the lower envelope is uncertain (near boundaries, with competing candidates) reaches an accurate diagram with
  fewer calculations than a uniform μ grid.
* **Baseline**: uniform grid of searches.
* **Metrics**: boundary position error vs. calculator calls; number of missing stable phases.
* **Minimum experiment**: analytic-energy synthetic system (known boundaries) with a noisy "calculator"; active-learning loop over μ.
