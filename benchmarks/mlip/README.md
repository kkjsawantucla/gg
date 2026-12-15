# MLIP benchmarks for gg 0.9.0: methodology, usage, cloud pilot

This directory benchmarks gg's molecular placement and graph-transformation search on potential energy surfaces
from pretrained machine-learning interatomic potentials (MLIPs). It does not train models or change their weights.
Cloud execution (`benchmarks/cloud/`) is separate from the `gg` package and is off by default.

The question is whether gg's graph moves, multi-anchor placement and network-guided exploration find physically
meaningful low-energy structures for fewer force evaluations than conventional basin hopping and legacy placement.
Running gg with MACE is a means to that, not the goal.

## Status at a glance

| | Status |
|---|---|
| Framework, offline tests, CI smoke campaign | **implemented, verified** (EMT, CPU) |
| Sampling-bias result (DFS vs uniform, CO3 tridentate) | **verified**: geometry only, no calculator involved |
| EMT smoke results (`benchmarks/results/mlip_smoke/`) | **verified pipeline output**. EMT is not a valid model for these chemistries |
| MACE on CPU (MP-0 small, OMAT-0 small, MH-1 `oc20_usemppbe`) | **verified** in the development container: checkpoints downloaded from upstream, SHA-256 pinned, energy/forces/finite differences/relaxation/descriptors pass (`benchmarks/results/mace_compat/`). Not yet run on a GitHub runner |
| Durable ledger, manifests, orchestration | **implemented, tested offline** (in-memory/file stores, mocked Modal). The Modal Dict store and Modal SDK calls are **not** exercised against Modal |
| GitHub workflows | **written, linted** (actionlint + shellcheck, zizmor). Not yet run on GitHub |
| $5 pilot | **planned**; nothing paid was ever submitted. Procedure: `benchmarks/cloud/OPERATIONS.md` |
| Research campaign | **proposed only**, cap $0 |

## Layout

```
benchmarks/mlip/   calculators.py  systems.py  relaxation.py  placement.py  legacy_worker.py  sampling.py
                   global_search.py  descriptor_search.py  metrics.py  reporting.py  run.py  configs/{smoke,pilot,research}.yaml
                   diagnostics.py  mace_compat.py
benchmarks/cloud/  lifecycle.py (dry-run/run/resume)  orchestrate.py  budget.py (estimates + ledger)  manifest.py  gha.py
                   modal_app.py  worker.py  gha.py  aggregate.py  modal_runner.py (deprecated shim)  OPERATIONS.md
benchmarks/requirements/  offline.txt  orchestrator.txt  mace.txt  modal-worker.txt
tests/test_mlip_benchmarks.py  tests/test_bench_cloud.py
```

## Calculators (`calculators.py`)

| name | `mace_mp(model=)` | license (per mace-torch 0.3.17) | notes |
|---|---|---|---|
| `mace-mp-0-small` | `small` | MIT (redistributable) | MPtrj bulk training; sha256 `2ddb079c…` |
| `mace-omat-0-small` | `small-omat-0` | ASL (academic, no redistribution) | OMat24; sha256 `0abfde07…` |
| `mace-mh-1` | `mh-1` | ASL (mace-foundations model table) | multi-head, **`head` must be given**; sha256 `a522eb7f…` |
| `emt`, `lj` | | | offline test potentials |
| `generic` | `factory: "module:callable"` | | any ASE calculator |

Identifiers and URLs come from `mace/calculators/foundations_models.py` in mace-torch 0.3.17 and were confirmed by
downloading each checkpoint (`python -m benchmarks.mlip.mace_compat`). MACE-MH-1 heads, read from the checkpoint:
`matpes_r2scan, mp_pbe_refit_add, spice_wB97M, oc20_usemppbe, omol, omat_pbe`. `oc20_usemppbe` is the head
whose training data (OC20: adsorbates on surfaces) covers OH/formate on Cu, so it is the configured MH-1 head;
`omat_pbe` (bulk) was the previous, unverified choice. Its accuracy for these adsorbates is not validated here. mace-torch silently falls back to the last head on an unknown name; `build()` raises.
Checkpoints are verified against the pinned SHA-256 before use.

**Compatibility finding.** mace-torch 0.3.17 compares `atoms.info` with `!=` in `check_state`; gg structures carry
array-valued `info` entries, so every MACE call on a gg-generated structure raised `ValueError`. `CountingCalculator`
now passes only scalar `info` entries to the model.

**Scientific appropriateness.** MP-0 and OMAT-0 are trained on bulk crystals: adequate for pipeline and throughput
calibration, not for quantitative adsorption energies. MH-1 with the OC20 head is the first candidate for the
chemistry; none is validated against DFT here.

Options: `device: cpu|cuda`, `dtype: float32|float64`, `threads`, `cache_dir`. `cache_dir` sets `XDG_CACHE_HOME`,
which is where mace-torch caches checkpoints, and is a Modal Volume in the cloud. Provenance records the
checkpoint path, its SHA-256, the URL, license, heads and the mace/torch/CUDA versions. A model is loaded once per
process.

**Force-evaluation accounting (audited).** `CountingCalculator` instruments the inner model's `calculate`, so it
counts *model executions*, not ASE property requests: a property served from the model's cache is not counted, a
separate stress pass is (`extra_passes`). Counts are split by category (`initial`, `proposal`, `relaxation`, ...),
plus `failed` (exception or non-finite output) and `repeat_geometry` (an identical geometry evaluated again). Search
trajectories additionally attribute executions to the initial relaxation and to accepted, rejected and failed
steps. A strict `limit` raises `ForceBudgetExhausted` *before* a model execution beyond the budget, so searches
never overshoot (`overshoot` is reported and tested to be 0); the unfinished relaxation is discarded. Descriptor
extraction (`mlip_descriptor`) is a separate model pass counted in `DESCRIPTOR_CALLS`, outside the budget.
Reference energies for chemical potentials use a separate calculator instance and are not part of search budgets.

## Benchmark systems (`systems.py`)

`SYSTEMS[name].document()` gives geometry, cell, periodicity, fixed atoms, composition, transformations,
chemical-potential references and MLIP notes. All systems have 13–38 atoms.

| system | objective | atoms | constraints | MLIP status |
|---|---|---|---|---|
| cu13, cu38 | fixed-composition GO | 13 / 38 | none | supported (clusters are extrapolation) |
| cuau38 | swap moves | 38 | none | supported, small mixing energies |
| o-cu111 | O adsorption/removal/diffusion | 28 | bottom 2 layers fixed | supported |
| oh-cu111 | monodentate | 27 + OH | bottom 2 layers | limited |
| formate-cu111 | bidentate | 27 + HCOO | bottom 2 layers | limited |
| co3-mgo100 | multidentate | 24 + CO3 | bottom layer | limited; **tridentate infeasible**, see below |
| znoh-cu111 | anchor exchange (Zn/O down) | 27 + ZnOH | bottom 2 layers | limited |
| znox-cu111 | variable-composition reconstruction | 33 | bottom 2 layers | limited |
| sio4-silica | irregular multidentate | 24 + SiO4 | bottom 1.5 Å | **unsupported**: rattled crystal, not melt-quenched |

Measured findings that changed the plan:
* CO3 on MgO(100) has no valid tridentate placement on Mg tops: O–O is 2.2 Å and Mg–Mg is 2.98 Å.
  Explicit anchors (C on a lattice O, two O on Mg) also find none at pair tolerance 0.3–0.5.
* SiO4 on the quasi-amorphous slab has no tridentate placement within a 1.0 Å residual.
* Both systems therefore use bidentate placement, and this is stated in their records.

**Chemical potentials.** Ω = E − Σᵢ μᵢNᵢ with μᵢ = E_ref,i + Δμᵢ:
* E_ref is computed with the **same calculator**. For O and H it is ½E(O₂) and ½E(H₂), relaxed.
* For C, μ_C = E(CO₂) − 2μ_O,ref.
* For Zn, Si and Mg it is the bulk energy per atom (`ase.build.bulk`, unrelaxed cell).
* Δμ comes from `System.dmu`.
* Ω values are comparable only within one system, one calculator and one set of references. Fixed-composition
  systems use Ω = E.

## Placement benchmark (`placement.py`)

There are six generators:
* `legacy`: gg 0.8.0 `Add`/`AddBi` at commit `3d38e6a`. It runs in a subprocess against a `git archive` export of
  that commit; the current package is unchanged and has no compatibility layer.
* `rigid` and `flexible`: `FragmentPlacer`.
* `uniform` and `dfs`: assignment sampling.
* `random_geometric`: random pose, accepted under the same contact rule and only if every anchor is within bonding
  distance.

For each candidate the benchmark runs a single point and then a BFGS relaxation and records:
* E₀ and F_max;
* status and force evaluations;
* final Ω, anchor coordination, connectivity preservation, mode change, desorption and dissociation;
* the minimum id.

Kinds of rejection are kept separate:
* geometric rejections inside the generator;
* invalid generated structures (contact ratio < 0.5);
* `numerical_failure`, `unconverged` and `exploded`, from relaxation;
* physical outcomes (dissociated, desorbed, mode change), which are results, not failures.

Generation timing is reported three ways: cold first sample (empty cache), cached first sample, and batch
throughput. The legacy cold time includes interpreter start-up.

## Sampling bias (`sampling.py`)

* The reference support is `FragmentPlacer.enumerate()`, reduced by translation and automorphism (`Placement.key`).
* Uniform and DFS samples are mapped to the same keys.
* Reported per sampler: coverage, entropy/max, TV, KL, χ² p, a Monte-Carlo TV noise floor (95 %), seconds per sample
  and nodes per sample.

These are proposal distributions of an optimization heuristic. **No detailed-balance or equilibrium claim is made**
for the samplers or for GCBH.

Verified result (smoke, 300 samples, 18 reduced CO3-tridentate assignments on Cu(111) 3×3):

| sampler | TV vs uniform | TV noise floor | χ² p | time per sample |
|---|---|---|---|---|
| uniform | 0.079 | 0.122 | 0.84 | 6.9 ms (387 nodes) |
| randomized DFS | 0.278 | 0.122 | <0.001 | 2.3 ms (31 nodes) |

DFS is measurably biased (TV above the noise floor, χ² p < 0.001) and about 3× cheaper per sample. For the uniform
sampler, "no bias detected" at 300 samples is **not** proof of exact uniformity. Sampling efficiency and the
downstream effect are reported separately: when a placement campaign includes both `uniform` and `dfs`, the report
compares their relaxed-Ω distributions (two-sample KS; a large p means no difference detected, not equality).

## Global search (`global_search.py`) and descriptor ablation (`descriptor_search.py`)

Two ensembles, never ranked against each other:

| method | ensemble | what it is |
|---|---|---|
| conventional_bh | fixed composition | Gcbh + rattle of all free atoms, no graph filter (baseline) |
| graph_fixed / graph_fixed_ucb | fixed composition | composition-preserving graph moves: fragment re-placement (desorb+adsorb composite) + rattle |
| random_gcbh | grand canonical | baseline: random geometric insertion / random deletion of a whole fragment + rattle, no graph filter |
| grammar_gcbh / _ucb / _thompson | grand canonical | declarative adsorb/desorb/rattle; heuristic / UCB / Thompson |
| network_explore, population, descriptor_novelty | grand canonical | as before |
| legacy_gcbh, stochastic_walk, mlip_local_descriptor, activation_memory | — | **not available** in gg 0.9.0; listed, never substituted |

* A **block** is one system and seed with an identical start structure, paired random streams, the same checkpoint,
  relaxation settings and force-evaluation budget, for every method of the ensemble. Fixed-composition blocks on
  adsorbate systems start from one fragment placed by the seeded rigid placer.
* Planning keeps or drops whole blocks (whole seeds) to fit a budget and refuses if fewer than `min_seeds` fit.
  Aggregation compares methods only over **complete** blocks and lists excluded ones; paired differences against the
  ensemble baseline come with bootstrap CIs and, from 6 pairs, a Wilcoxon signed-rank p-value.
* Budgets are strict (see accounting); only **converged** minima count (optimizer verdict, and the stored final fmax
  when available).
* **Physical diagnostics** (`diagnostics.py`, configurable per system via `System.diagnostics`): `converged`,
  `unconverged`, `numerical_instability`, `fragment_dissociation`, `desorption`, `substrate_reconstruction`,
  `questionable`. Reconstruction and dissociation tests are permutation invariant. Only classes in the system's
  `invalid` policy (default: numerical instability) exclude a minimum from "best valid Ω"; dissociation, desorption
  and reconstruction are reported, not discarded.
* Descriptor ablation arms (random, bandit, novelty, bandit+descriptor) run in the grand-canonical ensemble.

**Deduplication.**
* Minima: same formula, |ΔE| ≤ 0.01 eV **and** sorted-distance descriptor distance ≤ 0.3 Å.
* Graphs: equal element-labelled bond graphs (1.2 × covalent radii).
* Anchor assignments are proposal identities and are never counted as minima.

**Statistics.**
* Medians across seeds with 95 % bootstrap CIs, plus IQR bands on the curves.
* Wilson intervals for rates.
* Seeds are paired: seed *k* gives the same start structure for every method.

## Running

```bash
python -m benchmarks.mlip.run --campaign smoke --device cpu       # ~25 s, EMT, writes benchmarks/results/mlip_smoke/
python -m benchmarks.mlip.run --campaign smoke --list             # job ids and state
python -m benchmarks.mlip.run --campaign smoke --aggregate        # re-merge + report, no compute
python -m benchmarks.mlip.mace_compat --model mace-mp-0-small      # Stage 0 locally (pip install -r benchmarks/requirements/mace.txt)
python -m benchmarks.cloud dry-run --stage full --budget-usd 3      # offline plan + cost estimate, no credentials
```

* Jobs are content-hashed. Re-running skips completed jobs (`DONE` marker) and leaves failed ones alone unless you
  pass `--retry-failed`.
* Each job directory holds `job.json`, `result.json`, `relaxed_<method>.extxyz` and its own `network.sqlite`.
* The campaign directory holds `metrics.json`, `results.csv`, `curves.json`, `failed_jobs.json`, `provenance.json`,
  `report.md`, `plots/` and, for cloud runs, `manifest_*.json`.
* Large per-job artifacts are git-ignored.

## The $5 pilot

Run entirely from GitHub Actions: **Actions → gg — Run Benchmark → Run workflow** (operation `run`, stage `full`,
a budget). Calibration, placement and search then run automatically in order; results, figures and the
expenditure summary arrive as the run's summary and artifacts. See `benchmarks/cloud/OPERATIONS.md` for one-time
configuration, the expenditure model, emergency control and the security review.

| stage | objective | allocation | where |
|---|---|---:|---|
| 0 | MACE CPU compatibility | $0 Modal | *gg — MACE CPU compatibility* workflow (GitHub CPU runner) |
| 1 | GPU compatibility + throughput calibration (formate & OH on Cu(111), 10 structures each) | $0.50 | Modal L4 |
| 2 | Placement: legacy AddBi, rigid, flexible, random geometric; formate/Cu(111) + OH control | $2.00 | Modal, sized from measured throughput, ≥2 paired seeds |
| 3 | Matched-budget search: conventional BH vs graph_fixed; random GCBH vs grammar GCBH (formate/Cu(111)) | $1.50 | Modal, sized from measured throughput, ≥2 paired seeds |
| reserve | failures, retries, extra validation | $1.00 | campaign cap $5.00 |

Dry-run manifests: `benchmarks/results/mlip_pilot/` (calibration is executable as planned at its commit; stage 2/3
files are **illustrative**, made with a hypothetical throughput, because real sizing requires the calibration).

## Known limitations

**Scientific**
* EMT smoke numbers are not physical. EMT stretches O–H to about 1.21 Å, beyond the 1.2×covalent bond cutoff, so
  nearly every OH and HCOO is flagged "dissociated". This is an EMT artifact, which is why the criterion is reported
  rather than tuned.
* Universal MLIPs are unvalidated for these adsorbates. The `mlip_status` per system says so; there is no DFT
  cross-check.
* Lattice constants are fixed (Cu 3.61 Å, MgO 4.21 Å) instead of each model's own equilibrium values.
* Bulk Zn/Si references are unrelaxed.
* Legacy GCBH, stochastic walking, MLIP local-descriptor proposals and activation memory are not available. The
  descriptor ablation uses existing structure descriptors only.
* Fixed-composition and grand-canonical searches are separate comparisons (see above).
* The smoke search budget (150 force evaluations, 2 seeds) is far too small for conclusions about efficiency.

**Infrastructure**
* Cost estimates use list rates and measured runtime.
* Container start-up is a constant (90 s).
* Population runs use one process per worker (one model load).
* Rates are list-price approximations; image builds and idle scale-down are not modelled (see OPERATIONS.md).
