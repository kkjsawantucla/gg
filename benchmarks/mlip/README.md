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
| EMT smoke results (`benchmarks/results/mlip_smoke/`) | **verified pipeline output**. EMT is not a valid model for these chemistries, so the numbers are not physical results |
| MACE calculators | **implemented, not executed here**: `torch` and `mace-torch` are not installed in the development container. The checkpoint was not downloaded and no MLIP smoke test was run |
| Modal runner | **implemented and tested with a mocked Modal**. No paid job was ever submitted |
| $5 pilot | **planned** (dry-run manifests committed). It needs your explicit authorization |
| Research campaign | **proposed only**. It is never run automatically |

## Layout

```
benchmarks/mlip/   calculators.py  systems.py  relaxation.py  placement.py  legacy_worker.py  sampling.py
                   global_search.py  descriptor_search.py  metrics.py  reporting.py  run.py  configs/{smoke,pilot,research}.yaml
benchmarks/cloud/  modal_runner.py  budget.py  manifest.py  aggregate.py
tests/test_mlip_benchmarks.py
```

## Calculators (`calculators.py`)

| name | `mace_mp(model=)` | license (per mace-torch 0.3.17) | notes |
|---|---|---|---|
| `mace-mp-0-small` | `small` | MIT | MPtrj bulk training |
| `mace-omat-0-small` | `small-omat-0` | ASL (academic) | OMat24 |
| `mace-mh-1` | `mh-1` | see ACEsuit/mace-foundations | multi-head. **`head` must be given** |
| `emt`, `lj` | | | offline test potentials |
| `generic` | `factory: "module:callable"` | | any ASE calculator |

Identifiers and URLs come from `mace/calculators/foundations_models.py` in mace-torch 0.3.17 (read from the wheel
source). MACE-MH-1 head names are stored inside the checkpoint and cannot be checked offline. If you give
mace-torch an unknown head, it silently falls back to the last head. `build()` instead compares the head with
`calc.available_heads` and raises on a mismatch. Before the pilot, run
`python -m benchmarks.mlip.run --list-heads mace-mh-1`, which prints the real heads, and fix `head:` in
`configs/pilot.yaml` / `research.yaml`. The configured value `omat_pbe` is **unverified**.

Options: `device: cpu|cuda`, `dtype: float32|float64`, `threads`, `cache_dir`. `cache_dir` sets `XDG_CACHE_HOME`,
which is where mace-torch caches checkpoints, and is a Modal Volume in the cloud. Provenance records the
checkpoint path, its SHA-256, the URL, license, heads and the mace/torch/CUDA versions. A model is loaded once per
process. `CountingCalculator` counts every actual calculator execution, so force-evaluation budgets are exact rather
than inferred from optimizer steps. `mlip_descriptor()` returns frozen MACE invariant features (inference only).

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

DFS is measurably biased and about 3× cheaper. Whether the bias changes downstream energy distributions has not
been tested yet; that is a pilot/research item (compare `uniform` vs `dfs` rows of the placement table with an MLIP).

## Global search (`global_search.py`) and descriptor ablation (`descriptor_search.py`)

Every method gets the same start structure, calculator, relaxation settings, μ and budget. The budget counts actual
calculator executions and includes the initial relaxation. Results are compared on a common grid at or below the
budget.

| method | available | what it is |
|---|---|---|
| conventional_bh | yes | Gcbh + rattle of all free atoms; **fixed composition** |
| grammar_gcbh / _ucb / _thompson | yes | the system's declarative transformations; heuristic / UCB / Thompson |
| network_explore | yes | `gg.explore.Explorer`, grand-potential best-first |
| population | yes | `gg.population`, 2 walkers, shared visited filter |
| descriptor_novelty | yes | `novelty_eps` + sorted-distance descriptor |
| legacy_gcbh | **no** | 0.8.0 run harness not ported; not substituted |
| stochastic_walk | **no** | no separate walker in gg 0.9.0 |
| mlip_local_descriptor, activation_memory | **no** | not implemented in gg 0.9.0 |

* Unavailable methods appear in the report as "not run", with the reason.
* For free single-element clusters the grammar set is two rattles, because `cluster_translate`/`cluster_rotate`
  apply to supported clusters. On cu13/cu38, grammar GCBH therefore differs from conventional BH only in move sizes.
* Every run reports two bests: best Ω over all converged minima, and best Ω over *physically valid* minima (one
  connected bond graph).
* Descriptor ablation arms are random, bandit, novelty and bandit+descriptor.
* Every replicate has a fresh directory and network database, so no information leaks between replicates. A
  cross-replicate persistent-memory arm is deliberately excluded from the paired comparison.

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
python -m benchmarks.mlip.run --campaign pilot --device cpu       # local MLIP run (needs pip install -e '.[mlip]')
```

* Jobs are content-hashed. Re-running skips completed jobs (`DONE` marker) and leaves failed ones alone unless you
  pass `--retry-failed`.
* Each job directory holds `job.json`, `result.json`, `relaxed_<method>.extxyz` and its own `network.sqlite`.
* The campaign directory holds `metrics.json`, `results.csv`, `curves.json`, `failed_jobs.json`, `provenance.json`,
  `report.md`, `plots/` and, for cloud runs, `manifest_*.json`.
* Large per-job artifacts are git-ignored.

## The $5 pilot: how to authorize and run it

Nothing below has been executed. The default budget is $0 and every paid path refuses without the steps below.

1. Install and log in: `pip install -e '.[mlip,cloud]'`, then `modal token new`.
   * The app uses only its own names: app `gg-mlip-bench`, volumes `gg-mlip-bench-models` and
     `gg-mlip-bench-results`.
   * It never deploys, schedules or keeps containers warm: `min_containers=0`, `scaledown_window=60 s`,
     `max_containers=4`, timeout 3600 s, at most 1 retry.
2. Set a hard workspace spending limit in the Modal dashboard. The application-level ledger estimates spending but
   **cannot guarantee an exact provider-side ceiling**: start-up time, billing granularity and price changes all
   affect the real bill.
3. Check the rates in `benchmarks/cloud/budget.py` (`DEFAULT_RATES`, approximate list prices) against
   https://modal.com/pricing.
4. Verify the MH-1 heads locally (`--list-heads mace-mh-1`) if you will use MH-1.
5. Calibration dry run, then execution:
   ```bash
   modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage calibration --max-budget-usd 5 --dry-run
   modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage calibration --max-budget-usd 5 --execute --confirm <hash>
   ```
   The committed `benchmarks/results/mlip_pilot/manifest_calibration.json` plans 4 jobs (2 CPU, 2 L4) in 2 batches:
   * estimated **$0.31**;
   * reserved **$0.61**, including one paid retry;
   * based on deliberately pessimistic assumed throughput (0.5 s/eval CPU, 0.08 s/eval L4).
6. Aggregate locally: `python -m benchmarks.cloud.modal_runner --campaign pilot --aggregate`. Results come back in
   the call return values. Relaxed structures and networks stay in the `gg-mlip-bench-results` volume; fetch them
   with `modal volume get`.
7. Main stage, sized from the **measured** throughput (`metrics.json` → `throughput`, ×1.5 safety factor):
   ```bash
   modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage main --max-budget-usd 5 --dry-run
   modal run benchmarks/cloud/modal_runner.py --campaign pilot --stage main --max-budget-usd 5 --execute --confirm <hash>
   ```
   * The ledger subtracts calibration spending from the $5.
   * Trailing batches (later seeds) are dropped until the plan fits.
   * The committed pre-calibration `manifest_main.json` (assumed throughput) reserves $4.93 for 7 of 13 batches.
     Real sizing happens after calibration.
8. Cancel with `modal run benchmarks/cloud/modal_runner.py --campaign pilot --cancel`. Cancelled and failed batches
   are charged conservatively, at the full reservation when the runtime is unknown. Enter provider-billed spend by
   hand in `ledger.json` (`provider_billed_usd`); it is kept separate from estimates.

`--confirm` must equal the hash of the exact plan printed by the dry run. Any change to the plan changes the hash.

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
* conventional_bh is fixed-composition. On variable-composition systems it cannot change coverage, so its Ω is not
  directly comparable.
* The smoke search budget (150 force evaluations, 2 seeds) is far too small for conclusions about efficiency.

**Infrastructure**
* Cost estimates use list rates and measured runtime.
* Container start-up is a constant (90 s).
* Remote structures are not downloaded automatically.
* Population runs use one process per worker (one model load).
