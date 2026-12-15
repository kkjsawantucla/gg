# gg MLIP benchmarks on Modal: operations, security and expenditure control

GitHub Actions is the control interface. Nothing paid runs on a laptop, from a pull request, or automatically.

```
Bench 0: MACE CPU compatibility   (GitHub CPU runner, $0 Modal, no credentials)
Bench 1: plan (no cost)           (GitHub runner, no credentials)   -> manifest + estimate + plan hash (artifact)
Bench 2: execute (paid)           (main only, environment `modal-research`, reviewers) -> ledger admission -> Modal
Bench 3: retrieve results         (environment `modal-research`, starts no compute)    -> report artifact
Bench 4: cancel / reconcile       (environment `modal-research`, starts no compute)
CI                                (every push / PR, incl. forks: offline tests, EMT smoke, mocked Modal; no secrets)
```

## 1. One-time manual configuration

Nothing below can be done from repository files; do it in the web UIs. Never paste tokens into issues, PRs,
commits or chat.

### Modal

1. **Environment.** Modal dashboard → *Settings → Environments* → create `gg-research`. Do not reuse an existing
   environment (the AxiomMatter apps, volumes and secrets live elsewhere and are never touched by this code).
2. **Spending limit (hard backstop).** *Settings → Usage & Billing*: set a workspace spending limit / alert at or
   slightly above the pilot cap (e.g. $6). The application ledger is an *estimate*; this limit is the only hard
   provider-side ceiling.
3. **Service user and token.** *Settings → Service users* (or *Members → Service users*, depending on the plan):
   create a dedicated service user, e.g. `gg-github-actions`, and create a token for it. If your plan supports
   environment-scoped permissions, grant it access to `gg-research` only. **Unverified here:** whether your Modal
   plan offers service users and per-environment restriction; if it does not, the token has workspace-wide access and
   isolation relies on (a) this code using only `--env gg-research` and the `gg-mlip-bench*` names and (b) the GitHub
   environment's required reviewers. Prefer a separate Modal workspace for research in that case.
4. Nothing else by hand. The benchmark's storage is provisioned by the explicit initialization stage (section 1a);
   no code path creates storage implicitly (`create_if_missing` is never used). The token must be allowed to list,
   create and read/write Volumes and Dicts **in `gg-research`**; nothing in any other environment (e.g. `main`) is
   listed, created or modified: the code refuses any environment other than `gg-research`.

### GitHub (repository settings)

1. **Environment** *Settings → Environments → New environment* `modal-research`:
   * *Deployment branches and tags*: **Selected branches → `main` only**.
   * *Required reviewers*: yourself (and optionally a second maintainer); enable *Prevent self-review* if a second
     reviewer exists. Every execute / retrieve / cancel run then waits for an explicit approval click.
   * *Environment secrets*: `MODAL_TOKEN_ID` and `MODAL_TOKEN_SECRET` from step Modal-3. Do **not** create them as
     repository or organization secrets.
2. **Branch protection / ruleset for `main`**: require pull requests and the `CI` check; block force pushes and
   deletion. This is what makes "runs from main" mean "runs reviewed code".
3. **Actions settings** (*Settings → Actions → General*):
   * *Workflow permissions*: **Read repository contents** (default token read-only); do not allow Actions to create
     or approve pull requests.
   * *Fork pull request workflows*: **Require approval for all external contributors** (fork runs never get
     secrets anyway, but this also avoids burning runner minutes).
   * Optionally *Allow only actions from GitHub and select non-GitHub actions*; every action used here is an
     official `actions/*` action pinned to a commit SHA.
4. **Artifacts are public** in a public repository. They contain manifests, reports, structures, ledger events
   (no credentials; every upload step runs `benchmarks.cloud.gha scan` first, which fails on credential values,
   token patterns or checkpoint files).

## 1a. Modal resource initialization

| resource (environment `gg-research`) | kind | role | if missing |
|---|---|---|---|
| `gg-mlip-bench-results` | Volume | **history**: results, invocation markers, ledger snapshots, `/init/<campaign>.json` | before the campaign began: created by init; afterwards: **refused** (`results_lost`) |
| `gg-mlip-bench-models` | Volume | checkpoint cache | re-created by init at any time |
| `gg-mlip-bench-ledger-<campaign>` | Dict | **expenditure ledger** (`ev:*` events, `meta:init`) | before the campaign began: created by init; afterwards: **refused** (`ledger_lost`) |
| app `gg-mlip-bench` | deployment | workers | deployed by Bench 2 after init and preflight; the app only *attaches* to the Volumes |

*Initialization* (`python -m benchmarks.cloud.orchestrate init`) is idempotent. It runs automatically as the step
**"Initialize Modal resources"** of *Bench 2: execute*, i.e. only inside the reviewer-gated `modal-research`
environment, after the plan was verified and before preflight and deployment. It can also be run on its own with
*Bench 4* action `initialize`. It creates only missing resources (`objects.create(..., allow_existing=True)`, safe
when two runs race), writes one random `init_id` into the ledger (atomic insert-if-absent, so concurrent runs
converge on one id) and into the init marker on the results Volume, and then re-checks that everything is consistent.

States reported by *Bench 4* action `resources` (read-only):

| state | meaning | what happens / what to do |
|---|---|---|
| `fresh` | nothing exists, no evidence of a campaign anywhere | init creates everything |
| `partial` | an earlier init stopped half-way; no expenditure event or snapshot exists | init completes it (adopting an existing `init_id`) |
| `cache_missing` | only the checkpoint cache is gone | init re-creates it (checkpoints are downloaded again, SHA-256 verified) |
| `ready` | present and consistent | preflight passes |
| `ledger_lost` | the campaign began (init marker, snapshot, or ledger events in trusted GitHub artifacts) but the ledger Dict is missing, empty, shorter than its snapshot or carries another `init_id` | init and every paid step **refuse**. Run *Bench 4* `restore-ledger` (confirm `RESTORE`): events are re-inserted from the Volume snapshot or, if the Volume is gone too, from the largest ledger in trusted artifacts |
| `results_lost` | the ledger has history but the results Volume or its init marker is gone | **refused**. Results and snapshots cannot be re-created. *Bench 4* `acknowledge-results-loss` (confirm `ACKNOWLEDGE`) creates a new empty results Volume marked `results_recreated`; the ledger is kept |

**Evidence outside Modal.** Every Modal-touching workflow uploads `ledger_events.json` as an artifact. Bench 2 and
Bench 4 read the newest benchmark artifacts (only those of `workflow_dispatch` runs of the benchmark workflows on
`main` in this repository; fork pull-request artifacts are ignored) before initializing. If those show expenditure
history while Modal holds nothing, the state is `ledger_lost`, not `fresh`. Limitation: artifacts expire after 90
days; after that, loss of *all* Modal storage is indistinguishable from a fresh environment.

**Errors.** A missing environment, missing resources and missing permissions produce messages naming the
environment, the resource and the fix (create `gg-research`, run initialization, check the service-user token).
Preflight (`orchestrate preflight`) and retrieval never create anything: they stop with
`Modal resources not ready: <state> (<reason>); <what to do>` (exit code 5).

**First execution failure, Dec 2026.** Preflight read the results Volume before anything had created it. Only
`modal deploy` created Volumes then, and deployment ran after preflight. It failed with `NotFoundError: Volume
'gg-mlip-bench-results' not found in environment 'gg-research'`. Fixed by the explicit initialization stage above.
Nothing had been admitted or submitted, so no expenditure occurred and no ledger existed. The next Bench 2 run
initializes the environment as `fresh`.

**Worker start-up loop, Dec 2026.** After the first deployment every worker container failed in Modal's "runtime
initialization" within about a second and printed no logs. Modal kept starting new containers for the queued
calls. The image set `PYTHONPATH=/root/src`, replacing the import path the Modal runtime relies on. Fixes:
* The image no longer sets `PYTHONPATH`. Code ships with `Image.add_local_python_source("gg", "benchmarks")`, and a
  test forbids the override.
* Bench 2 runs an **image smoke check** after deploying and before submitting any batch. The check is one GPU call
  with no retries and a 600 s timeout. It imports gg/torch/MACE, loads the checkpoint (SHA-256 checked) and computes
  one energy. If no result arrives within 8 minutes the call is **cancelled** and nothing is submitted. It runs once
  per (commit, GPU, model) and is charged to the campaign cap (it uses its own run budget, so the stage budget is
  untouched).
* To stop a loop that is already running: Modal dashboard → `gg-research` → `gg-mlip-bench` → **Stop app**, then
  *Bench 4* `cancel` so the ledger records the cancellation. Preflight refuses new work while attempts from an older
  commit are outstanding.

## 2. Launching the first experiment (all in the GitHub web UI)

0. **Stage 0 (free).** *Actions → "Bench 0: MACE CPU compatibility" → Run workflow* (`main`, model
   `mace-mp-0-small`, head `none`). Then again with `mace-mh-1` / `oc20_usemppbe`. Check the job summary: all
   required checks PASS, checkpoint SHA-256 equals the pinned value.
1. **Plan calibration.** *Actions → "Bench 1: plan (no cost)"*: stage `calibration`, model `mace-mp-0-small`,
   head `none`, GPU `L4`, precision `float32`, budget `0.50`, n_seeds `1`, calibration_run_id empty.
   The job summary shows the batches, estimated and reserved cost and the **plan hash**. Nothing was contacted.
2. **Execute calibration.** *Actions → "Bench 2: execute (paid)" → Run workflow* on `main`: plan run id (the number
   in the plan run's URL), the plan hash, budget `0.50`, confirm `EXECUTE`. Approve the `modal-research` deployment
   when prompted. The job verifies and re-generates the plan, **initializes the Modal resources** (first run:
   creates the two Volumes and the ledger Dict; later runs: no-op, or refusal on storage loss), runs preflight,
   deploys the scale-to-zero app, admits each batch in the durable ledger and spawns it, then exits (work continues
   on Modal). Optional: run *Bench 4* action `resources` first to see the state without changing anything.
3. **Retrieve.** After ~15–30 min: *"Bench 3: retrieve results"* with the same plan run id. Re-run until the
   summary shows all batches completed. The artifact `bench-results-<run>` holds the report and `throughput.json`.
4. **Plan stage 2 (placement)** with budget ≤ `2.00` and `calibration_run_id` = the retrieve run's id. Sizing now
   uses the measured GPU throughput. If even two complete paired seeds do not fit, planning **refuses** and prints
   the minimum expenditure. Then execute and retrieve as in 2–3.
5. **Stage 3 (search)** likewise with budget ≤ `1.50` (`search_budget` optional).
6. After the month closes, enter the real cost: *"Bench 4"* → `record-billing`, `usd` from the Modal usage page,
   `period` e.g. `2026-12`. Reports then show verified billing next to the estimates.

To stop work: *"Bench 4"* → `cancel` (all outstanding, or one attempt id). Cancelled attempts keep their full
reservation until verified billing is entered (a cancelled call may already have consumed time).

## 3. Expenditure accounting

* **Estimated** (plan), **reserved** (held before submission: step-limit runtime + start-up + model load, × (1 +
  retries), timeouts at the full limit) and **verified** (manually entered provider billing) are reported separately.
* Every attempt is a separate, append-only record. A retry of a failed batch is a new attempt and needs
  `--retry-failed`; the failed attempt's charge stays in the cumulative total.
* Every provider-side invocation (each Modal retry) writes a uniquely named marker on the results volume at start and
  end; reconciliation turns markers into ledger events. Completed attempts are charged from observed invocations
  (unknown runtimes at the timeout); failed and cancelled attempts keep the full reservation because invocations
  that crash before writing a marker are invisible.
* A submission that raises is **ambiguous**: the reservation is kept and the batch cannot be resubmitted. Bench 4
  `release-ambiguous` (confirm `RELEASE`) releases it only if no worker marker appeared within 2 h.
* Caps: per-run authorized budget (workflow input), per-stage allocation (`configs/pilot.yaml`), campaign cap ($5,
  cumulative over all stages, failures, retries and cancellations), and the Modal workspace limit.
* **No exact financial guarantee** is claimed: rates are list-price approximations (`budget.DEFAULT_RATES`, verify at
  modal.com/pricing), image builds and idle scale-down seconds are not modelled.

### Durable ledger: design decision

Requirements: atomic admission across ephemeral runners, append-only history, cross-workflow duplicate prevention,
fail-closed behaviour, minimal infrastructure. Chosen: an **append-only event log in a Modal Dict** with optimistic
concurrency. Each event claims sequence slot `n` with `Dict.put(key, value, skip_if_exists=True)`, a server-side
atomic insert-if-absent; a writer that loses the race re-reads, re-checks its invariant (budget, duplicates) and
retries. No locks, no lease expiry, no read-modify-write of a shared document. It uses the Modal token the execution
workflow already holds, in the same `gg-research` environment.

Rejected: a Modal **Volume** file (concurrent commits are last-writer-wins, not transactional); the GitHub
repository or artifacts (not transactional, and would need write tokens); an external database (new credentials
and infrastructure for a $5 pilot). Risk: Modal Dict entries can expire after long inactivity. Mitigations: every
Modal-touching workflow writes a full snapshot to the results volume and as an artifact; if the Dict holds fewer
events than the newest snapshot, the store raises and admission fails closed (restore with
`benchmarks.cloud.ledger_store.restore`). GitHub `concurrency: modal-ledger-pilot` additionally serializes
execute/retrieve/cancel runs; the ledger does not rely on it.

## 4. Security review of the workflows

| workflow | trigger | secrets | token permissions | notes |
|---|---|---|---|---|
| `ci.yml` | push to main, pull_request (forks) | none | contents: read | no environment; can never reach Modal |
| `mlip-cpu-smoke.yml` | workflow_dispatch | none | contents: read | downloads the checkpoint from upstream; SHA-256 pinned; never uploads it |
| `bench-plan.yml` | workflow_dispatch, main only | none | contents, actions: read | calibration artifact accepted only from a successful dispatch of bench-retrieve.yml on main in this repo; parsed as JSON |
| `bench-execute.yml` | workflow_dispatch, main only | env `modal-research` | contents, actions: read | plan artifact accepted only from bench-plan.yml dispatch on main **at the same commit**; plan re-generated from the checkout and hash-compared; budget, `EXECUTE` confirmation, reviewers |
| `bench-retrieve.yml` | workflow_dispatch, main only | env `modal-research` | contents, actions: read | checks out the manifest's commit only if it is an ancestor of main |
| `bench-cancel.yml` | workflow_dispatch, main only | env `modal-research` | contents, actions: read | never starts compute; `initialize` / `restore-ledger` / `acknowledge-results-loss` touch only `gg-research` benchmark storage; the latter two need typed confirmations |

* No `pull_request_target`, no `workflow_run`, no `issue_comment`/label/issue triggers: contributor-controlled
  events cannot start privileged jobs.
* All inputs go through `benchmarks/cloud/gha.py` (allowlists / regular expressions) via environment variables; no
  `${{ inputs.* }}` appears inside a `run:` script.
* Secrets are set only as *step* environment variables of the steps that call Modal (and the artifact scanner, which
  compares against their values without printing them). `persist-credentials: false` on every checkout.
* All actions pinned to commit SHAs: checkout v7.0.1 `3d3c42e5`, setup-python v7.1.0 `6d4fd22b`, upload-artifact
  v7.0.2 `cf430e03`, download-artifact v8.0.2 `9000827c` (resolved from the official tags; review before merging).
* Checked with `actionlint` 1.7.12 (+ shellcheck) and `zizmor` 1.33.1 (no findings; auditor persona: only
  naming/documentation notes).
* Workers have no Modal secrets attached and verify that the payload's commit equals the deployed image's commit.
* Residual risks: the Modal token is as powerful as the Modal plan allows (see Modal-3); a maintainer with write
  access to `main` can change these workflows (mitigated by branch protection and reviewers).

## 5. Reproducibility records

Each manifest records: gg commit, legacy gg 0.8.0 reference commit (`legacy_commit`, `3d38e6a`, exported into the image), campaign-config
SHA-256, plan inputs, model id/head/dtype, checkpoint URL + SHA-256 + license, environment fingerprint (hashes of
`modal_app.py`, `worker.py`, `requirements/modal-worker.txt`), GPU type, limits, rates, seeds and every job spec.
Each job result records provenance (checkpoint hash, mace/torch versions, CUDA device name) and per-category model
execution counts. Checkpoints are cached only in the private Modal volume `gg-mlip-bench-models`.
