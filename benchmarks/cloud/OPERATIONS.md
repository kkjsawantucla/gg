# gg MLIP benchmarks on Modal: operations, expenditure control and security

GitHub Actions is the control interface. Nothing paid runs from a laptop, from a pull request, or automatically.

```
gg — Run Benchmark                 dry-run | run | resume       the only workflow you normally use
gg — Benchmark control (emergency) status | cancel | reconcile | recover | record-billing | storage recovery
gg — MACE CPU compatibility (free) model compatibility on a GitHub CPU runner; no credentials
CI                                 every push / PR (incl. forks): tests, EMT smoke, mocked full lifecycle; no secrets
```

## 1. Running a benchmark

**Actions → "gg — Run Benchmark" → Run workflow** on `main`:

| input | meaning |
|---|---|
| operation | `dry-run` (free plan + estimate), `run` (paid), `resume` (continue a run) |
| stage | `full` = calibration → placement → search automatically; or one stage |
| system / model / head / gpu / precision | scientific configuration (allowlisted) |
| budget_usd | the most this run may commit, **all stages, deployment and smoke check included** (≤ $5.00) |
| n_seeds / search_budget | maximum paired seeds (whole blocks are dropped to fit) / force evaluations per search |
| retry_failed | allow resubmitting batches that failed earlier (paid; off by default) |
| run_key | `resume` only: the key shown in the earlier run's summary (`gh<run id>`) |

What happens:

1. Job **plan** (no credentials, no approval): validates inputs, plans every stage that can be planned, and writes
   the estimate to the job summary. For `dry-run` that is all.
2. Job **benchmark** (`run`/`resume`; waits for the `modal-research` environment approval) runs the lifecycle
   (`python -m benchmarks.cloud run`, `benchmarks/cloud/lifecycle.py`):

   ```
   resources: assess -> GitHub-side ledger evidence -> initialize what is missing (refuse on storage loss)
   reconcile outstanding work (settle finished calls, cancel overdue ones)
   for stage in calibration, placement, search:
       plan    calibration from assumed throughput; placement/search from the throughput *measured* by calibration
       deploy  once per run (scale-to-zero app)          -- reserved in the ledger
       smoke   once per (commit, GPU, model)             -- reserved in the ledger; no batch before it passes
       submit  admit each batch in the ledger, then spawn (detached, idempotent)
       monitor poll every 60 s; settle from worker markers
       retrieve results, aggregate, report, figures; calibration also stores throughput for later runs
   reconcile, report, upload (only after the credential scan passes)
   ```

3. The job summary shows configuration, commit, stage table (completed / running / failed / pending batches,
   estimate, reservation, throughput source, plan hash), model and checkpoint provenance, this run's and the
   campaign's expenditure, scientific results, artifacts, and whether the run can be resumed. Artifacts:
   `bench-report-<run key>-<attempt>` (reports, metrics, figures, manifests, structures) and
   `bench-ledger-pilot-<run id>-<attempt>` (ledger copy; backup evidence).

**Longer than one GitHub job (6 h).** The lifecycle stops waiting after 300 min, leaves everything durable (ledger +
run record on the results Volume) and reports *incomplete — resumable*. Run the workflow again with operation
`resume` and the run key. `resume` uses the *recorded* scientific configuration, never resubmits active or
completed batches, and plans remaining stages with the same authorization as first planned. With budget `0` it only
collects results.

**Reuse.** Batch and job ids are content hashes. A later run with the same scientific configuration skips completed
batches and reuses their results from the Volume; with `stage=full` a stored calibration for the same model,
precision and GPU is reused instead of being measured again.

**Locally**, without GitHub or Modal: `python -m benchmarks.mlip.run --campaign smoke --device cpu` runs the same
scientific jobs; `python -m benchmarks.cloud dry-run --stage full --budget-usd 3` plans and estimates a cloud run.

## 2. Emergency control

**Actions → "gg — Benchmark control (emergency)"**. Never starts paid work. It is *not* in the benchmark's
concurrency group (it does not wait behind a running benchmark), needs no earlier workflow run, and `status`,
`cancel`, `reconcile` and `recover` never download GitHub artifacts.

| action | effect |
|---|---|
| `status` | read-only: storage state, outstanding attempts with their live provider state, expenditure |
| `cancel` (confirm `CANCEL`) | target = run key or attempt id: cancel those calls. No target: **stop the Modal app** (works even if the ledger is unreadable) and cancel every outstanding attempt |
| `reconcile` | settle finished calls, record invocations, cancel overdue calls |
| `recover` (target = run key) | `resume` with budget 0 and no waiting: collect existing results into a report |
| `record-billing` | enter verified provider billing from the Modal usage page |
| `initialize` | create missing storage (also done automatically by `run`) |
| `release-ambiguous` (confirm `RELEASE`) | release ambiguous submissions with no worker marker after 2 h |
| `restore-ledger` (confirm `RESTORE`) | re-insert a lost ledger from the snapshot / artifact evidence (digest-checked) |
| `acknowledge-results-loss` (confirm `ACKNOWLEDGE`) | continue with a new, empty results Volume; the ledger is kept |

Cancelling the *Run Benchmark* workflow also cancels its Modal calls: the lifecycle catches the cancellation signal,
and an `if: cancelled()` step runs `cancel --target <run key>`. If the runner dies abruptly, provider-side limits
still bound the damage: every worker invocation is killed by Modal after 1800 s and retried at most once; the smoke
check has a 600 s timeout and no retries; and any call still running `OVERDUE_S` (≈ 1 h 40 min) after submission is
cancelled by the next reconciliation (any `run`, `resume`, `reconcile`).

## 3. Expenditure control

* **Estimated** (planning), **reserved** (held before submission: step-limit runtime + start-up + model load,
  × (1 + retries), timeouts at the full limit) and **verified** (provider billing, entered manually) are kept apart
  everywhere.
* Every paid operation is reserved in the durable ledger **before** it starts — batches, the GPU smoke check and the
  deployment (image build, charged at CPU rates). Each is charged against the run's authorization (`budget_usd`,
  enforced on all attempts with the run key) and the campaign cap ($5, cumulative over all runs, failures, retries,
  cancellations). Stage allocations (`configs/pilot.yaml`) cap each stage's plan.
* Because smoke check and deployment are charged to the run, a calibration-only run needs about $0.57 although the
  calibration plan itself reserves $0.34.
* Duplicate prevention: batch ids are content hashes; the ledger refuses a batch that is active or completed, so a
  re-run, a resume or two concurrent runs cannot submit it twice. A batch that failed (or was cancelled in the same
  run) is resubmitted only with `retry_failed`.
* A submission whose outcome is unknown is **ambiguous**: its reservation is held and it blocks resubmission until
  reconciliation observes it or an operator releases it.
* Failed and cancelled attempts keep their full reservation (invocations that crash before writing a marker are
  invisible); completed attempts are charged from observed invocations, unknown runtimes at the timeout.
* Missing or uncertain history never counts as zero: if the ledger cannot be read, is shorter than its snapshot or
  its artifact evidence, or diverges from either, **nothing is admitted**.

**Limitation (no exact ceiling).** Settled amounts are estimates from list rates (`budget.DEFAULT_RATES`; verify at
modal.com/pricing) and measured wall time. Billing granularity, image builds, container start-up, idle scale-down,
price changes and invocations that die before writing a marker are approximated or reserved for, not measured. The
**Modal workspace spending limit** (section 5) is the only hard provider-side ceiling; verified billing is
authoritative.

## 4. Durable ledger and recovery

**Authority.** An append-only event log in the Modal Dict `gg-mlip-bench-ledger-<campaign>` (environment
`gg-research`). Each event claims slot `n` with `Dict.put(key, value, skip_if_exists=True)` (server-side atomic
insert-if-absent); a writer that loses the race re-reads, re-checks budget and duplicates, and retries. No locks.

**Integrity.** Histories are summarised by a *hash chain* over event content (`budget.chain_digest`; it also covers
events written before the chain existed). Two histories agree up to length *n* exactly when their digests at *n*
agree. Every comparison uses digests, never the event count alone, so a truncated, rewritten or divergent history is
detected even when it is as long as the true one.

**Backups.** (1) After every Modal-touching step the full log and its checkpoint are written as a snapshot to the
results Volume; a snapshot is only ever replaced by a history that *extends* it. (2) Every benchmark and control run
uploads the ledger as an artifact (`bench-ledger-pilot-*`; legacy `bench-execute-*` and `bench-results-*` artifacts
of the retired workflows are read too). Artifacts are read **only** when (re)initializing storage, to detect loss of
all Modal storage; only artifacts of `workflow_dispatch` runs of the benchmark workflows on `main` of this repository
are considered; each copy is validated, and all copies must agree (digest) or the result is `divergent`.

| storage state | meaning | what happens |
|---|---|---|
| `fresh` | nothing exists and no evidence of a campaign anywhere | `run` initializes; **refused** if artifact evidence is unavailable or incomplete (earlier expenditure cannot be ruled out) |
| `partial` | an earlier initialization stopped half-way; no history exists | completed (adopting an existing init id) |
| `cache_missing` | only the checkpoint cache is gone | re-created |
| `ready` | present and consistent | proceeds; unavailable artifact evidence is only a warning (the Dict is authoritative) |
| `ledger_lost` | the campaign began (marker, snapshot or artifacts) but the Dict is missing, shorter, or has another init id | **refused**; control `restore-ledger` |
| `divergent` | Dict, snapshot or artifact evidence disagree on history | **refused**; investigate manually, nothing is resolved automatically |
| `results_lost` | the ledger has history but the results Volume or its init marker is gone | **refused**; control `acknowledge-results-loss` |

Limitation: artifacts expire after 90 days; after that, loss of *all* Modal storage is indistinguishable from a
fresh environment. No code path deletes Volumes, resets the ledger or discards campaign data.

**Artifact download.** `GET /repos/.../actions/artifacts/{id}/zip` answers `302` with a short-lived signed Azure
Blob Storage URL. `gha.GitHubClient` never follows redirects automatically: it sends the token only to
`https://api.github.com`, validates each redirect target (HTTPS, `*.blob.core.windows.net` /
`*.actions.githubusercontent.com`, no userinfo, at most 3 hops), fetches it **without** credentials, retries
transport errors / 429 / 5xx at most 3 times with back-off, never prints signed query strings, and distinguishes
`auth`, `missing`, `expired`, `corrupt`, `network` and `redirect` failures. Custom code remains necessary because
`actions/download-artifact` and `gh run download` need a known run id, while the evidence has to be discovered across
runs.

## 5. One-time configuration (web UIs; never paste tokens anywhere else)

**Modal.** (1) Create the environment `gg-research` (*Settings → Environments*); never reuse another environment.
(2) Set a workspace spending limit / alert slightly above the campaign cap (e.g. $6) — the hard backstop. (3) Create a
service user (e.g. `gg-github-actions`) and a token; restrict it to `gg-research` if your plan allows. **Unverified:**
whether your plan offers service users and per-environment restriction; otherwise isolation relies on this code
refusing every environment but `gg-research` and on the GitHub environment's reviewers. (4) Nothing else: storage is
created by the lifecycle's initialization; `create_if_missing` is never used.

**GitHub.** (1) *Settings → Environments* → `modal-research`: deployment branches **`main` only**, **required
reviewers**, environment secrets `MODAL_TOKEN_ID` / `MODAL_TOKEN_SECRET` (not repository secrets). Every
benchmark run and every control action waits for an approval click. (2) Branch protection on `main`: pull requests
and the `CI` check required; no force pushes. (3) *Settings → Actions → General*: workflow token **read-only**;
require approval for fork pull-request workflows. (4) Artifacts of a public repository are public; every upload is
preceded by `gha.scan`, and upload steps run only if the scan **succeeded**.

## 6. Security review

| workflow | trigger | secrets | token permissions | notes |
|---|---|---|---|---|
| `ci.yml` | push to main, pull_request (forks) | none | contents: read | no environment; cannot reach Modal |
| `mlip-cpu-smoke.yml` | workflow_dispatch | none | contents: read | checkpoint SHA-256 pinned, never uploaded |
| `benchmark.yml` job `plan` | workflow_dispatch | none | contents: read | offline planning only |
| `benchmark.yml` job `benchmark` | workflow_dispatch, `main` only | env `modal-research` | contents, actions: read | reviewers; paid only with a positive budget |
| `bench-control.yml` | workflow_dispatch, `main` only | env `modal-research` | contents, actions: read | never starts compute; destructive actions need typed confirmation |

* No `pull_request_target`, `workflow_run`, comment, label or issue triggers: contributor-controlled events cannot
  start privileged jobs. Fork pull requests never see the environment secrets.
* Inputs reach scripts only through environment variables and are validated by `gha.validate` (allowlists, regular
  expressions; run keys `gh<digits>`); no `${{ ... }}` expression appears inside any `run:` script (enforced by a
  test).
* Upload steps are conditional on `steps.scan.outcome == 'success'` (enforced by a test). Reports, summaries, status
  files and diagnostics pass through `gha.redact` (credential values, token patterns, URL query strings).
* Untrusted history cannot authorize spending: throughput used for sizing comes only from the results Volume written
  by this code (no longer from artifacts); artifact evidence can only make the storage assessment *more*
  conservative.
* `modal deploy` runs without `GH_TOKEN`; workers have no secrets and refuse payloads planned for another commit.
* Actions pinned to commit SHAs (checkout v7.0.1, setup-python v7.1.0, upload-artifact v7.0.2); checkout never
  persists credentials. Checked with `actionlint`.
* Residual risks: the Modal token is as powerful as the Modal plan allows; maintainers with write access to `main`
  can change these workflows (branch protection, reviewers).

## 7. Incident history (December 2026)

| run | what happened | resolution |
|---|---|---|
| 49555148471 | preflight read the results Volume before anything had created it (`NotFoundError`) | explicit, idempotent initialization (PR #69); now the lifecycle's first phase |
| 49581880516 | calibration attempt `3ace7f27fdb44f3b` (call `fc-01M9X6Q0Z2F1FW7NMQ9N0J6957`, reserve $0.336) submitted at `45fa859`, before the start-up-loop fix | worker containers failed in runtime initialization (image overrode `PYTHONPATH`; fixed in PR #70) |
| 49582894420 | retrieval 2 min later: still `submitted`, no worker marker | the call can never finish; it now blocks redeployment (outstanding work from another commit). The next `run`, `resume` or control `reconcile` cancels it as **overdue** (no compute), settles it as cancelled and keeps its reservation until verified billing is entered |
| 49630728868 | ledger-evidence step: HTTP 401 | `urllib` re-sent `Authorization: Bearer` to the signed Azure URL after GitHub's 302; fixed by the credential-scoped client (section 4) |

| 49639670588 (first unified run) | smoke check crash-looped: `cannot mount volume on non-empty path: "/models"` — also visible for the old `45fa859` worker | the image set `XDG_CACHE_HOME=/models`, so content landed at the Volume mount point; this, not `PYTHONPATH`, was the start-up loop. Mounts moved to `/vol/models` and `/vol/results`, the cache variable is set only at run time, and a test forbids image variables pointing into a mount. The run was cancelled during the smoke wait; its smoke attempt was cancelled and nothing was submitted |

After the fix, check the outcome with control action `status`, then enter the month's verified billing with
`record-billing`.

## 8. Reproducibility records

Each manifest records the gg commit, the legacy gg 0.8.0 reference commit, campaign-config SHA-256, plan inputs,
model/head/dtype, checkpoint URL + SHA-256 + license, environment fingerprint (hashes of `modal_app.py`, `worker.py`,
`requirements/modal-worker.txt`), GPU, limits, rates, seeds and every job spec; manifests are stored on the results
Volume (`/<campaign>/manifests/<plan hash>.json`) and in the report artifact. Each run record
(`/<campaign>/runs/<run key>.json`) lists its configuration, authorizations and stage plans. Each job result
records provenance (checkpoint hash, mace/torch versions, CUDA device) and per-category model execution counts.
Checkpoints are cached only in the private Modal Volume `gg-mlip-bench-models`.
