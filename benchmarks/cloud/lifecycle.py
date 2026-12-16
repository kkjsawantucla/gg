"""The benchmark lifecycle: one explicit state machine behind ``python -m benchmarks.cloud dry-run|run|resume``.

::

    validate -> plan ----------------------------------------------------------------> report   (dry-run stops here)
                 \\-> resources -> reconcile -> for each stage in dependency order:            (run / resume)
                        plan (calibration: assumed throughput; placement/search: measured throughput)
                        -> deploy (once) -> smoke (once per commit/GPU/model) -> submit -> monitor -> retrieve
                     -> reconcile -> report

Every paid step (deploy, smoke, batches) is reserved in the durable ledger *before* it starts and charged against
both the run's authorization (``budget_usd``, all stages together) and the campaign cap. Identities are persistent:
the *run key* (``gh<GITHUB_RUN_ID>``) names the run's attempts in the ledger and its record on the results Volume;
batch ids are content hashes, so a re-run, a resume or a later run never submits a batch that is active or completed.

If the GitHub job window ends before the work does, the state is already durable (ledger + run record): ``resume``
with the run key continues -- reconciles, waits, retrieves and plans the remaining stages. ``resume`` with budget 0
collects results without admitting any new paid work.

Scientific definitions (:mod:`benchmarks.mlip`) and planning (:mod:`benchmarks.cloud.manifest`) know nothing of
GitHub or Modal; :mod:`benchmarks.mlip.run` executes the same jobs locally.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import time
from dataclasses import asdict, dataclass, field

from benchmarks.cloud import manifest as M
from benchmarks.cloud import orchestrate as O
from benchmarks.cloud import resources as R
from benchmarks.cloud.budget import (ACTIVE, BudgetError, Ledger, LedgerUnavailable, Limits, Resources,
                                     checkpoint)
from benchmarks.cloud.gha import EvidenceError, redact
from benchmarks.cloud.worker import CHECK_TIMEOUT_S, VOL_RESULTS

STAGE_ORDER = ("calibration", "placement", "search")
DEPLOY_RESERVE_S = 900.0    # image build + upload, charged at CPU rates (approximation, see OPERATIONS.md)


class Refused(RuntimeError):
    """The lifecycle stopped deliberately (inputs, plan, budget or storage state); nothing unsafe happened."""


@dataclass
class Config:
    operation: str = "dry-run"            # dry-run | run | resume
    stage: str = "full"                   # full | calibration | placement | search
    campaign: str = "pilot"
    systems: list | None = None
    model: str | None = None
    head: str | None = None
    dtype: str | None = None
    gpu: str = "L4"
    budget_usd: float = 0.0
    n_seeds: int | None = None
    search_budget: int | None = None
    run_key: str = ""
    retry_failed: bool = False
    wait_s: float = 5 * 3600.0             # stay within one GitHub job (6 h hard limit)
    poll_s: float = 60.0
    throughput: dict | None = None         # dry-run only: a local throughput.json
    preview: bool = False                  # dry-run shown as the plan preview of a paid run

    def science(self) -> dict:
        return {k: getattr(self, k) for k in ("campaign", "stage", "systems", "model", "head", "dtype", "gpu",
                                              "n_seeds", "search_budget")}


@dataclass
class Services:
    """Everything that touches the outside world (injected; fakes in tests)."""
    backend: object = None                 # O.ModalBackend-like; backend.res is the resource API
    evidence: object = None                # () -> gha.collect_evidence(...) result; may raise EvidenceError
    deploy: object = None                  # (commit) -> None
    commit: str = ""
    actor: str = "local"
    invocation: str = "local"              # unique per workflow attempt (deploy reservation id)
    clock: object = time.time
    sleep: object = time.sleep


@dataclass
class Report:
    config: dict
    run_key: str
    commit: str
    phase: str = "validate"
    outcome: str = "running"     # completed | incomplete | partial | refused | error | dry-run | cancelled
    message: str = ""
    resumable: bool = False
    stages: dict = field(default_factory=dict)
    resources: dict | None = None
    evidence: dict | None = None
    cost: dict | None = None
    estimate: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)
    artifacts: list = field(default_factory=list)


# ------------------------------------------------------------------ helpers
def _stages(stage: str):
    return STAGE_ORDER if stage == "full" else (stage,)


def _cents_floor(x: float) -> float:
    return max(0.0, math.floor(x * 100 + 1e-9) / 100)


def _plan_inputs(cfg: Config, stage: str, authorized: float, throughput) -> dict:
    return {"campaign": cfg.campaign, "stage": stage, "model": cfg.model, "head": cfg.head, "dtype": cfg.dtype,
            "gpu": cfg.gpu, "authorized_usd": authorized, "n_seeds": cfg.n_seeds if stage != "calibration" else None,
            "systems": cfg.systems, "search_budget": cfg.search_budget if stage == "search" else None,
            "throughput": throughput}


def _calc(cfg: Config) -> dict:
    c = M.campaign_for(_plan_inputs(cfg, "calibration", 0.0, None))
    return {**c["calculator"], "device": "cuda"}


def smoke_reserve(cfg: Config) -> float:
    c = M.campaign_for(_plan_inputs(cfg, "calibration", 0.0, None))
    lim = Limits(**{**c.get("limits", {}), "max_budget_usd": c["cap_usd"]})
    return (CHECK_TIMEOUT_S + lim.startup_s) * Resources(gpu=cfg.gpu).usd_per_second()


def deploy_reserve() -> float:
    return (DEPLOY_RESERVE_S + Limits().startup_s) * Resources(gpu=None).usd_per_second()


def throughput_key(cfg: Config) -> str:
    from benchmarks.mlip.calculators import spec_key  # pylint: disable=import-outside-toplevel
    return hashlib.sha256((spec_key(_calc(cfg)) + "|" + cfg.gpu).encode()).hexdigest()[:16]


def run_record_path(campaign, run_key):
    return f"/{campaign}/runs/{run_key}.json"


def manifest_path(campaign, plan_hash):
    return f"/{campaign}/manifests/{plan_hash}.json"


def throughput_path(campaign, key):
    return f"/{campaign}/throughput/{key}.json"


def _read_json(res, path):
    data = res.read_file(VOL_RESULTS, path)
    return json.loads(data) if data else None


def _write_json(res, path, obj):
    res.write_file(VOL_RESULTS, path, json.dumps(obj, indent=1, sort_keys=True, default=str).encode())


def batch_states(st: dict, man: dict) -> dict:
    """Latest attempt state of each batch of ``man`` (``pending`` if never admitted)."""
    out = {}
    for b in man["batches"]:
        ids = st["batches"].get(b["batch"], [])
        states = [st["attempts"][a]["state"] for a in ids]
        out[b["batch"]] = ("completed" if "completed" in states else
                           next((s for s in reversed(states) if s in ACTIVE), states[-1] if states else "pending"))
    return out


def _count(states: dict) -> dict:
    c = {"completed": 0, "running": 0, "failed": 0, "pending": 0}
    for s in states.values():
        key = ("completed" if s == "completed" else "running" if s in ACTIVE else
               "failed" if s in ("failed", "cancelled", "released") else "pending")
        c[key] += 1
    return c


# ------------------------------------------------------------------ the lifecycle
class Lifecycle:
    def __init__(self, cfg: Config, svc: Services, out_dir: str):
        self.cfg, self.svc, self.out = cfg, svc, out_dir
        self.t0 = svc.clock()
        self.rep = Report(config=asdict(cfg) | {"throughput": bool(cfg.throughput)}, run_key=cfg.run_key,
                          commit=svc.commit)
        self.ledger = None
        self.record = None
        self.deployed = False
        os.makedirs(out_dir, exist_ok=True)

    # ---------------------------------------------------------- entry
    def run(self) -> Report:
        try:
            self._validate()
            if self.cfg.operation == "dry-run":
                self._dry_run()
            else:
                self._paid()
        except Refused as exc:
            self.rep.outcome, self.rep.message = "refused", redact(exc)
        except R.ResourceError as exc:
            self.rep.outcome, self.rep.message = "refused", f"Modal resources: {redact(exc)}"
        except (M.PlanError, BudgetError, ValueError) as exc:
            self.rep.outcome, self.rep.message = "refused", f"{type(exc).__name__}: {redact(exc)}"
        except KeyboardInterrupt:  # GitHub cancels a job with SIGINT: stop this run's Modal work before exiting
            self.rep.outcome, self.rep.message = "cancelled", "workflow cancelled; this run's outstanding calls were " \
                                                              "cancelled where possible"
            self._cancel_own()
        except Exception as exc:  # pylint: disable=broad-except
            self.rep.outcome, self.rep.message = "error", f"{type(exc).__name__}: {redact(exc)}"
        finally:
            self._finish()
        return self.rep

    def _validate(self):
        c = self.cfg
        if c.operation not in ("dry-run", "run", "resume"):
            raise Refused(f"unknown operation {c.operation!r}")
        if c.stage not in ("full",) + STAGE_ORDER:
            raise Refused(f"unknown stage {c.stage!r}")
        if not (isinstance(c.budget_usd, (int, float)) and math.isfinite(c.budget_usd) and c.budget_usd >= 0):
            raise Refused("budget must be a finite number >= 0")
        if c.operation == "run" and c.budget_usd <= 0:
            raise Refused("operation run needs a positive budget (it authorizes paid execution)")
        if c.operation != "dry-run" and not c.run_key:
            raise Refused("run key missing")
        camp = M.campaign_for(_plan_inputs(c, "calibration", 0.0, None))
        if c.budget_usd > camp["cap_usd"]:
            raise Refused(f"budget ${c.budget_usd:.2f} exceeds the campaign cap ${camp['cap_usd']:.2f}")

    # ---------------------------------------------------------- dry run (offline: no provider, no credentials)
    def _dry_run(self):
        self.rep.phase = "plan"
        camp = M.campaign_for(_plan_inputs(self.cfg, "calibration", 0.0, None))
        budget = self.cfg.budget_usd or camp["cap_usd"]
        overhead = smoke_reserve(self.cfg) + deploy_reserve()
        remaining = budget - overhead
        thr = self.cfg.throughput
        total = overhead
        for stage in _stages(self.cfg.stage):
            st_max = camp["stages"][stage]["max_usd"]
            auth = _cents_floor(min(st_max, remaining))
            info = {"status": "planned", "authorized_usd": auth}
            needs = camp["stages"][stage].get("requires_measured_throughput")
            if needs and not M.measured_spe(thr, _calc(self.cfg), self.cfg.gpu):
                info.update(status="sized after calibration", upper_bound_usd=auth,
                            note="placement and search are sized from the throughput measured by calibration")
                total += auth
                remaining -= auth
            else:
                try:
                    man = M.plan_from_inputs(_plan_inputs(self.cfg, stage, auth, thr))
                except M.PlanError as exc:
                    info.update(status="not plannable", note=str(exc))
                else:
                    M.write(man, os.path.join(self.out, f"manifest_{stage}.json"))
                    self.rep.artifacts.append(f"manifest_{stage}.json")
                    info.update(self._manifest_info(man))
                    total += man["total_reserve_usd"]
                    remaining -= man["total_reserve_usd"]
            self.rep.stages[stage] = info
        self.rep.estimate = {"overheads_usd": overhead, "upper_bound_total_usd": total, "budget_basis_usd": budget,
                             "basis": "authorized budget" if self.cfg.budget_usd else "campaign cap (no budget given)"}
        self.rep.outcome = "dry-run"
        self.rep.message = "nothing was submitted and no provider was contacted"

    @staticmethod
    def _manifest_info(man) -> dict:
        return {"plan_hash": man["plan_hash"], "n_jobs": man["n_jobs"], "n_batches": man["n_batches"],
                "seeds": man["seeds"], "seeds_dropped": man["seeds_dropped"],
                "throughput_source": man["throughput_source"], "estimated_usd": man["total_estimated_usd"],
                "reserve_usd": man["total_reserve_usd"], "authorized_usd": man["authorized_usd"],
                "model": man["calculator"]["model"], "head": man["calculator"].get("head"),
                "dtype": man["calculator"]["dtype"], "checkpoint_sha256": man["checkpoint"]["sha256"],
                "checkpoint_url": man["checkpoint"]["url"], "commit": man["git_commit"]}

    # ---------------------------------------------------------- paid lifecycle
    def _paid(self):
        cfg, be = self.cfg, self.svc.backend
        self.rep.phase = "resources"
        self._resources()
        self.ledger = Ledger(be.ledger_store(cfg.campaign), clock=self.svc.clock)
        camp0 = M.campaign_for(_plan_inputs(cfg, "calibration", 0.0, None))
        self.ledger.init_campaign(cfg.campaign, float(camp0["cap_usd"]),
                                  Limits(**{**camp0.get("limits", {}), "max_budget_usd": camp0["cap_usd"]}),
                                  self.svc.actor)  # idempotent; same values as every manifest's limits
        self._load_or_create_record()
        self.rep.phase = "reconcile"
        O.reconcile(self.ledger, be, cfg.campaign, actor=self.svc.actor, clock=self.svc.clock)
        self._snapshot()
        camp = M.campaign_for(_plan_inputs(cfg, "calibration", 0.0, None))
        for stage in _stages(cfg.stage):
            self.rep.phase = f"{stage}"
            if not self._stage(stage, camp):
                break
            self._save_record()
        self.rep.phase = "report"
        O.reconcile(self.ledger, be, cfg.campaign, actor=self.svc.actor, clock=self.svc.clock)
        outcomes = [s.get("status") for s in self.rep.stages.values()]
        if any(o in ("running", "waiting") for o in outcomes):
            self.rep.outcome, self.rep.resumable = "incomplete", True
            self.rep.message = (f"work is still running on Modal or waiting; resume with run key `{cfg.run_key}`")
        elif any(o not in ("completed", "reused") for o in outcomes) or not outcomes:
            self.rep.outcome = "partial"
            self.rep.message = "some stages did not complete; see the stage table"
            self.rep.resumable = any(o in ("budget exhausted", "pending") for o in outcomes)
        else:
            self.rep.outcome, self.rep.message = "completed", "all requested stages completed"

    def _resources(self):
        res = self.svc.backend.res
        pre = R.assess(res, self.cfg.campaign)
        try:
            ev = self.svc.evidence() if self.svc.evidence else {"status": "unavailable", "problems": ["not configured"]}
        except EvidenceError as exc:
            ev = {"status": "unavailable", "problems": [redact(exc)], "checkpoint": None}
        self.rep.evidence = {k: ev.get(k) for k in ("status", "checkpoint", "sources", "problems")}
        if ev["status"] == "divergent":
            raise Refused("ledger copies in GitHub artifacts disagree on recorded history; nothing was started. "
                          "Investigate before running (see OPERATIONS.md, 'divergent').")
        if ev["status"] != "ok":
            if pre["state"] in ("fresh", "partial"):
                raise Refused(f"Modal storage holds no ledger and the GitHub-side ledger evidence is {ev['status']} "
                              f"({'; '.join(ev.get('problems') or [])}): cannot confirm that no earlier expenditure "
                              "exists, so no paid work is admitted. Re-run when artifact access works.")
            self.rep.warnings.append(f"GitHub-side ledger evidence {ev['status']}; the Modal ledger (state "
                                     f"{pre['state']}) is authoritative and was used")
        st = R.initialize(res, self.cfg.campaign, self.svc.actor,
                          evidence=ev.get("checkpoint") if ev["status"] == "ok" else None)
        self.rep.resources = {k: st.get(k) for k in ("state", "reason", "created", "previous_state",
                                                     "ledger_events", "snapshot_events", "evidence_events")}

    def _load_or_create_record(self):
        res, cfg = self.svc.backend.res, self.cfg
        path = run_record_path(cfg.campaign, cfg.run_key)
        rec = _read_json(res, path)
        if cfg.operation == "resume":
            if rec is None:
                raise Refused(f"no run record for run key {cfg.run_key!r} in campaign {cfg.campaign!r}")
            for k, v in rec["science"].items():  # resume always uses the recorded scientific configuration
                setattr(cfg, k, v)
            self.rep.config.update(rec["science"])
        elif rec is None:
            rec = {"run_key": cfg.run_key, "campaign": cfg.campaign, "science": cfg.science(),
                   "created_at": self.svc.clock(), "created_commit": self.svc.commit, "stages": {}}
        elif rec["science"] != cfg.science():
            raise Refused(f"run key {cfg.run_key} already names a run with another configuration")
        rec.setdefault("budgets", []).append({"t": self.svc.clock(), "budget_usd": cfg.budget_usd,
                                              "operation": cfg.operation, "actor": self.svc.actor,
                                              "commit": self.svc.commit})
        self.record = rec
        self._save_record()

    def _save_record(self):
        rec = {**self.record, "updated_at": self.svc.clock()}
        _write_json(self.svc.backend.res, run_record_path(self.cfg.campaign, self.cfg.run_key), rec)

    def _snapshot(self):
        try:
            self.svc.backend.write_snapshot(self.cfg.campaign, self.ledger.store.read())
        except Exception as exc:  # pylint: disable=broad-except  (the Dict stays authoritative; reported)
            self.rep.warnings.append(f"ledger snapshot not written: {redact(exc)}")

    def _run_committed(self) -> float:
        return self.ledger.summary(self.cfg.run_key)["run_committed_usd"]

    def _throughput(self):
        return _read_json(self.svc.backend.res, throughput_path(self.cfg.campaign, throughput_key(self.cfg)))

    # ---------------------------------------------------------- one stage
    def _stage(self, stage: str, camp: dict) -> bool:
        """Plan, submit, monitor and retrieve one stage. Returns False when later stages must not start."""
        cfg, be = self.cfg, self.svc.backend
        info = self.rep.stages.setdefault(stage, {})
        rec_st = self.record["stages"].setdefault(stage, {})
        needs_thr = camp["stages"][stage].get("requires_measured_throughput")
        thr = self._throughput()
        if stage == "calibration" and cfg.stage == "full" and thr and M.measured_spe(thr, _calc(cfg), cfg.gpu) \
                and not rec_st.get("plan_hash"):
            info.update(status="reused", note=f"measured throughput of plan {thr.get('source_plan_hash', '?')[:16]} "
                                              f"(commit {str(thr.get('source_commit'))[:12]}) reused")
            return True
        if needs_thr and not M.measured_spe(thr, _calc(cfg), cfg.gpu):
            info.update(status="refused", note="needs measured throughput for this model, precision and GPU: run "
                                                "the calibration stage first (or stage=full)")
            return False
        # ---- plan (deterministic on resume: same authorization and throughput as first planned)
        smoke_due = not self._smoke_passed()
        if "authorized_usd" in rec_st:
            auth = rec_st["authorized_usd"]
        else:
            over = (smoke_reserve(cfg) if smoke_due else 0.0) + (0.0 if self.deployed else deploy_reserve())
            auth = _cents_floor(min(camp["stages"][stage]["max_usd"], cfg.budget_usd - self._run_committed() - over))
        if auth <= 0:
            info.update(status="budget exhausted", note=f"authorized ${cfg.budget_usd:.2f}, committed by this run "
                                                        f"${self._run_committed():.4f}")
            return False
        try:
            man = M.plan_from_inputs(_plan_inputs(cfg, stage, auth, thr if needs_thr else None))
        except M.PlanError as exc:
            info.update(status="not plannable", authorized_usd=auth, note=redact(exc))
            return stage != "calibration"
        _write_json(be.res, manifest_path(cfg.campaign, man["plan_hash"]), man)
        M.write(man, os.path.join(self.out, stage, "manifest.json"))
        rec_st.update(authorized_usd=auth, plan_hash=man["plan_hash"],
                      plan_hashes=sorted(set(rec_st.get("plan_hashes", [])) | {man["plan_hash"]}))
        self._save_record()
        info.update(self._manifest_info(man))
        # ---- submit what is not yet active or completed
        states = batch_states(self.ledger.state(), man)
        todo = [b for b, s in states.items() if s not in ACTIVE and s != "completed"]
        if todo and cfg.budget_usd > 0:
            blocked = O.preflight(self.ledger, man["git_commit"])
            if blocked:
                info.update(status="waiting", note="outstanding work planned at another commit must finish before "
                                                   f"redeploying: {[a for a, _ in blocked]}. It is cancelled "
                                                   "automatically once overdue; or use the control workflow "
                                                   "(cancel / release-ambiguous)")
                return False
            self._deploy()
            self.rep.phase = f"{stage}: smoke check"
            if smoke_due:
                info["smoke"] = O.smoke(man, M.campaign_for(man["inputs"]), self.ledger, be, cfg.run_key,
                                        self.svc.actor, clock=self.svc.clock, sleep=self.svc.sleep,
                                        run_budget_usd=cfg.budget_usd)
            self.rep.phase = f"{stage}: submit"
            sub = O.execute(man, M.campaign_for(man["inputs"]), man["plan_hash"], auth, self.ledger, be, cfg.run_key,
                            self.svc.actor, self.svc.commit, retry_failed=cfg.retry_failed,
                            run_budget_usd=cfg.budget_usd)
            info["submission"] = {k: len(v) for k, v in sub.items()}
            info["refused_batches"] = [redact(r["reason"]) for r in sub["refused"]]
            self._snapshot()
            if sub["ambiguous"]:
                info.update(status="running", note="a submission had an unknown outcome; its reservation is held "
                                                   "and reconciliation will settle it")
                return False
        elif todo:
            info["note"] = "budget 0: collecting existing results only, nothing submitted"
        # ---- monitor
        self.rep.phase = f"{stage}: monitor"
        states = self._monitor(man)
        info["experiments"] = {**_count(states), "batches": len(states), "jobs": man["n_jobs"]}
        # ---- retrieve
        self.rep.phase = f"{stage}: retrieve"
        done = _count(states)
        if done["completed"] or done["failed"]:
            self._retrieve(stage, man, info)
        if done["running"]:
            info["status"] = "running"
            return False
        if done["completed"] == len(states):
            info["status"] = "completed"
        elif done["pending"] and not done["failed"]:
            info["status"] = "budget exhausted" if cfg.budget_usd > 0 else "pending"
            return stage != "calibration"
        else:
            info["status"] = "partial" if done["completed"] else "failed"
        rec_st["status"] = info["status"]
        return info["status"] in ("completed", "partial") or stage != "calibration"

    def _smoke_passed(self) -> bool:
        from benchmarks.mlip.calculators import normalize  # pylint: disable=import-outside-toplevel
        batch = O.smoke_batch(self.svc.commit, self.cfg.gpu, normalize(_calc(self.cfg)))
        st = self.ledger.state()
        return any(st["attempts"][a]["state"] == "completed" for a in st["batches"].get(batch, []))

    def _deploy(self):
        if self.deployed:
            return
        self.rep.phase = "deploy"
        name = f"deploy-{self.svc.commit[:12]}-{self.svc.invocation}"
        est = {"force_evals": 0, "runtime_s": DEPLOY_RESERVE_S, "usd": deploy_reserve(),
               "usd_per_second": Resources(gpu=None).usd_per_second(), "reserve_usd": deploy_reserve(),
               "exceeds_runtime_limit": False}
        st = self.ledger.state()
        if any(st["attempts"][a]["state"] == "completed" for a in st["batches"].get(name, [])):
            self.deployed = True
            return
        a = self.ledger.admit(name, "", est, ["deploy"], self.cfg.run_key, self.cfg.budget_usd, retry_failed=True,
                              actor=self.svc.actor, commit=self.svc.commit)
        self.ledger.submitting(a)
        t = self.svc.clock()
        try:
            self.svc.deploy(self.svc.commit)
        except BaseException as exc:
            self.ledger.submitted(a, "local-deploy")
            self.ledger.settle(a, "failed", redact(f"{type(exc).__name__}: {exc}")[:300])
            raise
        self.ledger.submitted(a, "local-deploy")
        self.ledger.invocation(a, "deploy", max(0.0, self.svc.clock() - t), "completed")
        self.ledger.settle(a, "completed")
        self.deployed = True

    def _monitor(self, man) -> dict:
        deadline = self.t0 + self.cfg.wait_s
        while True:
            O.reconcile(self.ledger, self.svc.backend, self.cfg.campaign, actor=self.svc.actor, clock=self.svc.clock)
            states = batch_states(self.ledger.state(), man)
            if not any(s in ACTIVE for s in states.values()) or self.svc.clock() + self.cfg.poll_s > deadline:
                self._snapshot()
                return states
            self.svc.sleep(self.cfg.poll_s)

    def _retrieve(self, stage, man, info):
        d = os.path.join(self.out, stage)
        os.makedirs(d, exist_ok=True)
        r = O.retrieve(man, self.ledger, self.svc.backend, d)
        info["results"] = results_tables(r["summary"])
        info["downloaded"] = r["downloaded"]
        self.rep.artifacts.append(f"{stage}/")
        thr_file = os.path.join(d, "throughput.json")
        if stage == "calibration" and os.path.exists(thr_file):
            with open(thr_file, encoding="utf-8") as f:
                thr = json.load(f)
            _write_json(self.svc.backend.res, throughput_path(self.cfg.campaign, throughput_key(self.cfg)), thr)
            info["throughput"] = {k: v.get("seconds_per_force_eval") for k, v in thr.get("systems", {}).items()}

    # ---------------------------------------------------------- cancellation and finish
    def _cancel_own(self):
        if self.ledger is None:
            return
        try:
            O.cancel(self.ledger, self.svc.backend, run_id=self.cfg.run_key)
        except Exception as exc:  # pylint: disable=broad-except
            self.rep.warnings.append(f"cancellation incomplete: {redact(exc)}; use the control workflow")

    def _finish(self):
        if self.record is not None and self.rep.outcome in ("error", "cancelled"):
            # The ledger and run record are durable and resume is idempotent (it never resubmits active or completed
            # batches), so a run that stopped after storage was opened can always be resumed; with budget 0 that only
            # collects results (run 49736646735 failed while downloading finished search results).
            self.rep.resumable = True
            self.rep.message += (f". Completed work is kept: resume with run key `{self.cfg.run_key}` (budget 0 "
                                 "collects results without new paid work)")
        if self.ledger is not None:
            try:
                events = self.ledger.store.read()
                self.rep.cost = self.ledger.summary(self.cfg.run_key)
                ld = os.path.join(self.out, "ledger")
                os.makedirs(ld, exist_ok=True)
                with open(os.path.join(ld, "ledger_events.json"), "w", encoding="utf-8") as f:
                    json.dump(events, f, indent=1)
                with open(os.path.join(ld, "ledger_checkpoint.json"), "w", encoding="utf-8") as f:
                    json.dump(checkpoint(events), f)
                self._snapshot()
            except (LedgerUnavailable, OSError) as exc:
                self.rep.warnings.append(f"final ledger read failed: {redact(exc)}")
        if self.record is not None:
            try:
                self.record["last"] = {"outcome": self.rep.outcome, "phase": self.rep.phase, "t": self.svc.clock()}
                self._save_record()
            except Exception as exc:  # pylint: disable=broad-except
                self.rep.warnings.append(f"run record not saved: {redact(exc)}")
        with open(os.path.join(self.out, "status.json"), "w", encoding="utf-8") as f:
            f.write(redact(json.dumps(asdict(self.rep), indent=1, default=str)))
        with open(os.path.join(self.out, "summary.md"), "w", encoding="utf-8") as f:
            f.write(markdown(self.rep))
        if self.rep.outcome in ("error", "refused", "cancelled"):
            with open(os.path.join(self.out, "diagnostics.md"), "w", encoding="utf-8") as f:
                f.write(redact(f"# Diagnostics\n\noutcome: {self.rep.outcome}\nphase: {self.rep.phase}\n"
                               f"message: {self.rep.message}\nwarnings: {self.rep.warnings}\n"))


def exit_code(rep: Report) -> int:
    return {"completed": 0, "dry-run": 0, "incomplete": 0, "partial": 4, "refused": 2, "cancelled": 130}.get(
        rep.outcome, 1)


# ------------------------------------------------------------------ reporting
def results_tables(s: dict) -> str:
    lines = [f"Jobs: {s['n_completed']} completed, {s['n_failed']} failed (force evaluations are actual model "
             "executions)."]
    if s.get("placement"):
        lines += ["", "| placement | candidates | converged | unique minima | force evals | best Omega |",
                  "|---|---|---|---|---|---|"]
        for k, v in s["placement"].items():
            conv = v["converged"]["rate"]
            lines.append(f"| {k} | {v['n_candidates']} | {conv if conv is None else f'{conv:.2f}'} | "
                         f"{v['unique_minima']} | {v['force_evals_total']} | {v['omega_best']} |")
    for ens, block in (s.get("search_by_ensemble") or {}).items():
        if not block.get("methods"):
            continue
        lines += ["", f"**{ens}** (complete paired blocks only: {block.get('n_complete_blocks')})", "",
                  "| system/method | seeds | best Omega (median) | unique converged minima | force evals |",
                  "|---|---|---|---|---|"]
        for k, v in block["methods"].items():
            lines.append(f"| {k} | {v['n_seeds']} | {v['best_omega']['median']} | {v['unique_minima']['median']} | "
                         f"{v['force_evals']['median']} |")
    if s.get("throughput"):
        lines += ["", "| throughput | s / force eval |", "|---|---|"]
        lines += [f"| {k} | {v.get('seconds_per_force_eval')} |" for k, v in s["throughput"].items()]
    return "\n".join(lines)


ICON = {"completed": "✅", "dry-run": "📝", "incomplete": "⏳", "partial": "⚠️", "refused": "⛔", "error": "❌",
        "cancelled": "🛑"}


def _usd(x):
    return "—" if x is None else f"${x:.4f}"


def markdown(rep: Report) -> str:
    c = rep.config
    head = {"completed": "Benchmark completed",
            "dry-run": ("Plan preview — the paid job runs after environment approval" if c.get("preview")
                        else "Dry run (nothing submitted)"),
            "incomplete": "Benchmark incomplete — still running on Modal (resumable)",
            "partial": "Benchmark partially completed", "refused": "Benchmark refused — nothing unsafe was started",
            "error": "Benchmark failed", "cancelled": "Benchmark cancelled"}[rep.outcome]
    L = [f"## {ICON.get(rep.outcome, '')} gg — {head}", "", f"**{rep.message}**", ""]
    L += ["| | |", "|---|---|",
          f"| operation / stage | `{c['operation']}` / `{c['stage']}` |",
          f"| run key | `{rep.run_key or '—'}` |", f"| commit | `{rep.commit or '—'}` |",
          f"| campaign / systems | `{c['campaign']}` / {', '.join(c['systems'] or ['all'])} |",
          f"| model / head / precision | `{c['model'] or 'campaign default'}` / `{c['head'] or '—'}` / "
          f"`{c['dtype'] or 'campaign default'}` |",
          f"| GPU | `{c['gpu']}` |", f"| seeds (max) / search budget | {c['n_seeds'] or 'default'} / "
                                     f"{c['search_budget'] or 'default'} |",
          f"| authorized budget | ${c['budget_usd']:.2f} |", f"| last phase | {rep.phase} |",
          f"| safely resumable | {'yes — operation `resume`, run key `' + rep.run_key + '`' if rep.resumable else 'no'} |"]
    if rep.estimate:
        e = rep.estimate
        L += ["", f"Estimated upper bound for this request: **{_usd(e['upper_bound_total_usd'])}** (basis: "
                  f"{e['basis']} ${e['budget_basis_usd']:.2f}; includes {_usd(e['overheads_usd'])} for deployment and "
                  "the GPU smoke check)."]
    if rep.stages:
        L += ["", "### Stages", "", "| stage | status | jobs / batches | done / running / failed / pending | "
              "estimate | reserved | throughput | plan |", "|---|---|---|---|---|---|---|---|"]
        for name, s in rep.stages.items():
            ex = s.get("experiments") or {}
            L.append(f"| {name} | {s.get('status', '—')} | {s.get('n_jobs', '—')} / {s.get('n_batches', '—')} | "
                     + (f"{ex['completed']} / {ex['running']} / {ex['failed']} / {ex['pending']}" if ex else "—")
                     + f" | {_usd(s.get('estimated_usd'))} | {_usd(s.get('reserve_usd') or s.get('upper_bound_usd'))}"
                     f" | {s.get('throughput_source', '—')} | `{(s.get('plan_hash') or '—')[:16]}` |")
        notes = [f"- **{n}**: {s['note']}" for n, s in rep.stages.items() if s.get("note")]
        notes += [f"- **{n}**: refused batch: {r}" for n, s in rep.stages.items() for r in s.get("refused_batches", [])]
        if notes:
            L += [""] + notes
        prov = next((s for s in rep.stages.values() if s.get("checkpoint_sha256")), None)
        if prov:
            L += ["", f"Model provenance: `{prov['model']}` head `{prov['head']}` dtype `{prov['dtype']}`, checkpoint "
                      f"sha256 `{prov['checkpoint_sha256']}` ({prov['checkpoint_url']})."]
    if rep.cost:
        k = rep.cost
        v = "not entered" if k["verified_provider_usd"] is None else _usd(k["verified_provider_usd"])
        L += ["", "### Expenditure (estimates; only verified billing is authoritative)", "", "| | this run | campaign |",
              "|---|---|---|", f"| authorized / cap | ${c['budget_usd']:.2f} | ${k['cap_usd']:.2f} |",
              f"| outstanding reservations | {_usd(k.get('run_reserved_outstanding_usd'))} | "
              f"{_usd(k['reserved_outstanding_usd'])} |",
              f"| committed (reserved + settled estimates) | {_usd(k.get('run_committed_usd'))} | "
              f"{_usd(k['committed_usd'])} |",
              f"| remaining under cap | | {_usd(k['remaining_usd'])} |", f"| verified provider billing | | {v} |"]
    for name, s in rep.stages.items():
        if s.get("results"):
            L += ["", f"### Results: {name}", "", s["results"]]
    if rep.resources:
        L += ["", f"Modal resources: `{rep.resources['state']}` ({rep.resources['reason']})"
              + (f"; created {rep.resources['created']}" if rep.resources.get("created") else "")]
    if rep.evidence:
        L += [f"GitHub-side ledger evidence: `{rep.evidence['status']}`"
              + (f", {rep.evidence['checkpoint']['n_events']} events" if rep.evidence.get("checkpoint") else "")]
    if rep.warnings:
        L += [""] + [f"> ⚠️ {w}" for w in rep.warnings]
    L += ["", "Artifacts: " + (", ".join(f"`{a}`" for a in rep.artifacts) if rep.artifacts else
                               "no scientific results were produced by this run") +
          (" — uploaded only after the credential scan passes." if rep.artifacts else "")]
    return redact("\n".join(L) + "\n")
