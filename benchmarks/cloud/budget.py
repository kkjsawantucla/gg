"""Application-level expenditure control for cloud benchmark workers.

Three quantities are kept apart everywhere (ledger, manifests, reports):

``estimated``  planning-time cost from configurable rates x estimated runtime (``estimate_batch``).
``reserved``   conservative amount held *before* a submission: every relaxation at its step limit, container start
               and model load, times ``1 + max_retries`` because provider-side retries are billed.
``verified``   provider-reported billing, entered explicitly from the Modal usage page (never inferred).

Durable ledger
--------------
:class:`Ledger` is an **append-only event log** with optimistic concurrency. Every state change (admission,
submission, provider invocation, settlement, cancellation, billing entry) is one immutable event stored at sequence
number ``n``. A writer replays the log, checks its invariant (budget, duplicates) on the replayed state, and then
claims slot ``n = len(log)`` with an *atomic create-if-absent*. If another orchestrator claimed the slot first, the
claim fails, the writer replays again and re-checks. No event is ever overwritten or deleted, so

* expenditure of a failed attempt can never be overwritten by a retry (each attempt has its own id and events);
* two orchestrators can never both admit work that only fits once (the second re-checks after the first's event);
* the full history survives the orchestrating process (ephemeral GitHub runners) because the store is remote.

Stores (:mod:`benchmarks.cloud.ledger_store`): ``FileStore`` (local runs, tests; atomic ``link(2)``),
``MemoryStore`` (tests), ``ModalDictStore`` (production: ``modal.Dict.put(key, value, skip_if_exists=True)``, which
is a server-side atomic insert-if-absent). The design never relies on concurrent writes to a Modal *Volume* being
transactional; Volumes only hold results and per-invocation marker files with unique names.

Any store error is raised as :class:`LedgerUnavailable` (a :class:`BudgetError`): admission **fails closed**.

**Limitation:** settled amounts are estimates from configurable rates and measured wall time. They cannot guarantee an
exact provider-side ceiling (billing granularity, image builds, container start-up, idle scale-down time, price
changes, invocations that crash before the worker records a marker). The Modal workspace/environment spending limit
is the hard backstop; ``verified`` billing is authoritative.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
import uuid
from dataclasses import asdict, dataclass

# Approximate Modal list prices (USD per second). VERIFY against https://modal.com/pricing before authorizing a run;
# override with the `rates` mapping of a campaign.
DEFAULT_RATES = {"gpu": {"L4": 0.000222, "T4": 0.000164, "A10G": 0.000306, "A100-40GB": 0.000583, "H100": 0.001097},
                 "cpu_core": 0.0000131, "memory_gib": 0.00000222}
ALLOWED_GPUS = ("L4", "T4", "A10G")  # cheapest adequate types; larger GPUs need a code change and review


class BudgetError(RuntimeError):
    """Admission refused."""


class LedgerUnavailable(BudgetError):
    """The durable ledger could not be read or written: nothing may be admitted (fail closed)."""


# ------------------------------------------------------------------ history integrity
GENESIS = "0" * 64


def chain_digest(events, n: int | None = None) -> str:
    """Hash chain over the first ``n`` events (all by default): ``h_i = sha256(h_{i-1} || canonical(e_i))``.

    Computed from event content, so ledgers written before the chain existed are covered too. Two histories agree up
    to length ``n`` exactly when their digests at ``n`` are equal; comparing digests, not lengths, detects a
    divergent history that happens to be as long as (or longer than) the true one."""
    h = GENESIS
    for e in events[: len(events) if n is None else n]:
        h = hashlib.sha256((h + json.dumps(e, sort_keys=True, separators=(",", ":"))).encode()).hexdigest()
    return h


def validate_events(events) -> None:
    """Raise ``ValueError`` unless ``events`` is a well-formed contiguous log of one campaign."""
    if not isinstance(events, list):
        raise ValueError("ledger history is not a list")
    camp = None
    for i, e in enumerate(events):
        if not isinstance(e, dict) or e.get("seq") != i or not isinstance(e.get("type"), str):
            raise ValueError(f"ledger history malformed at event {i}")
        if e["type"] == "campaign":
            if camp is not None and e.get("campaign") != camp:
                raise ValueError("ledger history mixes campaigns")
            camp = e.get("campaign")


def checkpoint(events) -> dict:
    """Compact, verifiable summary of a history (stored with every snapshot and evidence artifact)."""
    return {"n_events": len(events), "digest": chain_digest(events)}


def extends(events, cp: dict | None) -> bool:
    """True when ``events`` contains the history summarised by checkpoint ``cp`` as a prefix."""
    if not cp or not cp.get("n_events"):
        return True
    if len(events) < cp["n_events"]:
        return False
    return cp.get("digest") is None or chain_digest(events, cp["n_events"]) == cp["digest"]


def _finite_nonneg(name, v, integer=False, positive=False):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ValueError(f"{name} must be a number, got {v!r}")
    if not math.isfinite(v) or v < 0 or (positive and v == 0):
        raise ValueError(f"{name} must be finite and {'> 0' if positive else '>= 0'}, got {v!r}")
    if integer and int(v) != v:
        raise ValueError(f"{name} must be an integer, got {v!r}")
    return v


@dataclass(frozen=True)
class Resources:
    gpu: str | None = "L4"
    cpu: float = 2.0
    memory_gib: float = 8.0

    def __post_init__(self):
        if self.gpu is not None and self.gpu not in DEFAULT_RATES["gpu"]:
            raise ValueError(f"unknown gpu {self.gpu!r}")
        _finite_nonneg("cpu", self.cpu, positive=True)
        _finite_nonneg("memory_gib", self.memory_gib, positive=True)

    def usd_per_second(self, rates=DEFAULT_RATES) -> float:
        g = rates["gpu"][self.gpu] if self.gpu else 0.0
        return g + self.cpu * rates["cpu_core"] + self.memory_gib * rates["memory_gib"]


@dataclass(frozen=True)
class Limits:
    max_budget_usd: float = 0.0
    max_jobs: int = 200
    max_runtime_s: int = 3600       # per batch (also the Modal function timeout)
    max_concurrency: int = 4
    max_retries: int = 1
    startup_s: float = 90.0         # container start + imports (charged to every invocation)
    model_load_s: float = 60.0      # checkpoint load (charged to every invocation)

    def __post_init__(self):
        _finite_nonneg("max_budget_usd", self.max_budget_usd)
        _finite_nonneg("max_jobs", self.max_jobs, integer=True, positive=True)
        _finite_nonneg("max_runtime_s", self.max_runtime_s, positive=True)
        _finite_nonneg("max_concurrency", self.max_concurrency, integer=True, positive=True)
        _finite_nonneg("max_retries", self.max_retries, integer=True)
        _finite_nonneg("startup_s", self.startup_s)
        _finite_nonneg("model_load_s", self.model_load_s)
        if self.max_concurrency > 8 or self.max_retries > 3 or self.max_runtime_s > 4 * 3600:
            raise ValueError("limits above the reviewed maxima (concurrency 8, retries 3, runtime 4 h)")


def estimate_batch(force_evals: int, seconds_per_eval: float, res: Resources, lim: Limits, rates=DEFAULT_RATES,
                   cpu_seconds: float = 0.0) -> dict:
    _finite_nonneg("force_evals", force_evals)
    _finite_nonneg("seconds_per_eval", seconds_per_eval)
    _finite_nonneg("cpu_seconds", cpu_seconds)
    runtime = lim.startup_s + lim.model_load_s + force_evals * seconds_per_eval + cpu_seconds
    usd = runtime * res.usd_per_second(rates)
    # a provider retry re-runs the whole invocation; a timed-out invocation runs to max_runtime_s
    per_attempt = max(usd, 0.0) if runtime <= lim.max_runtime_s else lim.max_runtime_s * res.usd_per_second(rates)
    return {"force_evals": int(force_evals), "runtime_s": runtime, "usd": usd, "usd_per_second": res.usd_per_second(rates),
            "reserve_usd": per_attempt * (1 + lim.max_retries), "exceeds_runtime_limit": runtime > lim.max_runtime_s}


# ------------------------------------------------------------------ durable ledger
ACTIVE = ("reserved", "submitting", "submitted", "ambiguous", "cancel_requested")   # reservation held
TERMINAL = ("completed", "failed", "cancelled", "released")


class Ledger:
    """Durable, append-only expenditure ledger of one campaign (see module docstring)."""

    MAX_CAS_RETRIES = 50

    def __init__(self, store, limits: Limits | None = None, clock=time.time):
        self.store, self.clock = store, clock
        self._limits = limits

    # ---------------------------------------------------------- log primitives
    def _read(self) -> list:
        try:
            ev = self.store.read()
        except Exception as exc:  # pylint: disable=broad-except
            raise LedgerUnavailable(f"ledger unreadable: {type(exc).__name__}: {exc}") from exc
        try:
            validate_events(ev)
        except ValueError as exc:
            raise LedgerUnavailable(f"ledger corrupt: {exc}") from exc
        return ev

    def _append(self, etype: str, check=None, **fields) -> dict:
        """Replay, check the invariant on the replayed state, claim the next slot atomically; retry on conflict."""
        for _ in range(self.MAX_CAS_RETRIES):
            events = self._read()
            st = replay(events)
            if check is not None:
                check(st)  # raises BudgetError
            ev = {"seq": len(events), "t": self.clock(), "type": etype, **fields}
            try:
                ok = self.store.try_append(len(events), ev)
            except Exception as exc:  # pylint: disable=broad-except
                # the write may or may not have landed: callers must treat this as ambiguous (fail closed)
                raise LedgerUnavailable(f"ledger write failed: {type(exc).__name__}: {exc}") from exc
            if ok:
                return ev
        raise LedgerUnavailable("ledger contention: could not claim a slot")

    def state(self) -> dict:
        return replay(self._read())

    # ---------------------------------------------------------- campaign
    def init_campaign(self, campaign: str, cap_usd: float, limits: Limits, actor: str = "") -> None:
        """Create the campaign with a cumulative cap. Idempotent. Once the campaign exists its cap is changed only by
        an explicit :meth:`set_cap` (an operator may have lowered it): re-initialization never resets it, and only
        updates the operational limits when they changed."""
        _finite_nonneg("cap_usd", cap_usd)

        def check(st):
            if st["campaign"] is not None and st["campaign"] != campaign:
                raise BudgetError(f"ledger belongs to campaign {st['campaign']!r}, not {campaign!r}")
        st = self.state()
        if st["campaign"] is not None:
            check(st)
            if st["limits"] == asdict(limits):
                return
            cap_usd = st["cap_usd"]  # keep the recorded cap
        self._append("campaign", check, campaign=campaign, cap_usd=float(cap_usd), limits=asdict(limits), actor=actor)

    # ---------------------------------------------------------- admission
    def admit(self, batch: str, plan_hash: str, estimate: dict, jobs, run_id: str, run_budget_usd: float,
              retry_failed: bool = False, actor: str = "", commit: str = "") -> str:
        """Reserve ``estimate['reserve_usd']`` for a new attempt of ``batch``; returns the attempt id.

        Refused when the campaign has no cap, the batch is active/completed (duplicate), a previous attempt failed and
        ``retry_failed`` is not set, the run's own authorized budget or the campaign's cumulative cap would be exceeded,
        or the estimated runtime exceeds the per-batch limit.
        """
        _finite_nonneg("run_budget_usd", run_budget_usd)
        reserve = _finite_nonneg("reserve_usd", float(estimate["reserve_usd"]))
        attempt = uuid.uuid4().hex[:16]

        def check(st):
            if st["campaign"] is None:
                raise BudgetError("campaign not initialised in the ledger (no cap): refused")
            lim = Limits(**st["limits"])
            if estimate.get("exceeds_runtime_limit"):
                raise BudgetError(f"batch {batch}: estimated runtime {estimate['runtime_s']:.0f}s > {lim.max_runtime_s}s")
            prev = [st["attempts"][a] for a in st["batches"].get(batch, [])]
            for p in prev:
                if p["state"] in ACTIVE or p["state"] == "completed":
                    raise BudgetError(f"batch {batch} already {p['state']} (attempt {p['id']}): duplicate refused")
            if any(p["state"] == "failed" for p in prev) and not retry_failed:
                raise BudgetError(f"batch {batch} failed before; retry needs explicit retry_failed")
            n_jobs = sum(len(a["jobs"]) for a in st["attempts"].values() if a["state"] in ACTIVE)
            if n_jobs + len(jobs) > lim.max_jobs:
                raise BudgetError(f"max_jobs {lim.max_jobs} exceeded")
            run_committed = sum(_charge(a) for a in st["attempts"].values() if a["run_id"] == run_id)
            if run_committed + reserve > run_budget_usd + 1e-12:
                raise BudgetError(f"run {run_id}: ${run_committed + reserve:.4f} > authorized ${run_budget_usd:.4f}")
            total = committed(st) + reserve
            if total > st["cap_usd"] + 1e-12:
                raise BudgetError(f"campaign cap: committed would be ${total:.4f} > cap ${st['cap_usd']:.2f}")
        self._append("reserve", check, attempt=attempt, batch=batch, plan_hash=plan_hash, reserve_usd=reserve,
                     usd_per_second=float(estimate.get("usd_per_second") or 0.0), jobs=list(jobs), run_id=run_id,
                     actor=actor, commit=commit)
        return attempt

    def _need(self, attempt, states):
        def check(st):
            a = st["attempts"].get(attempt)
            if a is None or a["state"] not in states:
                raise BudgetError(f"attempt {attempt} is {a and a['state']}, expected one of {states}")
        return check

    def submitting(self, attempt):
        """Written *before* the provider call: a crash after this point leaves the attempt ambiguous, never free."""
        self._append("submitting", self._need(attempt, ("reserved",)), attempt=attempt)

    def submitted(self, attempt, call_id: str):
        self._append("submitted", self._need(attempt, ("submitting", "ambiguous")), attempt=attempt, call_id=call_id)

    def submit_failed(self, attempt, error: str, definitely_not_submitted: bool):
        """``definitely_not_submitted`` only when the request provably never reached the provider (e.g. refused
        locally); otherwise the attempt becomes ``ambiguous`` and keeps its full reservation."""
        self._append("released" if definitely_not_submitted else "ambiguous",
                     self._need(attempt, ("reserved", "submitting")), attempt=attempt, error=str(error)[:300])

    def invocation(self, attempt, invocation: str, runtime_s: float | None, status: str = ""):
        """A provider-side execution of the attempt (one per Modal retry), observed from worker markers."""
        if runtime_s is not None:
            _finite_nonneg("runtime_s", runtime_s)
        st = self.state()
        old = st["attempts"].get(attempt, {}).get("invocations", {}).get(invocation)
        if old is not None and old.get("runtime_s") == runtime_s:
            return  # idempotent
        self._append("invocation", None, attempt=attempt, invocation=invocation, runtime_s=runtime_s, status=status)

    def settle(self, attempt, status: str, note: str = ""):
        """``status``: completed | failed | cancelled. Completed attempts are charged from observed invocations;
        failed/cancelled ones keep the full reservation because unobserved provider retries cannot be excluded."""
        if status not in ("completed", "failed", "cancelled"):
            raise ValueError(status)
        self._append("settle", self._need(attempt, ACTIVE), attempt=attempt, status=status, note=note)

    def cancel_requested(self, attempt):
        self._append("cancel_requested", self._need(attempt, ("submitted", "ambiguous")), attempt=attempt)

    def release_unobserved(self, attempt, actor: str, reason: str):
        """Operator decision (reconciliation): an *ambiguous* attempt with no worker marker after its deadline is
        released. Explicit, logged, never automatic."""
        self._append("released", self._need(attempt, ("ambiguous",)), attempt=attempt, error=reason, actor=actor)

    def provider_billing(self, usd: float, period: str, source: str, actor: str = ""):
        _finite_nonneg("usd", usd)
        self._append("billing", None, usd=float(usd), period=period, source=source, actor=actor)

    def set_cap(self, cap_usd: float, actor: str, reason: str):
        _finite_nonneg("cap_usd", cap_usd)
        self._append("cap", None, cap_usd=float(cap_usd), actor=actor, reason=reason)

    # ---------------------------------------------------------- views
    def outstanding(self) -> dict:
        st = self.state()
        return {k: a for k, a in st["attempts"].items() if a["state"] in ACTIVE}

    def summary(self, run_id: str | None = None) -> dict:
        return summarize(self.state(), run_id)


def _invocation_usd(a: dict, lim: Limits) -> tuple:
    """Estimated cost of the observed invocations; unknown runtimes are charged at the timeout."""
    usd, unknown = 0.0, 0
    for inv in a["invocations"].values():
        rt = inv.get("runtime_s")
        if rt is None:
            unknown += 1
            rt = lim.max_runtime_s
        usd += (rt + lim.startup_s) * a["usd_per_second"]
    return usd, unknown


def _charge(a: dict) -> float:
    if a["state"] in ACTIVE or a["state"] in ("failed", "cancelled"):
        return a["reserve_usd"] if a["settled_usd"] is None else max(a["settled_usd"], 0.0)
    if a["state"] == "completed":
        return a["settled_usd"]
    return 0.0  # released (provably never submitted, or operator-released after reconciliation)


def committed(st) -> float:
    return sum(_charge(a) for a in st["attempts"].values())


def replay(events: list) -> dict:
    st = {"campaign": None, "cap_usd": 0.0, "limits": asdict(Limits()), "attempts": {}, "batches": {}, "billing": [],
          "n_events": len(events)}
    for e in events:
        t = e["type"]
        if t == "campaign":
            st.update(campaign=e["campaign"], cap_usd=e["cap_usd"], limits=e["limits"])
        elif t == "cap":
            st["cap_usd"] = e["cap_usd"]
        elif t == "billing":
            st["billing"].append({k: e[k] for k in ("usd", "period", "source", "t")})
        elif t == "reserve":
            st["attempts"][e["attempt"]] = {"id": e["attempt"], "batch": e["batch"], "plan_hash": e["plan_hash"],
                                            "reserve_usd": e["reserve_usd"], "usd_per_second": e["usd_per_second"],
                                            "jobs": e["jobs"], "run_id": e["run_id"], "state": "reserved",
                                            "commit": e.get("commit", ""),
                                            "call_id": None, "invocations": {}, "settled_usd": None, "t_reserve": e["t"],
                                            "t_submit": None, "error": None, "note": ""}
            st["batches"].setdefault(e["batch"], []).append(e["attempt"])
        else:
            a = st["attempts"].get(e.get("attempt"))
            if a is None:
                continue
            if t == "submitting":
                a["state"], a["t_submit"] = "submitting", e["t"]
            elif t == "submitted":
                a["state"], a["call_id"] = "submitted", e["call_id"]
            elif t in ("ambiguous", "released"):
                a["state"], a["error"] = t, e.get("error")
            elif t == "cancel_requested":
                a["state"] = "cancel_requested"
            elif t == "invocation":
                a["invocations"][e["invocation"]] = {"runtime_s": e["runtime_s"], "status": e.get("status")}
            elif t == "settle":
                lim = Limits(**st["limits"])
                obs, unknown = _invocation_usd(a, lim)
                if e["status"] == "completed" and a["invocations"]:
                    a["settled_usd"] = obs
                else:  # failed / cancelled / nothing observed: the conservative reservation is retained
                    a["settled_usd"] = max(a["reserve_usd"], obs)
                a["state"], a["note"], a["unknown_runtime_invocations"] = e["status"], e.get("note", ""), unknown
    return st


def summarize(st, run_id: str | None = None) -> dict:
    """Campaign totals; with ``run_id`` also the share of one benchmark run (its authorization is enforced on it)."""
    by = {}
    for a in st["attempts"].values():
        by[a["state"]] = by.get(a["state"], 0) + 1
    held = sum(a["reserve_usd"] for a in st["attempts"].values() if a["state"] in ACTIVE)
    settled = sum(_charge(a) for a in st["attempts"].values() if a["state"] in TERMINAL)
    billed = [b["usd"] for b in st["billing"]]
    return {"campaign": st["campaign"], "cap_usd": st["cap_usd"], "committed_usd": committed(st),
            "reserved_outstanding_usd": held, "estimated_settled_usd": settled,
            "remaining_usd": st["cap_usd"] - committed(st), "attempts": by,
            "provider_invocations": sum(len(a["invocations"]) for a in st["attempts"].values()),
            "verified_provider_usd": sum(billed) if billed else None, "billing_entries": st["billing"],
            "n_events": st["n_events"],
            **({"run_id": run_id,
                "run_committed_usd": sum(_charge(a) for a in st["attempts"].values() if a["run_id"] == run_id),
                "run_reserved_outstanding_usd": sum(a["reserve_usd"] for a in st["attempts"].values()
                                                    if a["run_id"] == run_id and a["state"] in ACTIVE)}
               if run_id else {}),
            "note": "committed = outstanding reservations + settled estimates (failed/cancelled keep the reservation). "
                    "Estimates from configurable rates; only verified provider billing is authoritative."}
