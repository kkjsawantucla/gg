"""Application-level expenditure control for cloud benchmark workers.

The ledger is one JSON file owned by the single submitting process (the machine running ``modal run``); workers never
write to it, so there are no concurrent writers. It records, per batch:

``reserved``   estimated cost reserved *before* submission (conservative: every relaxation at its step limit, plus
               container start and model load, times ``1 + max_retries`` because retries are billed);
``submitted``  the provider call id (for cancellation);
``settled``    estimated cost from the measured runtime (completed, failed and cancelled batches are all charged);
``provider``   provider-reported billing, entered by hand from the Modal dashboard (never inferred).

Admission refuses a batch when ``reserved + settled + new reservation > max_budget_usd``; the default budget is $0, so
nothing paid can be admitted unless a budget is set explicitly. A batch already reserved, submitted or completed is
never admitted twice (duplicate prevention); completed batches are skipped on resume.

**Limitation:** these are estimates from configurable rates and measured wall time. They cannot guarantee an exact
provider-side ceiling (billing granularity, container start-up, idle scale-down time, price changes, rounding). Set a
workspace spending limit in the Modal dashboard as the hard backstop.
"""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass, asdict

# Approximate Modal list prices (USD per second). VERIFY against https://modal.com/pricing before authorizing a run;
# override with --rates or the `rates` mapping of a campaign.
DEFAULT_RATES = {"gpu": {"L4": 0.000222, "T4": 0.000164, "A10G": 0.000306, "A100-40GB": 0.000583, "H100": 0.001097},
                 "cpu_core": 0.0000131, "memory_gib": 0.00000222}


@dataclass(frozen=True)
class Resources:
    gpu: str | None = "L4"
    cpu: float = 2.0
    memory_gib: float = 8.0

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
    startup_s: float = 90.0         # container start + imports (charged to every batch)
    model_load_s: float = 60.0      # checkpoint load (charged to every batch)


class BudgetError(RuntimeError):
    """Admission refused."""


def estimate_batch(force_evals: int, seconds_per_eval: float, res: Resources, lim: Limits, rates=DEFAULT_RATES,
                   cpu_seconds: float = 0.0) -> dict:
    runtime = lim.startup_s + lim.model_load_s + force_evals * seconds_per_eval + cpu_seconds
    usd = runtime * res.usd_per_second(rates)
    return {"force_evals": int(force_evals), "runtime_s": runtime, "usd": usd,
            "reserve_usd": usd * (1 + lim.max_retries), "exceeds_runtime_limit": runtime > lim.max_runtime_s}


class Ledger:
    def __init__(self, path: str, limits: Limits | None = None):
        self.path = path
        self.data = {"limits": asdict(limits or Limits()), "batches": {}, "provider_billed_usd": None, "events": []}
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                self.data = json.load(f)
            if limits is not None:  # the budget may be changed explicitly; history is kept
                self.data["limits"] = asdict(limits)

    @property
    def limits(self) -> Limits:
        return Limits(**self.data["limits"])

    def save(self):
        os.makedirs(os.path.dirname(os.path.abspath(self.path)), exist_ok=True)
        tmp = self.path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=1)
        os.replace(tmp, self.path)

    def _log(self, what, **kw):
        self.data["events"].append({"t": time.time(), "event": what, **kw})

    def committed_usd(self) -> float:
        tot = 0.0
        for b in self.data["batches"].values():
            if b["state"] in ("reserved", "submitted"):
                tot += b["reserve_usd"]
            else:
                tot += b.get("settled_usd") or 0.0
        return tot

    def state(self, batch_id) -> str | None:
        b = self.data["batches"].get(batch_id)
        return b["state"] if b else None

    def admit(self, batch_id: str, estimate: dict, job_ids) -> None:
        lim = self.limits
        st = self.state(batch_id)
        if st in ("reserved", "submitted", "completed"):
            raise BudgetError(f"batch {batch_id} already {st}: duplicate submission refused")
        if estimate["exceeds_runtime_limit"]:
            raise BudgetError(f"batch {batch_id} estimated {estimate['runtime_s']:.0f}s > max_runtime_s {lim.max_runtime_s}")
        n_jobs = sum(len(b["jobs"]) for b in self.data["batches"].values() if b["state"] != "cancelled")
        if n_jobs + len(job_ids) > lim.max_jobs:
            raise BudgetError(f"max_jobs {lim.max_jobs} exceeded")
        new = self.committed_usd() + estimate["reserve_usd"]
        if new > lim.max_budget_usd + 1e-12:
            raise BudgetError(f"reservation ${estimate['reserve_usd']:.4f} would bring committed spend to ${new:.4f} "
                              f"> max_budget_usd ${lim.max_budget_usd:.2f}")
        self.data["batches"][batch_id] = {"state": "reserved", "jobs": list(job_ids), "reserve_usd": estimate["reserve_usd"],
                                          "estimate": estimate, "call_id": None, "settled_usd": None, "runtime_s": None,
                                          "attempts": 0}
        self._log("reserve", batch=batch_id, usd=estimate["reserve_usd"])
        self.save()

    def submitted(self, batch_id, call_id):
        b = self.data["batches"][batch_id]
        b["state"], b["call_id"] = "submitted", call_id
        b["attempts"] += 1
        self._log("submit", batch=batch_id, call_id=call_id)
        self.save()

    def settle(self, batch_id, status: str, runtime_s: float | None, usd_per_second: float):
        """``status``: completed | failed | cancelled. Unknown runtime is charged at the full reservation."""
        b = self.data["batches"][batch_id]
        lim = self.limits
        if runtime_s is None:
            usd = b["reserve_usd"]
        else:
            usd = (runtime_s + lim.startup_s) * usd_per_second
        b.update(state=status, runtime_s=runtime_s, settled_usd=usd)
        self._log("settle", batch=batch_id, status=status, usd=usd)
        self.save()

    def release(self, batch_id):
        """Drop a reservation that was never submitted (e.g. submission refused or aborted)."""
        b = self.data["batches"].get(batch_id)
        if b and b["state"] == "reserved":
            del self.data["batches"][batch_id]
            self._log("release", batch=batch_id)
            self.save()

    def pending_calls(self) -> dict:
        return {k: b["call_id"] for k, b in self.data["batches"].items() if b["state"] == "submitted" and b["call_id"]}

    def summary(self) -> dict:
        by = {}
        for b in self.data["batches"].values():
            by[b["state"]] = by.get(b["state"], 0) + 1
        return {"max_budget_usd": self.limits.max_budget_usd, "committed_estimated_usd": self.committed_usd(),
                "settled_estimated_usd": sum(b.get("settled_usd") or 0.0 for b in self.data["batches"].values()),
                "batches": by, "provider_billed_usd": self.data["provider_billed_usd"],
                "note": "estimated from configurable rates and measured runtime; provider billing is authoritative"}
