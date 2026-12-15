"""Planning: campaign stage -> complete experimental blocks -> batches -> cost -> immutable manifest.

Pure and offline: no provider is contacted, no credentials are needed.

Experimental blocks
-------------------
A *block* is the unit that must be kept or dropped as a whole: every job of one comparison that shares the system,
seed (hence the identical starting structure and paired random streams), calculator spec (model, head, dtype,
checkpoint pin), relaxation settings and force-evaluation budget, for **all** methods of that comparison
(placement: all placement methods in one job; search: all methods of one *ensemble*). Workload reduction to fit a
budget removes whole seeds (all blocks of that seed) from the end; it never drops a method or a single seed of one
method. If fewer than ``min_seeds`` complete seeds fit, planning **refuses** and reports the minimum expenditure.

Throughput
----------
Paid stages after calibration (``requires_measured_throughput``) are sized only from *measured* seconds per force
evaluation for the same calculator spec and GPU type (``throughput.json`` from the calibration report), with a 1.5x
safety factor; the campaign's assumed value is used only for the calibration stage itself.

Immutability
------------
``plan_hash`` is the SHA-256 of the canonical JSON of the whole manifest except ``plan_hash`` and ``planned_at``
(job specs, limits, rates, resources, estimates, commit, campaign-config hash, environment fingerprint, checkpoint
pins). :func:`verify` recomputes it and compares the manifest against the *current* checkout before execution.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import time
from dataclasses import asdict

from benchmarks.cloud.budget import ALLOWED_GPUS, DEFAULT_RATES, Limits, Resources, estimate_batch
from benchmarks.mlip.run import estimated_force_evals, expand

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SCHEMA = 2
SAMPLING_CPU_S = 120.0  # per sampling job (geometry only), from the smoke run scaled conservatively
SAFETY = 1.5
ENV_FILES = ("benchmarks/cloud/modal_app.py", "benchmarks/cloud/worker.py", "benchmarks/requirements/modal-worker.txt")


class PlanError(ValueError):
    """The requested plan is not admissible (reason in the message)."""


def canonical(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode()).hexdigest()


def environment_fingerprint() -> dict:
    """Hashes of the files that define the remote execution environment (image + pinned dependencies)."""
    out = {}
    for rel in ENV_FILES:
        p = os.path.join(REPO, rel)
        with open(p, "rb") as f:
            out[rel] = hashlib.sha256(f.read()).hexdigest()
    out["python"] = "3.13"
    return out


def git_commit() -> str | None:
    env = os.environ.get("GG_COMMIT") or os.environ.get("GITHUB_SHA")
    if env:
        return env
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True,
                              cwd=REPO).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _legacy_commit() -> str:
    from benchmarks.mlip.placement import LEGACY_COMMIT  # pylint: disable=import-outside-toplevel
    return LEGACY_COMMIT


def batch_id(jobs) -> str:
    return hashlib.sha256(",".join(sorted(j["id"] for j in jobs)).encode()).hexdigest()[:16]


def block_key(job) -> str:
    """Jobs with the same key form one paired experimental block."""
    from benchmarks.mlip.global_search import METHODS  # pylint: disable=import-outside-toplevel
    ens = METHODS[job["method"]]["ensemble"] if job["kind"] == "search" else job["kind"]
    calc = canonical(job.get("calculator"))
    return canonical([job["kind"], job.get("system", job.get("case")), job["seed"], ens, calc, job.get("relax"),
                      job.get("budget"), job.get("n")])


def check_blocks(jobs, campaign) -> dict:
    """Every block must contain all methods of its comparison; returns {block: [job ids]}."""
    from benchmarks.mlip.global_search import METHODS  # pylint: disable=import-outside-toplevel
    blocks = {}
    for j in jobs:
        blocks.setdefault(block_key(j), []).append(j)
    for k, js in blocks.items():
        if js[0]["kind"] == "search":
            ens = METHODS[js[0]["method"]]["ensemble"]
            want = {m for m in campaign["search"]["methods"] if METHODS[m]["ensemble"] == ens}
            have = {j["method"] for j in js}
            if have != want:
                raise PlanError(f"incomplete block {k}: methods {sorted(have)} != {sorted(want)}")
        if js[0]["kind"] == "placement" and set(js[0]["methods"]) != set(campaign["placement"]["methods"]):
            raise PlanError(f"incomplete placement block {k}")
    return {k: [j["id"] for j in js] for k, js in blocks.items()}


def measured_spe(throughput: dict | None, calc_spec: dict, gpu: str) -> float | None:
    """Seconds per force evaluation measured for exactly this calculator and GPU (max over systems, x SAFETY)."""
    if not throughput:
        return None
    from benchmarks.mlip.calculators import spec_key  # pylint: disable=import-outside-toplevel
    if throughput.get("calculator") != spec_key({k: v for k, v in calc_spec.items() if k != "cache_dir"}) or \
            throughput.get("gpu") != gpu:
        return None
    vals = [v["seconds_per_force_eval"] for k, v in throughput.get("systems", {}).items() if k.endswith("/cuda")]
    return max(vals) * SAFETY if vals else None


def make_batches(jobs, spe, target_batch_s: float):
    groups = {}
    for j in jobs:
        groups.setdefault(canonical(j.get("calculator")), []).append(j)
    batches = []
    for _, js in groups.items():
        cur, t = [], 0.0
        for j in js:
            dt = estimated_force_evals(j) * spe + (SAMPLING_CPU_S if j["kind"] == "sampling" else 0.0)
            if cur and t + dt > target_batch_s:
                batches.append(cur)
                cur, t = [], 0.0
            cur.append(j)
            t += dt
        if cur:
            batches.append(cur)
    return batches


def _plan_jobs(campaign, jobs, gpu, spe, src, lim, rates, target_batch_s):
    res = Resources(gpu=gpu)
    out = []
    for b in make_batches(jobs, spe, target_batch_s):
        fe = sum(estimated_force_evals(j) for j in b)
        cpu_s = SAMPLING_CPU_S * sum(j["kind"] == "sampling" for j in b)
        est = estimate_batch(fe, spe, res, lim, rates, cpu_s)
        out.append({"batch": batch_id(b), "resources": asdict(res), "throughput_source": src,
                    "seconds_per_force_eval": spe, "jobs": [j["id"] for j in b], "job_specs": b, "estimate": est})
    return out


def plan(campaign: dict, stage: str, gpu: str = "L4", authorized_usd: float = 0.0, n_seeds: int | None = None,
         throughput: dict | None = None, rates=DEFAULT_RATES, target_batch_s: float = 1200.0, systems=None) -> dict:
    """Immutable manifest of one campaign stage. Raises :class:`PlanError` when no admissible plan exists."""
    if gpu not in ALLOWED_GPUS:
        raise PlanError(f"gpu {gpu!r} not in {ALLOWED_GPUS}")
    st = campaign.get("stages", {}).get(stage)
    if st is None:
        raise PlanError(f"campaign {campaign['campaign']} has no stage {stage!r}")
    if not isinstance(authorized_usd, (int, float)) or authorized_usd != authorized_usd or authorized_usd < 0:
        raise PlanError("authorized budget must be a finite number >= 0")
    if authorized_usd > st["max_usd"]:
        raise PlanError(f"authorized ${authorized_usd:.2f} exceeds stage allocation ${st['max_usd']:.2f}")
    lim = Limits(**{**campaign.get("limits", {}), "max_budget_usd": float(authorized_usd)})
    calc = campaign["calculator"]
    if st.get("requires_measured_throughput"):
        spe = measured_spe(throughput, {**calc, "device": "cuda"}, gpu)
        if spe is None:
            raise PlanError(f"stage {stage} needs measured throughput for {calc} on {gpu} (run the calibration stage "
                            "and pass its throughput.json); assumed GPU performance is not used for sizing")
        src = "measured"
    else:
        spe, src = campaign["cost"]["seconds_per_force_eval"]["gpu"], "assumed"
    seeds_all = list(campaign["seeds"])
    max_seeds = len(seeds_all) if n_seeds is None else int(n_seeds)
    if max_seeds < 1 or max_seeds > len(seeds_all):
        raise PlanError(f"n_seeds must be in 1..{len(seeds_all)}")
    min_seeds = int(st.get("min_seeds", 1))
    if max_seeds < min_seeds:
        raise PlanError(f"n_seeds {max_seeds} < min_seeds {min_seeds} for a paired comparison")

    def for_seeds(k):
        c = {**campaign, "seeds": seeds_all[:k]}
        jobs = expand(c, "gpu", tuple(st["kinds"]))
        if systems:
            jobs = [j for j in jobs if j.get("system") in systems]
        if not jobs:
            raise PlanError("no jobs for this selection")
        blocks = check_blocks(jobs, campaign) if set(st["kinds"]) & {"search", "placement"} else {}
        return jobs, blocks, _plan_jobs(campaign, jobs, gpu, spe, src, lim, rates, target_batch_s)

    k, chosen = max_seeds, None
    while k >= min_seeds:
        jobs, blocks, batches = for_seeds(k)
        total = sum(b["estimate"]["reserve_usd"] for b in batches)
        if any(b["estimate"]["exceeds_runtime_limit"] for b in batches):
            raise PlanError("a batch exceeds the per-batch runtime limit; lower target_batch_s or the job size")
        if total <= authorized_usd + 1e-12:
            chosen = (k, jobs, blocks, batches, total)
            break
        k -= 1
    minimum = sum(b["estimate"]["reserve_usd"] for b in for_seeds(min_seeds)[2])
    if chosen is None:
        raise PlanError(f"no complete experimental block set fits ${authorized_usd:.2f}: the minimum ({min_seeds} "
                        f"paired seed(s), all methods) reserves ${minimum:.4f}")
    k, jobs, blocks, batches, total = chosen
    from benchmarks.mlip.calculators import MACE_MODELS, normalize  # pylint: disable=import-outside-toplevel
    model = normalize({**calc, "device": "cuda"})
    info = MACE_MODELS.get(model["model"], {})
    m = {"schema": SCHEMA, "campaign": campaign["campaign"], "stage": stage, "gpu": gpu, "device": "cuda",
         "git_commit": git_commit(), "legacy_commit": _legacy_commit(), "config_sha256": sha256_text(canonical(campaign)),
         "environment": environment_fingerprint(), "calculator": model,
         "checkpoint": {"url": info.get("url"), "sha256": model.get("checkpoint_sha256") or info.get("sha256"),
                        "license": info.get("license"), "redistributable": info.get("redistributable")},
         "authorized_usd": float(authorized_usd), "stage_max_usd": st["max_usd"], "campaign_cap_usd": campaign["cap_usd"],
         "limits": asdict(lim), "rates": rates, "seeds": seeds_all[:k], "n_seeds_requested": max_seeds,
         "seeds_dropped": seeds_all[k:max_seeds], "blocks": blocks, "n_blocks": len(blocks), "n_jobs": len(jobs),
         "n_batches": len(batches), "batches": batches, "throughput_source": src, "seconds_per_force_eval": spe,
         "total_force_evals": sum(b["estimate"]["force_evals"] for b in batches),
         "total_estimated_usd": sum(b["estimate"]["usd"] for b in batches), "total_reserve_usd": total,
         "minimum_reserve_usd": minimum, "fits_budget": total <= authorized_usd + 1e-12,
         "planner": {"python": platform.python_version()}, "planned_at": time.time()}
    m["plan_hash"] = plan_hash(m)
    return m


INPUT_KEYS = ("campaign", "stage", "model", "head", "dtype", "gpu", "authorized_usd", "n_seeds", "systems",
              "search_budget", "throughput")


def campaign_for(inputs: dict) -> dict:
    """The campaign configuration a plan is made from: the committed YAML plus the allowlisted plan inputs."""
    from benchmarks.mlip.run import load_campaign  # pylint: disable=import-outside-toplevel
    c = load_campaign(inputs["campaign"])
    model, head, dtype = inputs.get("model"), inputs.get("head"), inputs.get("dtype")
    if model:
        alts = [c["calculator"]] + c.get("alt_calculators", [])
        match = [a for a in alts if a["model"] == model and (head or None) == a.get("head")]
        if not match:
            raise PlanError(f"model {model!r} head {head!r} is not in the campaign's calculator allowlist")
        c["calculator"] = dict(match[0])
    if dtype:
        if dtype not in ("float32", "float64"):
            raise PlanError("dtype must be float32 or float64")
        c["calculator"]["dtype"] = dtype
    c.pop("alt_calculators", None)
    sb = inputs.get("search_budget")
    if sb:
        if not isinstance(sb, int) or not 20 <= sb <= 5000:
            raise PlanError("search budget must be an integer force-evaluation count in 20..5000")
        if "search" in c:
            c["search"] = {**c["search"], "budget": sb}
    return c


def plan_from_inputs(inputs: dict) -> dict:
    unknown = set(inputs) - set(INPUT_KEYS)
    if unknown:
        raise PlanError(f"unknown plan inputs {sorted(unknown)}")
    c = campaign_for(inputs)
    m = plan(c, inputs["stage"], inputs.get("gpu") or "L4", float(inputs.get("authorized_usd") or 0.0),
             inputs.get("n_seeds"), inputs.get("throughput"), systems=inputs.get("systems") or None)
    m["inputs"] = {k: inputs.get(k) for k in INPUT_KEYS}
    m["plan_hash"] = plan_hash(m)
    return m


def plan_hash(manifest: dict) -> str:
    core = {k: v for k, v in manifest.items() if k not in ("plan_hash", "planned_at")}
    return sha256_text(canonical(core))


def verify(manifest: dict, expected_hash: str, campaign: dict | None, authorized_usd: float,
           commit: str | None = None) -> None:
    """Refuse (raise :class:`PlanError`) unless the manifest is exactly the authorized, current plan.

    Besides the field checks, the plan is **regenerated** from the trusted checkout with the recorded inputs and must
    reproduce the same hash: a manifest that trusted code at this commit would not produce is never executed, even
    if its own hash is self-consistent (e.g. an artifact uploaded by an untrusted workflow run)."""
    problems = []
    if campaign is None:
        try:
            campaign = campaign_for(manifest.get("inputs") or {})
        except (PlanError, KeyError, OSError) as exc:
            raise PlanError(f"manifest inputs invalid: {exc}") from exc
    if not expected_hash or manifest.get("plan_hash") != expected_hash:
        problems.append("plan hash does not match the authorized hash")
    if plan_hash(manifest) != manifest.get("plan_hash"):
        problems.append("manifest content was modified after planning (hash mismatch)")
    if manifest.get("schema") != SCHEMA:
        problems.append(f"manifest schema {manifest.get('schema')} != {SCHEMA}")
    if manifest.get("git_commit") != (commit or git_commit()):
        problems.append(f"manifest commit {manifest.get('git_commit')} != current {commit or git_commit()}")
    if manifest.get("config_sha256") != sha256_text(canonical(campaign)):
        problems.append("campaign configuration changed since planning")
    if manifest.get("environment") != environment_fingerprint():
        problems.append("execution environment (image definition / pinned requirements) changed since planning")
    from benchmarks.mlip.calculators import MACE_MODELS  # pylint: disable=import-outside-toplevel
    info = MACE_MODELS.get(manifest.get("calculator", {}).get("model"), {})
    if info and manifest.get("checkpoint", {}).get("sha256") != (manifest["calculator"].get("checkpoint_sha256")
                                                                 or info.get("sha256")):
        problems.append("checkpoint pin differs from the current model registry")
    if manifest.get("gpu") not in ALLOWED_GPUS:
        problems.append("gpu not allowed")
    if not (isinstance(authorized_usd, (int, float)) and authorized_usd > 0):
        problems.append("authorized budget must be > 0")
    elif manifest.get("total_reserve_usd", float("inf")) > authorized_usd + 1e-12:
        problems.append(f"plan reserves ${manifest.get('total_reserve_usd'):.4f} > authorized ${authorized_usd:.2f}")
    if manifest.get("authorized_usd") != authorized_usd:
        problems.append("authorized budget differs from the budget the plan was made for")
    st = campaign.get("stages", {}).get(manifest.get("stage"), {})
    if not st or manifest.get("total_reserve_usd", 0) > st.get("max_usd", 0) + 1e-12:
        problems.append("plan exceeds its stage allocation")
    for b in manifest.get("batches", []):
        if batch_id(b["job_specs"]) != b["batch"] or [j["id"] for j in b["job_specs"]] != b["jobs"]:
            problems.append(f"batch {b.get('batch')} identity mismatch")
        from benchmarks.mlip.run import job_id  # pylint: disable=import-outside-toplevel
        for j in b["job_specs"]:
            if job_id({k: v for k, v in j.items() if k != "id"}) != j["id"]:
                problems.append(f"job {j.get('id')} spec does not match its id")
    if not problems and manifest.get("inputs"):
        saved = os.environ.get("GG_COMMIT")
        os.environ["GG_COMMIT"] = commit or git_commit() or ""
        try:
            again = plan_from_inputs(manifest["inputs"])
        except PlanError as exc:
            problems.append(f"plan cannot be regenerated: {exc}")
        else:
            if again["plan_hash"] != manifest["plan_hash"]:
                problems.append("regenerated plan differs from the manifest (not produced by this checkout)")
        finally:
            if saved is None:
                os.environ.pop("GG_COMMIT", None)
            else:
                os.environ["GG_COMMIT"] = saved
    elif not manifest.get("inputs"):
        problems.append("manifest has no recorded plan inputs")
    if problems:
        raise PlanError("; ".join(problems))


def write(manifest: dict, path: str):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)


def load(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        return json.load(f)
