"""GitHub Actions helpers for the benchmark workflows (no third-party code, no shell interpolation).

Workflow inputs are passed to this module **only through environment variables** (``INPUT_*``), validated against
explicit allowlists / regular expressions, and written to ``$GITHUB_OUTPUT``; workflow ``run:`` scripts never
interpolate ``${{ inputs.* }}`` directly.

    python -m benchmarks.cloud.gha inputs plan|execute|retrieve|cancel|cpu
    python -m benchmarks.cloud.gha source-run --run-id N --workflow bench-plan.yml
    python -m benchmarks.cloud.gha scan DIR [DIR ...]
"""
from __future__ import annotations

import json
import os
import re
import sys
import urllib.request

CAMPAIGNS = ("pilot",)
STAGES = ("calibration", "placement", "search")
SYSTEMS = ("all", "formate-cu111", "oh-cu111")
MODELS = ("mace-mp-0-small", "mace-omat-0-small", "mace-mh-1")
HEADS = ("none", "oc20_usemppbe", "omat_pbe", "mp_pbe_refit_add", "matpes_r2scan", "omol", "spice_wB97M")
GPUS = ("L4", "T4", "A10G")
DTYPES = ("float32", "float64")
CANCEL_ACTIONS = ("inspect", "reconcile", "cancel", "release-ambiguous", "record-billing", "resources", "initialize",
                  "restore-ledger", "acknowledge-results-loss")
CONFIRM_WORDS = {"release-ambiguous": "RELEASE", "restore-ledger": "RESTORE", "acknowledge-results-loss": "ACKNOWLEDGE"}
RE_USD = re.compile(r"^(0|[1-9][0-9]?)(\.[0-9]{1,2})?$")      # 0 .. 99.99, at most two decimals
RE_INT = re.compile(r"^[1-9][0-9]{0,4}$")
RE_RUN = re.compile(r"^[1-9][0-9]{0,19}$")
RE_HASH = re.compile(r"^[0-9a-f]{64}$")
RE_ATTEMPT = re.compile(r"^[0-9a-f]{16}$")
RE_PERIOD = re.compile(r"^[0-9]{4}-[0-9]{2}(-[0-9]{2})?(/[0-9]{4}-[0-9]{2}(-[0-9]{2})?)?$")
MAX_AUTHORIZED_USD = 5.00   # nothing above the pilot cap can be authorized from the UI without a code change


class InputError(ValueError):
    pass


def _get(name, required=True, default=""):
    v = os.environ.get(f"INPUT_{name.upper()}", default).strip()
    if required and not v:
        raise InputError(f"input {name} is required")
    return v


def _choice(name, allowed, default=None):
    v = _get(name, default is None, default or "")
    if v not in allowed:
        raise InputError(f"input {name}={v!r} not in {allowed}")
    return v


def _usd(name, positive=False):
    v = _get(name)
    if not RE_USD.match(v):
        raise InputError(f"input {name} must be a dollar amount like 0.50")
    x = float(v)
    if positive and x <= 0:
        raise InputError(f"input {name} must be > 0")
    if x > MAX_AUTHORIZED_USD:
        raise InputError(f"input {name} exceeds the ${MAX_AUTHORIZED_USD:.2f} pilot maximum")
    return v


def _regex(name, rx, required=True):
    v = _get(name, required)
    if v and not rx.match(v):
        raise InputError(f"input {name} has an invalid format")
    return v


def validate(kind: str) -> dict:
    out = {}
    if kind in ("plan",):
        out["campaign"] = _choice("campaign", CAMPAIGNS)
        out["stage"] = _choice("stage", STAGES)
        out["system"] = _choice("system", SYSTEMS, "all")
        out["model"] = _choice("model", MODELS)
        out["head"] = _choice("head", HEADS, "none")
        if (out["model"] == "mace-mh-1") != (out["head"] != "none"):
            raise InputError("mace-mh-1 needs an explicit head; other models take head=none")
        out["gpu"] = _choice("gpu", GPUS)
        out["precision"] = _choice("precision", DTYPES)
        out["budget_usd"] = _usd("budget_usd")
        out["search_budget"] = _regex("search_budget", RE_INT, required=False)
        if out["search_budget"] and not 20 <= int(out["search_budget"]) <= 5000:
            raise InputError("search_budget must be 20..5000 force evaluations")
        out["n_seeds"] = _regex("n_seeds", RE_INT)
        if int(out["n_seeds"]) > 10:
            raise InputError("n_seeds must be <= 10")
        out["calibration_run_id"] = _regex("calibration_run_id", RE_RUN, required=False)
    elif kind == "execute":
        out["plan_run_id"] = _regex("plan_run_id", RE_RUN)
        out["plan_hash"] = _regex("plan_hash", RE_HASH)
        out["budget_usd"] = _usd("budget_usd", positive=True)
        if _get("confirm") != "EXECUTE":
            raise InputError("type EXECUTE in the confirmation field to authorize paid execution")
    elif kind == "retrieve":
        out["plan_run_id"] = _regex("plan_run_id", RE_RUN)
    elif kind == "cancel":
        out["campaign"] = _choice("campaign", CAMPAIGNS)
        out["action"] = _choice("action", CANCEL_ACTIONS)
        out["attempt"] = _regex("attempt", RE_ATTEMPT, required=False)
        word = CONFIRM_WORDS.get(out["action"])
        if word and _get("confirm", required=False) != word:
            raise InputError(f"type {word} in the confirmation field for action {out['action']}")
        if out["action"] == "record-billing":
            out["usd"] = _regex("usd", re.compile(r"^[0-9]{1,3}(\.[0-9]{1,4})?$"))
            out["period"] = _regex("period", RE_PERIOD)
    elif kind == "cpu":
        out["model"] = _choice("model", MODELS)
        out["head"] = _choice("head", HEADS, "none")
        if (out["model"] == "mace-mh-1") != (out["head"] != "none"):
            raise InputError("mace-mh-1 needs an explicit head; other models take head=none")
        out["precision"] = _choice("precision", DTYPES)
    else:
        raise InputError(f"unknown input set {kind}")
    return out


def write_outputs(d: dict):
    path = os.environ.get("GITHUB_OUTPUT")
    lines = "".join(f"{k}={v}\n" for k, v in d.items())  # values are allowlisted: no newlines possible
    if path:
        with open(path, "a", encoding="utf-8") as f:
            f.write(lines)
    else:
        sys.stdout.write(lines)


def source_run(run_id: str, workflow: str, sha: str, repo: str, token: str, api=None) -> dict:
    """Refuse artifacts from any run except a successful ``workflow_dispatch`` of ``workflow`` on ``main`` at ``sha``
    in this repository (fork pull-request runs upload artifacts to the same repository and are rejected here)."""
    if not RE_RUN.match(run_id):
        raise InputError("bad run id")
    if api is None:
        def api(url):
            req = urllib.request.Request(url, headers={"Authorization": f"Bearer {token}",
                                                       "Accept": "application/vnd.github+json"})
            with urllib.request.urlopen(req, timeout=30) as r:  # nosec: fixed GitHub API host
                return json.load(r)
    run = api(f"https://api.github.com/repos/{repo}/actions/runs/{run_id}")
    problems = []
    if run.get("path") != f".github/workflows/{workflow}":
        problems.append(f"run is {run.get('path')}, not {workflow}")
    if run.get("event") != "workflow_dispatch":
        problems.append(f"run event {run.get('event')} is not workflow_dispatch")
    if run.get("head_branch") != "main":
        problems.append("run is not on main")
    if (run.get("head_repository") or {}).get("full_name") != repo or (run.get("repository") or {}).get("full_name") != repo:
        problems.append("run is not from this repository")
    if sha and run.get("head_sha") != sha:
        problems.append(f"run commit {run.get('head_sha')} != current {sha}")
    if run.get("conclusion") != "success":
        problems.append(f"run conclusion {run.get('conclusion')}")
    if problems:
        raise InputError("; ".join(problems))
    return {"run_id": run_id, "head_sha": run.get("head_sha"), "actor": (run.get("actor") or {}).get("login")}


EVIDENCE_PREFIXES = {"bench-execute-": "bench-execute.yml", "bench-ledger-": "bench-cancel.yml",
                     "bench-results-": "bench-retrieve.yml"}


def ledger_evidence(repo: str, token: str, campaign: str, out_dir: str, api=None, download=None, limit: int = 30,
                    verify_run=None) -> dict:
    """Largest expenditure ledger found in this repository's recent workflow artifacts (GitHub-side evidence that a
    campaign has begun, independent of Modal storage). Only artifacts of successful-or-failed ``workflow_dispatch``
    runs of the benchmark workflows on ``main`` in this repository are read; files are parsed as JSON only."""
    import io  # pylint: disable=import-outside-toplevel
    import zipfile  # pylint: disable=import-outside-toplevel
    if api is None or download is None:
        def _req(url, raw=False):
            req = urllib.request.Request(url, headers={"Authorization": f"Bearer {token}",
                                                       "Accept": "application/vnd.github+json"})
            with urllib.request.urlopen(req, timeout=60) as r:  # nosec: fixed GitHub API host
                return r.read() if raw else json.load(r)
        api = api or _req
        download = download or (lambda url: _req(url, raw=True))
    if verify_run is None:
        def verify_run(run_id, wf):
            run = api(f"https://api.github.com/repos/{repo}/actions/runs/{run_id}")
            return (run.get("path") == f".github/workflows/{wf}" and run.get("event") == "workflow_dispatch"
                    and run.get("head_branch") == "main"
                    and (run.get("head_repository") or {}).get("full_name") == repo)
    arts = api(f"https://api.github.com/repos/{repo}/actions/artifacts?per_page=100").get("artifacts", [])
    best = {"events": [], "artifact": None}
    n_checked = 0
    for a in sorted(arts, key=lambda x: x.get("created_at", ""), reverse=True):
        wf = next((w for p, w in EVIDENCE_PREFIXES.items() if a.get("name", "").startswith(p)), None)
        if wf is None or a.get("expired") or n_checked >= limit:
            continue
        run_id = (a.get("workflow_run") or {}).get("id")
        if not run_id or not verify_run(run_id, wf):
            continue  # e.g. an artifact uploaded by a fork pull-request run: ignored
        n_checked += 1
        with zipfile.ZipFile(io.BytesIO(download(a["archive_download_url"]))) as z:
            for name in z.namelist():
                if not name.endswith("ledger_events.json"):
                    continue
                try:
                    ev = json.loads(z.read(name))
                except ValueError:
                    continue
                camp = next((e.get("campaign") for e in ev if isinstance(e, dict) and e.get("type") == "campaign"), None)
                if camp == campaign and len(ev) > len(best["events"]):
                    best = {"events": ev, "artifact": a["name"]}
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "ledger_events.json"), "w", encoding="utf-8") as f:
        json.dump(best["events"], f)
    return {"prior_events": len(best["events"]), "artifact": best["artifact"], "checked": n_checked}


SECRET_PATTERNS = [re.compile(p) for p in (r"\bak-[A-Za-z0-9]{16,}", r"\bas-[A-Za-z0-9]{16,}", r"ghp_[A-Za-z0-9]{20,}",
                                           r"github_pat_[A-Za-z0-9_]{20,}", r"MODAL_TOKEN_(ID|SECRET)\s*[=:]\s*\S",
                                           r"(?i)authorization:\s*(bearer|token)\s+\S")]


def scan(paths) -> list:
    """Files (never the matched text) that contain a credential value from the environment or a token pattern."""
    secrets = [os.environ[k].encode() for k in ("MODAL_TOKEN_ID", "MODAL_TOKEN_SECRET", "GITHUB_TOKEN", "GH_TOKEN")
               if len(os.environ.get(k, "")) >= 8]
    hits = []
    for root in paths:
        for dp, _, fs in os.walk(root):
            for fn in fs:
                p = os.path.join(dp, fn)
                if fn.endswith((".model", ".pt", ".pth", ".ckpt")):
                    hits.append((p, "model checkpoint must not be published"))
                    continue
                try:
                    with open(p, "rb") as f:
                        data = f.read()
                except OSError:
                    continue
                if any(s in data for s in secrets):
                    hits.append((p, "contains a credential value from the environment"))
                    continue
                text = data.decode("utf-8", "ignore")
                if any(rx.search(text) for rx in SECRET_PATTERNS):
                    hits.append((p, "matches a credential pattern"))
    return hits


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    try:
        if argv[:1] == ["inputs"]:
            write_outputs(validate(argv[1]))
        elif argv[:1] == ["source-run"]:
            args = dict(zip(argv[1::2], argv[2::2]))
            sha = "" if args.get("--any-sha") == "yes" else os.environ.get("GITHUB_SHA", "")
            info = source_run(args["--run-id"], args["--workflow"], sha,
                              os.environ["GITHUB_REPOSITORY"], os.environ["GH_TOKEN"])
            print(f"source run verified: {info['run_id']} at {info['head_sha']} by {info['actor']}")
        elif argv[:1] == ["ledger-evidence"]:
            args = dict(zip(argv[1::2], argv[2::2]))
            if args.get("--campaign") not in CAMPAIGNS:
                raise InputError("bad campaign")
            info = ledger_evidence(os.environ["GITHUB_REPOSITORY"], os.environ["GH_TOKEN"], args["--campaign"],
                                   args["--out"])
            print(f"GitHub-side ledger evidence: {info['prior_events']} events (artifact {info['artifact']}, "
                  f"{info['checked']} trusted artifacts checked)")
            write_outputs({"prior_events": info["prior_events"]})
        elif argv[:1] == ["scan"]:
            hits = scan(argv[1:])
            for p, why in hits:
                print(f"::error::{p}: {why}")
            return 1 if hits else 0
        else:
            print(__doc__)
            return 2
    except InputError as exc:
        print(f"::error::{exc}")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
