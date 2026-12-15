"""GitHub Actions integration of the benchmark workflows (standard library only; no shell interpolation).

* **Inputs.** Workflow inputs reach Python only through ``INPUT_*`` environment variables, are validated against
  allowlists / regular expressions here, and are written to ``$GITHUB_OUTPUT``. ``run:`` scripts never interpolate
  ``${{ inputs.* }}``.
* **Credential hygiene.** :func:`scan` refuses to let an artifact directory be uploaded if it contains a credential
  value, a token pattern or a model checkpoint; :func:`redact` scrubs text before it reaches logs or reports.
* **Ledger evidence.** :func:`collect_evidence` reads the ledger copies that earlier benchmark runs uploaded as
  artifacts. This is *backup* evidence only, used when (re)initializing storage, to detect loss of Modal storage.
  Inspection and cancellation never depend on it.

Why custom artifact download code is still needed: ``actions/download-artifact`` and ``gh run download`` both need a
known run id; discovering the newest ledger copy across runs needs the artifacts listing API. The download itself
follows GitHub's documented flow: ``GET .../artifacts/{id}/zip`` answers ``302`` with a short-lived *signed* URL on
Azure Blob Storage. The signed URL carries its own authorization, and Azure answers ``401`` when it also receives a
GitHub ``Authorization`` header (run 49630728868: ``urllib`` copies request headers onto redirects). Here redirects
are never followed automatically; credentials are attached only to ``https://api.github.com`` and each redirect
target is checked (HTTPS, allowlisted storage host) before it is fetched **without** credentials.

    python -m benchmarks.cloud.gha inputs benchmark|control|cpu
    python -m benchmarks.cloud.gha scan DIR [DIR ...]
"""
from __future__ import annotations

import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

CAMPAIGNS = ("pilot",)
OPERATIONS = ("dry-run", "run", "resume")
STAGES = ("full", "calibration", "placement", "search")
SYSTEMS = ("all", "formate-cu111", "oh-cu111")
MODELS = ("mace-mp-0-small", "mace-omat-0-small", "mace-mh-1")
HEADS = ("none", "oc20_usemppbe", "omat_pbe", "mp_pbe_refit_add", "matpes_r2scan", "omol", "spice_wB97M")
GPUS = ("L4", "T4", "A10G")
DTYPES = ("float32", "float64")
CONTROL_ACTIONS = ("status", "cancel", "reconcile", "recover", "record-billing", "initialize", "release-ambiguous",
                   "restore-ledger", "acknowledge-results-loss")
CONFIRM_WORDS = {"cancel": "CANCEL", "release-ambiguous": "RELEASE", "restore-ledger": "RESTORE",
                 "acknowledge-results-loss": "ACKNOWLEDGE"}
RE_USD = re.compile(r"^(0|[1-9][0-9]?)(\.[0-9]{1,2})?$")      # 0 .. 99.99, at most two decimals
RE_INT = re.compile(r"^[1-9][0-9]{0,4}$")
RE_RUN_KEY = re.compile(r"^(gh[1-9][0-9]{0,19}|local-[0-9a-f]{12})$")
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


def _usd(name):
    v = _get(name)
    if not RE_USD.match(v):
        raise InputError(f"input {name} must be a dollar amount like 0.50")
    if float(v) > MAX_AUTHORIZED_USD:
        raise InputError(f"input {name} exceeds the ${MAX_AUTHORIZED_USD:.2f} pilot maximum")
    return v


def _regex(name, rx, required=True):
    v = _get(name, required)
    if v and not rx.match(v):
        raise InputError(f"input {name} has an invalid format")
    return v


def _model_head():
    model, head = _choice("model", MODELS), _choice("head", HEADS, "none")
    if (model == "mace-mh-1") != (head != "none"):
        raise InputError("mace-mh-1 needs an explicit head; other models take head=none")
    return model, head


def validate(kind: str) -> dict:
    out = {}
    if kind == "benchmark":
        out["operation"] = _choice("operation", OPERATIONS)
        out["stage"] = _choice("stage", STAGES)
        out["system"] = _choice("system", SYSTEMS, "all")
        out["model"], out["head"] = _model_head()
        out["gpu"] = _choice("gpu", GPUS)
        out["precision"] = _choice("precision", DTYPES)
        out["budget_usd"] = _usd("budget_usd")
        out["n_seeds"] = _regex("n_seeds", RE_INT)
        if int(out["n_seeds"]) > 10:
            raise InputError("n_seeds must be <= 10")
        out["search_budget"] = _regex("search_budget", RE_INT, required=False)
        if out["search_budget"] and not 20 <= int(out["search_budget"]) <= 5000:
            raise InputError("search_budget must be 20..5000 force evaluations")
        out["retry_failed"] = _choice("retry_failed", ("true", "false"), "false")
        out["run_key"] = _regex("run_key", RE_RUN_KEY, required=False)
        if out["operation"] == "resume" and not out["run_key"]:
            raise InputError("resume needs the run key shown in the summary of the run to resume (e.g. gh123456)")
        if out["operation"] != "resume" and out["run_key"]:
            raise InputError("run_key is only used with operation=resume")
        if out["operation"] == "run" and float(out["budget_usd"]) <= 0:
            raise InputError("operation=run needs a positive budget (it authorizes paid execution)")
        out["paid"] = "true" if out["operation"] != "dry-run" else "false"
    elif kind == "control":
        out["campaign"] = _choice("campaign", CAMPAIGNS, "pilot")
        out["action"] = _choice("action", CONTROL_ACTIONS)
        out["target"] = _get("target", required=False)
        if out["target"] and not (RE_ATTEMPT.match(out["target"]) or RE_RUN_KEY.match(out["target"])):
            raise InputError("target must be a run key (gh123...) or a 16-hex attempt id")
        if out["action"] == "recover" and not RE_RUN_KEY.match(out["target"] or ""):
            raise InputError("recover needs target = the run key to recover")
        word = CONFIRM_WORDS.get(out["action"])
        if word and _get("confirm", required=False) != word:
            raise InputError(f"type {word} in the confirmation field for action {out['action']}")
        if out["action"] == "record-billing":
            out["usd"] = _regex("usd", re.compile(r"^[0-9]{1,3}(\.[0-9]{1,4})?$"))
            out["period"] = _regex("period", RE_PERIOD)
    elif kind == "cpu":
        out["model"], out["head"] = _model_head()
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


# ------------------------------------------------------------------ credential hygiene
SECRET_ENV = ("MODAL_TOKEN_ID", "MODAL_TOKEN_SECRET", "GITHUB_TOKEN", "GH_TOKEN")
SECRET_PATTERNS = [re.compile(p) for p in (r"\bak-[A-Za-z0-9]{16,}", r"\bas-[A-Za-z0-9]{16,}", r"ghp_[A-Za-z0-9]{20,}",
                                           r"ghs_[A-Za-z0-9]{20,}", r"github_pat_[A-Za-z0-9_]{20,}",
                                           r"MODAL_TOKEN_(ID|SECRET)\s*[=:]\s*\S",
                                           r"(?i)authorization:\s*(bearer|token)\s+\S",
                                           r"(?i)[?&](sig|se|sv|sp|skoid|sktid)=[^&\s\"']+")]
RE_URL_QUERY = re.compile(r"(https?://[^\s?\"'<>]+)\?[^\s\"'<>]*")


def _secret_values():
    return [os.environ[k] for k in SECRET_ENV if len(os.environ.get(k, "")) >= 8]


def redact(text) -> str:
    """Remove credential values, token patterns and URL query strings (signed URLs) from ``text``."""
    s = str(text)
    for v in _secret_values():
        s = s.replace(v, "***")
    s = RE_URL_QUERY.sub(r"\1?[redacted]", s)
    for rx in SECRET_PATTERNS:
        s = rx.sub("***", s)
    return s


def scan(paths) -> list:
    """Files (never the matched text) that contain a credential value from the environment or a token pattern."""
    secrets = [v.encode() for v in _secret_values()]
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
                    hits.append((p, "unreadable file cannot be verified"))
                    continue
                if any(s in data for s in secrets):
                    hits.append((p, "contains a credential value from the environment"))
                    continue
                text = data.decode("utf-8", "ignore")
                if any(rx.search(text) for rx in SECRET_PATTERNS):
                    hits.append((p, "matches a credential pattern"))
    return hits


# ------------------------------------------------------------------ GitHub API client (credential-scoped)
API_HOST = "api.github.com"
SIGNED_HOST_SUFFIXES = (".blob.core.windows.net", ".actions.githubusercontent.com")
MAX_ARCHIVE_BYTES = 50 * 2**20


class EvidenceError(RuntimeError):
    """``kind``: auth | missing | expired | corrupt | network | redirect. Messages never contain URLs' queries."""

    def __init__(self, kind: str, message: str):
        super().__init__(f"{kind}: {message}")
        self.kind = kind


def safe_url(url: str) -> str:
    p = urllib.parse.urlsplit(url)
    return f"{p.scheme}://{p.hostname}{p.path}" + ("?[redacted]" if p.query else "")


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):  # noqa: D401  pylint: disable=too-many-arguments
        return None  # surface 3xx to the caller instead of following it with the original headers


def urllib_send(url: str, headers: dict, timeout: float = 60.0, max_bytes: int = MAX_ARCHIVE_BYTES):
    """One HTTP GET, redirects **not** followed. Returns ``(status, lower-cased headers, body)``; raises
    ``ConnectionError`` for transport failures."""
    opener = urllib.request.build_opener(_NoRedirect)
    req = urllib.request.Request(url, headers=headers, method="GET")
    try:
        with opener.open(req, timeout=timeout) as r:  # nosec: URL validated by GitHubClient
            body = r.read(max_bytes + 1)
            return r.status, {k.lower(): v for k, v in r.headers.items()}, body
    except urllib.error.HTTPError as e:
        hdrs = {k.lower(): v for k, v in (e.headers or {}).items()}
        e.close()
        return e.code, hdrs, b""
    except (urllib.error.URLError, TimeoutError, OSError) as e:
        raise ConnectionError(type(e).__name__) from None


class GitHubClient:
    """GET-only client: ``Authorization`` is sent to ``https://api.github.com`` only; redirects are followed manually
    (at most 3) to HTTPS hosts on the signed-storage allowlist, without credentials. Transient failures (transport
    errors, 429, 5xx) are retried a bounded number of times with exponential back-off."""

    def __init__(self, token: str, send=urllib_send, sleep=time.sleep, retries: int = 3):
        self.token, self.send, self.sleep, self.retries = token, send, sleep, retries

    def _check_target(self, url: str) -> bool:
        p = urllib.parse.urlsplit(url)
        if p.scheme != "https" or not p.hostname:
            raise EvidenceError("redirect", f"refusing non-HTTPS URL {safe_url(url)}")
        if p.hostname == API_HOST and p.port in (None, 443):
            return True
        if p.hostname.endswith(SIGNED_HOST_SUFFIXES) and p.port in (None, 443) and not p.username:
            return False
        raise EvidenceError("redirect", f"redirect to unexpected host {p.hostname}")

    def _send(self, url, headers):
        delay = 2.0
        for attempt in range(self.retries + 1):
            try:
                status, hdrs, body = self.send(url, headers)
            except ConnectionError as e:
                if attempt == self.retries:
                    raise EvidenceError("network", f"{safe_url(url)}: {e} after {attempt + 1} attempts") from None
            else:
                if status not in (429, 500, 502, 503, 504) or attempt == self.retries:
                    return status, hdrs, body
            self.sleep(delay)
            delay *= 2
        raise AssertionError("unreachable")

    def get(self, url: str) -> bytes:
        for _ in range(4):
            trusted = self._check_target(url)
            headers = {"Accept": "application/vnd.github+json", "User-Agent": "gg-benchmark",
                       "X-GitHub-Api-Version": "2022-11-28"}
            if trusted:
                headers["Authorization"] = f"Bearer {self.token}"
            status, hdrs, body = self._send(url, headers)
            if status in (301, 302, 303, 307, 308):
                if not hdrs.get("location"):
                    raise EvidenceError("redirect", f"{status} without Location from {safe_url(url)}")
                url = urllib.parse.urljoin(url, hdrs["location"])
                continue
            if status == 200:
                if len(body) > MAX_ARCHIVE_BYTES:
                    raise EvidenceError("corrupt", f"{safe_url(url)}: response larger than {MAX_ARCHIVE_BYTES} bytes")
                return body
            if status in (401, 403) and trusted:
                raise EvidenceError("auth", f"GitHub API refused the token ({status}) for {safe_url(url)}")
            if status in (401, 403):
                raise EvidenceError("expired", f"signed download URL rejected ({status}); it may have expired")
            if status == 404:
                raise EvidenceError("missing", f"{safe_url(url)} not found")
            if status == 410:
                raise EvidenceError("expired", f"{safe_url(url)} has expired")
            raise EvidenceError("network", f"HTTP {status} from {safe_url(url)}")
        raise EvidenceError("redirect", "too many redirects")

    def json(self, url: str):
        try:
            return json.loads(self.get(url))
        except ValueError as exc:
            raise EvidenceError("corrupt", f"{safe_url(url)}: invalid JSON") from exc


# ------------------------------------------------------------------ ledger evidence from earlier runs' artifacts
# artifact name prefix -> workflows allowed to have produced it (legacy workflows are kept: their artifacts hold the
# campaign's earliest history)
EVIDENCE_SOURCES = {"bench-ledger-": ("benchmark.yml", "bench-control.yml", "bench-cancel.yml"),
                    "bench-execute-": ("bench-execute.yml",),
                    "bench-results-": ("bench-retrieve.yml",)}


def _run_trusted(client, repo, run_id, workflows, cache) -> bool:
    if run_id not in cache:
        run = client.json(f"https://{API_HOST}/repos/{repo}/actions/runs/{int(run_id)}")
        cache[run_id] = (run.get("event") == "workflow_dispatch" and run.get("head_branch") == "main"
                         and (run.get("head_repository") or {}).get("full_name") == repo
                         and (run.get("repository") or {}).get("full_name") == repo
                         and run.get("path", "").removeprefix(".github/workflows/"))
    return cache[run_id] in workflows


def _ledger_from_zip(data: bytes, campaign: str):
    from benchmarks.cloud.budget import validate_events  # pylint: disable=import-outside-toplevel
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            names = [n for n in z.namelist() if n.rsplit("/", 1)[-1] == "ledger_events.json"]
            if not names:
                return None
            ev = json.loads(z.read(names[0]))
    except (zipfile.BadZipFile, ValueError, KeyError) as exc:
        raise EvidenceError("corrupt", f"archive unreadable ({type(exc).__name__})") from exc
    try:
        validate_events(ev)
    except ValueError as exc:
        raise EvidenceError("corrupt", str(exc)) from exc
    camp = next((e.get("campaign") for e in ev if e["type"] == "campaign"), None)
    return ev if camp == campaign else None


def collect_evidence(repo: str, campaign: str, client: GitHubClient, max_pages: int = 20) -> dict:
    """Longest ledger history found in trusted artifacts, checked for consistency across *all* of them.

    Returns ``{"status", "events", "checkpoint", "sources", "problems"}``; ``status`` is

    * ``ok``         every readable trusted copy is a prefix of the longest one (or none exists);
    * ``divergent``  two copies disagree on history (digest mismatch): never resolved automatically;
    * ``incomplete`` a trusted, unexpired copy could not be read or is corrupt: the longest history is uncertain.

    Raises :class:`EvidenceError` (``auth`` / ``network``) when the artifact listing itself is unavailable. Expired or
    deleted artifacts are reported but are not an error (retention is limited; later runs carry later copies)."""
    from benchmarks.cloud.budget import chain_digest, checkpoint  # pylint: disable=import-outside-toplevel
    arts = []
    for page in range(1, max_pages + 1):
        got = client.json(f"https://{API_HOST}/repos/{repo}/actions/artifacts?per_page=100&page={page}")
        arts += got.get("artifacts", [])
        if len(got.get("artifacts", [])) < 100:
            break
    else:
        raise EvidenceError("network", f"more than {100 * max_pages} artifacts: listing incomplete")
    cands, problems, sources, cache = [], [], [], {}
    for a in sorted(arts, key=lambda x: x.get("created_at", ""), reverse=True):
        name = str(a.get("name", ""))
        wfs = next((w for p, w in EVIDENCE_SOURCES.items() if name.startswith(p)), None)
        run_id = (a.get("workflow_run") or {}).get("id")
        if wfs is None or not run_id:
            continue
        if not _run_trusted(client, repo, run_id, wfs, cache):
            continue  # e.g. uploaded by a fork pull-request run or another workflow: ignored
        if a.get("expired"):
            problems.append(f"{name}: expired (informational)")
            continue
        try:
            ev = _ledger_from_zip(client.get(a["archive_download_url"]), campaign)
        except EvidenceError as exc:
            if exc.kind in ("auth", "network"):
                raise
            problems.append(f"{name}: {exc}")
            if exc.kind == "corrupt" or exc.kind == "expired" and not a.get("expired"):
                cands.append(None)
            continue
        if ev:
            cands.append(ev)
            sources.append({"artifact": name, "run_id": run_id, "n_events": len(ev)})
    good = [c for c in cands if c is not None]
    longest = max(good, key=len, default=[])
    status = "incomplete" if None in cands else "ok"
    for c in good:
        if chain_digest(longest, len(c)) != chain_digest(c):
            status = "divergent"
            problems.append("artifact ledgers disagree on recorded history (digest mismatch)")
            break
    return {"status": status, "events": longest, "checkpoint": checkpoint(longest) if longest else None,
            "sources": sources, "problems": problems}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    try:
        if argv[:1] == ["inputs"] and len(argv) == 2:
            write_outputs(validate(argv[1]))
        elif argv[:1] == ["scan"]:
            hits = scan(argv[1:])
            for p, why in hits:
                print(f"::error::{p}: {why}")
            return 1 if hits else 0
        else:
            print(__doc__)
            return 2
    except InputError as exc:
        print(f"::error::{redact(exc)}")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
