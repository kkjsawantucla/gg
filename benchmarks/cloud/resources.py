"""Inventory, idempotent initialization and loss detection of the benchmark's Modal resources.

Resources (all in the dedicated Modal environment ``gg-research``; nothing else is listed, created or touched):

==================================  ========  ===========================================================
name                                kind      role
==================================  ========  ===========================================================
``gg-mlip-bench-results``           Volume    **history**: results, invocation markers, ledger snapshots, init marker
``gg-mlip-bench-models``            Volume    **cache**: downloaded checkpoints; may be re-created at any time
``gg-mlip-bench-ledger-<campaign>`` Dict      **ledger**: append-only expenditure events (``ev:*``) + ``meta:init``
==================================  ========  ===========================================================

Only :func:`initialize` creates anything, and only when the benchmark lifecycle (or control action ``initialize``) runs it
explicitly. Every other code path opens resources *without* ``create_if_missing`` and fails with an actionable
message if they are absent.

Campaign identity: initialization stores one random ``init_id`` both in the ledger Dict (``meta:init``, written with
an atomic insert-if-absent, so concurrent initializers converge on one id) and in ``/init/<campaign>.json`` on the
results Volume. :func:`assess` classifies the stored state:

``fresh``          no ledger Dict, no results Volume, no marker: nothing has ever happened -> initialization allowed
``partial``        an earlier initialization stopped half-way and **no expenditure event or snapshot exists** ->
                   initialization completes it (adopting any ``init_id`` already written)
``ready``          everything present and consistent
``cache_missing``  only the checkpoint cache is missing -> initialization re-creates it
``ledger_lost``    the campaign has begun (marker, snapshot or events exist somewhere) but the ledger Dict is
                   missing, empty, shorter than its snapshot, or carries another ``init_id`` -> **refused**; restore
                   from the snapshot with an explicit, separately confirmed operation
``results_lost``   the ledger has begun but the results Volume or its init marker is gone -> **refused**; results and
                   snapshots cannot be re-created; an operator may acknowledge the loss explicitly
``divergent``      the ledger, its snapshot and/or external evidence disagree on recorded history (different hash-chain
                   digests at a common length) -> **refused**; never resolved automatically

Histories are compared by their hash-chain digest (:func:`benchmarks.cloud.budget.chain_digest`), never by length
alone. *External evidence* is the checkpoint of the ledger copies uploaded as GitHub artifacts by earlier runs
(:mod:`benchmarks.cloud.gha`); it can only make the assessment more conservative.
"""
from __future__ import annotations

import json
import threading
import time
import uuid

from benchmarks.cloud.budget import chain_digest, checkpoint, extends, validate_events
from benchmarks.cloud.worker import VOL_MODELS, VOL_RESULTS

ALLOWED_ENVIRONMENTS = ("gg-research",)   # environment isolation: never `main` or any other environment
LEDGER_DICT = "gg-mlip-bench-ledger-{campaign}"


class ResourceError(RuntimeError):
    """Stored state does not allow the requested operation; the message says what to do."""


def inventory(campaign: str) -> list:
    return [{"kind": "volume", "name": VOL_RESULTS, "role": "history"},
            {"kind": "volume", "name": VOL_MODELS, "role": "cache"},
            {"kind": "dict", "name": LEDGER_DICT.format(campaign=campaign), "role": "ledger"}]


def check_environment(env: str):
    if env not in ALLOWED_ENVIRONMENTS:
        raise ResourceError(f"Modal environment {env!r} is not allowed; benchmark resources live only in "
                            f"{ALLOWED_ENVIRONMENTS} (production environments are never touched)")


# ------------------------------------------------------------------ resource back-ends
class MemoryResources:
    """In-memory stand-in for Modal (tests). Thread-safe; ``fail`` injects errors per operation name."""

    def __init__(self):
        self.objs, self.files, self.lock, self.fail = {}, {}, threading.RLock(), {}

    def _f(self, op):
        if op in self.fail:
            raise self.fail[op]

    def exists(self, kind, name):
        self._f("exists")
        with self.lock:
            return (kind, name) in self.objs

    def create(self, kind, name):
        self._f("create")
        with self.lock:
            self.objs.setdefault((kind, name), {})

    def delete(self, kind, name):  # tests only: simulates accidental deletion
        with self.lock:
            self.objs.pop((kind, name), None)
            if kind == "volume":
                self.files = {k: v for k, v in self.files.items() if k[0] != name}

    def dict_get(self, name, key):
        with self.lock:
            return self.objs[("dict", name)].get(key)

    def dict_put_if_absent(self, name, key, value) -> bool:
        self._f("dict_put")
        with self.lock:
            d = self.objs[("dict", name)]
            if key in d:
                return False
            d[key] = value
            return True

    def dict_events(self, name):
        with self.lock:
            d = self.objs[("dict", name)]
            return [d[k] for k in sorted(k for k in d if k.startswith("ev:"))]

    def read_file(self, vol, path):
        with self.lock:
            if ("volume", vol) not in self.objs:
                raise ResourceError(f"volume {vol} missing")
            return self.files.get((vol, path))

    def write_file(self, vol, path, data: bytes):
        self._f("write_file")
        with self.lock:
            self.files[(vol, path)] = data


class ModalResources:
    """Modal SDK adapter. Existence via ``objects.list`` (no implicit creation), creation via
    ``objects.create(allow_existing=True)`` (idempotent, safe under concurrency)."""

    def __init__(self, environment: str):
        check_environment(environment)
        import modal  # pylint: disable=import-outside-toplevel
        self.modal, self.env = modal, environment

    def _cls(self, kind):
        return self.modal.Volume if kind == "volume" else self.modal.Dict

    def _call(self, what, fn, *a, **k):
        exc = self.modal.exception
        try:
            return fn(*a, **k)
        except (exc.PermissionDeniedError, exc.AuthError) as e:
            raise ResourceError(f"{what}: permission denied in Modal environment {self.env!r} ({type(e).__name__}). "
                                "Check that MODAL_TOKEN_ID/MODAL_TOKEN_SECRET in the GitHub environment "
                                "`modal-research` belong to the benchmark service user and that it may manage "
                                f"Volumes and Dicts in {self.env!r}.") from e
        except exc.NotFoundError as e:
            if "environment" in str(e).lower() and "not found" in str(e).lower() and "volume" not in str(e).lower() \
                    and "dict" not in str(e).lower():
                raise ResourceError(f"{what}: Modal environment {self.env!r} does not exist. Create it in the Modal "
                                    "dashboard (Settings -> Environments); see benchmarks/cloud/OPERATIONS.md.") from e
            raise

    def exists(self, kind, name):
        objs = self._call(f"list {kind}s", self._cls(kind).objects.list, environment_name=self.env)
        return any(getattr(o, "name", None) == name for o in objs)

    def create(self, kind, name):
        self._call(f"create {kind} {name}", self._cls(kind).objects.create, name, allow_existing=True,
                   environment_name=self.env)

    def _dict(self, name):
        return self.modal.Dict.from_name(name, environment_name=self.env)  # never create_if_missing

    def dict_get(self, name, key):
        return self._call(f"read dict {name}", self._dict(name).get, key)

    def dict_put_if_absent(self, name, key, value):
        return bool(self._call(f"write dict {name}", self._dict(name).put, key, value, skip_if_exists=True))

    def dict_events(self, name):
        items = self._call(f"read dict {name}", lambda: dict(self._dict(name).items()))
        return [items[k] for k in sorted(k for k in items if isinstance(k, str) and k.startswith("ev:"))]

    def read_file(self, vol, path):
        v = self.modal.Volume.from_name(vol, environment_name=self.env)
        try:  # callers check the Volume's existence first (objects.list), so NotFound here means "no such file"
            return b"".join(self._call(f"read {vol}:{path}", v.read_file, path))
        except (self.modal.exception.NotFoundError, FileNotFoundError):
            return None

    def write_file(self, vol, path, data: bytes):
        import io  # pylint: disable=import-outside-toplevel
        v = self.modal.Volume.from_name(vol, environment_name=self.env)

        def up():
            with v.batch_upload(force=True) as b:
                b.put_file(io.BytesIO(data), path)
        self._call(f"write {vol}:{path}", up)


# ------------------------------------------------------------------ state machine
def marker_path(campaign):
    return f"/init/{campaign}.json"


def snapshot_path(campaign):
    return f"/ledger-snapshots/{campaign}.json"


def _json(b):
    return json.loads(b) if b else None


def _snapshot_cp(snap):
    if not snap:
        return None
    return {"n_events": int(snap.get("n_events", 0)), "digest": snap.get("digest")}


def assess(api, campaign: str, evidence: dict | None = None) -> dict:
    """Read-only classification of the stored state (see module docstring). Creates nothing.

    ``evidence``: checkpoint (``{"n_events", "digest"}``) of the longest consistent ledger found in trusted GitHub
    artifacts, or ``None`` when none was found."""
    ledger = LEDGER_DICT.format(campaign=campaign)
    have_vol, have_models, have_dict = (api.exists("volume", VOL_RESULTS), api.exists("volume", VOL_MODELS),
                                        api.exists("dict", ledger))
    marker = _json(api.read_file(VOL_RESULTS, marker_path(campaign))) if have_vol else None
    snap = _json(api.read_file(VOL_RESULTS, snapshot_path(campaign))) if have_vol else None
    meta = api.dict_get(ledger, "meta:init") if have_dict else None
    events = api.dict_events(ledger) if have_dict else []
    snap_cp, ev_cp = _snapshot_cp(snap), (evidence or None)
    n_snap = int((snap_cp or {}).get("n_events", 0))
    n_evid = int((ev_cp or {}).get("n_events", 0))
    out = {"campaign": campaign, "results_volume": have_vol, "models_volume": have_models, "ledger_dict": have_dict,
           "marker": marker, "ledger_meta": meta, "ledger_events": len(events), "snapshot_events": n_snap,
           "evidence_events": n_evid, "ledger_digest": chain_digest(events) if events else None}
    begun_results = bool(marker) or n_snap > 0 or n_evid > 0   # Volume evidence, or GitHub artifacts
    begun_ledger = len(events) > 0                            # evidence kept in the ledger
    need = max(n_snap, n_evid)
    try:
        validate_events(events)
        corrupt = None
    except ValueError as exc:
        corrupt = str(exc)
    if corrupt:
        out.update(state="divergent", reason=f"ledger corrupt: {corrupt}")
    elif begun_results and (not have_dict or meta is None or len(events) < need or
                            (marker and meta.get("init_id") != marker.get("init_id"))):
        why = ("ledger Dict missing" + (f" (GitHub artifacts hold {n_evid} events)" if n_evid else "")
               if not have_dict else "ledger has no init record" if meta is None else
               f"ledger holds {len(events)} events but the snapshot/evidence holds {need}" if len(events) < need else
               "ledger init id differs from the results-volume marker")
        out.update(state="ledger_lost", reason=why)
    elif not extends(events, snap_cp) or not extends(events, ev_cp):
        which = "snapshot" if not extends(events, snap_cp) else "GitHub artifact evidence"
        out.update(state="divergent", reason=f"ledger history differs from the {which} (hash-chain digest mismatch)")
    elif begun_ledger and (not have_vol or not marker):
        out.update(state="results_lost", reason="results Volume missing" if not have_vol else "init marker missing")
    elif not (have_vol or have_dict) and not have_models:
        out.update(state="fresh", reason="no benchmark resources exist yet")
    elif not (have_vol and have_dict and meta and marker):
        out.update(state="partial", reason="initialization incomplete; no expenditure history exists")
    elif not have_models:
        out.update(state="cache_missing", reason="checkpoint cache Volume missing (re-creatable)")
    else:
        out.update(state="ready", reason="all resources present and consistent")
    return out


def initialize(api, campaign: str, actor: str = "", acknowledge_results_loss: bool = False,
               evidence: dict | None = None) -> dict:
    """Idempotent: creates only what is missing and only in states where nothing historical can be lost.
    ``evidence``: checkpoint of the ledger found in trusted GitHub artifacts (survives loss of every Modal resource)."""
    st = assess(api, campaign, evidence)
    if st["state"] in ("ledger_lost", "divergent"):
        raise ResourceError(f"expenditure ledger of campaign {campaign!r} is {st['state'].replace('_', ' ')} "
                            f"({st['reason']}); refusing to re-create or extend it. Use the control workflow action "
                            "`restore-ledger` (confirm RESTORE) for a lost ledger, or investigate a divergent one in "
                            "the Modal dashboard.")
    if st["state"] == "results_lost" and not acknowledge_results_loss:
        raise ResourceError(f"results storage of campaign {campaign!r} is lost ({st['reason']}) while the ledger "
                            "holds expenditure history. Results and snapshots cannot be re-created. To continue "
                            "with a new, empty results Volume run the control workflow action "
                            "`acknowledge-results-loss` (confirm ACKNOWLEDGE); the ledger is kept.")
    if st["state"] == "ready":
        return {**st, "created": []}
    ledger = LEDGER_DICT.format(campaign=campaign)
    created = []
    for r in inventory(campaign):
        if not api.exists(r["kind"], r["name"]):
            api.create(r["kind"], r["name"])
            created.append(r["name"])
    api.dict_put_if_absent(ledger, "meta:init", {"init_id": uuid.uuid4().hex, "campaign": campaign,
                                                 "t": time.time(), "actor": actor})
    meta = api.dict_get(ledger, "meta:init")          # whoever won the insert race: one id for everybody
    marker = _json(api.read_file(VOL_RESULTS, marker_path(campaign)))
    if marker is None:
        api.write_file(VOL_RESULTS, marker_path(campaign), json.dumps(
            {**meta, "results_recreated": st["state"] == "results_lost"}).encode())
    elif marker.get("init_id") != meta["init_id"]:
        raise ResourceError("init marker and ledger disagree after initialization; investigate before continuing")
    after = assess(api, campaign, evidence)
    if after["state"] != "ready":
        raise ResourceError(f"initialization did not converge: {after['state']} ({after['reason']})")
    return {**after, "created": created, "previous_state": st["state"]}


HINTS = {"fresh": "run the benchmark workflow (it initializes resources) or control action `initialize`",
         "partial": "re-run initialization to complete it",
         "cache_missing": "re-run initialization (re-creates the checkpoint cache)",
         "ledger_lost": "restore the ledger (control action `restore-ledger`); never re-initialize",
         "divergent": "inspect the ledger and its snapshot in the Modal dashboard; nothing is resolved automatically",
         "results_lost": "see control action `acknowledge-results-loss`"}


def require_ready(api, campaign: str) -> dict:
    """Preflight gate: read-only; actionable error unless initialized and consistent."""
    st = assess(api, campaign)
    if st["state"] != "ready":
        raise ResourceError(f"Modal resources not ready: {st['state']} ({st['reason']}); {HINTS[st['state']]}")
    return st


def snapshot_checkpoint(api, campaign: str) -> dict | None:
    """Checkpoint of the ledger snapshot on the results Volume (``None`` if no snapshot was ever written). Errors
    other than 'no such file' propagate: a missing Volume is never mistaken for 'no history'."""
    return _snapshot_cp(_json(api.read_file(VOL_RESULTS, snapshot_path(campaign))))


def write_snapshot(api, campaign: str, events: list) -> None:
    """Replace the snapshot only with a history that *extends* it (same digest prefix); never with a shorter or
    divergent one."""
    validate_events(events)
    cp = snapshot_checkpoint(api, campaign)
    if cp and not extends(events, cp):
        raise ResourceError("refusing to overwrite the ledger snapshot with a history that does not extend it")
    if cp and cp["n_events"] == len(events) and cp.get("digest"):
        return
    api.write_file(VOL_RESULTS, snapshot_path(campaign),
                   json.dumps({**checkpoint(events), "events": events, "t": time.time()}).encode())


def restore_ledger(api, campaign: str, actor: str, artifact_events=None) -> dict:
    """Re-insert history into an empty/missing ledger Dict (explicit operator action). Source: the snapshot on the
    results Volume and/or the longest consistent ledger from trusted GitHub artifacts; when both exist one must be a
    prefix of the other (digest-checked), and the longer one is used."""
    artifact_events = artifact_events or []
    try:
        validate_events(artifact_events)
    except ValueError as exc:
        raise ResourceError(f"restore refused: the GitHub evidence is not a contiguous event log ({exc})") from exc
    st = assess(api, campaign, checkpoint(artifact_events) if artifact_events else None)
    if st["state"] != "ledger_lost":
        raise ResourceError(f"restore refused: state is {st['state']}, not ledger_lost")
    snap = _json(api.read_file(VOL_RESULTS, snapshot_path(campaign))) if st["results_volume"] else None
    snap_events = (snap or {}).get("events", [])
    try:
        validate_events(snap_events)
    except ValueError as exc:
        raise ResourceError(f"restore refused: the snapshot is not a contiguous event log ({exc})") from exc
    if snap and snap.get("digest") and chain_digest(snap_events) != snap["digest"]:
        raise ResourceError("restore refused: the snapshot's events do not match its recorded digest")
    short, long_ = sorted((snap_events, artifact_events), key=len)
    if chain_digest(long_, len(short)) != chain_digest(short):
        raise ResourceError("restore refused: snapshot and GitHub evidence record divergent histories")
    events = long_
    ledger = LEDGER_DICT.format(campaign=campaign)
    present = api.dict_events(ledger) if st["ledger_dict"] else []
    if present and chain_digest(events, len(present)) != chain_digest(present):
        raise ResourceError("restore refused: the remaining ledger entries diverge from the backup")
    marker = st["marker"]
    if not marker:  # the results Volume (or its marker) is gone as well: start a new identity, recorded as restored
        if not st["results_volume"]:
            api.create("volume", VOL_RESULTS)
        marker = {"init_id": uuid.uuid4().hex, "campaign": campaign, "restored_from": "github-artifact"}
        api.write_file(VOL_RESULTS, marker_path(campaign), json.dumps(marker).encode())
    if st["ledger_dict"] and st["ledger_meta"] and st["ledger_meta"].get("init_id") != marker["init_id"]:
        raise ResourceError("restore refused: the ledger Dict belongs to another initialization; inspect manually")
    if not st["ledger_dict"]:
        api.create("dict", ledger)
    n = 0
    for e in events:
        n += api.dict_put_if_absent(ledger, f"ev:{e['seq']:09d}", e)
    api.dict_put_if_absent(ledger, "meta:init", {**{k: marker[k] for k in ("init_id", "campaign")},
                                                 "restored_by": actor, "t": time.time()})
    write_snapshot(api, campaign, events)
    if not api.exists("volume", VOL_MODELS):
        api.create("volume", VOL_MODELS)  # cache only
    after = assess(api, campaign, checkpoint(artifact_events) if artifact_events else None)
    return {**after, "restored_events": n}
