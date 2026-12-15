"""Modal resource initialization: fresh, repeated, partial, concurrent initialization, accidental deletion,
permissions, environment isolation and GitHub-side evidence (offline; Modal replaced by MemoryResources)."""
import json
import os
import threading

import pytest

from benchmarks.cloud import resources as R
from benchmarks.cloud.budget import chain_digest, checkpoint
from benchmarks.cloud.worker import VOL_MODELS, VOL_RESULTS

CAMP = "pilot"
LEDGER = R.LEDGER_DICT.format(campaign=CAMP)


def begin_campaign(api, n=3):
    """Initialize and record ``n`` expenditure events plus a snapshot (as the orchestrator does)."""
    R.initialize(api, CAMP)
    events = [{"seq": i, "type": "campaign" if i == 0 else "reserve", "campaign": CAMP} for i in range(n)]
    for e in events:
        api.dict_put_if_absent(LEDGER, f"ev:{e['seq']:09d}", e)
    R.write_snapshot(api, CAMP, events)
    return events


def test_inventory_and_environment_isolation():
    names = {r["name"]: r["role"] for r in R.inventory(CAMP)}
    assert names == {VOL_RESULTS: "history", VOL_MODELS: "cache", LEDGER: "ledger"}
    for env in ("main", "prod", "", "gg-research-x"):
        with pytest.raises(R.ResourceError, match="not allowed"):
            R.check_environment(env)
    R.check_environment("gg-research")


def test_fresh_environment_initializes_everything_and_preflight_gate():
    api = R.MemoryResources()
    st = R.assess(api, CAMP)
    assert st["state"] == "fresh"
    with pytest.raises(R.ResourceError, match="initializ"):
        R.require_ready(api, CAMP)                  # preflight never creates; it says what to do
    out = R.initialize(api, CAMP, "tester")
    assert out["state"] == "ready" and set(out["created"]) == {VOL_RESULTS, VOL_MODELS, LEDGER}
    marker = json.loads(api.read_file(VOL_RESULTS, R.marker_path(CAMP)))
    assert marker["init_id"] == api.dict_get(LEDGER, "meta:init")["init_id"]
    R.require_ready(api, CAMP)


def test_repeated_initialization_is_a_no_op():
    api = R.MemoryResources()
    first = R.initialize(api, CAMP)
    begin_campaign(api)
    snapshot = dict(api.objs), dict(api.files)
    for _ in range(3):
        again = R.initialize(api, CAMP)
        assert again["state"] == "ready" and again["created"] == []
    assert (dict(api.objs), dict(api.files)) == snapshot
    assert api.dict_get(LEDGER, "meta:init")["init_id"] == first["ledger_meta"]["init_id"]


@pytest.mark.parametrize("stop_after", ["results_volume", "all_objects", "meta", "models_only"])
def test_partial_initialization_is_completed(stop_after):
    api = R.MemoryResources()
    if stop_after == "models_only":
        api.create("volume", VOL_MODELS)
    else:
        api.create("volume", VOL_RESULTS)
    if stop_after in ("all_objects", "meta"):
        api.create("volume", VOL_MODELS)
        api.create("dict", LEDGER)
    if stop_after == "meta":           # crashed between the ledger init record and the volume marker
        api.dict_put_if_absent(LEDGER, "meta:init", {"init_id": "earlier", "campaign": CAMP})
    assert R.assess(api, CAMP)["state"] == "partial"
    out = R.initialize(api, CAMP)
    assert out["state"] == "ready"
    if stop_after == "meta":           # the earlier identity is adopted, not replaced
        assert json.loads(api.read_file(VOL_RESULTS, R.marker_path(CAMP)))["init_id"] == "earlier"


def test_partial_failure_during_initialization_leaves_retryable_state():
    api = R.MemoryResources()
    api.fail["write_file"] = ConnectionError("volume write failed")
    with pytest.raises(ConnectionError):
        R.initialize(api, CAMP)
    assert R.assess(api, CAMP)["state"] == "partial"          # no history yet: safe to complete
    api.fail.clear()
    assert R.initialize(api, CAMP)["state"] == "ready"


def test_concurrent_initialization_converges_on_one_identity():
    api = R.MemoryResources()
    results, errors = [], []

    def go():
        try:
            results.append(R.initialize(api, CAMP)["ledger_meta"]["init_id"])
        except Exception as exc:  # pylint: disable=broad-except
            errors.append(exc)
    ts = [threading.Thread(target=go) for _ in range(12)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert not errors and len(set(results)) == 1
    assert json.loads(api.read_file(VOL_RESULTS, R.marker_path(CAMP)))["init_id"] == results[0]
    assert R.assess(api, CAMP)["state"] == "ready"


def test_deleted_ledger_is_never_recreated_and_can_be_restored():
    api = R.MemoryResources()
    events = begin_campaign(api, 4)
    api.delete("dict", LEDGER)
    st = R.assess(api, CAMP)
    assert st["state"] == "ledger_lost"
    with pytest.raises(R.ResourceError, match="refusing to re-create"):
        R.initialize(api, CAMP)
    with pytest.raises(R.ResourceError, match="restore"):
        R.require_ready(api, CAMP)
    assert not api.exists("dict", LEDGER)                       # nothing was created silently
    out = R.restore_ledger(api, CAMP, "operator")
    assert out["state"] == "ready" and out["restored_events"] == 4 and out["ledger_events"] == len(events)


def test_emptied_truncated_or_foreign_ledger_is_detected():
    api = R.MemoryResources()
    begin_campaign(api, 3)
    with api.lock:
        api.objs[("dict", LEDGER)].pop("ev:000000002")           # entries expired / lost
    assert R.assess(api, CAMP)["state"] == "ledger_lost"
    api2 = R.MemoryResources()
    begin_campaign(api2, 1)
    with api2.lock:
        api2.objs[("dict", LEDGER)]["meta:init"] = {"init_id": "someone-else"}
    assert R.assess(api2, CAMP)["state"] == "ledger_lost"
    with pytest.raises(R.ResourceError, match="another initialization"):
        R.restore_ledger(api2, CAMP, "op")


def test_deleted_results_volume_requires_explicit_acknowledgement():
    api = R.MemoryResources()
    begin_campaign(api, 3)
    api.delete("volume", VOL_RESULTS)
    assert R.assess(api, CAMP)["state"] == "results_lost"
    with pytest.raises(R.ResourceError, match="acknowledge-results-loss"):
        R.initialize(api, CAMP)
    assert not api.exists("volume", VOL_RESULTS)
    out = R.initialize(api, CAMP, "op", acknowledge_results_loss=True)
    assert out["state"] == "ready" and out["ledger_events"] == 3   # the ledger is untouched
    assert json.loads(api.read_file(VOL_RESULTS, R.marker_path(CAMP)))["results_recreated"] is True


def test_deleted_marker_file_is_treated_as_loss():
    api = R.MemoryResources()
    begin_campaign(api, 2)
    with api.lock:
        api.files.pop((VOL_RESULTS, R.marker_path(CAMP)))
    assert R.assess(api, CAMP)["state"] == "results_lost"


def test_deleted_checkpoint_cache_is_recreated():
    api = R.MemoryResources()
    begin_campaign(api, 2)
    api.delete("volume", VOL_MODELS)
    assert R.assess(api, CAMP)["state"] == "cache_missing"
    out = R.initialize(api, CAMP)
    assert out["state"] == "ready" and out["created"] == [VOL_MODELS]


def test_total_modal_loss_detected_from_github_evidence_and_restored():
    api = R.MemoryResources()
    events = begin_campaign(api, 5)
    for kind, name in (("dict", LEDGER), ("volume", VOL_RESULTS), ("volume", VOL_MODELS)):
        api.delete(kind, name)
    assert R.assess(api, CAMP)["state"] == "fresh"               # Modal alone cannot tell (documented)
    assert R.assess(api, CAMP, evidence=checkpoint(events))["state"] == "ledger_lost"
    with pytest.raises(R.ResourceError):
        R.initialize(api, CAMP, evidence=checkpoint(events))
    assert not api.exists("dict", LEDGER)
    out = R.restore_ledger(api, CAMP, "op", artifact_events=events)
    assert out["state"] == "ready" and out["ledger_events"] == 5
    with pytest.raises(R.ResourceError, match="contiguous"):
        R.restore_ledger(R.MemoryResources(), CAMP, "op", artifact_events=[events[0], events[2]])


def test_insufficient_permissions_are_reported():
    api = R.MemoryResources()
    api.fail["create"] = PermissionError("denied")
    with pytest.raises(PermissionError):
        R.initialize(api, CAMP)
    assert R.assess(api, CAMP)["state"] == "fresh"


def test_modal_adapter_maps_permission_and_environment_errors():
    modal = pytest.importorskip("modal")
    r = R.ModalResources("gg-research")
    with pytest.raises(R.ResourceError, match="permission denied"):
        r._call("create volume x", lambda: (_ for _ in ()).throw(modal.exception.PermissionDeniedError("no")))
    with pytest.raises(R.ResourceError, match="does not exist"):
        r._call("list volumes", lambda: (_ for _ in ()).throw(
            modal.exception.NotFoundError("Environment 'gg-research' not found")))
    with pytest.raises(R.ResourceError):
        R.ModalResources("main")


def test_no_implicit_creation_left_in_access_paths():
    root = os.path.join(os.path.dirname(__file__), "..", "benchmarks", "cloud")
    for fn in ("modal_app.py", "ledger_store.py", "orchestrate.py"):
        code = [ln for ln in open(os.path.join(root, fn)).read().splitlines() if not ln.strip().startswith("#")]
        assert not any("create_if_missing=True" in ln for ln in code), fn


def test_legacy_count_only_snapshot_is_still_honoured_and_upgraded():
    api = R.MemoryResources()
    events = begin_campaign(api, 3)
    api.write_file(VOL_RESULTS, R.snapshot_path(CAMP), json.dumps({"n_events": 3, "events": events}).encode())
    assert R.assess(api, CAMP)["state"] == "ready"              # written before digests existed
    events.append({"seq": 3, "type": "reserve"})
    api.dict_put_if_absent(LEDGER, "ev:000000003", events[3])
    R.write_snapshot(api, CAMP, events)
    assert R.snapshot_checkpoint(api, CAMP) == checkpoint(events)


def test_divergent_history_is_detected_by_digest_not_length():
    api = R.MemoryResources()
    events = begin_campaign(api, 3)
    forged = [dict(e) for e in events] + [{"seq": 3, "type": "reserve"}]
    forged[1]["campaign"] = "rewritten"                        # longer, but not an extension
    st = R.assess(api, CAMP, evidence=checkpoint(forged))
    assert st["state"] == "ledger_lost"                         # shorter than the evidence: refuse
    for i in range(3, 5):
        api.dict_put_if_absent(LEDGER, f"ev:{i:09d}", {"seq": i, "type": "reserve"})
    assert R.assess(api, CAMP, evidence=checkpoint(forged))["state"] == "divergent"
    with pytest.raises(R.ResourceError, match="divergent"):
        R.initialize(api, CAMP, evidence=checkpoint(forged))
    with api.lock:                                              # the snapshot itself disagrees with the Dict
        api.objs[("dict", LEDGER)]["ev:000000000"] = {"seq": 0, "type": "campaign", "campaign": "x"}
    assert R.assess(api, CAMP)["state"] == "divergent"
    with pytest.raises(R.ResourceError, match="does not extend"):
        R.write_snapshot(api, CAMP, api.dict_events(LEDGER)[:2])


def test_restore_refuses_divergent_snapshot_and_evidence():
    api = R.MemoryResources()
    events = begin_campaign(api, 3)
    api.delete("dict", LEDGER)
    other = [dict(e) for e in events] + [{"seq": 3, "type": "x"}]
    other[2]["campaign"] = "y"
    with pytest.raises(R.ResourceError, match="divergent"):
        R.restore_ledger(api, CAMP, "op", artifact_events=other)
    longer = events + [{"seq": 3, "type": "x"}]                 # consistent and longer: used
    out = R.restore_ledger(api, CAMP, "op", artifact_events=longer)
    assert out["state"] == "ready" and out["ledger_events"] == 4
    assert chain_digest(api.dict_events(LEDGER)) == chain_digest(longer)
