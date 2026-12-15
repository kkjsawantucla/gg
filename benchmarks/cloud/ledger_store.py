"""Append-only event stores for :class:`benchmarks.cloud.budget.Ledger`.

Contract: ``read() -> [event, ...]`` in sequence order (contiguous from 0) and ``try_append(seq, event) -> bool``,
an atomic *create-if-absent* of slot ``seq`` (``False`` if the slot exists). Nothing is ever updated or deleted.

Decision (documented in ``benchmarks/cloud/OPERATIONS.md``): production uses a **Modal Dict** in the dedicated
``gg-research`` environment because ``Dict.put(key, value, skip_if_exists=True)`` is a server-side atomic insert, it
needs no additional infrastructure or credentials beyond the Modal token the execution workflow already holds, and it
is reachable from ephemeral GitHub runners. A Modal Volume is *not* used for the ledger: concurrent Volume commits are
last-writer-wins, not transactional. Because Modal Dict entries may expire after a period of inactivity, every
workflow also writes a snapshot of the full log to the results Volume and to the workflow artifact; if the Dict is
empty while a snapshot with events exists, :class:`ModalDictStore` raises (fail closed) instead of starting a new,
empty ledger.
"""
from __future__ import annotations

import json
import os
import threading
import uuid


class MemoryStore:
    def __init__(self):
        self._ev, self._lock = {}, threading.Lock()

    def read(self):
        with self._lock:
            return [self._ev[i] for i in range(len(self._ev))]

    def try_append(self, seq, event):
        with self._lock:
            if seq in self._ev or seq != len(self._ev):
                return False
            self._ev[seq] = json.loads(json.dumps(event))
            return True


class FileStore:
    """One file per event; the slot is claimed with ``os.link`` (atomic, fails if the name exists) after the
    content is fully written and fsynced, so readers never see partial events. Safe across processes on one host."""

    def __init__(self, path):
        self.dir = path
        os.makedirs(path, exist_ok=True)

    def _name(self, seq):
        return os.path.join(self.dir, f"{seq:09d}.json")

    def read(self):
        out, i = [], 0
        while os.path.exists(self._name(i)):
            with open(self._name(i), encoding="utf-8") as f:
                out.append(json.load(f))
            i += 1
        return out

    def try_append(self, seq, event):
        tmp = os.path.join(self.dir, f".tmp-{uuid.uuid4().hex}")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(event, f)
            f.flush()
            os.fsync(f.fileno())
        try:
            os.link(tmp, self._name(seq))
            return True
        except FileExistsError:
            return False
        finally:
            os.unlink(tmp)


class ModalDictStore:
    """Ledger events in a named Modal Dict (keys ``ev:000000042``).

    ``checkpoint`` (``{"n_events", "digest"}``, see :func:`benchmarks.cloud.budget.checkpoint`) summarises the newest
    known snapshot. A Dict that does not contain that history as a prefix -- fewer events (entries lost or expired) or
    a different chain digest (divergent history) -- is refused (fail closed). ``snapshot_count`` is accepted for
    count-only checkpoints of snapshots written before digests existed."""

    def __init__(self, name: str, environment: str, snapshot_count: int = 0, dict_obj=None, checkpoint=None):
        if dict_obj is None:
            import modal  # pylint: disable=import-outside-toplevel
            # never create_if_missing: a missing ledger is created only by resources.initialize()
            dict_obj = modal.Dict.from_name(name, environment_name=environment)
        self.d = dict_obj
        self.checkpoint = checkpoint or {"n_events": int(snapshot_count), "digest": None}

    def read(self):
        from benchmarks.cloud.budget import extends  # pylint: disable=import-outside-toplevel
        items = {k: v for k, v in self.d.items() if isinstance(k, str) and k.startswith("ev:")}
        ev = [items[k] for k in sorted(items)]
        n = int(self.checkpoint.get("n_events") or 0)
        if len(ev) < n:
            raise RuntimeError(f"ledger has {len(ev)} events but a snapshot has {n}: entries lost or expired; "
                               "restore from the snapshot before admitting work")
        if not extends(ev, self.checkpoint):
            raise RuntimeError(f"ledger history diverges from its snapshot within the first {n} events; "
                               "investigate before admitting work")
        return ev

    def try_append(self, seq, event):
        return bool(self.d.put(f"ev:{seq:09d}", event, skip_if_exists=True))


def restore(store, events):
    """Re-insert snapshot events into an empty/partial store (operator action, idempotent)."""
    for e in events:
        store.try_append(e["seq"], e)
