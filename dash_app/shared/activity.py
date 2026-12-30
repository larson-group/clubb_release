"""Durable local dashboard activity and broker-owned job state."""

from __future__ import annotations

import fcntl
import hashlib
import json
import time
from contextlib import contextmanager
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator

from dash_app.shared.runtime import atomic_write_json, private_path, restrict_existing


REPO_ROOT = Path(__file__).resolve().parents[2]
_TOKEN = hashlib.sha256(str(REPO_ROOT).encode("utf-8")).hexdigest()[:16]
_LEGACY_ACTIVITY_PATH = Path("/tmp") / f"clubb_dash_agent_{_TOKEN}.json"
_LEGACY_LOCK_PATH = Path("/tmp") / f"clubb_dash_agent_{_TOKEN}.lock"
ACTIVITY_PATH = private_path(REPO_ROOT, "activity.json")
LOCK_PATH = private_path(REPO_ROOT, "activity.lock")
restrict_existing(_LEGACY_ACTIVITY_PATH)
restrict_existing(_LEGACY_LOCK_PATH)
MAX_EVENTS = 120
ACTIVE_JOB_STATES = frozenset({"queued", "submitting", "running", "stopping"})


def _initial_state() -> dict[str, Any]:
    return {
        "version": 11,
        "next_id": 1,
        "events": [],
        "broker": {},
        "jobs": {
            "compile": None,
            "profile": None,
            "pyplotgen": None,
            "tune": None,
            "loss_runs": {},
        },
    }


def _read_state() -> dict[str, Any]:
    try:
        payload = json.loads(ACTIVITY_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        # Preserve a currently running older broker across the first upgrade.
        try:
            payload = json.loads(_LEGACY_ACTIVITY_PATH.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            return _initial_state()
    if not isinstance(payload, dict):
        return _initial_state()
    defaults = _initial_state()
    # Retain durable jobs when reading an older checkout's activity file.
    payload = {key: value for key, value in payload.items() if key in defaults}
    payload["version"] = defaults["version"]
    for key, value in defaults.items():
        payload.setdefault(key, value)
    jobs = dict(payload.get("jobs") or {})
    for key, value in defaults["jobs"].items():
        jobs.setdefault(key, value)
    # SCM lifecycle is canonical in services/jobs.py.  Drop stale pre-v10
    # mirrors so the activity snapshot stays small regardless of run history.
    jobs.pop("runs", None)
    jobs.pop("scm_batches", None)
    payload["jobs"] = jobs
    return payload


def read_activity() -> dict[str, Any]:
    """Return a browser-safe snapshot of local dashboard state."""
    return _read_state()


def broker_jobs() -> dict[str, Any]:
    """Return the broker-owned job snapshot used to rehydrate a Dash view."""
    jobs = read_activity().get("jobs") or {}
    from dash_app.services.jobs import JobStore

    return {
        "compile": dict(jobs.get("compile") or {}) or None,
        "profile": dict(jobs.get("profile") or {}) or None,
        "pyplotgen": dict(jobs.get("pyplotgen") or {}) or None,
        "run_summary": JobStore().scm_summary(),
        "tune": dict(jobs.get("tune") or {}) or None,
        "loss_runs": {str(name): dict(value or {}) for name, value in (jobs.get("loss_runs") or {}).items()},
    }


def count_active_jobs(jobs: Any) -> int:
    """Count active broker job records without depending on job categories."""
    if isinstance(jobs, dict):
        if "active_count" in jobs and "revision" in jobs:
            try:
                return max(0, int(jobs.get("active_count") or 0))
            except (TypeError, ValueError):
                return 0
        if str(jobs.get("state") or "") in ACTIVE_JOB_STATES:
            return 1
        return sum(count_active_jobs(value) for value in jobs.values())
    if isinstance(jobs, (list, tuple)):
        return sum(count_active_jobs(value) for value in jobs)
    return 0


@contextmanager
def _locked_state() -> Iterator[dict[str, Any]]:
    LOCK_PATH.parent.mkdir(parents=True, exist_ok=True)
    with LOCK_PATH.open("a+", encoding="utf-8") as lock_file:
        try:
            LOCK_PATH.chmod(0o600)
        except OSError:
            pass
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        exists = ACTIVITY_PATH.is_file()
        state = _read_state()
        original = deepcopy(state)
        try:
            yield state
        finally:
            # Avoid a temporary file, fsync and rename on idle polls.
            if not exists or state != original:
                atomic_write_json(ACTIVITY_PATH, state)
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


def _append_event(state: dict[str, Any], kind: str, message: str, detail: str, status: str) -> dict[str, Any]:
    event_id = int(state.get("next_id") or 1)
    event = {
        "id": event_id,
        "time": datetime.now(timezone.utc).astimezone().strftime("%H:%M:%S"),
        "kind": str(kind),
        "message": str(message),
        "detail": str(detail or ""),
        "status": str(status),
    }
    state["next_id"] = event_id + 1
    state["events"] = [*(state.get("events") or []), event][-MAX_EVENTS:]
    return event


def publish_event(kind: str, message: str, detail: str = "", *, status: str = "info") -> dict[str, Any]:
    """Append one job event without controlling the browser."""
    with _locked_state() as state:
        return _append_event(state, kind, message, detail, status)


def set_broker_metadata(**metadata: Any) -> dict[str, Any]:
    """Persist broker identity without treating a Dash reload as a new session."""
    with _locked_state() as state:
        broker = dict(state.get("broker") or {})
        broker.update(metadata)
        broker["updated_at"] = time.time()
        state["broker"] = broker
        return dict(broker)


def set_broker_job(kind: str, payload: dict[str, Any] | None) -> dict[str, Any] | None:
    """Store one JSON-safe broker job record for a browser that reconnects later."""
    if kind not in {"compile", "profile", "pyplotgen", "tune"}:
        raise ValueError("broker job kind must be compile, profile, pyplotgen, or tune")
    with _locked_state() as state:
        jobs = dict(state.get("jobs") or {})
        record = None if payload is None else dict(payload)
        if record is not None:
            record["updated_at"] = time.time()
        jobs[kind] = record
        jobs.setdefault("loss_runs", {})
        jobs.setdefault("profile", None)
        state["jobs"] = jobs
        return None if record is None else dict(record)


def update_broker_job(kind: str, **updates: Any) -> dict[str, Any] | None:
    """Merge status/log updates into an existing singular broker job."""
    if kind not in {"compile", "profile", "pyplotgen", "tune"}:
        raise ValueError("broker job kind must be compile, profile, pyplotgen, or tune")
    with _locked_state() as state:
        jobs = dict(state.get("jobs") or {})
        current = jobs.get(kind)
        if not isinstance(current, dict):
            return None
        current = dict(current)
        current.update(updates)
        current["updated_at"] = time.time()
        jobs[kind] = current
        jobs.setdefault("loss_runs", {})
        jobs.setdefault("profile", None)
        state["jobs"] = jobs
        return dict(current)


def set_broker_loss_run(run_id: str, payload: dict[str, Any] | None) -> dict[str, Any] | None:
    """Persist a broker-owned Tune result run for status and reconnect views."""
    name = str(run_id or "").strip()
    if not name:
        raise ValueError("broker loss run requires a run id")
    with _locked_state() as state:
        jobs = dict(state.get("jobs") or {})
        runs = {str(key): dict(value or {}) for key, value in (jobs.get("loss_runs") or {}).items()}
        if payload is None:
            runs.pop(name, None)
            record = None
        else:
            record = dict(payload)
            record["updated_at"] = time.time()
            runs[name] = record
        jobs["loss_runs"] = runs
        jobs.setdefault("compile", None)
        jobs.setdefault("profile", None)
        jobs.setdefault("tune", None)
        state["jobs"] = jobs
        return None if record is None else dict(record)


def update_broker_loss_run(run_identifier: str, **updates: Any) -> dict[str, Any] | None:
    """Merge a completion or log update into one Tune result run."""
    name = str(run_identifier or "").strip()
    with _locked_state() as state:
        jobs = dict(state.get("jobs") or {})
        runs = {str(key): dict(value or {}) for key, value in (jobs.get("loss_runs") or {}).items()}
        current = runs.get(name)
        if current is None:
            return None
        current.update(updates)
        current["updated_at"] = time.time()
        runs[name] = current
        jobs["loss_runs"] = runs
        jobs.setdefault("compile", None)
        jobs.setdefault("profile", None)
        jobs.setdefault("tune", None)
        state["jobs"] = jobs
        return dict(current)


def reset_activity() -> None:
    """Clear the local stream; useful in focused tests and manual resets."""
    with _locked_state() as state:
        state.clear()
        state.update(_initial_state())
