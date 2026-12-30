"""Launch, monitor and recover work for the local dashboard broker.

Only the internal dashboard gateway dispatches these requests. Durable job
state is independent of browser navigation and the lifetime of the web server.
"""

from __future__ import annotations

import json
import os
import re
import shlex
import signal
import threading
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]

from .activity import (
    publish_event,
    broker_jobs,
    set_broker_job,
    set_broker_loss_run,
    update_broker_job,
    update_broker_loss_run,
)
from dash_app.compile_tab.discovery import discover_compile_state
from dash_app.compile_tab.runtime import (
    cancel_compile_job,
    finish_compile_job,
    poll_compile_job,
    read_log_increment as read_compile_log_increment,
    start_compile_job,
    start_rebuild_job,
)
from dash_app.run_tab.settings import cleanup_temp_files
from dash_app.run_tab.runtime import (
    get_proc,
    record_case_finish,
    start_case_process,
)
from dash_app.run_tab.telemetry import run_telemetry as collect_run_telemetry
from dash_app.run_tab.state import MAX_RUN_PROCS
from dash_app.run_tab.state import DEFAULT_STATS_NAME
from dash_app.plot_tab.pyplotgen_runtime import (
    release_pyplotgen,
    start_pyplotgen,
    stop_pyplotgen,
)
from dash_app.profile_tab.runtime import (
    profile_process_status,
    profile_results_complete,
    read_log_tail as read_profile_log_tail,
    read_profile_results,
    release_profile_process,
    start_profile_process,
    stop_profile_process,
)
from dash_app.shared.tunable_configs import available_tunable_configs
from dash_app.tune_tab.discovery import (
    available_fields_for_cases,
    load_case_defaults,
    load_tunable_names,
)
from dash_app.tune_tab.runtime import (
    active_tuning_job_data,
    active_job_exited,
    poll_loss_runs,
    read_tuning_status,
    resume_tuning_job,
    start_loss_run,
    start_draft_tuning_job,
    start_tuning_job,
    stop_loss_run,
    stop_active_tuning_job,
    stop_tuning_job,
)
from tuner.workspaces import (
    create_revision as create_tune_workspace_revision,
    delete_workspace as delete_tune_workspace,
    list_workspace_activity as list_tune_workspace_activity,
    list_workspaces as list_tune_workspaces,
    load_execution as load_tune_workspace_execution,
    rename_workspace as rename_tune_workspace,
    reset_execution as reset_tune_workspace_execution,
)
from tuner.case_defaults import read_case_defaults
from tuner.request import (
    apply_required_parameter_links,
    evaluate_tune_settings,
)
from tuner.job_runtime import TunerJob
from tuner.system_defaults import available_logical_cpu_count
from utilities.loss_metrics import normalize_loss_weights
from tuner.taylor_metrics import (
    AGGREGATION_MODE_NAMES,
    DEFAULT_AGGREGATION_MODE,
    DEFAULT_AGGREGATION_WEIGHTS,
    DEFAULT_LOSS_WEIGHTS,
    normalize_aggregation_weights,
)
from input.scripts.create_case_namelist import (
    available_case_names, normalize_override_string, parse_override_pairs, resolve_case_model_input,
)
from utilities.output_paths import resolve_output_dir
from utilities.clubb_settings_validation import (
    canonical_flag_name,
    canonical_parameter_name,
    is_independently_tunable,
    resolve_clubb_settings,
)
from dash_app.shared.stats import stats_input_path, validate_stats_selection
from dash_app.shared.tunable_configs import canonical_tunable_parameter_name, config_entries
from dash_app.services import (
    ArtifactStore,
    JobStore,
    ScmRunBatchRequest,
    ScmRunRequest,
    SubmissionConflict,
)
from dash_app.shared.provenance import sha256_file
from clubb_jax.run_jax import runtime_configuration, runtime_selection
from dash_app.shared.runtime import (
    exclusive_file_lock,
    private_path,
    process_is_alive as _pid_is_alive,
)


_CASE_RE = re.compile(r"^[A-Za-z0-9_]+$")
_NAMELIST_KEY_RE = re.compile(r"^[A-Za-z_]\w*$")
_TUNE_PARAM_RE = re.compile(r"^[A-Za-z]\w*$")
_BATCH_ID_RE = re.compile(r"^batch_[A-Za-z0-9_-]+$")
# Native Tune presets intentionally span coupled closure families.  The
# largest current preset has thirteen logical sampled coordinates, so keep a
# modest broker-side guard without making a valid dashboard preset impossible
# to launch.  This limits logical coordinates, not their linked physical
# targets.
_TUNE_MAX_PARAMETERS = 24
_TUNE_MAX_RANDOM_SAMPLES = 1000
_TUNE_MAX_SIMANN_ITERS = 5000
_TUNE_MAX_ADAM_UPDATES = 5000
_TUNE_MAX_RESOLVE_SAMPLES = 1000
_TUNE_MAX_BATCH_SIZE = 64
_PROFILE_WINDOW_PRESETS = {"loss", "pyplotgen"}
_JOB_STORE = JobStore()
_ARTIFACT_STORE = ArtifactStore()
_BATCH_QUEUE_LOCK = threading.Lock()
_BATCH_RESULT_LOCK = threading.Lock()
_BATCH_WATCHERS_LOCK = threading.Lock()
_BATCH_WATCHERS: set[str] = set()
_BROKER_SHUTTING_DOWN = threading.Event()


def _tail(text: str, limit: int = 1800) -> str:
    text = str(text or "").strip()
    return text[-limit:] if len(text) > limit else text


def _read_log_tail(log_path: str | None, limit: int = 16000) -> str:
    """Read a bounded log suffix for reconnecting Dash consoles."""
    if not log_path:
        return ""
    try:
        path = Path(log_path)
        with path.open("rb") as handle:
            handle.seek(0, 2)
            size = handle.tell()
            handle.seek(max(0, size - limit))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def _write_run_result_summary(job_id: str, output_directory: str | None, returncode: int) -> str | None:
    """Seal compact output checksums after an isolated SCM process exits."""
    if not output_directory:
        return None
    root = Path(output_directory)
    checksums: list[dict[str, Any]] = []
    try:
        candidates = sorted(path for path in root.rglob("*") if path.is_file())[:64]
    except OSError:
        candidates = []
    for path in candidates:
        try:
            checksums.append({"path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)})
        except OSError:
            continue
    try:
        summary = _ARTIFACT_STORE.write_summary(
            job_id,
            "execution_result.json",
            {
                "job_id": job_id,
                "returncode": int(returncode),
                "output_directory": str(root),
                "output_checksums": checksums,
                "truncated": len(candidates) >= 64,
                "completed_at_unix_seconds": time.time(),
            },
        )
        return str(summary)
    except (OSError, ValueError, FileExistsError):
        return None


def _public_scm_output_root() -> Path:
    return REPO_ROOT / "output" / "dashboard_runs"


def _resolve_batch_output_dir(value: str) -> Path:
    """Resolve one batch output path while keeping it below the repo output root."""
    output_root = (REPO_ROOT / "output").resolve()
    requested = Path(str(value or "").strip()).expanduser()
    if not requested:
        raise ValueError("out_dir must not be empty")
    candidate = requested if requested.is_absolute() else output_root / requested
    if not requested.is_absolute() and requested.parts and requested.parts[0] == "output":
        candidate = REPO_ROOT / requested
    resolved = candidate.resolve()
    try:
        resolved.relative_to(output_root)
    except ValueError as exc:
        raise ValueError("out_dir must resolve inside the repository output directory") from exc
    return resolved


def _public_scm_batch_output_dir(batch_id: str) -> Path:
    """Return the default single flat, broker-owned directory for one batch."""
    safe_batch = str(batch_id or "").strip()
    if not _BATCH_ID_RE.fullmatch(safe_batch):
        raise ValueError("SCM batch is missing a valid batch identifier")
    return (_public_scm_output_root() / safe_batch).resolve()


def _canonical_output_directory(value: Any) -> str:
    """Return one stable filesystem identity without creating the directory."""
    text = str(value or "").strip()
    return str(Path(text).expanduser().resolve()) if text else ""


def _scm_record_output_directory(record: dict[str, Any]) -> str:
    """Read the canonical target from current and pre-migration SCM records."""
    runtime = dict(record.get("runtime") or {})
    proc_data = dict(runtime.get("proc_data") or {})
    display = dict(record.get("display") or {})
    cli_options = dict(display.get("cli_options") or {})
    for value in (
        record.get("output_directory"),
        runtime.get("output_directory"),
        proc_data.get("output_directory"),
        cli_options.get("out_dir"),
    ):
        canonical = _canonical_output_directory(value)
        if canonical:
            return canonical
    return ""


def _batch_child_summary(record: dict[str, Any]) -> dict[str, Any]:
    """Expose durable child identity/status without copying large runtime logs."""
    summary = {
        key: record.get(key)
        for key in (
            "job_id",
            "run_id",
            "state",
            "returncode",
            "error",
            "output_directory",
            "runtime",
            "finished_at_unix_seconds",
            "updated_at_unix_seconds",
            "result_summary_job_id",
            "result_summary_path",
        )
        if record.get(key) is not None
    }
    case = record.get("case") or (record.get("request") or {}).get("case")
    if case:
        summary["case"] = case
    return summary


def _batch_child_job_ids(batch: dict[str, Any]) -> list[str]:
    """Read canonical child references, with compatibility for pre-v10 batches."""
    child_ids = list(batch.get("child_job_ids") or [])
    if child_ids:
        return [str(job_id) for job_id in child_ids if job_id]
    return [
        str(child.get("job_id") or "")
        for child in batch.get("children") or []
        if child.get("job_id")
    ]


def _batch_children(batch: dict[str, Any], transaction=None) -> list[dict[str, Any]]:
    getter = transaction.get if transaction is not None else _JOB_STORE.get
    return [
        record
        for job_id in _batch_child_job_ids(batch)
        if (record := getter(job_id)) is not None
    ]


def _materialize_scm_batch(batch: dict[str, Any] | None) -> dict[str, Any] | None:
    """Attach current child summaries at public response boundaries."""
    if batch is None:
        return None
    public_batch = dict(batch)
    public_batch.pop("public_manifest_path", None)
    return {
        **public_batch,
        "children": [
            _batch_child_summary(child) for child in _batch_children(batch)
        ],
    }


def _batch_record(job_id: str) -> dict[str, Any] | None:
    record = _JOB_STORE.get(job_id)
    return record if record and record.get("kind") == "scm_batch" else None


def _batch_terminal(state: str) -> bool:
    return state in {"finished", "partial_failure", "error", "cancelled"}


def _batch_state(children: list[dict[str, Any]]) -> str:
    if not children:
        return "finished"
    states = {str(child.get("state") or "queued") for child in children}
    if states & {"starting", "running", "stopping"}:
        return "running"
    if states & {"queued", "submitting"}:
        return "queued"
    if states and all(str(child.get("state")) == "finished" and child.get("returncode") == 0 for child in children):
        return "finished"
    return "partial_failure"


def _refresh_scm_batch(batch_job_id: str, _child_job_id: str | None = None) -> dict[str, Any] | None:
    """Derive the parent lifecycle from its canonical child records."""
    def refresh(transaction):
        batch = transaction.get(batch_job_id)
        if batch is None or batch.get("kind") != "scm_batch":
            return None
        children = _batch_children(batch, transaction)
        cancellation_requested = bool(batch.get("cancellation_requested"))
        children_active = any(
            str(child.get("state") or "") in {"starting", "running", "stopping"}
            for child in children
        )
        state = (
            "stopping" if children_active else "cancelled"
        ) if cancellation_requested else _batch_state(children)
        terminal = _batch_terminal(state)
        result_path = str(_ARTIFACT_STORE.bundle_dir(batch_job_id) / "execution_result.json")
        return transaction.update(
            batch_job_id,
            state=state,
            result_summary_path=result_path if terminal else batch.get("result_summary_path"),
            finished_at_unix_seconds=time.time() if terminal else None,
        )

    updated = _materialize_scm_batch(_JOB_STORE.transaction(refresh))
    if updated is None:
        return None
    state = str(updated.get("state") or "")
    if _batch_terminal(state):
        returncode = 0 if state == "finished" else 1
        with _BATCH_RESULT_LOCK:
            result_summary_path = Path(str(updated.get("result_summary_path") or ""))
            if not result_summary_path.is_file():
                _write_run_result_summary(
                    batch_job_id, updated.get("output_directory"), returncode
                )
        _ARTIFACT_STORE.release(batch_job_id)
    return updated


def _validate_case(case: str) -> str:
    value = str(case or "").strip()
    if not _CASE_RE.fullmatch(value):
        raise ValueError("case must be a simple CLUBB case name")
    if value not in available_case_names():
        raise ValueError(f"unknown or unavailable case: {value}")
    return value


def _watch_compile(job: dict[str, Any], job_id: str | None = None) -> None:
    offset = 0
    while True:
        chunk, offset = read_compile_log_increment(job.get("log"), offset)
        if chunk:
            publish_event("compile", "Compile output", _tail(chunk), status="running")
            update_broker_job("compile", log_tail=_read_log_tail(job.get("log")), log_offset=offset)
            if job_id:
                _JOB_STORE.update(job_id, progress={"log_offset": offset})
        returncode = poll_compile_job(job)
        if returncode is not None:
            final_job = finish_compile_job(job, returncode)
            requested_stop = str((broker_jobs().get("compile") or {}).get("state") or "") == "stopping"
            broker_state = "finished" if returncode == 0 else ("stopped" if requested_stop else "error")
            job_state = "finished" if returncode == 0 else ("cancelled" if requested_stop else "error")
            update_broker_job("compile", state=broker_state, returncode=returncode, log_offset=offset)
            publish_event(
                "compile",
                "Compile finished" if returncode == 0 else ("Compile stopped" if requested_stop else "Compile failed"),
                _tail(str(final_job.get("command") or "")),
                status="success" if returncode == 0 else ("info" if requested_stop else "error"),
            )
            if job_id:
                _JOB_STORE.update(job_id, state=job_state, returncode=returncode, log_tail=_read_log_tail(job.get("log")))
                _ARTIFACT_STORE.release(job_id)
            return
        time.sleep(0.75)


def _watch_profile(job: dict[str, Any]) -> None:
    """Mirror one timing wrapper into durable broker state and activity."""
    while True:
        run_id, rows = read_profile_results(job)
        running, returncode = profile_process_status(job)
        log_tail = read_profile_log_tail(job.get("log"))
        if run_id:
            job["run_id"] = run_id
        update_broker_job(
            "profile",
            run_id=job.get("run_id") or "",
            result_rows=len(rows),
            log_tail=log_tail,
        )
        if not running:
            record = dict(broker_jobs().get("profile") or {})
            requested_stop = str(record.get("state") or "") == "stopping"
            complete = profile_results_complete(job, rows)
            success = returncode == 0 or (returncode is None and complete)
            state = "finished" if success else ("stopped" if requested_stop else "error")
            update_broker_job(
                "profile",
                state=state,
                returncode=returncode,
                run_id=job.get("run_id") or "",
                result_rows=len(rows),
                log_tail=log_tail,
                finished_at=time.time(),
            )
            release_profile_process(job.get("pid"))
            publish_event(
                "profile",
                "Profile timing finished"
                if success
                else ("Profile timing stopped" if requested_stop else "Profile timing failed"),
                str(job.get("output") or ""),
                status="success" if success else ("info" if requested_stop else "error"),
            )
            return
        time.sleep(0.5)


def _watch_run(case: str, proc_data: dict[str, Any], job_id: str | None = None) -> None:
    pid = proc_data.get("pid")
    while True:
        proc = get_proc(pid)
        # A detached broker can restart while SCM continues.  In that case
        # there is no local Popen, but PID liveness is enough to retain the
        # log stream, stop control, and active-job guard.  Once it exits the
        # POSIX exit status is no longer observable, so report that recovery
        # limitation explicitly rather than inventing a successful result.
        returncode = proc.poll() if proc is not None else (None if _pid_is_alive(pid) else 1)
        if returncode is not None:
            requested_stop = returncode in {-signal.SIGTERM, -signal.SIGKILL}
            if job_id:
                requested_stop = requested_stop or str(
                    (_JOB_STORE.get(job_id) or {}).get("state") or ""
                ) in {"stopping", "cancelled"}
            record_case_finish(case, pid, returncode)
            cleanup_temp_files(proc_data.get("temp_files") or [])
            recovered_exit = proc is None
            job_state = "finished" if returncode == 0 else ("cancelled" if requested_stop else "error")
            batch_job_id = ""
            if job_id:
                child_record = _JOB_STORE.get(job_id) or {}
                batch_job_id = str(child_record.get("batch_job_id") or "")
                _JOB_STORE.update(
                    job_id,
                    state=job_state,
                    returncode=returncode,
                    finished_at_unix_seconds=time.time(),
                    recovery_note=(
                        "exit code unavailable after broker recovery"
                        if recovered_exit
                        else None
                    ),
                )
                if batch_job_id:
                    batch_state = _refresh_scm_batch(batch_job_id, job_id)
                    if batch_state and any(
                        str(item.get("state") or "") == "queued"
                        for item in batch_state.get("children") or []
                    ):
                        _ensure_scm_batch_watcher(batch_job_id)
            publish_event(
                "run",
                f"{case} finished" if returncode == 0 else (f"{case} stopped" if requested_stop else f"{case} failed"),
                f"exit code {returncode}",
                status="success" if returncode == 0 else ("info" if requested_stop else "error"),
            )
            if job_id:
                if not batch_job_id:
                    result_summary = _write_run_result_summary(
                        job_id, proc_data.get("output_directory"), returncode
                    )
                    _JOB_STORE.update(
                        job_id,
                        result_summary_path=result_summary,
                    )
                _ARTIFACT_STORE.release(job_id)
            return
        time.sleep(0.2)


def _background(target, *args) -> None:
    threading.Thread(target=target, args=args, daemon=True).start()


def _finite_float(value: Any, label: str) -> float:
    try:
        numeric = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be numeric") from exc
    if numeric != numeric or numeric in {float("inf"), float("-inf")}:
        raise ValueError(f"{label} must be finite")
    return numeric


def _positive_int(value: Any, label: str, *, maximum: int | None = None) -> int:
    numeric = _finite_float(value, label)
    if int(numeric) != numeric or numeric < 1:
        raise ValueError(f"{label} must be an integer >= 1")
    result = int(numeric)
    if maximum is not None and result > maximum:
        raise ValueError(f"{label} must be <= {maximum}")
    return result


def _valid_tune_config(config: str) -> str:
    value = str(config or "default").strip() or "default"
    available = {
        str(item.get("value") or "").strip()
        for item in available_tunable_configs()
        if str(item.get("value") or "").strip()
    }
    if value not in available:
        raise ValueError(f"unknown tunable configuration: {value}")
    return value


def _normalize_tune_override(overrides: str) -> str:
    value = normalize_override_string(overrides)
    if not value:
        return ""
    if any(character in value for character in "\n\r;|&`$<>"):
        raise ValueError("tuning overrides may contain only comma-separated namelist key=value pairs")
    pairs = parse_override_pairs(value)
    if not pairs or any(not _TUNE_PARAM_RE.fullmatch(str(key).strip()) or not str(raw).strip() for key, raw in pairs):
        raise ValueError("tuning overrides must be comma-separated key=value pairs")
    return value


def _normalize_tune_cases(raw_cases: list[Any], case_data: dict[str, Any]) -> tuple[list[str], list[dict[str, Any]]]:
    if not isinstance(raw_cases, list) or not raw_cases:
        raise ValueError("provide at least one tuning case")

    names: list[str] = []
    configurations: list[dict[str, Any]] = []
    for item in raw_cases:
        if isinstance(item, str):
            raw_item: dict[str, Any] = {"case_name": item}
        elif isinstance(item, dict):
            raw_item = dict(item)
            if "case" in raw_item and "case_name" not in raw_item:
                raw_item["case_name"] = raw_item.pop("case")
        else:
            raise ValueError("each tuning case must be a case name or an object")

        name = _validate_case(str(raw_item.get("case_name") or ""))
        if name in names:
            raise ValueError(f"duplicate tuning case: {name}")
        if name not in case_data:
            raise ValueError(f"no tuner benchmark defaults are available for case: {name}")

        allowed = {
            "case_name",
            "time_average_range",
            "altitude_comparison_range",
            "average_time_seconds",
            "num_time_windows",
        }
        unknown = sorted(set(raw_item) - allowed)
        if unknown:
            raise ValueError(f"unsupported tuning case setting(s) for {name}: {', '.join(unknown)}")

        overrides = {key: raw_item[key] for key in allowed - {"case_name"} if key in raw_item}
        try:
            defaults = read_case_defaults(name, overrides=overrides)
        except (RuntimeError, TypeError, ValueError) as exc:
            raise ValueError(f"invalid tuning window for {name}: {exc}") from exc
        config = {
            "case_name": name,
            "time_average_range": list(defaults["time_average_range"]),
            "altitude_comparison_range": list(defaults["altitude_comparison_range"]),
            "num_time_windows": int(defaults.get("num_time_windows", 1)),
        }
        if defaults.get("average_time_seconds") is not None:
            config["average_time_seconds"] = int(defaults["average_time_seconds"])
        names.append(name)
        configurations.append(config)
    return names, configurations


def _normalize_tune_ranges(raw_ranges: list[dict[str, Any]], config: str) -> list[dict[str, Any]]:
    if not isinstance(raw_ranges, list) or not raw_ranges:
        raise ValueError("provide at least one parameter range")
    if len(raw_ranges) > _TUNE_MAX_PARAMETERS:
        raise ValueError(f"at most {_TUNE_MAX_PARAMETERS} parameter ranges may be requested at once")
    names = load_tunable_names(config)
    allowed = set(names)
    ranges: list[dict[str, Any]] = []
    seen: set[str] = set()
    owned_targets: set[str] = set()
    for item in raw_ranges:
        if not isinstance(item, dict):
            raise ValueError("each parameter range must be an object with name, min, and max")
        name = canonical_tunable_parameter_name(item.get("name"), names)
        if name not in allowed:
            raise ValueError(f"{name or 'parameter'} is not available in config {config}")
        if name in seen:
            raise ValueError(f"duplicate tuning parameter: {name}")
        # Pydantic serializes an omitted optional ``targets`` field as None;
        # native Dash requests omit the key entirely.  Both mean the ordinary
        # one-target range.
        raw_targets = item.get("targets") or [name]
        if isinstance(raw_targets, str):
            raw_targets = [raw_targets]
        targets = [
            canonical_tunable_parameter_name(target, names)
            for target in (raw_targets or [])
            if str(target).strip()
        ]
        if not targets:
            raise ValueError(f"{name} requires at least one physical target")
        if targets[0] != name:
            raise ValueError(f"{name} must be the first target of its linked range")
        if len(targets) != len(set(targets)):
            raise ValueError(f"{name} repeats a physical target")
        unknown_targets = sorted(set(targets) - allowed)
        if unknown_targets:
            raise ValueError(
                f"linked target(s) unavailable in config {config}: {', '.join(unknown_targets)}"
            )
        duplicate_targets = sorted(owned_targets.intersection(targets))
        if duplicate_targets:
            raise ValueError(
                "a physical tuning parameter may only belong to one range: "
                + ", ".join(duplicate_targets)
            )
        low = _finite_float(item.get("min"), f"{name} min")
        high = _finite_float(item.get("max"), f"{name} max")
        if low > high:
            raise ValueError(f"{name} requires min <= max")
        ranges.append({"name": name, "targets": targets, "min": low, "max": high})
        seen.add(name)
        owned_targets.update(targets)
    return ranges


def _normalize_tune_strategy(
    strategy: str,
    ranges: list[dict[str, float | str]],
    *,
    strategy_options: dict[str, Any] | None = None,
    max_samples_limit: int | None = _TUNE_MAX_RANDOM_SAMPLES,
) -> dict[str, Any]:
    """Validate catalog options and enforce the Tune workload limits."""
    from tuner.algorithm_registry import normalize_options

    name = str(strategy or "random").strip().lower()
    options = normalize_options(name, strategy_options if strategy_options is not None else {})
    # Preserve the session's workload limits. Native UI budgets
    # use the same registry but deliberately omit the random-sample cap.
    if name == "random" and (max_samples_limit is not None or options.get("max_samples") is not None):
        _positive_int(options.get("max_samples"), "max_samples", maximum=max_samples_limit)
    if "max_iters" in options:
        _positive_int(options["max_iters"], "max_iters", maximum=_TUNE_MAX_SIMANN_ITERS)
    if "max_updates" in options:
        _positive_int(options["max_updates"], "max_updates", maximum=_TUNE_MAX_ADAM_UPDATES)
    if name == "resolve":
        from tuner.algorithm_registry import get_algorithm
        if get_algorithm("resolve").strategy_class.sample_count(options, ranges) > _TUNE_MAX_RESOLVE_SAMPLES:
            raise ValueError(f"the resolve grid would exceed {_TUNE_MAX_RESOLVE_SAMPLES} samples; use a coarser spacing or fewer ranges")
    return {"name": name, "options": options}


def _typed_override_text(values: dict[str, Any]) -> str:
    """Convert strict public key/value overrides to the legacy runner form."""

    pairs: list[str] = []
    for key, value in sorted(dict(values or {}).items()):
        name = str(key).strip()
        if not _TUNE_PARAM_RE.fullmatch(name):
            raise ValueError(f"invalid override name: {name or '<empty>'}")
        if isinstance(value, bool):
            rendered = "true" if value else "false"
        elif isinstance(value, (str, int, float)) and str(value).strip():
            rendered = str(value).strip()
        else:
            raise ValueError(f"invalid override value for {name}")
        if any(character in rendered for character in "\n\r;|&`$<>"):
            raise ValueError(f"invalid override value for {name}")
        pairs.append(f"{name}={rendered}")
    # ``create_case_namelist.parse_override_pairs`` deliberately uses commas
    # as assignment separators because values may contain spaces.  Keep the
    # typed request on that exact wire format: a space-separated rendering
    # would silently turn every later ``name=value`` into the first value.
    return ",".join(pairs)


def _validated_stats_file(stats_file: str) -> str:
    value = str(stats_file or DEFAULT_STATS_NAME).strip()
    return validate_stats_selection(value)


def _active_scm_processes(*, exclude_job_id: str | None = None) -> set[tuple[str, str]]:
    """Return active broker-owned SCM children, deduplicated by PID."""
    active: set[tuple[str, str]] = set()
    for item in _JOB_STORE.list_kind("scm"):
        if str(item.get("job_id") or "") == str(exclude_job_id or ""):
            continue
        if str(item.get("state") or "") not in {"starting", "running", "stopping"}:
            continue
        runtime = dict(item.get("runtime") or {})
        pid = (runtime.get("proc_data") or {}).get("pid")
        case_name = str((item.get("request") or {}).get("case") or "")
        active.add(("pid", str(pid)) if pid else ("job", str(item.get("job_id") or case_name)))
    return active


_SCM_RESERVED_STATES = {"queued", "submitting", "starting", "running", "stopping"}


def _matching_scm_records(
    case_name: str,
    output_directory: str | Path | None = None,
    *,
    states: set[str] | None = None,
    exclude_job_id: str | None = None,
    records: Any = None,
) -> list[dict[str, Any]]:
    """Return case/output matches, conservatively including old unknown paths."""
    target = _canonical_output_directory(output_directory)
    matches = []
    for raw_record in records if records is not None else _JOB_STORE.list_kind("scm"):
        if not isinstance(raw_record, dict) or raw_record.get("kind") != "scm":
            continue
        record = dict(raw_record)
        if str(record.get("job_id") or "") == str(exclude_job_id or ""):
            continue
        if states is not None and str(record.get("state") or "") not in states:
            continue
        if str((record.get("request") or {}).get("case") or "") != str(case_name):
            continue
        record_target = _scm_record_output_directory(record)
        # Pre-migration active records without a known target remain global
        # blockers rather than risking two writers for one case.
        if target and record_target and record_target != target:
            continue
        matches.append(record)
    return matches


def _scm_output_conflict(
    case_name: str,
    output_directory: str | Path,
    *,
    exclude_job_id: str | None = None,
    records: Any = None,
) -> dict[str, Any] | None:
    """Return the existing reservation for a case/output pair, if any."""
    matches = _matching_scm_records(
        case_name,
        output_directory,
        states=_SCM_RESERVED_STATES,
        exclude_job_id=exclude_job_id,
        records=records,
    )
    return max(
        matches,
        key=lambda record: float(
            record.get("updated_at_unix_seconds")
            or record.get("created_at_unix_seconds")
            or 0
        ),
        default=None,
    )


def scm_run_summary() -> dict[str, Any]:
    """Return compact authoritative counts for global dashboard labels."""
    return _JOB_STORE.scm_summary()


def run_telemetry(
    known_revision: Any = None,
    log_cursors: dict[str, Any] | None = None,
) -> dict[str, Any]:
    return collect_run_telemetry(
        known_revision, log_cursors, store=_JOB_STORE
    )


def _assert_scm_admission(
    case_name: str,
    output_directory: str | Path,
    *,
    exclude_job_id: str | None = None,
) -> None:
    """Apply output-scoped identity and global process admission rules."""
    target = _canonical_output_directory(output_directory)
    if _scm_output_conflict(
        case_name, target, exclude_job_id=exclude_job_id
    ) is not None:
        raise ValueError(f"{case_name} is already active in {target}")
    if len(_active_scm_processes(exclude_job_id=exclude_job_id)) >= MAX_RUN_PROCS:
        raise ValueError(f"maximum active SCM runs is {MAX_RUN_PROCS}")


def _normalize_dashboard_overrides(overrides: dict[str, Any] | None) -> dict[str, dict[str, str]]:
    """Validate native Run-tab namelist deltas before the broker writes them."""
    result: dict[str, dict[str, str]] = {"flags": {}, "tunable": {}, "silhs": {}}
    raw = dict(overrides or {})
    for group in result:
        entries = raw.get(group) or {}
        if not isinstance(entries, dict):
            raise ValueError(f"{group} overrides must be a name/value mapping")
        for name, value in entries.items():
            key = str(name).strip()
            text = str(value).strip()
            if not _NAMELIST_KEY_RE.fullmatch(key) or not text or len(text) > 256:
                raise ValueError(f"invalid {group} namelist override")
            result[group][key] = text
    return result


def _canonical_scm_request(request: ScmRunRequest) -> tuple[ScmRunRequest, dict[str, Any]]:
    """Resolve known flags and tunables before storing the immutable request.

    Leave other override names to the namelist builder.
    """
    from dash_app.run_tab.settings import is_bool_value, is_true

    runtime_selection(
        request.jax_profile if request.implementation == "jax" else "cpu",
        device=request.jax_gpu, prealloc_gpu_mem=request.jax_xla_prealloc,
    )
    config = _valid_tune_config(request.config)
    flag_entries = config_entries(config, "flags")
    parameter_entries = config_entries(config, "tunable")
    flags = {
        entry["name"]: is_true(entry["value"]) if is_bool_value(entry["value"]) else entry["value"]
        for entry in flag_entries
    }
    parameter_names = {entry["name"] for entry in parameter_entries}
    resolved_parameters: dict[str, Any] = {}
    effective_overrides: dict[str, Any] = {}
    for raw_name, value in dict(request.overrides or {}).items():
        flag_name = canonical_flag_name(raw_name)
        parameter_name = canonical_parameter_name(raw_name)
        if flag_name in flags:
            flags[flag_name] = value
            effective_overrides[flag_name] = value
        elif parameter_name in parameter_names:
            # Pass only explicit parameter edits to the resolver.  Defaults
            # must not masquerade as user-supplied values, otherwise a
            # one-sided equality rule (C6rt -> C6thl) cannot identify its
            # follower.
            resolved_parameters[parameter_name] = value
            effective_overrides[parameter_name] = value
        else:
            effective_overrides[str(raw_name).strip()] = value

    resolution = resolve_clubb_settings(flags, resolved_parameters, auto_correct=True)
    errors = [issue.message for issue in resolution.issues if issue.severity == "error"]
    if errors:
        raise ValueError("; ".join(errors))
    effective_overrides.update(resolution.forced_flags)
    effective_overrides.update(resolution.forced_parameters)
    return request.model_copy(update={"config": config, "overrides": effective_overrides}), resolution.as_dict()


def _normalize_dashboard_cli_options(cli_options: dict[str, Any] | None) -> dict[str, Any]:
    """Keep native Run controls explicit while preserving their current inputs."""
    raw = dict(cli_options or {})
    allowed = {
        "multicol", "batch_size", "max_iters", "debug", "dt_main", "dt_rad",
        "tout", "out_dir", "extra_args", "implementation", "install_dir", "jax_profile", "jax_gpu", "jax_xla_prealloc",
    }
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError("unsupported run option(s): " + ", ".join(unknown))
    normalized: dict[str, Any] = {}
    if raw.get("jax_xla_prealloc") is not None:
        normalized["jax_xla_prealloc"] = raw["jax_xla_prealloc"]
    for key in allowed - {"extra_args", "jax_xla_prealloc"}:
        if key not in raw or raw[key] in {None, ""}:
            continue
        value = str(raw[key]).strip()
        if not value or len(value) > 512:
            raise ValueError(f"invalid {key} run option")
        normalized[key] = value
    implementation = str(normalized.get("implementation") or "fortran").lower()
    if implementation not in {"fortran", "python", "jax"}:
        raise ValueError("implementation must be fortran, python, or jax")
    if "implementation" in normalized:
        normalized["implementation"] = implementation
    if normalized.get("jax_profile"):
        jax_profile = normalized["jax_profile"].lower()
        if implementation != "jax":
            raise ValueError("jax_profile requires the JAX implementation")
        if jax_profile not in {"cpu", "gpu"}:
            raise ValueError("JAX profile must be cpu or gpu")
        normalized["jax_profile"] = jax_profile
    runtime_selection(
        normalized.get("jax_profile") if implementation == "jax" else "cpu",
        device=normalized.get("jax_gpu", ""),
        prealloc_gpu_mem=normalized.get("jax_xla_prealloc"),
    )
    if implementation == "jax":
        normalized.pop("install_dir", None)
    if normalized.get("install_dir"):
        install_dir = Path(normalized["install_dir"]).expanduser().resolve()
        install_root = (REPO_ROOT / "install").resolve()
        if not install_dir.is_relative_to(install_root) or not install_dir.is_dir():
            raise ValueError("install_dir must name an installed CLUBB build")
        normalized["install_dir"] = str(install_dir)
    extra = raw.get("extra_args") or []
    if isinstance(extra, str):
        extra = shlex.split(extra)
    if not isinstance(extra, (list, tuple)):
        raise ValueError("extra_args must be a list of command arguments")
    tokens = [str(item).strip() for item in extra if str(item).strip()]
    if len(tokens) > 64 or any(len(item) > 512 or "\x00" in item for item in tokens):
        raise ValueError("invalid extra run arguments")
    managed = {"-python", "--python", "-jax", "--jax", "-exe", "--exe", "-install_dir", "--install_dir"}
    if any(token in managed or any(token.startswith(option + "=") for option in managed) for token in tokens):
        raise ValueError("implementation and install directory are managed by the build selector")
    if tokens:
        normalized["extra_args"] = tokens
    return normalized


def _run_common_manifest_inputs(stats_file: str, config: str) -> dict[str, Any]:
    """Checksum batch-wide SCM inputs once."""
    paths = {
        "stats": stats_input_path(stats_file),
        "clubb_params": REPO_ROOT / "input/clubb_params.jsonc",
        "model_flags": REPO_ROOT / "input/clubb_config_flags.jsonc",
        "silhs_params": REPO_ROOT / "input/clubb_params.jsonc",
    }
    return {
        name: {"path": str(path), "sha256": sha256_file(Path(path))}
        for name, path in paths.items()
        if path is not None and Path(path).is_file()
    }


def _run_manifest_inputs(
    case: str,
    stats_file: str,
    config: str,
    *,
    common_inputs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Capture one case input plus batch-wide SCM inputs."""
    inputs = dict(common_inputs or _run_common_manifest_inputs(stats_file, config))
    definition = resolve_case_model_input(case)
    inputs["case_setup"] = {"path": definition["source_file"], "sha256": definition["sha256"],
                            "case": case}
    return inputs


def _scm_build_identity(cli_options: dict[str, Any] | None = None) -> dict[str, Any]:
    """Capture the exact implementation selected by ``run_scm.py``.

    The regular SCM runner resolves ``install/selected`` before
    ``install/latest``.  Storing its resolved path and digest makes a later
    rebuild distinguishable without relying on mutable UI selection or a log.
    """
    options = dict(cli_options or {})
    implementation = str(options.get("implementation") or "fortran").lower()
    if implementation == "jax":
        jax_root = REPO_ROOT / "clubb_jax"
        runtime = runtime_configuration(
            options.get("jax_profile") or None,
            device=options.get("jax_gpu", ""),
            prealloc_gpu_mem=options.get("jax_xla_prealloc"),
        )
        wrapper = jax_root / "run_jax.py"
        driver = jax_root / "src" / "clubb_standalone.py"
        requirements = jax_root / "backends" / Path(runtime["requirements"]).name

        def source_identity(path: Path) -> dict[str, Any]:
            return {
                "path": str(path),
                "sha256": sha256_file(path),
                "bytes": path.stat().st_size if path.is_file() else None,
            }

        return {
            "install_selector": None,
            "install_directory": None,
            "implementation": "jax",
            "runtime": "repository-managed",
            "profile": runtime["profile"],
            "executable": source_identity(wrapper),
            "launcher": source_identity(wrapper),
            "driver": source_identity(driver),
            "requirements": source_identity(requirements),
            "environment": runtime["environment"],
            "precision": runtime["precision"],
            "accelerator": runtime["accelerator"],
        }

    selected = REPO_ROOT / "install" / "selected"
    latest = REPO_ROOT / "install" / "latest"
    install = Path(options["install_dir"]) if options.get("install_dir") else (
        selected if os.path.lexists(selected) else latest
    )
    resolved_install = install.resolve(strict=False)
    executable = resolved_install / "clubb_standalone"
    return {
        "install_selector": str(install),
        "install_directory": str(resolved_install),
        "implementation": implementation,
        "executable": {
            "path": str(executable),
            "sha256": sha256_file(executable),
            "bytes": executable.stat().st_size if executable.is_file() else None,
        },
        "environment": {
            "FC": os.environ.get("FC", ""),
            "CC": os.environ.get("CC", ""),
            "LMOD_FAMILY_COMPILER": os.environ.get("LMOD_FAMILY_COMPILER", ""),
            "LOADEDMODULES": os.environ.get("LOADEDMODULES", ""),
        },
        "precision": "double",
    }


def _start_scm_submission(
    request: ScmRunRequest,
    record: dict[str, Any],
    stats_file: str,
    settings_resolution: dict[str, Any],
    *,
    output_dir: Path,
    batch_job_id: str,
    native_overrides: dict[str, Any] | None = None,
    native_cli_options: dict[str, Any] | None = None,
    common_inputs: dict[str, Any] | None = None,
    build_identity: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Prepare one SCM child, then atomically launch it if still active."""
    try:
        _assert_scm_admission(
            request.case,
            output_dir,
            exclude_job_id=str(record.get("job_id") or ""),
        )
    except ValueError as exc:
        code = (
            "CASE_OUTPUT_ACTIVE"
            if "already active" in str(exc)
            else "SCM_CONCURRENCY_LIMIT"
        )
        _JOB_STORE.update(record["job_id"], state="rejected", error={"code": code, "message": str(exc)})
        raise
    try:
        output_dir.mkdir(parents=True, exist_ok=True)
        manifest = _ARTIFACT_STORE.create_manifest(
            record["job_id"],
            {
                "job": record,
                "run_id": record["run_id"],
                "case": request.case,
                "batch_job_id": batch_job_id,
                "stats_file": stats_file,
                "configuration": request.config,
                "overrides": request.overrides,
                "settings_resolution": settings_resolution,
                "output_directory": str(output_dir),
                "vertical_coordinate": {"name": "zt", "units": "m"},
                "inputs": _run_manifest_inputs(
                    request.case,
                    stats_file,
                    request.config,
                    common_inputs=common_inputs,
                ),
                "execution": {
                    "state": "planned",
                    "runner": "run_scripts/run_scm.py",
                    "build_identity": build_identity or _scm_build_identity(),
                },
                "output_checksums": {
                    "state": "pending",
                    "result_resource": f"clubb-artifact://{batch_job_id}/execution_result.json",
                },
            },
            active=True,
        )
        _JOB_STORE.update(
            record["job_id"],
            output_directory=str(output_dir),
            manifest_path=str(manifest),
            batch_job_id=batch_job_id,
        )
        cli_options = request.run_options.model_dump(exclude_none=True)
        if native_cli_options is not None:
            cli_options.update(native_cli_options)
        cli_options.setdefault("implementation", request.implementation)
        if request.implementation == "jax":
            cli_options.setdefault("jax_profile", request.jax_profile)
            cli_options.setdefault("jax_gpu", request.jax_gpu)
            cli_options.setdefault("jax_xla_prealloc", request.jax_xla_prealloc)
        if native_overrides is None:
            override_text = _typed_override_text(request.overrides)
            if override_text:
                cli_options["extra_args"] = [
                    *(cli_options.get("extra_args") or []),
                    "-override",
                    override_text,
                ]
            launch_overrides = {"flags": {}, "tunable": {}, "silhs": {}}
        else:
            launch_overrides = native_overrides
        cli_options["out_dir"] = str(output_dir)
        # Setup above may be relatively slow.  Serialize only the final state
        # check and process spawn so cancellation remains prompt and cannot
        # race a child from ``starting`` into an untracked running process.
        with _BATCH_QUEUE_LOCK:
            current = _JOB_STORE.get(record["job_id"]) or {}
            if str(current.get("state") or "") not in {"submitting", "starting"}:
                raise ValueError("SCM launch was cancelled")
            result = _launch_scm_process(
                request.case,
                stats_file,
                request.config,
                launch_overrides,
                cli_options,
                job_id=record["job_id"],
                run_id=record["run_id"],
                batch_job_id=batch_job_id,
            )
            updated = _JOB_STORE.update(
                record["job_id"], state="running", runtime=result
            ) or current
        _ARTIFACT_STORE.write_summary(record["job_id"], "submission_result.json", {"state": "started", "runtime": result})
        proc_data = dict(result.get("proc_data") or {})
        if proc_data:
            # Persist running before the watcher can observe a very short run
            # finishing.  Otherwise its terminal update can be overwritten by
            # this routine after the watcher has already exited.
            _background(_watch_run, request.case, proc_data, record["job_id"])
        return {"status": "started", **updated}
    except Exception as exc:
        _ARTIFACT_STORE.release(record["job_id"])
        current = _JOB_STORE.get(record["job_id"]) or {}
        if str(current.get("state") or "") not in {"cancelled", "stopping"}:
            _JOB_STORE.update(
                record["job_id"],
                state="error",
                error={"code": "SCM_SUBMISSION_FAILED", "message": str(exc)},
            )
        raise


def _canonical_scm_batch_request(request: ScmRunBatchRequest) -> tuple[ScmRunBatchRequest, dict[str, Any]]:
    """Apply the singular SCM validator once to common batch settings."""
    cases = [_validate_case(case) for case in request.cases]
    if len(cases) != len(set(cases)):
        raise ValueError("SCM batch cases must be unique")
    representative = ScmRunRequest(
        request_id="canonical-scm-batch",
        case=cases[0],
        implementation=request.implementation,
        jax_profile=request.jax_profile,
        jax_gpu=request.jax_gpu,
        jax_xla_prealloc=request.jax_xla_prealloc,
        stats_file=request.stats_file,
        config=request.config,
        overrides=request.overrides,
        run_options=request.run_options,
        out_dir=request.out_dir,
    )
    canonical, resolution = _canonical_scm_request(representative)
    return request.model_copy(
        update={
            "cases": cases,
            "stats_file": _validated_stats_file(request.stats_file),
            "config": canonical.config,
            "overrides": canonical.overrides,
        }
    ), resolution


def _batch_child_request(request: ScmRunBatchRequest, parent: dict[str, Any], case: str) -> ScmRunRequest:
    """Create a deterministic internal child request for retry-safe batches."""
    return ScmRunRequest(
        request_id=f"{parent['job_id']}-{case}",
        case=case,
        implementation=request.implementation,
        jax_profile=request.jax_profile,
        jax_gpu=request.jax_gpu,
        jax_xla_prealloc=request.jax_xla_prealloc,
        stats_file=request.stats_file,
        config=request.config,
        overrides=request.overrides,
        run_options=request.run_options,
        out_dir=request.out_dir,
    )


def _start_one_queued_scm_batch_child(
    batch_job_id: str,
) -> tuple[dict[str, Any] | None, bool]:
    """Claim and start at most one child without blocking cancellation setup."""
    child_record = None
    rejected_error = None
    with _BATCH_QUEUE_LOCK:
        batch = _batch_record(batch_job_id)
        if batch is None or batch.get("cancellation_requested") or _batch_terminal(str(batch.get("state") or "")):
            return _materialize_scm_batch(batch), False
        request = ScmRunBatchRequest.model_validate(batch.get("request") or {})
        children = _batch_children(batch)
        active = sum(
            str(child.get("state") or "") in {"starting", "running", "stopping"}
            for child in children
        )
        if active >= (request.max_workers or MAX_RUN_PROCS):
            return _materialize_scm_batch(batch), False
        for candidate in children:
            if str(candidate.get("state") or "") != "queued":
                continue
            child_job_id = str(candidate.get("job_id") or "")
            case = str((candidate.get("request") or {}).get("case") or "")
            try:
                _assert_scm_admission(
                    case,
                    str(candidate.get("output_directory") or ""),
                    exclude_job_id=child_job_id,
                )
            except ValueError as exc:
                if "maximum active SCM runs" in str(exc):
                    return _materialize_scm_batch(batch), False
                _JOB_STORE.update(
                    child_job_id,
                    state="error",
                    error={"code": "SCM_BATCH_CHILD_REJECTED", "message": str(exc)},
                )
                rejected_error = exc
                break
            child_record = _JOB_STORE.update(child_job_id, state="starting") or candidate
            break

    if rejected_error is not None:
        return _refresh_scm_batch(batch_job_id), True
    if child_record is None:
        return _refresh_scm_batch(batch_job_id), False

    child_job_id = str(child_record.get("job_id") or "")
    child_request = ScmRunRequest.model_validate(child_record.get("request") or {})
    try:
        _start_scm_submission(
            child_request,
            child_record,
            child_request.stats_file,
            dict(batch.get("settings_resolution") or {}),
            output_dir=Path(str(batch["output_directory"])),
            batch_job_id=batch_job_id,
            native_overrides=batch.get("native_overrides"),
            native_cli_options=batch.get("native_cli_options"),
            common_inputs=batch.get("common_inputs"),
            build_identity=batch.get("build_identity"),
        )
    except Exception as exc:
        current = _JOB_STORE.get(child_job_id) or {}
        if str(current.get("state") or "") not in {"cancelled", "stopping"}:
            updates: dict[str, Any] = {"state": "error"}
            if not current.get("error"):
                updates["error"] = {
                    "code": "SCM_BATCH_CHILD_FAILED",
                    "message": str(exc)[:500],
                }
            _JOB_STORE.update(child_job_id, **updates)
    return _refresh_scm_batch(batch_job_id), True


def _start_queued_scm_batch_children(batch_job_id: str) -> dict[str, Any] | None:
    """Fill available slots while yielding between launches for instant cancel."""
    if _BROKER_SHUTTING_DOWN.is_set():
        return _materialize_scm_batch(_batch_record(batch_job_id))
    latest = _materialize_scm_batch(_batch_record(batch_job_id))
    while True:
        latest, attempted = _start_one_queued_scm_batch_child(batch_job_id)
        if not attempted:
            return latest
        time.sleep(0)


def _ensure_scm_batch_watcher(batch_job_id: str) -> None:
    """Keep a durable batch queue moving even when no browser is polling."""
    with _BATCH_WATCHERS_LOCK:
        if batch_job_id in _BATCH_WATCHERS:
            return
        _BATCH_WATCHERS.add(batch_job_id)
    _background(_watch_scm_batch_queue, batch_job_id)


def _watch_scm_batch_queue(batch_job_id: str) -> None:
    try:
        while True:
            batch = _batch_record(batch_job_id)
            if batch is None or batch.get("cancellation_requested") or _batch_terminal(str(batch.get("state") or "")):
                return
            updated = _start_queued_scm_batch_children(batch_job_id) or batch
            queued = any(str(child.get("state") or "") == "queued" for child in updated.get("children") or [])
            if not queued:
                return
            time.sleep(0.2)
    finally:
        with _BATCH_WATCHERS_LOCK:
            _BATCH_WATCHERS.discard(batch_job_id)


def submit_scm_batch(
    request: ScmRunBatchRequest,
    *,
    native_overrides: dict[str, Any] | None = None,
    native_cli_options: dict[str, Any] | None = None,
    origin: str = "unknown",
    visibility: str = "user",
) -> dict[str, Any]:
    """Submit one durable multi-case SCM group into one shared output directory."""
    request, settings_resolution = _canonical_scm_batch_request(request)
    normalized_native_overrides = None
    normalized_native_cli_options = None
    native_output_directory: Path | None = None
    if native_overrides is not None or native_cli_options is not None:
        if native_overrides is not None:
            normalized_native_overrides = _normalize_dashboard_overrides(native_overrides)
        normalized_native_cli_options = _normalize_dashboard_cli_options(native_cli_options or {})
        # Honor the checkout output field using the standard CLI path rules.
        requested_output = normalized_native_cli_options.get("out_dir") or "output"
        native_output_directory = resolve_output_dir(requested_output).resolve()
        normalized_native_cli_options["out_dir"] = str(native_output_directory)
    payload = request.model_dump(mode="json") | {"stats_file": request.stats_file}
    submission_origin = str(origin or "unknown")[:32]
    submission_visibility = "internal" if visibility == "internal" else "user"
    common_inputs = _run_common_manifest_inputs(request.stats_file, request.config)
    build_identity = _scm_build_identity(
        normalized_native_cli_options
        or {
            "implementation": request.implementation,
            "jax_profile": request.jax_profile,
            "jax_gpu": request.jax_gpu,
            "jax_xla_prealloc": request.jax_xla_prealloc,
        }
    )

    def create_batch(transaction):
        parent, created = transaction.submit("scm_batch", request.request_id, payload)
        if not created:
            return parent, False
        batch_id = str(parent["batch_id"])
        output_directory = (
            native_output_directory
            or (_resolve_batch_output_dir(request.out_dir) if request.out_dir else None)
            or _public_scm_batch_output_dir(batch_id)
        )
        output_directory = Path(output_directory).resolve()
        child_job_ids: list[str] = []
        accepted_cases: list[str] = []
        skipped_cases: list[dict[str, Any]] = []
        parent_result_summary = str(
            _ARTIFACT_STORE.bundle_dir(parent["job_id"]) / "execution_result.json"
        )
        for case in request.cases:
            conflict = _scm_output_conflict(
                case,
                output_directory,
                records=transaction.state.values(),
            )
            if conflict is not None:
                skipped_cases.append(
                    {
                        "case": case,
                        "code": "CASE_OUTPUT_ACTIVE",
                        "output_directory": str(output_directory),
                        "conflicting_job_id": str(conflict.get("job_id") or ""),
                        "conflicting_run_id": str(conflict.get("run_id") or ""),
                    }
                )
                continue
            child_request = _batch_child_request(request, parent, case)
            child_payload = child_request.model_dump(mode="json") | {
                "stats_file": request.stats_file
            }
            child, child_created = transaction.submit(
                "scm", child_request.request_id, child_payload
            )
            if not child_created:
                existing_batch = str(child.get("batch_job_id") or "")
                if existing_batch and existing_batch != parent["job_id"]:
                    raise ValueError("SCM batch child request is already owned by another batch")
            child = transaction.update(
                child["job_id"],
                state="queued",
                batch_id=batch_id,
                batch_job_id=parent["job_id"],
                output_directory=str(output_directory),
                result_summary_job_id=parent["job_id"],
                result_summary_path=parent_result_summary,
                origin=submission_origin,
                visibility=submission_visibility,
                display={
                    "case": case,
                    "stats_file": request.stats_file,
                    "config": request.config,
                    "cli_options": normalized_native_cli_options
                    or request.run_options.model_dump(exclude_none=True),
                },
            ) or child
            child_job_ids.append(str(child["job_id"]))
            accepted_cases.append(case)
        manifest_path = _ARTIFACT_STORE.bundle_dir(parent["job_id"]) / "manifest.json"
        state = "queued" if child_job_ids else "finished"
        parent = transaction.update(
            parent["job_id"],
            state=state,
            batch_id=batch_id,
            output_directory=str(output_directory),
            manifest_path=str(manifest_path),
            child_job_ids=child_job_ids,
            accepted_cases=accepted_cases,
            skipped_cases=skipped_cases,
            outcome="queued" if child_job_ids else "no_op",
            settings_resolution=settings_resolution,
            common_inputs=common_inputs,
            build_identity=build_identity,
            native_overrides=normalized_native_overrides,
            native_cli_options=normalized_native_cli_options,
            origin=submission_origin,
            visibility=submission_visibility,
            finished_at_unix_seconds=None if child_job_ids else time.time(),
        ) or parent
        return parent, True

    try:
        updated, created = _JOB_STORE.transaction(create_batch)
    except SubmissionConflict as exc:
        raise ValueError(f"REQUEST_ID_CONFLICT: {exc}") from exc
    if not created:
        existing = _materialize_scm_batch(updated) or updated
        return {"status": "existing", **existing}

    updated = _materialize_scm_batch(updated) or updated

    _ARTIFACT_STORE.create_manifest(
        updated["job_id"],
        {
            "job": updated,
            "batch_id": updated["batch_id"],
            "requested_batch": payload,
            "output_directory": updated["output_directory"],
            "settings_resolution": settings_resolution,
            "execution": {"state": "planned", "runner": "run_scripts/run_scm.py"},
        },
        active=bool(updated.get("children")),
    )
    # Return as soon as the complete durable queue exists.  The detached
    # watcher owns admission and launch, keeping the browser request fast even
    # when many SCM processes need setup work.
    if updated.get("children"):
        _ensure_scm_batch_watcher(updated["job_id"])
        return {"status": "queued", **updated}
    return {"status": "no_op", **updated}


def recover_active_runs_from_state() -> list[dict[str, Any]]:
    """Re-adopt surviving broker-owned SCM PIDs after a broker restart.

    The original process is intentionally not recreated; the recovered watcher
    reads its log and owns cancellation/status from the durable record.  A
    terminal status after a broker gap is conservatively marked failed because
    POSIX does not preserve another process's exit code for later retrieval.
    """
    recovered: list[dict[str, Any]] = []
    for record in _JOB_STORE.list_kind("scm"):
        if str(record.get("state") or "") not in {"running", "stopping"}:
            continue
        runtime = dict(record.get("runtime") or {})
        proc_data = dict(runtime.get("proc_data") or {})
        job_id = str(record.get("job_id") or "")
        case = str((record.get("request") or {}).get("case") or "")
        if not proc_data or not _pid_is_alive(proc_data.get("pid")):
            message = "SCM process ended while its durable monitor was unavailable; exit status could not be recovered"
            if job_id:
                _JOB_STORE.update(
                    job_id,
                    state="error",
                    error={"code": "SCM_RECOVERY_EXIT_UNKNOWN", "message": message},
                    finished_at_unix_seconds=time.time(),
                )
                _ARTIFACT_STORE.release(job_id)
            continue
        _background(_watch_run, case, proc_data, job_id or None)
        recovered.append({"case": case, "pid": proc_data.get("pid"), "job_id": job_id or None})
    if recovered:
        publish_event("run", "Recovered SCM job monitoring", ", ".join(item["case"] for item in recovered), status="info")
    return recovered


def clear_terminal_scm_session() -> dict[str, Any]:
    """Clear terminal SCM control records and their temporary wrapper logs."""
    def prune(transaction):
        active_batches = {
            str(record.get("job_id") or "")
            for record in transaction.state.values()
            if isinstance(record, dict)
            and record.get("kind") == "scm_batch"
            and str(record.get("state") or "") in {"queued", "submitting", "starting", "running", "stopping"}
        }
        protected_children = {
            child_job_id
            for record in transaction.state.values()
            if isinstance(record, dict) and str(record.get("job_id") or "") in active_batches
            for child_job_id in _batch_child_job_ids(record)
        }
        terminal_records = [
            dict(record)
            for record in transaction.state.values()
            if isinstance(record, dict)
            and record.get("kind") in {"scm", "scm_batch"}
            and str(record.get("visibility") or "user") == "user"
            and str(record.get("state") or "") not in {"queued", "submitting", "starting", "running", "stopping"}
            and str(record.get("job_id") or "") not in protected_children
        ]
        terminal_ids = {
            str(record.get("job_id") or "") for record in terminal_records
        }
        transaction.delete(terminal_ids)
        return terminal_records

    removed_records = _JOB_STORE.transaction(prune)
    removed_logs = []
    for record in removed_records:
        runtime = dict(record.get("runtime") or {})
        log_path = str((runtime.get("proc_data") or {}).get("log") or "")
        if not log_path:
            continue
        try:
            Path(log_path).unlink()
            removed_logs.append(log_path)
        except FileNotFoundError:
            pass
    return {
        "status": "cleared",
        "removed_jobs": sorted(
            str(record.get("job_id") or "") for record in removed_records
        ),
        "removed_logs": removed_logs,
    }


def recover_queued_scm_batches() -> list[dict[str, Any]]:
    """Resume broker-owned batch queue advancement after a broker restart."""
    recovered: list[dict[str, Any]] = []
    for batch in _JOB_STORE.list_kind("scm_batch"):
        if str(batch.get("state") or "") not in {"queued", "running"}:
            continue
        if not any(
            str(child.get("state") or "") == "queued"
            for child in _batch_children(batch)
        ):
            continue
        updated = _start_queued_scm_batch_children(str(batch.get("job_id") or ""))
        if updated:
            _ensure_scm_batch_watcher(str(batch.get("job_id") or ""))
            recovered.append({"batch_id": updated.get("batch_id"), "job_id": updated.get("job_id"), "state": updated.get("state")})
    return recovered


def recover_active_compile_from_state() -> dict[str, Any] | None:
    """Resume compile log/status monitoring after a broker-only restart."""
    record = dict(broker_jobs().get("compile") or {})
    if str(record.get("state") or "") not in {"running", "stopping"}:
        return None
    job = dict(record.get("job") or {})
    job_id = str(record.get("job_id") or "")
    if not job or not _pid_is_alive(job.get("pid")):
        message = "compile process ended while its durable monitor was unavailable; exit status could not be recovered"
        update_broker_job(
            "compile",
            state="error",
            returncode=None,
            recovery_error=message,
        )
        if job_id:
            _JOB_STORE.update(
                job_id,
                state="error",
                error={"code": "COMPILE_RECOVERY_EXIT_UNKNOWN", "message": message},
                finished_at_unix_seconds=time.time(),
            )
            _ARTIFACT_STORE.release(job_id)
        return None
    _background(_watch_compile, job, job_id or None)
    publish_event("compile", "Recovered compile job monitoring", str(job.get("command") or job.get("pid") or ""), status="info")
    return {"pid": job.get("pid"), "job_id": job_id or None}


def _signal_scm_record(record: dict[str, Any]) -> dict[str, Any]:
    """Signal the exact process recorded by one SCM child."""
    runtime = dict(record.get("runtime") or {})
    proc_data = dict(runtime.get("proc_data") or {})
    case_name = str((record.get("request") or {}).get("case") or "")
    try:
        pid = int(proc_data.get("pid"))
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{case_name or 'SCM'} process is not available to stop") from exc
    try:
        os.killpg(pid, signal.SIGTERM)
    except OSError:
        try:
            os.kill(pid, signal.SIGTERM)
        except OSError as exc:
            raise ValueError(
                f"{case_name or 'SCM'} process is no longer available to stop"
            ) from exc

    def force_stop() -> None:
        time.sleep(1.0)
        if not _pid_is_alive(pid):
            return
        try:
            os.killpg(pid, signal.SIGKILL)
        except OSError:
            try:
                os.kill(pid, signal.SIGKILL)
            except OSError:
                pass

    _background(force_stop)
    publish_event(
        "run",
        f"Stop requested for {case_name}",
        str(proc_data.get("log") or ""),
        status="info",
    )
    return {
        "status": "stop_requested",
        "case": case_name,
        "job_id": str(record.get("job_id") or ""),
        "pid": pid,
    }


def _cancel_scm_job(job_id: str) -> dict[str, Any]:
    """Cancel one exact SCM child without relying on case-name uniqueness."""
    with _BATCH_QUEUE_LOCK:
        record = _JOB_STORE.get(str(job_id))
        if record is None or record.get("kind") != "scm":
            raise ValueError("SCM job was not found")
        state = str(record.get("state") or "")
        if state not in _SCM_RESERVED_STATES:
            return {"status": "already_terminal", **record}
        runtime = dict(record.get("runtime") or {})
        proc_data = dict(runtime.get("proc_data") or {})
        if proc_data.get("pid"):
            updated = _JOB_STORE.update(str(job_id), state="stopping") or record
            target = updated
        else:
            updated = _JOB_STORE.update(
                str(job_id),
                state="cancelled",
                returncode=1,
                finished_at_unix_seconds=time.time(),
            ) or record
            target = None

    batch_job_id = str(updated.get("batch_job_id") or "")
    if target is not None:
        operation = _signal_scm_record(target)
        return {"status": "stop_requested", "operation": operation, **updated}
    _ARTIFACT_STORE.release(str(job_id))
    if batch_job_id:
        _refresh_scm_batch(batch_job_id, str(job_id))
    return {"status": "cancelled", **updated}


def cancel_scm_batch(batch_job_id: str) -> dict[str, Any]:
    """Cancel queued and active children of one SCM batch in one broker request."""
    with _BATCH_QUEUE_LOCK:
        def cancel(transaction):
            batch = transaction.get(batch_job_id)
            if batch is None or batch.get("kind") != "scm_batch":
                raise ValueError("SCM batch job was not found")
            if _batch_terminal(str(batch.get("state") or "")):
                return batch, [], True
            process_targets: list[dict[str, Any]] = []
            for child_record in _batch_children(batch, transaction):
                child_id = str(child_record.get("job_id") or "")
                child_state = str(child_record.get("state") or "")
                proc_data = dict(
                    (child_record.get("runtime") or {}).get("proc_data") or {}
                )
                if child_state not in _SCM_RESERVED_STATES:
                    continue
                if proc_data.get("pid"):
                    updated_child = transaction.update(
                        child_id, state="stopping"
                    ) or child_record
                    process_targets.append(updated_child)
                else:
                    transaction.update(
                        child_id,
                        state="cancelled",
                        returncode=1,
                        finished_at_unix_seconds=time.time(),
                    )
            batch = transaction.update(
                batch_job_id,
                state="stopping" if process_targets else "cancelled",
                cancellation_requested=True,
                finished_at_unix_seconds=(
                    None if process_targets else time.time()
                ),
            ) or batch
            return batch, process_targets, False

        batch, process_targets, already_terminal = _JOB_STORE.transaction(cancel)
        batch = _materialize_scm_batch(batch) or batch
        if already_terminal:
            return {"status": "already_terminal", **batch}

    errors = []
    stopped_cases = []
    for target in process_targets:
        case_name = str((target.get("request") or {}).get("case") or "")
        try:
            _signal_scm_record(target)
            stopped_cases.append(case_name)
        except ValueError as exc:
            errors.append(f"{case_name}: {exc}")
    for child in batch.get("children") or []:
        if str(child.get("state") or "") == "cancelled":
            _ARTIFACT_STORE.release(str(child.get("job_id") or ""))
    if not process_targets:
        _write_run_result_summary(batch_job_id, batch.get("output_directory"), 1)
        _ARTIFACT_STORE.release(batch_job_id)
    return {
        "status": "stop_requested" if process_targets else "cancelled",
        "stopped_cases": stopped_cases,
        "errors": errors,
        **batch,
    }


def cancel_all_scm_runs() -> dict[str, Any]:
    """Cancel every queued or running Run-tab SCM job in one broker action."""
    with _BATCH_QUEUE_LOCK:
        # Read process identities only after launch has left its short critical
        # section.  Every running child is then either signalled here or was
        # cancelled before it could spawn.
        targets = []
        for record in _JOB_STORE.list_kind("scm"):
            runtime = dict(record.get("runtime") or {})
            proc_data = dict(runtime.get("proc_data") or {})
            if (
                str(record.get("state") or "") not in {"running", "stopping"}
                or not proc_data.get("pid")
            ):
                continue
            targets.append(
                {
                    "case": str((record.get("request") or {}).get("case") or ""),
                    "job_id": str(record.get("job_id") or ""),
                    "pid": int(proc_data["pid"]),
                }
            )
        target_job_ids = {
            target["job_id"] for target in targets if target["job_id"]
        }
        target_cases = {target["case"] for target in targets}
        now = time.time()

        def cancel(transaction):
            cancelled_children: list[str] = []
            affected_cases: set[str] = set(target_cases)
            for record in list(transaction.state.values()):
                if not isinstance(record, dict) or record.get("kind") != "scm":
                    continue
                if str(record.get("state") or "") not in {
                    "queued",
                    "submitting",
                    "starting",
                    "running",
                    "stopping",
                }:
                    continue
                case = str((record.get("request") or {}).get("case") or "")
                affected_cases.add(case)
                has_process = str(record.get("job_id") or "") in target_job_ids
                updates = {"state": "stopping" if has_process else "cancelled"}
                if not has_process:
                    updates.update(returncode=1, finished_at_unix_seconds=now)
                    cancelled_children.append(str(record.get("job_id") or ""))
                transaction.update(str(record.get("job_id") or ""), **updates)

            batches: dict[str, dict[str, Any]] = {}
            for record in list(transaction.state.values()):
                if (
                    not isinstance(record, dict)
                    or record.get("kind") != "scm_batch"
                    or _batch_terminal(str(record.get("state") or ""))
                ):
                    continue
                children = _batch_children(record, transaction)
                has_process = any(
                    str(child.get("state") or "") == "stopping"
                    for child in children
                )
                updated = transaction.update(
                    str(record.get("job_id") or ""),
                    state="stopping" if has_process else "cancelled",
                    cancellation_requested=True,
                    finished_at_unix_seconds=None if has_process else now,
                )
                if updated:
                    batches[str(updated["job_id"])] = updated
            return batches, affected_cases, cancelled_children

        batches, affected_cases, cancelled_children = _JOB_STORE.transaction(cancel)

    errors = []
    signalled_pids = []
    for target in targets:
        pid = target["pid"]
        try:
            os.killpg(pid, signal.SIGTERM)
        except OSError:
            try:
                os.kill(pid, signal.SIGTERM)
            except OSError as exc:
                errors.append(f"{target['case']}: {exc}")
                continue
        signalled_pids.append(pid)

    def force_stop() -> None:
        time.sleep(1.0)
        for pid in signalled_pids:
            if not _pid_is_alive(pid):
                continue
            try:
                os.killpg(pid, signal.SIGKILL)
            except OSError:
                try:
                    os.kill(pid, signal.SIGKILL)
                except OSError:
                    pass

    if signalled_pids:
        _background(force_stop)

    def finish_cancellation() -> None:
        for batch in batches.values():
            if str(batch.get("state") or "") == "cancelled":
                _write_run_result_summary(
                    batch["job_id"], batch.get("output_directory"), 1
                )
                _ARTIFACT_STORE.release(batch["job_id"])
        for job_id in cancelled_children:
            if job_id:
                _ARTIFACT_STORE.release(job_id)

    if batches or cancelled_children:
        _background(finish_cancellation)
    return {
        "status": (
            "stop_requested" if targets else "cancelled" if affected_cases else "idle"
        ),
        "stopped_cases": sorted(target_cases),
        "errors": errors,
        "summary": scm_run_summary(),
    }


def launch_compile_request(options: dict[str, Any], *, env_id: str = "current", job_id: str | None = None) -> dict[str, Any]:
    """Start one compile through the broker-owned lifecycle used by Dash."""
    normalized = dict(options or {})
    if (broker_jobs().get("compile") or {}).get("state") in {"running", "stopping"}:
        raise ValueError("a CLUBB compile is already active")
    publish_event("compile", "Starting CLUBB compile", "Resolving the current compiler environment.", status="running")
    job = start_compile_job(discover_compile_state(), str(env_id or "current"), normalized)
    set_broker_job(
        "compile",
        {
            "state": "running",
            "job": dict(job),
            "log_tail": "",
            "log_offset": 0,
            "returncode": None,
            "broker_managed": True,
            "job_id": job_id,
        },
    )
    publish_event(
        "compile",
        "Compile command started",
        str(job.get("command") or ""),
        status="running",
    )
    _background(_watch_compile, job, job_id)
    return {"status": "started", "pid": job.get("pid"), "command": job.get("command"), "job": dict(job)}


def launch_profile_request(settings: dict[str, Any]) -> dict[str, Any]:
    """Start one process-based CLUBB timing sweep under broker ownership."""
    existing = dict(broker_jobs().get("profile") or {})
    if str(existing.get("state") or "") in {"running", "stopping"}:
        raise ValueError("a Profile timing sweep is already active")
    job = start_profile_process(dict(settings or {}))
    record = {
        **job,
        "broker_managed": True,
        "log_tail": "",
        "returncode": None,
    }
    set_broker_job("profile", record)
    publish_event(
        "profile",
        "Profile timing started",
        str(job.get("command_display") or ""),
        status="running",
    )
    _background(_watch_profile, dict(job))
    return {"status": "started", "job": record}


def _watch_pyplotgen(job: dict[str, Any], process) -> None:
    returncode = process.wait()
    success = returncode == 0 and Path(str(job.get("html_path") or "")).is_file()
    current = dict(broker_jobs().get("pyplotgen") or {})
    requested_stop = str(current.get("state") or "") == "stopping"
    state = "finished" if success else ("stopped" if requested_stop else "error")
    error = None
    if not success and not requested_stop:
        error = f"PyPlotGen exited with status {returncode}; see {job.get('log_path')}"
    update_broker_job(
        "pyplotgen",
        state=state,
        returncode=returncode,
        error=error,
        finished_at=time.time(),
    )
    release_pyplotgen(process)
    publish_event(
        "plot",
        "PyPlotGen gallery finished" if success else "PyPlotGen gallery failed",
        str(job.get("html_path") if success else job.get("log_path") or ""),
        status="success" if success else ("info" if requested_stop else "error"),
    )


def launch_pyplotgen_request(output_dirs: list[str], options=None, option_values=None) -> dict[str, Any]:
    """Start one fixed-destination Plot-tab PyPlotGen export."""
    existing = dict(broker_jobs().get("pyplotgen") or {})
    if str(existing.get("state") or "") in {"queued", "submitting", "running", "stopping"}:
        raise ValueError("a PyPlotGen export is already active")
    job, process = start_pyplotgen(list(output_dirs or []), options=options, option_values=option_values)
    set_broker_job("pyplotgen", job)
    publish_event(
        "plot",
        "PyPlotGen gallery started",
        str(job.get("command_display") or ""),
        status="running",
    )
    _background(_watch_pyplotgen, dict(job), process)
    return {"status": "started", "job": job}


def stop_pyplotgen_request() -> dict[str, Any]:
    """Immediately stop the active PyPlotGen process group."""
    record = dict(broker_jobs().get("pyplotgen") or {})
    state = str(record.get("state") or "")
    if state == "stopping":
        return {"status": "stop_requested", "job": record}
    if state not in {"queued", "submitting", "running"}:
        raise ValueError("no PyPlotGen export is active")
    pid = int(record.get("pid"))
    updated = update_broker_job("pyplotgen", state="stopping") or {**record, "state": "stopping"}
    stop_pyplotgen(pid)

    def force_stop() -> None:
        time.sleep(1.0)
        try:
            os.killpg(pid, signal.SIGKILL)
        except OSError:
            pass

    _background(force_stop)
    publish_event("plot", "Stopping PyPlotGen gallery", str(record.get("output_dir") or ""), status="info")
    return {"status": "stop_requested", "job": updated}


def launch_rebuild_request(
    builds: list[dict[str, Any]],
    discovery: dict[str, Any],
    label: str,
    *,
    job_id: str | None = None,
) -> dict[str, Any]:
    """Start a selected-build rebuild through the durable compile lifecycle.

    Rebuilds are still a normal Dash-only operation, but they must share the
    compile admission guard and broker-owned process handle with typed compile
    requests.  Otherwise a reload could let a rebuild and a compile overlap.
    """
    if (broker_jobs().get("compile") or {}).get("state") in {"running", "stopping"}:
        raise ValueError("a CLUBB compile is already active")
    selected = [dict(build) for build in (builds or []) if isinstance(build, dict) and build.get("path")]
    if not selected:
        raise ValueError("select at least one existing build to rebuild")
    publish_event("compile", "Starting CLUBB rebuild", str(label or "selected builds"), status="running")
    job = start_rebuild_job(selected, dict(discovery or {}), str(label or "selected builds"))
    set_broker_job(
        "compile",
        {
            "state": "running",
            "job": dict(job),
            "log_tail": "",
            "log_offset": 0,
            "returncode": None,
            "broker_managed": True,
            "job_id": job_id,
            "operation": "rebuild",
        },
    )
    publish_event(
        "compile",
        "Rebuild command started",
        str(job.get("command") or ""),
        status="running",
    )
    _background(_watch_compile, job, job_id)
    return {"status": "started", "pid": job.get("pid"), "command": job.get("command"), "job": dict(job)}


def _launch_scm_process(
    case: str,
    stats_file: str,
    config: str,
    overrides: dict[str, Any] | None,
    cli_options: dict[str, Any] | None,
    *,
    job_id: str | None = None,
    run_id: str | None = None,
    batch_job_id: str | None = None,
) -> dict[str, Any]:
    """Launch the process owned by one already-persisted typed SCM child."""
    case_name = str(case)
    stats_name = str(stats_file)
    config_name = str(config)
    normalized_overrides = dict(overrides or {})
    normalized_options = dict(cli_options or {})
    with exclusive_file_lock(private_path(REPO_ROOT, "scm-submission.lock")):
        _assert_scm_admission(
            case_name,
            normalized_options.get("out_dir") or "",
            exclude_job_id=job_id,
        )
        detail = " ".join(normalized_options.get("extra_args") or []) or "dashboard configuration"
        publish_event("run", f"Starting {case_name}", detail, status="running")
        proc_data = start_case_process(case_name, stats_name, normalized_overrides, normalized_options, config_name)
        if normalized_options.get("out_dir"):
            proc_data["output_directory"] = str(normalized_options["out_dir"])
    return {
        "status": "started",
        "case": case_name,
        "pid": proc_data.get("pid"),
        "log": proc_data.get("log"),
        "proc_data": dict(proc_data),
        "stats_file": stats_name,
        "config": config_name,
        "cli_options": normalized_options,
        "output_directory": normalized_options.get("out_dir"),
    }


def _watch_tuning(job: dict[str, Any], request: dict[str, Any], job_id: str | None = None) -> None:
    """Keep the file-backed tuner alive independently of Dash and mirror its status."""
    last_heartbeat = 0.0
    while True:
        now = time.monotonic()
        if now - last_heartbeat >= 5.0:
            TunerJob.from_dict(job).heartbeat()
            last_heartbeat = now
        status = read_tuning_status(job.get("status_path"))
        state = str(status.get("state") or "")
        requested_stop = str((broker_jobs().get("tune") or {}).get("state") or "") == "stopping"
        update_broker_job(
            "tune",
            status=status,
            state="stopping" if requested_stop else "running",
            log_tail=_tail(_read_log_tail(job.get("log_path")), 16000),
        )
        if job_id:
            _JOB_STORE.update(job_id, progress={"samples_evaluated": status.get("samples_evaluated", 0), "best_total_loss": status.get("best_total_loss")})
        # A manual Tune job recovered after a Dash reload has a durable job
        # directory but no in-process Popen/pid. Its status file remains the
        # authority; treating a missing pid as "exited" would immediately
        # discard a worker that is still running.
        exited = bool(job.get("pid")) and active_job_exited(job)
        if state in {"finished", "stopped", "error"} or exited:
            if state == "finished":
                message, event_status = "Tuning finished", "success"
            elif state == "stopped":
                message, event_status = "Tuning stopped", "info"
            else:
                message, event_status = "Tuning failed", "error"
            detail = (
                f"samples: {status.get('samples_evaluated', 0)} | "
                f"best loss: {status.get('best_total_loss', '--')} | "
                f"log: {job.get('log_path') or '--'}"
            )
            update_broker_job("tune", status=status, state=state if state in {"finished", "stopped", "error"} else "error", finished_at=time.time())
            publish_event("tune", message, detail, status=event_status)
            if job_id:
                _JOB_STORE.update(job_id, state=state if state in {"finished", "stopped", "error"} else "error", finished_at_unix_seconds=time.time())
                _ARTIFACT_STORE.release(job_id)
            return
        time.sleep(1.0)


def recover_active_tuning_from_disk() -> dict[str, Any] | None:
    """Adopt the newest active file-backed Tune worker after a Dash-only reload.

    A worker created by an older/manual Tune-tab callback may outlive the Dash
    process that started it. The job directory is enough to renew its lease and
    restore its UI; process identity is deliberately optional here because the
    status/control files are the tuner's durable control contract.
    """
    existing = broker_jobs().get("tune") or {}
    if str(existing.get("state") or "") in {"running", "stopping"}:
        existing_job = dict(existing.get("job") or {})
        # A recovered worker intentionally has no PID, so its status file is
        # its liveness authority.  A broker-owned job has a PID: retain it only
        # while that PID is alive.  This admission-time check covers a watcher
        # that was interrupted while cancellation was in progress.
        existing_status = read_tuning_status(existing_job.get("status_path"))
        persisted_state = str(existing_status.get("state") or "").lower()
        pid = existing_job.get("pid")
        worker_exited = bool(pid) and active_job_exited(existing_job)
        recovered_without_live_status = not pid and persisted_state not in {"running", "stopping"}
        if worker_exited or recovered_without_live_status:
            final_state = persisted_state if persisted_state in {"finished", "stopped", "error"} else "error"
            if worker_exited:
                detail = (
                    "Discarded stale Tune record: recorded worker PID "
                    f"{pid} has exited; status is {persisted_state or 'missing'}"
                )
            else:
                detail = (
                    "Discarded stale recovered Tune record: no worker PID and "
                    f"status is {persisted_state or 'missing'}"
                )
            update_broker_job(
                "tune",
                state=final_state,
                status=existing_status,
                recovery_error=detail,
                finished_at=time.time(),
            )
            publish_event("tune", "Stale Tune recovery cleared", detail, status="error")
        else:
            return dict(existing)

    output_roots = [REPO_ROOT / "output" / "tuner"]
    candidates: list[tuple[float, Path, dict[str, Any]]] = []
    status_paths = []
    for output_root in output_roots:
        try:
            status_paths.extend(output_root.glob("*/status.json"))
            status_paths.extend(output_root.glob("*/*/status.json"))
        except OSError:
            continue
    for status_path in status_paths:
        try:
            status = read_tuning_status(str(status_path))
            if str(status.get("state") or "") not in {"running", "stopping"}:
                continue
            candidates.append((status_path.stat().st_mtime, status_path.parent, status))
        except OSError:
            continue
    if not candidates:
        return None

    _, job_dir, status = max(candidates, key=lambda item: item[0])
    try:
        request = json.loads((job_dir / "request.json").read_text(encoding="utf-8"))
        if not isinstance(request, dict):
            raise ValueError("request is not an object")
        job = TunerJob.from_dir(job_dir).to_dict()
    except (OSError, RuntimeError, ValueError, TypeError) as exc:
        publish_event("tune", "Could not recover Tune worker", str(exc), status="error")
        return None

    record = {
        "state": str(status.get("state") or "running"),
        "job": job,
        "request": request,
        "status": status,
        "log_tail": _read_log_tail(job.get("log_path")),
        "broker_managed": True,
        "recovered": True,
    }
    set_broker_job("tune", record)
    publish_event("tune", "Recovered running Tune job", str(job_dir), status="info")
    _background(_watch_tuning, job, request)
    return record


def launch_tuning(
    cases: list[Any],
    parameter_ranges: list[dict[str, Any]],
    fields: list[str] | None = None,
    *,
    config: str = "default",
    strategy: str = "random",
    strategy_options: dict[str, Any] | None = None,
    batch_size: int = 1,
    max_workers: int = 1,
    loss_weights: dict[str, float] | None = None,
    aggregation_mode: str = DEFAULT_AGGREGATION_MODE,
    aggregation_weights: list[float] | tuple[float, ...] = DEFAULT_AGGREGATION_WEIGHTS,
    overrides: str = "",
    backend: str = "fortran",
    grad: bool = False,
    gradient_mode: str = 'auto',
    jax_options: str = "cpu",
    jax_gpu: str = "",
    jax_xla_prealloc: bool | None = None,
    job_id: str | None = None,
    workspace_id: str | None = None,
    revision_id: str | None = None,
    workspace_display_name: str | None = None,
    _max_samples_limit: int | None = _TUNE_MAX_RANDOM_SAMPLES,
) -> dict[str, Any]:
    """Start a bounded, fully visible tuning job from a structured request.

    Record the exact worker request so it can be inspected and resumed.
    """
    # File-backed workers can survive a broker reload.
    recover_active_tuning_from_disk()
    active_tune = broker_jobs().get("tune") or {}
    if str(active_tune.get("state") or "") in {"running", "stopping"}:
        raise ValueError("a Tune job is already active")
    selected_config = _valid_tune_config(config)
    case_data = load_case_defaults()
    case_names, case_configs = _normalize_tune_cases(cases, case_data)
    common_fields = set(available_fields_for_cases(case_names, case_data))
    requested_fields = [str(field).strip() for field in (fields or []) if str(field).strip()]
    if not requested_fields:
        requested_fields = [
            field
            for field in (case_data.get(case_names[0], {}) or {}).get("default_clubb_fields", [])
            if field in common_fields
        ]
    if not requested_fields:
        raise ValueError("no common tunable benchmark fields are available for the selected cases")
    invalid_fields = sorted(set(requested_fields) - common_fields)
    if invalid_fields:
        raise ValueError("field(s) unavailable for every selected case: " + ", ".join(invalid_fields))

    ranges = _normalize_tune_ranges(parameter_ranges, selected_config)
    normalized_override = _normalize_tune_override(overrides)
    resolution = evaluate_tune_settings(selected_config, normalized_override)
    errors = [str(issue.get("message") or "") for issue in resolution.get("issues", []) if issue.get("severity") == "error"]
    if errors:
        raise ValueError("; ".join(errors))
    inactive = sorted(
        target
        for item in ranges
        for target in item["targets"]
        if not is_independently_tunable(resolution.get("parameter_states", {}).get(target))
    )
    if inactive:
        details = "; ".join(
            f"{name}: {resolution['parameter_states'][name]['reason']}" for name in inactive
        )
        raise ValueError("Tune request selects inactive parameter(s): " + details)
    ranges = apply_required_parameter_links(ranges, resolution)
    # The UI default intentionally uses roughly physical-core parallelism,
    # but a user-selected maximum must not be silently capped at that
    # conservative default.  The process affinity is the real machine limit
    # exposed to this local dashboard/broker.
    worker_cap = max(1, available_logical_cpu_count())
    requested_workers = _positive_int(max_workers, "max_workers", maximum=worker_cap)
    requested_batch_size = _positive_int(batch_size, "batch_size", maximum=_TUNE_MAX_BATCH_SIZE)
    selected_loss_weights = normalize_loss_weights(loss_weights)
    selected_aggregation_mode = str(aggregation_mode or DEFAULT_AGGREGATION_MODE).strip()
    if selected_aggregation_mode not in AGGREGATION_MODE_NAMES:
        raise ValueError("unknown aggregation mode")
    try:
        selected_aggregation_weights = normalize_aggregation_weights(aggregation_weights)
    except ValueError as exc:
        raise ValueError(str(exc)) from exc
    request = {
        "backend": backend,
        "grad": grad,
        "gradient_mode": gradient_mode,
        "jax_options": jax_options,
        "jax_gpu": jax_gpu,
        "jax_xla_prealloc": jax_xla_prealloc,
        "config": selected_config,
        "override": normalized_override,
        "cases": case_names,
        "case_configs": case_configs,
        "selected_fields": requested_fields,
        "batch_size": requested_batch_size,
        "max_workers": requested_workers,
        "loss_weights": selected_loss_weights,
        "aggregation_mode": selected_aggregation_mode,
        "aggregation_weights": selected_aggregation_weights,
        "parameter_ranges": ranges,
        "settings_resolution": resolution,
        "strategy": _normalize_tune_strategy(
            strategy,
            ranges,
            strategy_options=strategy_options,
            max_samples_limit=_max_samples_limit,
        ),
    }
    from tuner.algorithm_registry import prepare_strategy
    prepare_strategy(request)
    from tuner.job_runtime import tuner_runtime_settings

    tuner_runtime_settings(request)
    publish_event(
        "tune",
        "Starting tuning job",
        f"cases: {', '.join(case_names)} | ranges: {', '.join(str(item['name']) for item in ranges)}",
        status="running",
    )
    if bool(workspace_id) != bool(revision_id):
        raise ValueError("workspace_id and revision_id must be supplied together")
    if workspace_id:
        job = start_draft_tuning_job(workspace_id, revision_id, request)
    else:
        job = start_tuning_job(request, display_name=workspace_display_name)
    set_broker_job(
        "tune",
        {
            "state": "running",
            "job": dict(job),
            "request": dict(request),
            "status": read_tuning_status(job.get("status_path")),
            "log_tail": "",
            "broker_managed": True,
            "job_id": job_id,
        },
    )
    event = publish_event("tune", "Started tuning job", str(job.get("log_path") or ""), status="running")
    _background(_watch_tuning, job, request, job_id)
    return {
        "status": "started",
        "activity_id": event["id"],
        "pid": job.get("pid"),
        "job_dir": job.get("job_dir"),
        "log": job.get("log_path"),
        "request": request,
        "job": dict(job),
    }


def launch_tuning_request(request: dict[str, Any]) -> dict[str, Any]:
    """Broker-launch a validated native Tune-tab request without shrinking its UI budget."""
    payload = dict(request or {})
    strategy = dict(payload.get("strategy") or {})
    options = dict(strategy.get("options") or {})
    return launch_tuning(
        list(payload.get("case_configs") or []),
        list(payload.get("parameter_ranges") or []),
        list(payload.get("selected_fields") or []),
        config=payload.get("config", "default"),
        strategy=strategy.get("name", "random"),
        strategy_options=options,
        batch_size=payload.get("batch_size", 1),
        max_workers=payload.get("max_workers", 1),
        loss_weights=payload.get("loss_weights", DEFAULT_LOSS_WEIGHTS),
        aggregation_mode=payload.get("aggregation_mode", DEFAULT_AGGREGATION_MODE),
        aggregation_weights=payload.get("aggregation_weights", DEFAULT_AGGREGATION_WEIGHTS),
        overrides=payload.get("override", ""),
        backend=payload.get("backend", "fortran"),
        grad=payload.get("grad", False),
        gradient_mode=payload.get('gradient_mode', 'auto'),
        jax_options=payload.get("jax_options", "cpu"),
        jax_gpu=payload.get("jax_gpu", ""),
        jax_xla_prealloc=payload.get("jax_xla_prealloc"),
        workspace_id=payload.get("workspace_id"),
        revision_id=payload.get("revision_id"),
        workspace_display_name=payload.get("workspace_display_name"),
        _max_samples_limit=None,
    )


def list_tuning_workspaces() -> dict[str, Any]:
    """Return all durable Tune workspaces and their execution revisions."""
    return {"workspaces": list_tune_workspaces()}


def list_tuning_workspace_activity() -> dict[str, Any]:
    """Return cheap revision-state data for the Tune activity indicator."""
    return {"activity": list_tune_workspace_activity()}


def load_tuning_workspace(workspace_id: str, revision_id: str) -> dict[str, Any]:
    """Read one saved Tune execution for read-only display."""
    return load_tune_workspace_execution(workspace_id, revision_id)


def create_tuning_revision(workspace_id: str, revision_id: str, *, restart: bool = False) -> dict[str, Any]:
    """Create an unstarted revision or an exact restart attempt."""
    job = create_tune_workspace_revision(workspace_id, revision_id, restart=restart)
    return {
        "workspace_id": workspace_id,
        "revision_id": job.job_dir.name,
        "job": job.to_dict(),
        "kind": "restart" if restart else "revision",
    }


def reset_tuning_revision(workspace_id: str, revision_id: str) -> dict[str, Any]:
    """Destructively erase one inactive revision's generated data into a draft."""
    job = reset_tune_workspace_execution(workspace_id, revision_id)
    return {"workspace_id": workspace_id, "revision_id": revision_id, "job": job.to_dict(), "status": "draft"}


def resume_tuning_revision(workspace_id: str, revision_id: str) -> dict[str, Any]:
    """Continue a stopped revision from its durable scheduler checkpoint."""
    loaded = load_tune_workspace_execution(workspace_id, revision_id)
    job_data = dict(loaded["job"])
    job_data.update({"workspace_id": workspace_id, "revision_id": revision_id})
    job = resume_tuning_job(job_data)
    request = dict(loaded["request"])
    set_broker_job(
        "tune",
        {
            "state": "running",
            "job": dict(job),
            "request": request,
            "status": read_tuning_status(job.get("status_path")),
            "log_tail": "",
            "broker_managed": True,
        },
    )
    _background(_watch_tuning, job, request)
    return {"status": "resumed", "job": job, "request": request}


def rename_tuning_workspace(workspace_id: str, display_name: str) -> dict[str, Any]:
    """Rename a saved Tune workspace without moving its immutable files."""
    return rename_tune_workspace(workspace_id, display_name)


def delete_tuning_workspace(workspace_id: str) -> dict[str, Any]:
    """Delete an inactive Tune workspace after an explicit dashboard request."""
    delete_tune_workspace(workspace_id)
    return {"deleted": workspace_id}


def stop_tuning() -> dict[str, Any]:
    """Request a graceful stop for the active Dash-owned tuning job."""
    job = stop_active_tuning_job()
    if not job:
        raise ValueError("no active tuning job is owned by this dashboard")
    try:
        request = json.loads(Path(str(job.get("request_path") or "")).read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        request = {}
    event = publish_event("tune", "Stop requested", str(job.get("log_path") or ""))
    update_broker_job("tune", state="stopping", request=request)
    return {"status": "stop_requested", "activity_id": event["id"], "pid": job.get("pid"), "job_dir": job.get("job_dir")}


def stop_compile() -> dict[str, Any]:
    """Ask the broker-owned compile subprocess to stop, including after Dash reload."""
    record = broker_jobs().get("compile") or {}
    job = dict(record.get("job") or {})
    if str(record.get("state") or "") not in {"running", "stopping"} or not job:
        raise ValueError("no broker-owned compile is running")
    cancelled = cancel_compile_job(job)
    if not cancelled:
        try:
            os.killpg(os.getpgid(int(job["pid"])), signal.SIGTERM)
            cancelled = True
        except (KeyError, OSError, TypeError, ValueError):
            cancelled = False
    if not cancelled:
        raise ValueError("compile process is no longer available to stop")
    update_broker_job("compile", state="stopping")
    publish_event("compile", "Compile stop requested", str(job.get("command") or ""), status="info")
    return {"status": "stop_requested", "pid": job.get("pid")}


def stop_profile() -> dict[str, Any]:
    """Gracefully stop the broker-owned timing wrapper and its child groups."""
    job = dict(broker_jobs().get("profile") or {})
    if str(job.get("state") or "") not in {"running", "stopping"}:
        raise ValueError("no broker-owned Profile timing sweep is running")
    stop_profile_process(job)
    update_broker_job("profile", state="stopping")
    publish_event(
        "profile",
        "Profile timing stop requested",
        str(job.get("log") or ""),
        status="info",
    )
    return {"status": "stop_requested", "pid": job.get("pid")}


def stop_all_broker_work(*, reason: str = "dashboard manager is stopping") -> dict[str, Any]:
    """Best-effort, idempotent shutdown of every broker-owned worker."""
    _BROKER_SHUTTING_DOWN.set()
    from dash_app.plot_tab.tasks import close_workers
    close_workers()
    snapshot = broker_jobs()
    requested: list[str] = []
    errors: list[str] = []

    compile_record = dict(snapshot.get("compile") or {})
    if str(compile_record.get("state") or "") in {"running", "stopping"}:
        try:
            stop_compile()
            requested.append("compile")
            job_id = str(compile_record.get("job_id") or "")
            if job_id:
                _JOB_STORE.update(job_id, state="stopping")
        except ValueError as exc:
            errors.append(f"compile: {exc}")

    profile_record = dict(snapshot.get("profile") or {})
    if str(profile_record.get("state") or "") in {"running", "stopping"}:
        try:
            stop_profile()
            requested.append("Profile")
        except ValueError as exc:
            errors.append(f"Profile: {exc}")

    pyplotgen_record = dict(snapshot.get("pyplotgen") or {})
    if str(pyplotgen_record.get("state") or "") in {"running", "stopping"}:
        try:
            stop_pyplotgen(pyplotgen_record.get("pid"))
            update_broker_job("pyplotgen", state="stopping")
            requested.append("PyPlotGen")
        except (OSError, TypeError, ValueError) as exc:
            errors.append(f"PyPlotGen: {exc}")

    if _JOB_STORE.list_kind("scm") or _JOB_STORE.list_kind("scm_batch"):
        try:
            scm_result = cancel_all_scm_runs()
            requested.extend(
                f"SCM:{case}" for case in scm_result.get("stopped_cases") or []
            )
            errors.extend(f"SCM:{message}" for message in scm_result.get("errors") or [])
        except ValueError as exc:
            errors.append(f"SCM: {exc}")

    tune_record = dict(snapshot.get("tune") or {})
    if str(tune_record.get("state") or "") in {"running", "stopping"}:
        job = dict(tune_record.get("job") or {})
        try:
            if not job:
                raise ValueError("durable Tune process metadata is missing")
            stop_tuning_job(job)
            update_broker_job("tune", state="stopping")
            requested.append("Tune")
            job_id = str(tune_record.get("job_id") or "")
            if job_id:
                _JOB_STORE.update(job_id, state="stopping")
        except (KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
            errors.append(f"Tune: {exc}")

    for run_id, raw_record in (snapshot.get("loss_runs") or {}).items():
        record = dict(raw_record or {})
        if str(record.get("state") or "") not in {"running", "stopping"}:
            continue
        try:
            update_broker_loss_run(str(run_id), **stop_loss_run(record))
            requested.append(f"Tune-result:{run_id}")
            job_id = str(record.get("job_id") or "")
            if job_id:
                _JOB_STORE.update(job_id, state="stopping")
        except (OSError, RuntimeError, TypeError, ValueError) as exc:
            errors.append(f"Tune-result:{run_id}: {exc}")

    publish_event(
        "broker",
        "Stopping broker-owned work",
        f"{reason} | requested: {', '.join(requested) if requested else 'none'}"
        + (f" | errors: {'; '.join(errors)}" if errors else ""),
        status="error" if errors else "info",
    )
    return {"status": "stop_requested", "requested": requested, "errors": errors}


def inspect_tuning() -> dict[str, Any]:
    """Return the current Tune worker's exact request and file-backed status."""
    loss_runs = broker_jobs().get("loss_runs") or {}
    job = active_tuning_job_data()
    if not job:
        record = broker_jobs().get("tune") or {}
        job = dict(record.get("job") or {})
        request = dict(record.get("request") or {})
        if job:
            return {"status": read_tuning_status(job.get("status_path")), "job": job, "request": request, "loss_runs": loss_runs}
    if not job:
        return {"status": "idle", "job": None, "request": None, "loss_runs": loss_runs}
    try:
        request = json.loads(Path(str(job.get("request_path") or "")).read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        request = {}
    return {"status": read_tuning_status(job.get("status_path")), "job": job, "request": request, "loss_runs": loss_runs}


def _watch_tuning_loss_run(run_data: dict[str, Any], job_id: str | None = None) -> None:
    """Mirror one broker-owned Tune result run into the durable activity stream."""
    run_id = str(run_data.get("run_id") or "")
    last_log = ""
    while run_id:
        updated, _any_running = poll_loss_runs({run_id: run_data})
        current = dict(updated.get(run_id) or run_data)
        log_tail = _tail(_read_log_tail(current.get("log_path")), 4000)
        if log_tail and log_tail != last_log:
            publish_event("tune", "Tune result run output", log_tail, status="running")
            last_log = log_tail
        update_broker_loss_run(run_id, **current, log_tail=log_tail)
        if job_id:
            _JOB_STORE.update(job_id, progress={"run_id": run_id, "log_tail": log_tail[-4000:]})
        if current.get("state") != "running":
            success = current.get("state") == "success"
            stopped = current.get("state") == "stopped"
            publish_event(
                "tune",
                "Tune result run finished" if success else ("Tune result run stopped" if stopped else "Tune result run failed"),
                f"pid: {current.get('pid')} | log: {current.get('log_path')}",
                status="success" if success else ("info" if stopped else "error"),
            )
            if job_id:
                _JOB_STORE.update(job_id, state="finished" if success else ("cancelled" if stopped else "error"), result=current)
                _ARTIFACT_STORE.release(job_id)
            return
        run_data = current
        time.sleep(1.0)


def run_tuning_loss(
    mode: str = "window", max_results: int = 16, *, job_id: str | None = None,
    workspace_id: str | None = None, revision_id: str | None = None,
) -> dict[str, Any]:
    """Run the current Tune leaderboard through its loss window or full SCM path."""
    selected_mode = str(mode or "window").strip().lower()
    if selected_mode not in {"window", "complete"}:
        raise ValueError("mode must be 'window' or 'complete'")
    result_limit = _positive_int(max_results, "max_results", maximum=16)
    if bool(workspace_id) != bool(revision_id):
        raise ValueError("workspace_id and revision_id must be supplied together")
    if workspace_id:
        loaded = load_tune_workspace_execution(workspace_id, revision_id)
        job = dict(loaded.get("job") or {})
        job.update(workspace_id=workspace_id, revision_id=revision_id)
        request = dict(loaded.get("request") or {})
    else:
        record = broker_jobs().get("tune") or {}
        job = dict(record.get("job") or active_tuning_job_data() or {})
        request = dict(record.get("request") or {})
    if not job:
        raise ValueError("no Tune job is available; run a tuning job before requesting a result run")
    if not request:
        try:
            request = json.loads(Path(str(job.get("request_path") or "")).read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            request = {}
    status = read_tuning_status(job.get("status_path"))
    top_results = list(status.get("top_results") or [])[:result_limit]
    param_sets = [dict(result.get("params") or {}) for result in top_results if isinstance(result, dict)]
    param_sets = [params for params in param_sets if params]
    if not param_sets:
        raise ValueError("the Tune leaderboard has no parameter rows to run yet")

    case_configs = [dict(item or {}) for item in (request.get("case_configs") or [])]
    case_names = [str(item.get("case_name") or "").strip() for item in case_configs]
    if not case_names:
        case_names = [str(item).strip() for item in (request.get("cases") or []) if str(item).strip()]
    if not case_names:
        raise ValueError("the Tune request does not contain any cases")
    fields = [str(item).strip() for item in (request.get("selected_fields") or []) if str(item).strip()]
    if selected_mode == "window" and (not case_configs or not fields):
        raise ValueError("the Tune request lacks its editable case windows or selected fields")

    run_data = start_loss_run(
        case_names,
        fields if selected_mode == "window" else [],
        param_sets,
        rank=f"dashboard_{selected_mode}",
        case_configs=case_configs if selected_mode == "window" else None,
        run_mode=selected_mode,
        config=str(request.get("config") or "default"),
        override=str(request.get("override") or ""),
        runtime_request=request,
        workspace_id=job.get("workspace_id"),
        revision_id=job.get("revision_id"),
    )
    run_id = str(run_data["run_id"])
    set_broker_loss_run(run_id, {**run_data, "mode": selected_mode, "result_count": len(param_sets), "broker_managed": True, "job_id": job_id})
    event = publish_event(
        "tune",
        f"Started {selected_mode} result run",
        f"{len(param_sets)} leaderboard row(s) | pid: {run_data.get('pid')} | log: {run_data.get('log_path')}",
        status="running",
    )
    _background(_watch_tuning_loss_run, run_data, job_id)
    return {
        "status": "started",
        "activity_id": event["id"],
        "mode": selected_mode,
        "result_count": len(param_sets),
        "column_count": run_data.get("column_count"),
        "run": run_data,
    }


def dispatch(action: str, payload: dict[str, Any]) -> dict[str, Any]:
    """Dispatch only registered semantic operations; never execute raw commands."""
    if action == "stop_all_broker_work":
        return stop_all_broker_work(reason=str(payload.get("reason") or "dashboard manager is stopping"))
    if _BROKER_SHUTTING_DOWN.is_set():
        raise ValueError("the dashboard runtime broker is shutting down")
    # Validate batch requests again in the process that owns the workers.
    if action == "domain_submit_scm_batch":
        return submit_scm_batch(
            ScmRunBatchRequest.model_validate(payload.get("request") or {}),
            native_overrides=payload.get("native_overrides") if "native_overrides" in payload else None,
            native_cli_options=payload.get("native_cli_options") if "native_cli_options" in payload else None,
            origin=str(payload.get("submission_origin") or "unknown"),
        )
    if action == "domain_cancel_all_scm":
        return cancel_all_scm_runs()
    if action == "clear_terminal_scm_session":
        return clear_terminal_scm_session()
    if action == "launch_compile_request":
        return launch_compile_request(dict(payload.get("options") or {}), env_id=payload.get("env_id", "current"))
    if action == "launch_profile_request":
        return launch_profile_request(dict(payload.get("settings") or {}))
    if action in {"plot_task_submit", "plot_task_poll"}:
        from dash_app.plot_tab.tasks import manager
        if action == "plot_task_submit":
            return manager().submit(payload)
        if "requests" in payload:
            return manager().poll_many(payload["requests"])
        return manager().poll(str(payload.get("scope") or ""), int(payload.get("revision") or 0))
    if action == "launch_pyplotgen_request":
        return launch_pyplotgen_request(list(payload.get("output_dirs") or []),
                                        options=payload.get("options"), option_values=payload.get("option_values"))
    if action == "stop_pyplotgen_request":
        return stop_pyplotgen_request()
    if action == "stop_profile":
        return stop_profile()
    if action == "launch_rebuild_request":
        return launch_rebuild_request(
            list(payload.get("builds") or []),
            dict(payload.get("discovery") or {}),
            str(payload.get("label") or "selected builds"),
        )
    if action == "launch_tuning_request":
        return launch_tuning_request(payload.get("request") or {})
    if action == "list_tuning_workspaces":
        return list_tuning_workspaces()
    if action == "list_tuning_workspace_activity":
        return list_tuning_workspace_activity()
    if action == "load_tuning_workspace":
        return load_tuning_workspace(payload.get("workspace_id", ""), payload.get("revision_id", ""))
    if action == "create_tuning_revision":
        return create_tuning_revision(
            payload.get("workspace_id", ""),
            payload.get("revision_id", ""),
            restart=bool(payload.get("restart", False)),
        )
    if action == "reset_tuning_revision":
        return reset_tuning_revision(payload.get("workspace_id", ""), payload.get("revision_id", ""))
    if action == "resume_tuning_revision":
        return resume_tuning_revision(payload.get("workspace_id", ""), payload.get("revision_id", ""))
    if action == "rename_tuning_workspace":
        return rename_tuning_workspace(payload.get("workspace_id", ""), payload.get("display_name", ""))
    if action == "delete_tuning_workspace":
        return delete_tuning_workspace(payload.get("workspace_id", ""))
    if action == "stop_tuning":
        return stop_tuning()
    if action == "stop_compile":
        return stop_compile()
    if action == "inspect_tuning":
        return inspect_tuning()
    if action == "run_tuning_loss":
        return run_tuning_loss(
            payload.get("mode", "window"), payload.get("max_results", 16),
            workspace_id=payload.get("workspace_id"), revision_id=payload.get("revision_id"),
        )
    raise ValueError(f"Unknown dashboard operation: {action}")
