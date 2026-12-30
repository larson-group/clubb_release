"""Callbacks for the compile tab."""

from __future__ import annotations

import errno
import json
import os
from pathlib import Path
import shutil
import time

from dash import ALL, Input, Output, State, callback_context, html, no_update, set_props

from dash_app.shared.notecard import notecard

from .build_selector import (
    jax_device_info,
    build_implementation_capability,
)

from .discovery import (
    available_modules_after_stack,
    command_in_env,
    compiler_from_env,
    discover_compile_state,
    module_is_compiler_like,
    netcdf_modules_after_stack,
    resolve_lmod_stack,
    install_prefix_matches_build_name,
)
from .runtime import (
    append_log_tail,
    build_compile_spec,
    build_warnings,
    cancel_compile_job,
    compile_settings_from_build,
    detect_build_statuses,
    finish_compile_job,
    format_runtime,
    job_process_is_live,
    poll_compile_job,
    read_rebuild_progress,
    read_log_increment,
    rebuild_failed_path_from_log,
    read_source_check_log,
    run_clubb_standards_check,
    update_active_job,
)
from .state import BUILD_DIR, INSTALL_DIR


DELETE_RETRY_DELAYS = (0.05, 0.1, 0.2, 0.4, 0.8)
RETRIABLE_DELETE_ERRNOS = {errno.EBUSY, errno.ENOTEMPTY}


def options_from_flags(flag_values):
    """Convert checklist values to the compile options dict."""
    flags = set(flag_values or [])
    return {
        "debug": "debug" in flags,
        "run_tests": False,
        "python": "python" in flags,
        "fresh": False,
        "openmp": "openmp" in flags,
        "gptl": "gptl" in flags,
    }


def collect_options(precision, gpu, toolchain, flag_values, extra_args, module_stack=None):
    """Collect all UI values into compile.py options."""
    options = options_from_flags(flag_values)
    options.update(
        {
            "precision": precision or "double",
            "gpu": gpu or "none",
            "toolchain": toolchain or "auto",
            "extra_args": extra_args or "",
            "module_stack": module_stack or [],
        }
    )
    return options


def lmod_available(discovery):
    """Return whether the current discovery payload has Lmod support."""
    return bool((discovery or {}).get("lmod", {}).get("available"))


def selected_module_stack(discovery, compiler_module, netcdf_module, extra_modules):
    """Build the active module stack for Lmod mode."""
    if not lmod_available(discovery):
        return []
    stack = []
    for module in [compiler_module, netcdf_module, *(extra_modules or [])]:
        if module and module not in stack:
            stack.append(module)
    return stack


def lmod_compiler_options(discovery):
    """Build compiler-module dropdown options."""
    options = []
    for item in (discovery or {}).get("lmod", {}).get("compiler_modules", []):
        label = item.get("module", "")
        canonical = item.get("canonical")
        if canonical:
            label = f"{label} ({canonical})"
        elif item.get("unverified"):
            label = f"{label} (unverified)"
        if item.get("enabled") is False:
            reason = item.get("disabled_reason") or "does not expose a supported compiler"
            label = f"{label} - {reason}"
        options.append(
            {
                "label": label,
                "value": item.get("module"),
                "disabled": item.get("enabled") is False,
            }
        )
    return options


def module_options(module_names, selected=()):
    """Build generic module dropdown options."""
    selected_set = set(selected or [])
    return [
        {"label": module, "value": module, "disabled": module in selected_set}
        for module in module_names
    ]


def lmod_compiler_module_names(discovery):
    """Return module names that should only be selectable as compilers."""
    names = set()
    for item in (discovery or {}).get("lmod", {}).get("compiler_modules", []):
        module = item.get("module")
        if module and not item.get("unverified"):
            names.add(module)
    return names


def first_enabled_value(options):
    """Return the first enabled dropdown value."""
    for option in options:
        if not option.get("disabled"):
            return option.get("value")
    return None


def default_netcdf_module(options):
    """Pick the most useful NetCDF module by default."""
    enabled = [option["value"] for option in options if not option.get("disabled")]
    if not enabled:
        return None
    for value in enabled:
        if "fortran" in value.lower():
            return value
    return enabled[0]


def render_lmod_stack_summary(discovery, compiler_module, netcdf_module, extra_modules):
    """Render loaded-stack diagnostics for Lmod mode."""
    if not lmod_available(discovery):
        return ""
    stack = selected_module_stack(discovery, compiler_module, netcdf_module, extra_modules)
    if not stack:
        return html.Div("Select a compiler module to inspect the resulting environment.", className="compile-muted")
    result = resolve_lmod_stack(stack)
    if not result.get("ok"):
        return html.Div(
            [
                html.Div("Module stack failed to load.", className="compile-warning"),
                html.Div(result.get("stderr", "").strip(), className="compile-path"),
            ]
        )
    env = result.get("env", {})
    rows = [
        ("Loaded", " ".join(stack)),
        ("Compiler", compiler_from_env(env) or "not detected"),
        ("FC", env.get("FC") or "not set"),
        ("CC", env.get("CC") or "not set"),
        ("nf-config", command_in_env("nf-config", env) or "not found"),
        ("nc-config", command_in_env("nc-config", env) or "not found"),
    ]
    children = [
        html.Div([html.Span(key, className="compile-key"), html.Span(value)])
        for key, value in rows
    ]
    stderr = (result.get("stderr") or "").strip()
    if stderr:
        children.append(html.Div(stderr.splitlines()[0], className="compile-warning"))
    return html.Div(children, className="compile-lmod-diagnostics")


def warning_is_blocking(warning):
    """Return whether a warning should prevent launching a compile."""
    return any(
        text in warning
        for text in [
            "requires NetCDF",
            "not currently available",
            "cmake was not found",
            "reject GPU",
            "Cannot load",
            "Select a compiler module",
            "No matching CLUBB toolchain",
            "does not match the selected compiler module",
        ]
    )


def environment_options(discovery):
    """Build dropdown options for environments."""
    options = []
    for environment in (discovery or {}).get("environments", []):
        label = environment.get("label", environment.get("id"))
        detail = environment.get("detail")
        if detail:
            label = f"{label} - {detail}"
        options.append(
            {
                "label": label,
                "value": environment.get("id"),
                "disabled": environment.get("enabled") is False,
            }
        )
    return options


def toolchain_options(discovery):
    """Build dropdown options for CMake toolchains."""
    options = [{"label": "Auto from environment", "value": "auto"}]
    for toolchain in (discovery or {}).get("toolchains", []):
        label = toolchain["name"]
        if not toolchain.get("matches_host"):
            label = f"{label} (other platform)"
        options.append({"label": label, "value": toolchain["path"]})
    return options


def retained_toolchain_value(options, selected_toolchain):
    """Keep a valid explicit choice; otherwise start from environment auto-detection."""
    valid_values = {option["value"] for option in options}
    return selected_toolchain if selected_toolchain in valid_values else "auto"


def toolchain_selection_mode(toolchain):
    """Classify the dropdown selection for compiler-module changes."""
    return "manual" if toolchain and toolchain != "auto" else "auto"


def render_detection(discovery):
    """Render compiler/toolchain discovery summary."""
    env = (discovery or {}).get("env", {})
    tools = (discovery or {}).get("tools", {})
    lmod = (discovery or {}).get("lmod", {})
    rows = [
        html.Div([html.Span("Host", className="compile-key"), html.Span((discovery or {}).get("host_platform", ""))]),
        html.Div([html.Span("cmake", className="compile-key"), html.Span(tools.get("cmake") or "not found")]),
        html.Div([html.Span("ninja", className="compile-key"), html.Span(tools.get("ninja") or "not found")]),
        html.Div([html.Span("FC", className="compile-key"), html.Span(env.get("FC") or "not set")]),
        html.Div([html.Span("LMOD", className="compile-key"), html.Span(lmod.get("message") or "not detected")]),
    ]
    return rows


def clicked_trigger_id():
    """Resolve the positive click itself when Dash batches it with zero-click mounts."""
    for item in callback_context.triggered:
        prop_id = item.get("prop_id", "")
        value = item.get("value")
        if prop_id.endswith(".n_clicks") and isinstance(value, (int, float)) and value > 0:
            component_id = prop_id.rsplit(".", 1)[0]
            return json.loads(component_id) if component_id.startswith("{") else component_id
    return None


REBUILDABLE_BUILD_STATUSES = {"needs_configure", "needs_rebuild", "needs_install", "toolchain_dirty"}
DELETE_ALL_BUILDS_TARGET = "__all__"


def build_status_for(statuses, build_path):
    """Return status metadata for one build path."""
    return ((statuses or {}).get("statuses") or {}).get(
        build_path,
        {"status": "checking", "label": "checking", "detail": "Checking build freshness."},
    )


def render_build_status_badge(status_info):
    """Render a compact build freshness badge."""
    status = (status_info or {}).get("status", "checking")
    label = (status_info or {}).get("label") or status.replace("_", " ")
    class_name = "compile-badge"
    if status == "current":
        class_name += " compile-badge-good"
    elif status in REBUILDABLE_BUILD_STATUSES:
        class_name += " compile-badge-warn"
    elif status == "unknown":
        class_name += " compile-badge-bad"
    return html.Span(label, className=class_name, title=(status_info or {}).get("detail", ""))


def build_card_status_class(build, status, failed_rebuild_paths=None):
    """Return the visual state class for one build card."""
    if build.get("path") in (failed_rebuild_paths or set()):
        return "compile-build-card-failed"
    if build.get("install_prefix_mismatch"):
        return "compile-build-card-stale"
    if not build.get("install_exists") or status == "unknown":
        return "compile-build-card-failed"
    if status == "current":
        return "compile-build-card-current"
    if status in REBUILDABLE_BUILD_STATUSES:
        return "compile-build-card-stale"
    return "compile-build-card-checking"


def render_build_status_summary(discovery, statuses):
    """Render a one-line summary of current/stale build status."""
    builds = (discovery or {}).get("builds", [])
    status_map = (statuses or {}).get("statuses") or {}
    if not builds:
        return ""
    if not status_map:
        return "Checking build freshness..."
    counts = {"current": 0, "stale": 0, "unknown": 0, "checking": 0}
    for build in builds:
        status = status_map.get(build.get("path"), {}).get("status", "checking")
        if status == "current":
            counts["current"] += 1
        elif status in REBUILDABLE_BUILD_STATUSES:
            counts["stale"] += 1
        elif status == "unknown":
            counts["unknown"] += 1
        else:
            counts["checking"] += 1
    parts = []
    if counts["stale"]:
        parts.append(f"{counts['stale']} stale")
    if counts["current"]:
        parts.append(f"{counts['current']} current")
    if counts["unknown"]:
        parts.append(f"{counts['unknown']} unknown")
    if counts["checking"]:
        parts.append(f"{counts['checking']} checking")
    return " | ".join(parts)


def completed_rebuild_paths_for_ui(job, statuses=None):
    """Return paths from a rebuild job that finished successfully outside store state."""
    if (job or {}).get("kind") != "rebuild":
        return set()
    if job.get("status") == "running":
        status = poll_compile_job(job)
        if status == 0:
            return set(job.get("build_paths") or [])
        return set()
    if job.get("returncode") == 0:
        checked_at = float((statuses or {}).get("checked_at") or 0)
        start_time = float(job.get("start_time") or 0)
        if checked_at < start_time:
            return set(job.get("build_paths") or [])
    return set()


def visible_failed_rebuild_paths(failures=None, statuses=None):
    """Return failed rebuild paths that have not been superseded by a fresh current check."""
    status_map = (statuses or {}).get("statuses") or {}
    checked_at = float((statuses or {}).get("checked_at") or 0)
    visible_paths = set()
    for path, failure in (failures or {}).items():
        status_info = status_map.get(path) or {}
        failed_at = float((failure or {}).get("failed_at") or 0)
        resolved_after_failure = (
            status_info.get("status") == "current"
            and checked_at > 0
            and failed_at > 0
            and checked_at >= failed_at
        )
        if not resolved_after_failure:
            visible_paths.add(path)
    return visible_paths


def build_visual_state(statuses=None, failures=None, job=None):
    """Compute the rebuild/status view shared by full and compact build lists."""
    job_running = job_process_is_live(job)
    rebuild_progress = read_rebuild_progress(job) if job_running else {}
    failure_records = dict(failures or {})
    if (job or {}).get("kind") == "rebuild" and (job or {}).get("status") == "failed":
        failed_path = job.get("failed_build_path") or rebuild_failed_path_from_log(job.get("log"))
        if failed_path:
            failure_records[failed_path] = {
                "returncode": job.get("returncode"),
                "failed_at": job.get("start_time") or time.time(),
            }
    return {
        "job_running": job_running,
        "active_path": rebuild_progress.get("current_path"),
        "queued_paths": set(rebuild_progress.get("queued_paths") or []),
        "rebuilding_paths": set((job or {}).get("build_paths") or []) if job_running else set(),
        "completed_paths": completed_rebuild_paths_for_ui(job, statuses),
        "failed_paths": visible_failed_rebuild_paths(failure_records, statuses),
    }


def displayed_build_status(build, statuses, visual_state):
    """Return freshness metadata, including a just-completed rebuild."""
    status_info = build_status_for(statuses, build.get("path"))
    if build.get("path") in visual_state["completed_paths"]:
        return {
            **status_info,
            "status": "current",
            "label": "current",
            "detail": "Rebuild finished; freshness check pending.",
        }
    return status_info


def jax_preallocation_available(runtime_info, profile, gpu):
    """Require a compatible selection, not stale metadata for a different GPU."""
    info = jax_device_info((runtime_info or {}).get("gpu") or {}, gpu)
    selected = ((info.get("hardware") or {}).get("selected_gpu") or {}).get("uuid")
    return (
        profile == "gpu"
        and (info.get("runtime") or {}).get("accelerator") != "metal"
        and info.get("selectable") is True
        and info.get("status") in {"ready", "setup_required"}
        and (not gpu or gpu == selected)
        and build_implementation_capability("", "jax", jax_profile="gpu")[0]
    )


def render_delete_confirmation(build):
    """Render the guarded delete confirmation row for one build."""
    return html.Div(
        [
            html.Div(f"Delete build {build.get('name')}?", className="compile-delete-title"),
            html.Div(
                [
                    html.Div("This removes the CMake build directory and its install directory.", className="compile-warning"),
                    html.Div(build.get("path", ""), className="compile-path"),
                    html.Div(build.get("install_prefix") or "No install prefix", className="compile-path"),
                ],
                className="compile-delete-body",
            ),
            html.Div(
                [
                    html.Button(
                        "Cancel",
                        id={"type": "compile-build-delete-cancel", "index": build["path"]},
                        type="button",
                        n_clicks=0,
                        className="compile-build-confirm-button",
                    ),
                    html.Button(
                        "Delete",
                        id={"type": "compile-build-delete-confirm", "index": build["path"]},
                        type="button",
                        n_clicks=0,
                        className="compile-build-confirm-button compile-build-confirm-delete",
                    ),
                ],
                className="compile-build-confirm-actions",
            ),
        ],
        className="compile-build-delete-confirm",
    )


def render_delete_all_confirmation(builds):
    """Render the guarded delete confirmation row for all builds."""
    build_count = len(builds or [])
    return html.Div(
        [
            html.Div(f"Delete all {build_count} builds?", className="compile-delete-title"),
            html.Div(
                [
                    html.Div("This removes every CMake build directory and its install directory.", className="compile-warning"),
                    html.Div(f"Build root: {BUILD_DIR}", className="compile-path"),
                    html.Div(f"Install root: {INSTALL_DIR}", className="compile-path"),
                ],
                className="compile-delete-body",
            ),
            html.Div(
                [
                    html.Button(
                        "Cancel",
                        id={"type": "compile-build-delete-all-cancel", "index": DELETE_ALL_BUILDS_TARGET},
                        type="button",
                        n_clicks=0,
                        className="compile-build-confirm-button",
                    ),
                    html.Button(
                        "Delete all",
                        id={"type": "compile-build-delete-all-confirm", "index": DELETE_ALL_BUILDS_TARGET},
                        type="button",
                        n_clicks=0,
                        className="compile-build-confirm-button compile-build-confirm-delete",
                    ),
                ],
                className="compile-build-confirm-actions",
            ),
        ],
        className="compile-build-delete-confirm",
    )


def render_build_list(discovery, statuses=None, failures=None, delete_target=None, job=None):
    """Render existing builds as selectable rows with maintenance actions."""
    builds = (discovery or {}).get("builds", [])
    if not builds:
        return html.Div("No CMake build directories found.", className="compile-muted")
    visual = build_visual_state(statuses, failures, job)
    job_running = visual["job_running"]
    active_rebuild_path = visual["active_path"]
    queued_rebuild_paths = visual["queued_paths"]
    rebuilding_paths = visual["rebuilding_paths"]
    items = []
    if delete_target == DELETE_ALL_BUILDS_TARGET:
        items.append(render_delete_all_confirmation(builds))
    for build in builds:
        if delete_target == build.get("path"):
            items.append(render_delete_confirmation(build))
            continue
        status_info = displayed_build_status(build, statuses, visual)
        status = status_info.get("status", "checking")
        badges = []
        if build.get("is_latest"):
            badges.append(html.Span("latest", className="compile-badge compile-badge-good"))
        if build.get("is_selected"):
            badges.append(html.Span("selected", className="compile-badge compile-badge-selected"))
        badges.append(render_build_status_badge(status_info))
        if build.get("path") == active_rebuild_path:
            badges.append(html.Span("rebuilding", className="compile-badge compile-badge-warn"))
        elif build.get("path") in queued_rebuild_paths:
            badges.append(html.Span("queued", className="compile-badge compile-badge-warn"))
        elif build.get("path") in rebuilding_paths:
            badges.append(html.Span("queued", className="compile-badge compile-badge-warn"))
        if build.get("install_prefix_mismatch"):
            badges.append(html.Span("prefix mismatch", className="compile-badge compile-badge-warn"))
        if build.get("install_exists"):
            badges.append(html.Span("installed", className="compile-badge"))
        meta = " | ".join(
            part
            for part in [
                build.get("build_type"),
                f"precision {build.get('precision')}" if build.get("precision") else "",
                f"gpu {build.get('gpu')}" if build.get("gpu") else "",
                "openmp" if build.get("openmp") == "ON" else "",
                "python" if build.get("python") == "ON" else "",
            ]
            if part
        )
        card_class = " ".join(
            [
                "compile-build-card",
                "compile-build-card-button",
                build_card_status_class(build, status, visual["failed_paths"]),
                "compile-build-card-rebuild-active" if build.get("path") == active_rebuild_path else "",
                "compile-build-card-rebuild-queued" if build.get("path") in queued_rebuild_paths else "",
                "compile-build-card-selected" if build.get("is_selected") else "",
            ]
        ).strip()
        prefix_warning = []
        if build.get("install_prefix_mismatch"):
            prefix_warning.append(
                html.Div(
                    "Install prefix points at another build; rebuild this card to repair it.",
                    className="compile-warning",
                )
            )
        if build.get("install_prefix_mismatch"):
            select_title = "Install prefix points at another build"
        elif build.get("install_exists"):
            select_title = "Use this build for run_scm.py"
        else:
            select_title = "Install directory not found"
        row_children = [
            *prefix_warning,
            html.Button(
                [
                    html.Div(
                        [
                            html.Div([html.Span(build["name"], className="compile-build-name"), html.Span(badges, className="compile-badges")]),
                        ],
                        className="compile-build-card-header",
                    ),
                    html.Div(meta or "No cache metadata", className="compile-muted"),
                    html.Div(build.get("install_prefix") or "No install prefix", className="compile-path"),
                ],
                id={"type": "compile-build-select", "index": build["path"]},
                type="button",
                n_clicks=0,
                disabled=bool(build.get("is_selected") or not build.get("install_exists") or build.get("install_prefix_mismatch")),
                className=card_class,
                title=select_title,
            ),
            html.Div(
                [
                    html.Button(
                        "↻",
                        id={"type": "compile-build-rebuild", "index": build["path"]},
                        type="button",
                        n_clicks=0,
                        disabled=job_running,
                        className="compile-build-row-button compile-build-rebuild-button",
                        title=f"Rebuild {build.get('name')}",
                    ),
                    html.Button(
                        "×",
                        id={"type": "compile-build-delete-request", "index": build["path"]},
                        type="button",
                        n_clicks=0,
                        disabled=job_running,
                        className="compile-build-row-button compile-build-delete-button",
                        title=f"Delete {build.get('name')}",
                    ),
                ],
                className="compile-build-actions",
            ),
        ]
        items.append(
            html.Div(
                row_children,
                className="compile-build-row",
            )
        )
    return items


def render_warnings(warnings):
    """Render warning lines."""
    if not warnings:
        return ""
    return [html.Div(warning, className="compile-warning") for warning in warnings]


def render_source_check_warning(source_check):
    """Render source-check failure text below the build list."""
    warning = (source_check or {}).get("warning")
    if not warning:
        return ""
    log_path = str((source_check or {}).get("log") or "")
    children = []
    for line in warning.splitlines():
        if log_path and "LOG FILE FOR DETAILS:" in line and line.endswith(log_path):
            children.append(line[: -len(log_path)])
            children.append(
                html.Button(
                    log_path,
                    id={"type": "compile-source-check-open-log", "index": "source-check"},
                    type="button",
                    n_clicks=0,
                    className="compile-source-check-log-link",
                    title="Open source-check log",
                )
            )
            children.append("\n")
        else:
            children.append(line + "\n")
    if children and children[-1] == "\n":
        children.pop()
    return html.Pre(children, className="compile-source-check-warning")


def render_source_check_log_notecard(log_payload=None, error=None):
    """Render the source-check log overlay."""
    path = (log_payload or {}).get("path", "")
    content = (log_payload or {}).get("content", "")
    title = "Source Check Log" if not error else "Source Check Log Error"
    return notecard(
        title,
        html.Pre(
            content if not error else str(error),
            className="shared-notecard-code",
            style={
                "flex": "1 1 auto",
                "margin": 0,
                "overflow": "auto",
                "padding": "14px",
                "whiteSpace": "pre-wrap",
                "fontFamily": "ui-monospace, SFMono-Regular, Menlo, Consolas, monospace",
                "fontSize": "13px",
                "lineHeight": 1.4,
            },
        ),
        {"type": "compile-source-check-log-close", "index": "source-check"},
        subtitle=path or str(error),
        size="full",
        body_class_name="shared-notecard-body-code",
    )


def update_build_failures(failures, job, returncode, failed_path=None):
    """Persist failed rebuild markers until that build later rebuilds successfully."""
    updated = dict(failures or {})
    if (job or {}).get("kind") != "rebuild":
        return updated
    build_paths = [path for path in (job or {}).get("build_paths", []) if path]
    if returncode == 0:
        for path in build_paths:
            updated.pop(path, None)
        return updated
    if failed_path and failed_path in build_paths:
        for path in build_paths[:build_paths.index(failed_path)]:
            updated.pop(path, None)
    if failed_path:
        updated[failed_path] = {"returncode": returncode, "failed_at": time.time()}
    return updated


def set_selected_install(install_prefix):
    """Point install/selected at install_prefix."""
    target = Path(install_prefix).resolve()
    if not target.is_dir():
        raise RuntimeError(f"Install directory not found: {target}")
    selected_path = Path(INSTALL_DIR) / "selected"
    selected_path.parent.mkdir(parents=True, exist_ok=True)
    selected_str = str(selected_path)
    if os.path.lexists(selected_str):
        if not selected_path.is_symlink():
            raise RuntimeError(f"{selected_path} exists and is not a symlink.")
        selected_path.unlink()
    os.symlink(str(target), selected_str)
    return selected_path


def latest_install_target(updated_after=None):
    """Return install/latest when it was updated recently and points at an install directory."""
    latest_path = Path(INSTALL_DIR) / "latest"
    try:
        if latest_path.exists() or latest_path.is_symlink():
            if updated_after is not None:
                try:
                    if latest_path.lstat().st_mtime < float(updated_after):
                        return ""
                except (TypeError, ValueError):
                    pass
            target = latest_path.resolve()
            if target.is_dir():
                return str(target)
    except OSError:
        return ""
    return ""


def pending_latest_install_target(updated_after=None):
    """Return a newly compiled install only until a newer selection has been made.

    A terminal compile job can be restored whenever the shared broker snapshot
    changes.  Comparing the symlink timestamps makes that callback idempotent:
    selecting the compile result creates a newer ``install/selected`` link, and
    a later manual selection remains newer still.
    """
    install_prefix = latest_install_target(updated_after)
    if not install_prefix:
        return ""

    install_root = Path(INSTALL_DIR)
    latest_path = install_root / "latest"
    selected_path = install_root / "selected"
    try:
        latest_mtime_ns = latest_path.lstat().st_mtime_ns
        if os.path.lexists(str(selected_path)):
            if selected_path.lstat().st_mtime_ns >= latest_mtime_ns:
                return ""
    except OSError:
        return ""
    return install_prefix


def find_build(discovery, build_path):
    """Return one discovered build by path."""
    return next(
        (item for item in (discovery or {}).get("builds", []) if item.get("path") == build_path),
        None,
    )


def discovery_with_selected_install(discovery, install_prefix):
    """Return discovery data with only selected-build flags updated."""
    try:
        selected_target = str(Path(install_prefix).resolve())
    except (OSError, TypeError):
        selected_target = ""

    updated = dict(discovery or {})
    updated_builds = []
    for build in (discovery or {}).get("builds", []):
        item = dict(build)
        prefix_matches = install_prefix_matches_build_name(item.get("name"), item.get("install_prefix") or "")
        try:
            item_target = str(Path(item.get("install_prefix") or "").resolve())
        except (OSError, TypeError):
            item_target = ""
        item["is_selected"] = bool(prefix_matches and selected_target and item_target == selected_target)
        updated_builds.append(item)
    updated["builds"] = updated_builds
    return updated


def safe_child_path(path_value, root_value, label):
    """Resolve path_value and require it to be inside root_value."""
    root = Path(root_value).resolve()
    path = Path(path_value or "").resolve()
    if path == root or not path.is_relative_to(root):
        raise RuntimeError(f"{label} is outside {root}: {path}")
    return path


def unlink_install_aliases(install_path):
    """Remove selected/latest symlinks if they point at install_path."""
    removed = []
    target = Path(install_path).resolve()
    for name in ["selected", "latest"]:
        alias = Path(INSTALL_DIR) / name
        try:
            if alias.is_symlink() and alias.resolve() == target:
                alias.unlink()
                removed.append(name)
        except OSError:
            continue
    return removed


def rmtree_with_retries(path, label):
    """Recursively delete a directory, retrying macOS ENOTEMPTY/EBUSY races."""
    for attempt, delay in enumerate((0, *DELETE_RETRY_DELAYS)):
        if delay:
            time.sleep(delay)
        try:
            shutil.rmtree(path)
            return
        except FileNotFoundError:
            return
        except OSError as exc:
            if exc.errno not in RETRIABLE_DELETE_ERRNOS or attempt == len(DELETE_RETRY_DELAYS):
                raise RuntimeError(f"Could not delete {label} {path}: {exc}") from exc


def delete_existing_build(build):
    """Delete one discovered build and its install directory when safe."""
    build_path = safe_child_path(build.get("path"), BUILD_DIR, "Build directory")
    install_prefix = build.get("install_prefix") or ""
    install_path = None
    if install_prefix and install_prefix_matches_build_name(build.get("name"), install_prefix):
        install_path = safe_child_path(install_prefix, INSTALL_DIR, "Install directory")
    removed = []

    if install_path and install_path.exists():
        unlink_install_aliases(install_path)
        if install_path.is_symlink():
            install_path.unlink()
        elif install_path.is_dir():
            rmtree_with_retries(install_path, "install directory")
        else:
            install_path.unlink()
        removed.append(str(install_path))

    if build_path.is_symlink():
        build_path.unlink()
    elif build_path.exists():
        rmtree_with_retries(build_path, "build directory")
    removed.append(str(build_path))
    return removed


def delete_all_existing_builds(builds):
    """Delete all discovered builds using the same guards as single-build deletion."""
    removed = []
    for build in builds or []:
        removed.extend(delete_existing_build(build))
    return removed


def register_compile_callbacks(app):
    """Register Compile controls and broker job observations."""
    @app.callback(
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-log-offset", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Output("compile-interval", "n_intervals", allow_duplicate=True),
        Input("dashboard-broker-jobs", "data"),
        prevent_initial_call=True,
    )
    def restore_broker_compile(jobs):
        """Reattach the Compile tab after Dash reloads while its broker lives on."""
        record = dict((jobs or {}).get("compile") or {})
        source_job = record.get("job")
        if not isinstance(source_job, dict):
            return (no_update,) * 5
        state = str(record.get("state") or "")
        job = dict(source_job)
        job["broker_managed"] = True
        job["status"] = state or "running"
        job["returncode"] = record.get("returncode")
        header = f"--- Local compile ---\n{job.get('command') or ''}\n\n"
        tail = str(record.get("log_tail") or "")
        log = header + tail
        running = state in {"running", "stopping"}
        return job, log, int(record.get("log_offset") or len(tail)), not running, 0


    @app.callback(
        Output("compile-discovery", "data"),
        Input("compile-refresh", "n_clicks", allow_optional=True),
        prevent_initial_call=True,
    )
    def refresh_discovery(_n_clicks):
        """Explicitly refresh the shared catalog from a mounted Compile tab."""
        return discover_compile_state() if _n_clicks else no_update

    @app.callback(
        Output("compile-source-check", "data", allow_duplicate=True),
        Input("compile-refresh", "n_clicks"),
        prevent_initial_call=True,
    )
    def refresh_source_checks(_n_clicks):
        return run_clubb_standards_check()

    @app.callback(
        Output("compile-discovery", "data", allow_duplicate=True),
        Output("compile-build-list", "children", allow_duplicate=True),
        Output("compile-build-status-summary", "children", allow_duplicate=True),
        Output("compile-build-select-message", "children"),
        Output("compile-toolchain-select", "value", allow_duplicate=True),
        Output("compile-precision-select", "value"),
        Output("compile-gpu-select", "value"),
        Output("compile-feature-flags", "value"),
        Output("compile-extra-args", "value"),
        Output("compile-lmod-compiler", "value", allow_duplicate=True),
        Input({"type": "compile-build-select", "index": ALL}, "n_clicks"),
        Input("runner-selected-build", "data"),
        State("compile-discovery", "data"),
        State("compile-build-statuses", "data"),
        State("compile-build-failures", "data", allow_optional=True),
        State("compile-build-delete-target", "data", allow_optional=True),
        State("compile-job", "data", allow_optional=True),
        prevent_initial_call=True,
    )
    def select_existing_build(_n_clicks, _selector_clicks, discovery, statuses, failures, delete_target, job):
        """Apply the selected install and its settings when Compile is mounted."""
        if job is None:
            return (no_update,) * 10
        triggered = callback_context.triggered_id if callback_context.triggered_id == "runner-selected-build" else clicked_trigger_id()
        if not triggered:
            return (no_update,) * 10
        if triggered == "runner-selected-build":
            build = (_selector_clicks or {}).get("build")
            if not build:
                return (no_update,) * 10
        else:
            build = find_build(discovery, triggered.get("index"))
        if not build:
            return (
                no_update,
                no_update,
                no_update,
                html.Div("Build no longer exists. Refresh and try again.", className="compile-warning"),
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
            )
        if not build.get("install_exists"):
            return (
                no_update,
                no_update,
                no_update,
                html.Div("This build does not have an install directory.", className="compile-warning"),
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
            )
        try:
            set_selected_install(build.get("install_prefix", ""))
        except RuntimeError as exc:
            return (
                no_update,
                no_update,
                no_update,
                html.Div(str(exc), className="compile-warning"),
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
                no_update,
            )
        settings = compile_settings_from_build(build, discovery)
        updated_discovery = discovery_with_selected_install(discovery, build.get("install_prefix", ""))
        updated_discovery["selected_build_settings"] = settings
        if isinstance(triggered, dict):
            set_props("runner-selected-build", {"data": {"build": build, "revision": time.time_ns()}})
        return (
            updated_discovery,
            render_build_list(updated_discovery, statuses, failures, delete_target, job),
            render_build_status_summary(updated_discovery, statuses),
            html.Div(f"Selected build and applied compile settings: {build.get('name')} (toolchain remains Auto unless selected explicitly).", className="compile-muted"),
            no_update,
            settings["precision"],
            settings["gpu"],
            settings["flags"],
            settings["extra_args"],
            settings["lmod_compiler"] or no_update,
        )

    @app.callback(
        Output("compile-build-delete-target", "data"),
        Input("compile-delete-all-request", "n_clicks"),
        Input({"type": "compile-build-delete-request", "index": ALL}, "n_clicks"),
        Input({"type": "compile-build-delete-cancel", "index": ALL}, "n_clicks"),
        Input({"type": "compile-build-delete-all-cancel", "index": ALL}, "n_clicks"),
        prevent_initial_call=True,
    )
    def set_delete_target(_all_clicks, _request_clicks, _cancel_clicks, _all_cancel_clicks):
        triggered = clicked_trigger_id()
        if not triggered:
            return no_update
        if triggered == "compile-delete-all-request":
            return DELETE_ALL_BUILDS_TARGET
        if triggered.get("type") == "compile-build-delete-request":
            return triggered.get("index")
        return None

    @app.callback(
        Output("compile-discovery", "data", allow_duplicate=True),
        Output("compile-build-delete-target", "data", allow_duplicate=True),
        Output("compile-build-select-message", "children", allow_duplicate=True),
        Input({"type": "compile-build-delete-confirm", "index": ALL}, "n_clicks"),
        Input({"type": "compile-build-delete-all-confirm", "index": ALL}, "n_clicks"),
        State("compile-discovery", "data"),
        State("compile-job", "data", allow_optional=True),
        prevent_initial_call=True,
    )
    def confirm_delete_build(_confirm_clicks, _confirm_all_clicks, discovery, job):
        triggered = clicked_trigger_id()
        if not triggered:
            return no_update, no_update, no_update
        if job_process_is_live(job):
            return no_update, no_update, html.Div("Cannot delete a build while a compile job is running.", className="compile-warning")
        if triggered.get("type") == "compile-build-delete-all-confirm":
            builds = (discovery or {}).get("builds", [])
            if not builds:
                return no_update, None, html.Div("No build directories are available to delete.", className="compile-warning")
            try:
                delete_all_existing_builds(builds)
            except RuntimeError as exc:
                return no_update, no_update, html.Div(str(exc), className="compile-warning")
            return discover_compile_state(), None, html.Div(f"Deleted {len(builds)} builds.", className="compile-muted")
        build = find_build(discovery, triggered.get("index"))
        if not build:
            return no_update, None, html.Div("Build no longer exists. Refresh and try again.", className="compile-warning")
        try:
            delete_existing_build(build)
        except RuntimeError as exc:
            return no_update, no_update, html.Div(str(exc), className="compile-warning")
        return discover_compile_state(), None, html.Div(f"Deleted build: {build.get('name')}", className="compile-muted")

    @app.callback(
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-log-offset", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Output("compile-interval", "n_intervals", allow_duplicate=True),
        Output("compile-build-select-message", "children", allow_duplicate=True),
        Output("compile-source-check", "data", allow_duplicate=True),
        Input("compile-rebuild-all", "n_clicks"),
        Input({"type": "compile-build-rebuild", "index": ALL}, "n_clicks"),
        State("compile-discovery", "data"),
        prevent_initial_call=True,
    )
    def start_rebuild(_all_clicks, _rebuild_clicks, discovery):
        triggered = clicked_trigger_id()
        if not triggered:
            return (no_update,) * 7
        builds = (discovery or {}).get("builds", [])
        if triggered == "compile-rebuild-all":
            selected_builds = [build for build in builds if build.get("path")]
            label = "all builds"
            name = "all builds"
        else:
            build = find_build(discovery, triggered.get("index"))
            if not build:
                message = html.Div("Build no longer exists. Refresh and try again.", className="compile-warning")
                return no_update, no_update, no_update, no_update, no_update, message, no_update
            selected_builds = [build]
            label = build.get("name") or "selected build"
            name = label
        try:
            from dash_app.shared.broker_client import perform_action

            result = perform_action(
                "launch_rebuild_request",
                {"builds": selected_builds, "discovery": discovery or {}, "label": label},
                internal=True,
            )
            job = dict(result.get("job") or {})
            if not job:
                raise RuntimeError("dashboard broker did not return rebuild job metadata")
            job["broker_managed"] = True
        except (OSError, RuntimeError, ValueError) as exc:
            return no_update, append_log_tail("", f"{exc}\n"), no_update, no_update, no_update, html.Div(str(exc), className="compile-warning"), {}
        header = f"--- Running rebuild job ---\n{job['command']}\n\n"
        message = html.Div(f"Started rebuild: {name}", className="compile-muted")
        return job, header, 0, False, 0, message, {}

    @app.callback(
        Output("compile-env-select", "options"),
        Output("compile-env-select", "value"),
        Output("compile-toolchain-select", "options"),
        Output("compile-toolchain-select", "value"),
        Output("compile-detection-summary", "children"),
        Output("compile-native-env-field", "style"),
        Output("compile-lmod-panel", "style"),
        Output("compile-lmod-compiler", "options"),
        Output("compile-lmod-compiler", "value"),
        Input("compile-discovery", "data"),
        State("compile-env-select", "value"),
        State("compile-toolchain-select", "value"),
        State("compile-lmod-compiler", "value"),
    )
    def update_discovery_views(discovery, selected_env, selected_toolchain, selected_lmod_compiler):
        env_options = environment_options(discovery)
        env_values = [option["value"] for option in env_options if not option.get("disabled")]
        env_value = selected_env if selected_env in env_values else (env_values[0] if env_values else None)
        compiler_options = lmod_compiler_options(discovery)
        compiler_values = [option["value"] for option in compiler_options if not option.get("disabled")]
        selected_build_lmod_compiler = ((discovery or {}).get("selected_build_settings") or {}).get("lmod_compiler")
        if selected_build_lmod_compiler in compiler_values:
            compiler_value = selected_build_lmod_compiler
        else:
            compiler_value = selected_lmod_compiler if selected_lmod_compiler in compiler_values else first_enabled_value(compiler_options)

        tc_options = toolchain_options(discovery)
        tc_value = retained_toolchain_value(tc_options, selected_toolchain)
        native_style = {"display": "none"} if lmod_available(discovery) else {}
        lmod_style = {} if lmod_available(discovery) else {"display": "none"}
        return (
            env_options,
            env_value,
            tc_options,
            tc_value,
            render_detection(discovery),
            native_style,
            lmod_style,
            compiler_options,
            compiler_value,
        )

    @app.callback(
        Output("compile-toolchain-mode", "data"),
        Input("compile-toolchain-select", "value"),
        prevent_initial_call=True,
    )
    def record_toolchain_selection(toolchain):
        return toolchain_selection_mode(toolchain)

    @app.callback(
        Output("compile-toolchain-select", "value", allow_duplicate=True),
        Input("compile-lmod-compiler", "value"),
        State("compile-toolchain-mode", "data"),
        prevent_initial_call=True,
    )
    def use_auto_toolchain_for_compiler_module(_compiler_module, selection_mode):
        """Let compile.py infer the selected module's toolchain unless overridden."""
        return no_update if selection_mode == "manual" else "auto"

    @app.callback(
        Output("compile-build-statuses", "data"),
        Input("compile-discovery", "data"),
        Input("compile-build-status-interval", "n_intervals", allow_optional=True),
        Input("compile-job", "data", allow_optional=True),
    )
    def update_build_statuses(discovery, _tick, job):
        """Check shared build status once Compile supplies its local controls."""
        if _tick is None and job is None:
            return no_update
        if not discovery:
            return {}
        if job_process_is_live(job):
            return no_update
        return detect_build_statuses(discovery)

    @app.callback(
        Output("compile-build-list", "children"),
        Output("compile-build-status-summary", "children"),
        Input("compile-discovery", "data"),
        Input("compile-build-statuses", "data"),
        Input("compile-build-failures", "data"),
        Input("compile-build-delete-target", "data"),
        Input("compile-job", "data"),
        Input("compile-interval", "n_intervals"),
    )
    def update_build_list(discovery, statuses, failures, delete_target, job, _compile_tick):
        return (
            render_build_list(discovery, statuses, failures, delete_target, job),
            render_build_status_summary(discovery, statuses),
        )

    @app.callback(
        Output("compile-source-check-warning", "children"),
        Input("compile-source-check", "data"),
    )
    def update_source_check_warning(source_check):
        return render_source_check_warning(source_check)

    @app.callback(
        Output("compile-source-check-log-modal", "children"),
        Input({"type": "compile-source-check-open-log", "index": ALL}, "n_clicks"),
        Input({"type": "compile-source-check-log-close", "index": ALL}, "n_clicks"),
        State("compile-source-check", "data"),
        prevent_initial_call=True,
    )
    def update_source_check_log_notecard(open_clicks, close_clicks, source_check):
        trigger_id = callback_context.triggered_id
        if isinstance(trigger_id, dict) and trigger_id.get("type") == "compile-source-check-log-close":
            return ""
        if not (isinstance(trigger_id, dict) and trigger_id.get("type") == "compile-source-check-open-log"):
            return no_update
        if not any(open_clicks or []):
            return no_update
        try:
            log_payload = read_source_check_log((source_check or {}).get("log"))
        except RuntimeError as exc:
            return render_source_check_log_notecard(error=exc)
        return render_source_check_log_notecard(log_payload=log_payload)

    @app.callback(
        Output("compile-rebuild-all", "disabled"),
        Output("compile-delete-all-request", "disabled"),
        Input("compile-job", "data"),
        Input("compile-discovery", "data"),
        Input("compile-interval", "n_intervals"),
    )
    def update_build_toolbar_disabled(job, discovery, _compile_tick):
        disabled = job_process_is_live(job) or not bool((discovery or {}).get("builds"))
        return disabled, disabled

    @app.callback(
        Output("compile-lmod-netcdf", "options"),
        Output("compile-lmod-netcdf", "value"),
        Input("compile-discovery", "data"),
        Input("compile-lmod-compiler", "value"),
        State("compile-lmod-netcdf", "value"),
    )
    def update_lmod_netcdf_options(discovery, compiler_module, selected_netcdf):
        if not lmod_available(discovery) or not compiler_module:
            return [], None
        netcdf_names = netcdf_modules_after_stack([compiler_module])
        netcdf_options = module_options(netcdf_names)
        netcdf_values = [option["value"] for option in netcdf_options if not option.get("disabled")]
        netcdf_value = selected_netcdf if selected_netcdf in netcdf_values else default_netcdf_module(netcdf_options)
        return netcdf_options, netcdf_value

    @app.callback(
        Output("compile-lmod-extra", "options"),
        Output("compile-lmod-extra", "value"),
        Input("compile-discovery", "data"),
        Input("compile-lmod-compiler", "value"),
        Input("compile-lmod-netcdf", "value"),
        State("compile-lmod-extra", "value"),
    )
    def update_lmod_extra_options(discovery, compiler_module, netcdf_value, selected_extra):
        if not lmod_available(discovery) or not compiler_module:
            return [], []
        stack_for_extra = [compiler_module] + ([netcdf_value] if netcdf_value else [])
        compiler_modules = lmod_compiler_module_names(discovery)
        extra_names = [
            module for module in available_modules_after_stack(stack_for_extra)
            if module not in stack_for_extra
            and module not in compiler_modules
            and not module_is_compiler_like(module)
        ]
        extra_value = [module for module in (selected_extra or []) if module in extra_names]
        return module_options(extra_names, stack_for_extra), extra_value

    @app.callback(
        Output("compile-lmod-stack-summary", "children"),
        Input("compile-discovery", "data"),
        Input("compile-lmod-compiler", "value"),
        Input("compile-lmod-netcdf", "value"),
        Input("compile-lmod-extra", "value"),
    )
    def update_lmod_stack_summary(discovery, compiler_module, netcdf_module, extra_modules):
        return render_lmod_stack_summary(discovery, compiler_module, netcdf_module, extra_modules)

    @app.callback(
        Output("compile-command-preview", "children"),
        Output("compile-command-copy", "content"),
        Output("compile-warnings", "children"),
        Input("compile-discovery", "data"),
        Input("compile-env-select", "value"),
        Input("compile-toolchain-select", "value"),
        Input("compile-precision-select", "value"),
        Input("compile-gpu-select", "value"),
        Input("compile-feature-flags", "value"),
        Input("compile-extra-args", "value"),
        Input("compile-lmod-compiler", "value"),
        Input("compile-lmod-netcdf", "value"),
        Input("compile-lmod-extra", "value"),
    )
    def update_command_preview(discovery, env_id, toolchain, precision, gpu, flags, extra_args, compiler_module, netcdf_module, extra_modules):
        module_stack = selected_module_stack(discovery, compiler_module, netcdf_module, extra_modules)
        options = collect_options(precision, gpu, toolchain, flags, extra_args, module_stack)
        spec = build_compile_spec(discovery, env_id, options)
        warnings = build_warnings(discovery, env_id, options)
        return spec["display"], spec["display"], render_warnings(warnings)

    @app.callback(
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-log-offset", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Output("compile-interval", "n_intervals"),
        Output("compile-source-check", "data", allow_duplicate=True),
        Input("compile-start", "n_clicks"),
        Input("compile-start-fresh", "n_clicks"),
        Input("compile-start-tests", "n_clicks"),
        State("compile-discovery", "data"),
        State("compile-env-select", "value"),
        State("compile-toolchain-select", "value"),
        State("compile-precision-select", "value"),
        State("compile-gpu-select", "value"),
        State("compile-feature-flags", "value"),
        State("compile-extra-args", "value"),
        State("compile-lmod-compiler", "value"),
        State("compile-lmod-netcdf", "value"),
        State("compile-lmod-extra", "value"),
        prevent_initial_call=True,
    )
    def start_compile(
        _compile_clicks,
        _fresh_clicks,
        _test_clicks,
        discovery,
        env_id,
        toolchain,
        precision,
        gpu,
        flags,
        extra_args,
        compiler_module,
        netcdf_module,
        extra_modules,
    ):
        trigger_id = clicked_trigger_id()
        if trigger_id not in {"compile-start", "compile-start-fresh", "compile-start-tests"}:
            return (no_update,) * 6
        module_stack = selected_module_stack(discovery, compiler_module, netcdf_module, extra_modules)
        options = collect_options(precision, gpu, toolchain, flags, extra_args, module_stack)
        if trigger_id == "compile-start-fresh":
            options["fresh"] = True
        elif trigger_id == "compile-start-tests":
            options["run_tests"] = True
        warnings = build_warnings(discovery, env_id, options)
        if any(warning_is_blocking(warning) for warning in warnings):
            log = "Cannot start compile with the current selection:\n" + "\n".join(f"- {warning}" for warning in warnings) + "\n"
            return {}, log, 0, True, no_update, {}
        try:
            # Compile lifecycle belongs to the durable broker even for the
            # native button, so a Dash reload cannot create a second compile.
            from dash_app.shared.broker_client import perform_action

            result = perform_action(
                "launch_compile_request",
                {"options": options, "env_id": env_id},
                internal=True,
            )
            job = dict(result.get("job") or {})
            if not job:
                raise RuntimeError("dashboard broker did not return compile job metadata")
            job["broker_managed"] = True
        except (OSError, RuntimeError, ValueError) as exc:
            return no_update, append_log_tail("", f"{exc}\n"), no_update, no_update, no_update, {}
        action_label = {
            "compile-start": "compile job",
            "compile-start-fresh": "fresh compile job",
            "compile-start-tests": "CTest compile job",
        }[trigger_id]
        header = f"--- Running {action_label} ---\n{job['command']}\n\n"
        return job, header, 0, False, 0, {}

    @app.callback(
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Input("compile-cancel", "n_clicks"),
        State("compile-job", "data"),
        State("compile-log", "data"),
        prevent_initial_call=True,
    )
    def cancel_compile(_n_clicks, job, log_text):
        if not job or job.get("status") != "running":
            return no_update, no_update, no_update
        if job.get("broker_managed"):
            # The durable broker, not this potentially reloaded Dash worker,
            # owns the subprocess and its process group.
            try:
                from dash_app.shared.broker_client import perform_action

                perform_action("stop_compile", {}, internal=True)
            except (OSError, RuntimeError, ValueError):
                return no_update, no_update, no_update
            updated = dict(job)
            updated["status"] = "stopping"
            return updated, append_log_tail(log_text or "", "--- Stop requested from dashboard; waiting for broker ---\n"), False
        status = poll_compile_job(job)
        if status is not None:
            lost_job = status == "lost"
            returncode = 1 if lost_job else status
            updated = finish_compile_job(job, returncode)
            runtime_txt = format_runtime(time.time() - float(job.get("start_time", time.time())))
            job_label = "Rebuild" if job.get("kind") == "rebuild" else "Compile"
            label = "completed" if returncode == 0 else f"failed (exit {returncode})"
            if log_text and not log_text.endswith("\n"):
                log_text += "\n"
            if lost_job:
                log_text = append_log_tail(log_text or "", "--- Job process is no longer running; marking it failed. ---\n")
            return updated, append_log_tail(log_text or "", f"--- {job_label} {label}; runtime: {runtime_txt} ---\n"), True
        if not job_process_is_live(job):
            updated = finish_compile_job(job, 1)
            if log_text and not log_text.endswith("\n"):
                log_text += "\n"
            return updated, append_log_tail(log_text or "", "--- Job process is no longer running; marking it failed. ---\n"), True
        cancelled = cancel_compile_job(job)
        if not cancelled:
            return no_update, no_update, no_update
        runtime_txt = format_runtime(time.time() - float(job.get("start_time", time.time())))
        updated = dict(job)
        updated["status"] = "cancelled"
        updated["returncode"] = 1
        if log_text and not log_text.endswith("\n"):
            log_text += "\n"
        return updated, append_log_tail(log_text or "", f"--- Cancelled; runtime: {runtime_txt} ---\n"), True

    @app.callback(
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log-offset", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Output("compile-build-failures", "data"),
        Output("compile-source-check", "data", allow_duplicate=True),
        Input("compile-interval", "n_intervals"),
        State("compile-job", "data"),
        State("compile-log", "data"),
        State("compile-log-offset", "data"),
        State("compile-build-failures", "data"),
        prevent_initial_call=True,
    )
    def poll_compile(_tick, job, log_text, offset, build_failures):
        if not job:
            return no_update, no_update, no_update, True, no_update, no_update
        chunk, new_offset = read_log_increment(job.get("log"), int(offset or 0))
        updated_log = append_log_tail(log_text or "", chunk)
        if chunk:
            job = update_active_job(job, {"last_output_time": time.time()})
        status = poll_compile_job(job)
        if status is None:
            return updated_log if chunk else no_update, job if chunk else no_update, new_offset, False, no_update, no_update
        lost_job = status == "lost"
        returncode = 1 if lost_job else status
        chunk, new_offset = read_log_increment(job.get("log"), int(new_offset or 0))
        if chunk:
            updated_log = append_log_tail(updated_log, chunk)
            job = update_active_job(job, {"last_output_time": time.time()})
        runtime_txt = format_runtime(time.time() - float(job.get("start_time", time.time())))
        updated_job = finish_compile_job(job, returncode)
        failed_path = None
        if job.get("kind") == "rebuild" and returncode != 0:
            failed_path = rebuild_failed_path_from_log(job.get("log"))
            if failed_path:
                updated_job = dict(updated_job)
                updated_job["failed_build_path"] = failed_path
        updated_failures = update_build_failures(build_failures, job, returncode, failed_path)
        job_label = "Rebuild" if job.get("kind") == "rebuild" else "Compile"
        label = "completed" if returncode == 0 else f"failed (exit {returncode})"
        if updated_log and not updated_log.endswith("\n"):
            updated_log += "\n"
        if lost_job:
            updated_log = append_log_tail(updated_log, "--- Job process is no longer running; marking it failed. ---\n")
        updated_log = append_log_tail(updated_log, f"--- {job_label} {label}; runtime: {runtime_txt} ---\n")
        return updated_log, updated_job, new_offset, True, updated_failures, no_update

    @app.callback(
        Output("compile-discovery", "data", allow_duplicate=True),
        Input("compile-job", "data", allow_optional=True),
        prevent_initial_call=True,
    )
    def refresh_discovery_after_job(job):
        """Publish completed compilation results into the shared catalog."""
        if not job or job.get("status") == "running":
            return no_update
        if job.get("kind") not in {"compile", "rebuild"}:
            return no_update
        updated_discovery = discover_compile_state()
        if job.get("kind") == "compile" and job.get("status") != "cancelled":
            install_prefix = pending_latest_install_target(job.get("start_time"))
            if install_prefix:
                try:
                    set_selected_install(install_prefix)
                except RuntimeError:
                    return updated_discovery
                updated_discovery = discovery_with_selected_install(updated_discovery, install_prefix)
        return updated_discovery

    @app.callback(
        Output("compile-job", "data", allow_duplicate=True),
        Output("compile-log", "data", allow_duplicate=True),
        Output("compile-log-offset", "data", allow_duplicate=True),
        Output("compile-interval", "disabled", allow_duplicate=True),
        Output("compile-source-check", "data", allow_duplicate=True),
        Input("compile-clear", "n_clicks"),
        State("compile-job", "data"),
        prevent_initial_call=True,
    )
    def clear_compile(_n_clicks, job):
        if job_process_is_live(job):
            return no_update, no_update, no_update, no_update, no_update
        return {}, "", 0, True, {}

    @app.callback(
        Output("compile-console", "children"),
        Output("compile-job-summary", "children"),
        Input("compile-log", "data"),
        Input("compile-job", "data"),
        Input("compile-interval", "n_intervals"),
    )
    def render_console(log_text, job, _tick):
        if not job:
            summary = html.Div("No active compile job.", className="compile-muted")
            return log_text or "No compile jobs yet.", summary
        status = job.get("status", "running")
        if status == "running":
            now = time.time()
            runtime_txt = format_runtime(now - float(job.get("start_time", now)))
            quiet_txt = format_runtime(now - float(job.get("last_output_time") or job.get("start_time", now)))
            summary_text = f"running | pid {job.get('pid')} | elapsed {runtime_txt} | last output {quiet_txt} ago"
            status_class = "compile-status-running"
        elif status == "completed":
            summary_text = "completed | exit 0"
            status_class = "compile-status-good"
        elif status == "cancelled":
            summary_text = "cancelled"
            status_class = "compile-status-bad"
        else:
            summary_text = f"failed | exit {job.get('returncode')}"
            status_class = "compile-status-bad"
        summary = html.Div(summary_text, className=f"compile-job-state {status_class}")
        return log_text or "Waiting for output...", summary
