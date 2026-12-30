"""Expose local runner inventory and build selection to the shared compute picker.

The catalog and JAX environment are inspected in the bounded task workers.
Changing a browser preference never requests a hardware scan.
"""
from __future__ import annotations

from pathlib import Path
import time

from dash import Input, Output, State, no_update, set_props

from dash_app.plot_tab.async_callbacks import task_callback
from .build_selector import (
    build_implementation_capability, inspect_jax_runtime_profiles,
    jax_device_info, selected_build_info,
)
from .callbacks import (
    build_visual_state, discovery_with_selected_install, displayed_build_status,
    find_build, jax_preallocation_available, set_selected_install,
)
from .discovery import discover_compile_state, discover_existing_builds
from .runtime import detect_build_status, detect_build_statuses


def environment_change(runtime_info, previous):
    """Detect completed runtime setup from managed files, without querying hardware."""
    signatures = []
    for info in (runtime_info or {}).values():
        venv = (info.get("runtime") or {}).get("venv")
        if not venv:
            continue
        for path in (Path(venv) / ".clubb-jax-requirements.sha256", Path(venv) / "bin" / "python"):
            try:
                stat = path.stat()
                signatures.append([str(path), stat.st_mtime_ns, stat.st_size])
            except OSError:
                signatures.append([str(path), None, None])
    if not signatures or signatures == (previous or {}).get("signature"):
        return no_update
    return {"signature": signatures, "revision": int((previous or {}).get("revision", -1)) + 1}



def _requires_configuration(build, status):
    return build.get("install_prefix_mismatch") or status.get("status") in {"needs_configure", "needs_reconfigure"}


def runner_options(discovery, statuses, compile_state, runtime_info):
    """Describe installed builds and compatible devices without rendering a menu."""
    current = selected_build_info()
    discovery = discovery or {}
    if current.get("target"):
        discovery = discovery_with_selected_install(discovery, current["target"])
    record = (compile_state or {}).get("compile") or {}
    job = record.get("job") if record.get("state") in {"running", "stopping"} else {}
    visual = build_visual_state(statuses, {}, job)
    builds = []
    for build in discovery.get("builds", []):
        status = displayed_build_status(build, statuses, visual)
        if _requires_configuration(build, status):
            continue
        available, reason = build_implementation_capability(build.get("install_prefix") or "", "fortran")
        if not build.get("install_exists"):
            available, reason = False, "Install directory not found"
        builds.append({
            "id": build["path"], "name": build["name"], "selected": build.get("is_selected"),
            "available": available, "reason": reason or status.get("label") or status.get("status"),
            "compiler": Path(build.get("fortran_compiler") or "").name,
            "gpu": str(build.get("gpu") or "none").strip().lower(),
            "status": status.get("status", "checking"),
        })

    devices = []
    for profile, report in (runtime_info or {}).items():
        supported, error = build_implementation_capability("", "jax", jax_profile=profile)
        hardware = report.get("hardware") or {}
        gpus = hardware.get("gpus") if profile == "gpu" else None
        choices = [gpu for gpu in gpus or [] if gpu.get("uuid")]
        for gpu in [None, *choices]:
            device = gpu["uuid"] if gpu else ""
            info = jax_device_info(report, device)
            label = profile.upper()
            if gpu:
                label = f"GPU {gpu.get('index', '?')} · {gpu.get('name', device)}"
            elif choices:
                label = "GPU · Automatic"
            runtime = info.get("runtime") or {}
            devices.append({
                "id": device or profile, "label": label,
                "available": supported and bool(info.get("selectable")),
                "reason": error or info.get("reason") or info.get("status", "").replace("_", " "),
                "accelerator": runtime.get("accelerator"),
                "preallocate": jax_preallocation_available(runtime_info, profile, device),
            })
    builds.sort(key=lambda build: build["gpu"] != "none")
    devices.sort(key=lambda device: device["id"] != "cpu")
    return {"builds": builds, "current": current, "devices": devices}


def register_runner_selector(app):
    """Register the selector state owner without requiring any execution tab."""
    app.clientside_callback(
        "function(jobs, previous) { return window.clubbRunnerCatalog.compileState(jobs, previous); }",
        Output("runner-compile-state", "data"), Input("dashboard-broker-jobs", "data"),
        State("runner-compile-state", "data"),
    )

    app.clientside_callback(
        "function(refresh, environment, previous) { return window.clubbRunnerCatalog.runtimeRequest(refresh, environment, previous); }",
        Output("runner-runtime-request", "data"),
        Input("runner-refresh", "data"), Input("runner-environment-change", "data"),
        State("runner-runtime-request", "data"),
    )
    app.clientside_callback(
        "function(refresh, jobs, mounted, previous) { return window.clubbRunnerCatalog.catalogRequest(refresh, jobs, mounted, previous); }",
        Output("runner-catalog-request", "data"), Input("runner-refresh", "data"),
        Input("runner-compile-state", "data"), Input("compile-tab-layout", "id", allow_optional=True),
        State("runner-catalog-request", "data"),
    )
    app.clientside_callback(
        "function(discovery) { window.clubbPlotTasks.cancel('runner_catalog'); return dash_clientside.no_update; }",
        Output("runner-catalog-signal", "data"), Input("compile-discovery", "data"),
    )

    @task_callback(app, "runner_info",
        Output("compile-jax-runtime-info", "data"),
        Input("runner-runtime-request", "data"), State("compile-jax-runtime-info", "data"),
    )
    def refresh_jax_runtime_info(request, current):
        """Discover devices once, or refresh readiness after a managed environment changes."""
        if not request:
            return no_update
        if request.get("kind") != "environment" or not current:
            return inspect_jax_runtime_profiles()
        from clubb_jax.runtime_info import refresh_environment
        from clubb_jax.run_jax import runtime_paths
        updated = {}
        for profile, info in current.items():
            accelerator = (info.get("runtime") or {}).get("accelerator")
            if not accelerator:
                updated[profile] = info
                continue
            requirements, _, _ = runtime_paths(accelerator)
            updated[profile] = refresh_environment(info, requirements)
        return updated

    app.callback(
        Output("runner-options", "data"),
        Input("compile-discovery", "data"), Input("compile-build-statuses", "data"),
        Input("runner-compile-state", "data"), Input("compile-jax-runtime-info", "data"),
    )(runner_options)

    @task_callback(app, "runner_catalog",
        Output("compile-discovery", "data", allow_duplicate=True),
        Output("compile-build-statuses", "data", allow_duplicate=True),
        Input("runner-catalog-request", "data"), prevent_initial_call=True,
    )
    def discover_runner(request):
        """Initialize or explicitly invalidate the shared build catalog in its worker."""
        if not request:
            return no_update, no_update
        discovery = discover_compile_state()
        return discovery, detect_build_statuses(discovery)

    @app.callback(
        Output("runner-selected-build", "data"),
        Output("runner-message", "data"),
        Output("compile-discovery", "data", allow_duplicate=True),
        Input("runner-selection-request", "data"),
        State("compile-discovery", "data"), prevent_initial_call=True,
    )
    def choose_build(request, discovery):
        """Resolve opaque build choices on disk before selecting or submitting a rebuild."""
        if not request:
            return no_update, no_update, no_update
        catalog = {**(discovery or {}), "builds": discover_existing_builds()}
        build = find_build(catalog, request.get("id"))
        if not build:
            return no_update, "Build unavailable. Refresh the runner list.", catalog
        try:
            if _requires_configuration(build, detect_build_status(build)):
                return no_update, "This build needs configuration. Open Compile to configure it.", catalog
            if request.get("operation") == "rebuild":
                from dash_app.shared.broker_client import perform_action
                result = perform_action("launch_rebuild_request", {
                    "builds": [build], "discovery": catalog, "label": build.get("name"),
                }, internal=True)
                set_props("runner-compile-state", {"data": {"compile": {"state": "running", "job": result["job"]}}})
                return no_update, "", no_update
            if (request.get("operation") != "select" or not build.get("install_exists")
                    or build.get("install_prefix_mismatch")
                    or not build_implementation_capability(build["install_prefix"], "fortran")[0]):
                return no_update, "Build unavailable. Refresh the runner list.", catalog
            set_selected_install(build["install_prefix"])
        except (OSError, RuntimeError, ValueError) as exc:
            return no_update, str(exc), no_update
        return ({"build": build, "revision": time.time_ns()}, "",
                discovery_with_selected_install(catalog, build["install_prefix"]))
