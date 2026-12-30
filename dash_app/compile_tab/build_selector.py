"""Provide runtime validation and the shared runner selector's layout.

Use selected_build_info and selected_launch_target to resolve the installed
Fortran build or JAX environment without setting up a runtime. The normalizers
normalize_run_implementation and normalize_jax_profile canonicalize preferences;
build_implementation_capability checks required files, while
inspect_jax_runtime_profiles invokes the read-only wrapper readiness report.
jax_device_info resolves a CUDA selection from the cached inventory.

Mount runner_stores once outside the tab bodies for the shared browser picker.
Runtime inspection must execute in that worker lane, rather than an HTTP callback.
"""

from __future__ import annotations

import json
from copy import deepcopy
import os
import platform
import subprocess
from pathlib import Path
from typing import Any

from dash import dcc, html
from clubb_jax.run_jax import runtime_arguments, runtime_selection


REPO_ROOT = Path(__file__).resolve().parents[2]
RUN_IMPLEMENTATIONS = ("fortran", "jax")
JAX_PROFILES = ("cpu", "gpu")


def inspect_jax_runtime_profiles(repo_root: Path = REPO_ROOT, *, jax_gpu="", jax_xla_prealloc=False) -> dict[str, dict[str, Any]]:
    """Read profile metadata from the JAX wrapper without preparing an environment."""
    wrapper = Path(repo_root) / "clubb_jax" / "run_jax.py"
    profiles: dict[str, dict[str, Any]] = {}
    if not wrapper.is_file() or not os.access(wrapper, os.X_OK):
        return profiles
    for profile in JAX_PROFILES:
        error = "JAX runtime inspection returned invalid metadata."
        try:
            result = subprocess.run(
                [str(wrapper), *runtime_arguments(
                    profile, device=jax_gpu if profile == "gpu" else "",
                    prealloc_gpu_mem=jax_xla_prealloc if profile == "gpu" else None,
                ), "-info=json"],
                cwd=repo_root,
                capture_output=True,
                text=True,
                timeout=20,
            )
            payload = json.loads(result.stdout) if result.returncode == 0 else None
            if result.returncode != 0:
                detail = next(iter((result.stderr or result.stdout).strip().splitlines()), "")
                error = f"JAX runtime inspection failed (exit {result.returncode}). {detail}".strip()
        except subprocess.TimeoutExpired:
            payload = None
            error = "JAX runtime inspection timed out. Reopen the selector to retry."
        except (OSError, json.JSONDecodeError) as exc:
            payload = None
            error = f"JAX runtime inspection failed: {exc}"
        if (
            isinstance(payload, dict)
            and payload.get("schema_version") == 1
            and payload.get("profile") == profile
            and payload.get("status")
            in {"ready", "setup_required", "unavailable", "unknown"}
            and isinstance(payload.get("selectable"), bool)
        ):
            profiles[profile] = payload
        else:
            profiles[profile] = {
                "schema_version": 1, "profile": profile, "status": "unknown",
                "selectable": False, "reason": error,
            }
    return profiles



def jax_device_info(info, device):
    """Resolve a CUDA tile's compatibility from the cached inventory and environment."""
    if not device or (info.get("runtime") or {}).get("accelerator") != "cuda13":
        return info
    from clubb_jax.backends.cuda import compatibility
    result = deepcopy(info)
    hardware = result.setdefault("hardware", {})
    gpu = next((gpu for gpu in hardware.get("gpus") or [] if gpu.get("uuid") == device), None)
    selectable, reason = compatibility([gpu] if gpu else [], "")
    if not gpu:
        reason = f"Selected GPU is no longer detected: {device}"
    hardware["selected_gpu"] = gpu
    hardware["cuda_visible_devices"] = device
    result.update(selectable=selectable, reason=reason)
    result["status"] = (
        "ready" if result["runtime"].get("environment_ready") else "setup_required"
    ) if selectable else "unavailable"
    return result

def _cmake_cache(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return values
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith(("#", "//")) or "=" not in line:
            continue
        left, value = line.split("=", 1)
        values[left.split(":", 1)[0]] = value
    return values


def selected_build_info(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Resolve the default install exactly as run_scm.py does."""
    root = Path(repo_root)
    install_root = root / "install"
    selected = install_root / "selected"
    latest = install_root / "latest"
    if os.path.lexists(selected):
        alias = selected
        source = "selected"
    elif os.path.lexists(latest):
        alias = latest
        source = "latest"
    else:
        return {
            "name": "No build selected",
            "status": "missing",
            "source": "none",
            "target": "",
            "title": "No default CLUBB install was found. Compile and select a build before running CLUBB.",
        }

    try:
        target = alias.resolve()
    except OSError:
        target = alias
    name = target.name or alias.name
    target_exists = target.is_dir()
    build_dir = root / "build" / name
    cache = _cmake_cache(build_dir / "CMakeCache.txt")
    compiler_path = cache.get("CMAKE_Fortran_COMPILER", "")
    compiler_name = Path(compiler_path).name if compiler_path else "unknown"
    status = "ready" if target_exists else "broken"
    if status == "ready" and source == "latest":
        status = "fallback"

    lines = [
        f"Default CLUBB build: {name}",
        f"Selection: install/{source} → {target}",
        f"CMake build directory: {build_dir}",
        f"Fortran compiler: {compiler_name}",
    ]
    if compiler_path:
        lines.append(f"Compiler path: {compiler_path}")
    for label, key in (
        ("Build type", "CMAKE_BUILD_TYPE"),
        ("Precision", "PRECISION"),
        ("GPU backend", "GPU"),
        ("OpenMP", "ENABLE_OMP"),
        ("GPTL", "USE_GPTL"),
    ):
        if cache.get(key):
            lines.append(f"{label}: {cache[key]}")
    if source == "latest":
        lines.append("install/selected is not set, so run_scm.py will use install/latest.")
    if not target_exists:
        lines.append("The selected install target is missing; runs using the default will fail.")
    lines.append("Explicit -exe or -install_dir runner options override this default.")
    return {
        "name": name,
        "status": status,
        "source": source,
        "target": str(target),
        "title": "\n".join(lines),
        "gpu": cache.get("GPU", "none"),
    }


def normalize_run_implementation(value: Any) -> str:
    """Normalize native chooser values, including retired saved choices, to Fortran or JAX."""
    implementation = str(value or "fortran").strip().lower()
    return implementation if implementation in RUN_IMPLEMENTATIONS else "fortran"


def normalize_jax_profile(value: Any) -> str:
    profile = str(value or "cpu").strip().lower()
    return profile if profile in JAX_PROFILES else "cpu"


def build_implementation_capability(
    install_dir: str | Path,
    implementation: str,
    repo_root: Path = REPO_ROOT,
    *,
    jax_profile: Any = "cpu",
) -> tuple[bool, str]:
    """Return whether the selected implementation has its required runtime."""
    implementation = normalize_run_implementation(implementation)
    if implementation == "jax":
        profile = normalize_jax_profile(jax_profile)
        jax_root = Path(repo_root) / "clubb_jax"
        wrapper = jax_root / "run_jax.py"
        driver = jax_root / "src" / "clubb_standalone.py"
        requirements = jax_root / "backends" / (
            "requirements-metal.txt"
            if profile == "gpu" and platform.system() == "Darwin"
            else "requirements-cuda13.txt"
            if profile == "gpu"
            else "requirements.txt"
        )
        if not driver.is_file():
            return False, "JAX standalone driver is missing"
        if not wrapper.is_file() or not os.access(wrapper, os.X_OK):
            return False, "JAX environment wrapper is missing or not executable"
        if not requirements.is_file():
            return False, "JAX requirements file is missing"
        return True, ""

    available = (Path(install_dir) / "clubb_standalone").is_file()
    return available, "" if available else "Installed clubb_standalone is missing"


def selected_launch_target(
    implementation: Any,
    repo_root: Path = REPO_ROOT,
    *,
    jax_profile: Any = "cpu",
    jax_gpu: Any = "",
    jax_xla_prealloc: bool | None = None,
) -> dict[str, str]:
    """Resolve and validate the implementation/install pair at submission time."""
    implementation = normalize_run_implementation(implementation)
    if implementation == "jax":
        profile = normalize_jax_profile(jax_profile)
        available, reason = build_implementation_capability(
            "", implementation, repo_root, jax_profile=profile
        )
        if not available:
            raise ValueError(f"JAX cannot start: {reason}")
        return {
            "implementation": implementation,
            "jax_profile": profile,
            **({"jax_xla_prealloc": jax_xla_prealloc} if profile == "gpu" and jax_xla_prealloc is not None else {}),
            **({"jax_gpu": runtime_selection(profile, device=jax_gpu)["device"]} if profile == "gpu" and jax_gpu else {}),
            "install_dir": "",
            "build_name": f"{profile.upper()} environment",
        }

    info = selected_build_info(repo_root)
    install_dir = str(info.get("target") or "")
    if not install_dir:
        raise ValueError("select a CLUBB build before running")
    available, reason = build_implementation_capability(install_dir, implementation, repo_root)
    if not available:
        raise ValueError(f"{implementation.title()} cannot use {info['name']}: {reason}")
    return {
        "implementation": implementation,
        "install_dir": install_dir,
        "build_name": str(info["name"]),
    }


def runner_stores():
    """Keep one runner selection and inventory across lazy page mounts."""
    return html.Div(
        [
            dcc.Store(id="compile-discovery", data={}),
            dcc.Store(id="compile-build-statuses", data={}),
            dcc.Store(id="runner-compile-state", data={}),
            dcc.Store(id="runner-runtime-request"),
            dcc.Store(id="runner-catalog-request"),
            dcc.Store(id="runner-catalog-signal"),
            dcc.Store(id="runner-environment-change"),
            dcc.Store(id="runner-selected-build"),
            dcc.Store(id="runner-selection-request"),
            dcc.Store(id="runner-options"),
            dcc.Store(id="runner-message"),
            dcc.Store(id="runner-refresh", data=0),
            html.Div(id="runner-loading"),
            dcc.Store(
                id="compile-run-implementation",
                data="fortran",
                storage_type="local",
            ),
            dcc.Store(
                id="compile-run-jax-profile",
                data="cpu",
                storage_type="local",
            ),
            dcc.Store(id="compile-jax-runtime-info", data={}),
            dcc.Store(id="compile-run-jax-gpu", data="", storage_type="local"),
            dcc.Store(id="compile-run-jax-xla-prealloc", data=False, storage_type="local"),
        ], hidden=True,
    )
