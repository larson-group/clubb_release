import json
import subprocess
from pathlib import Path

import pytest

from dash.development.base_component import Component

from dash_app.run_tab.layout import build_run_action_section
from dash_app.compile_tab.build_selector import (
    build_implementation_capability,
    runner_stores,
    inspect_jax_runtime_profiles,
    selected_build_info,
    selected_launch_target,
)
from dash_app.compile_tab import callbacks, runner_selector
from dash_app.tune_tab.layout import build_top_controls


def component_ids(component) -> set[str]:
    if not isinstance(component, Component):
        return set()
    found = {component.id} if isinstance(getattr(component, "id", None), str) else set()
    children = getattr(component, "children", None)
    if children is None:
        return found
    for child in children if isinstance(children, (list, tuple)) else [children]:
        found.update(component_ids(child))
    return found


def component_id_count(component, target: str) -> int:
    if not isinstance(component, Component):
        return 0
    count = int(getattr(component, "id", None) == target)
    children = getattr(component, "children", None)
    if children is None:
        return count
    return count + sum(
        component_id_count(child, target)
        for child in (children if isinstance(children, (list, tuple)) else [children])
    )


def component_text(component) -> str:
    if isinstance(component, str):
        return component
    if not isinstance(component, Component):
        return ""
    children = getattr(component, "children", None)
    values = children if isinstance(children, (list, tuple)) else [children]
    return " ".join(component_text(child) for child in values if child is not None)


def write_cache(path: Path) -> None:
    path.parent.mkdir(parents=True)
    path.write_text(
        "\n".join(
            (
                "CMAKE_BUILD_TYPE:STRING=Release",
                "CMAKE_Fortran_COMPILER:FILEPATH=/opt/nvidia/bin/nvfortran",
                "PRECISION:STRING=double",
                "GPU:STRING=openacc",
                "ENABLE_OMP:BOOL=OFF",
                "USE_GPTL:BOOL=ON",
            )
        ),
        encoding="utf-8",
    )


def test_selected_build_matches_run_scm_alias_order_and_reports_cmake_details(tmp_path):
    name = "nvhpc_GPUopenacc_PRECdouble"
    install = tmp_path / "install" / name
    install.mkdir(parents=True)
    write_cache(tmp_path / "build" / name / "CMakeCache.txt")
    (tmp_path / "install" / "selected").symlink_to(install, target_is_directory=True)

    info = selected_build_info(tmp_path)

    assert info["name"] == name
    assert info["source"] == "selected"
    assert info["status"] == "ready"
    assert "Fortran compiler: nvfortran" in info["title"]
    assert "GPU backend: openacc" in info["title"]
    assert "GPTL: ON" in info["title"]
    assert "Explicit -exe or -install_dir" in info["title"]

    (tmp_path / "install" / "selected").unlink()
    (tmp_path / "install" / "latest").symlink_to(install, target_is_directory=True)
    fallback = selected_build_info(tmp_path)
    assert fallback["source"] == "latest"
    assert fallback["status"] == "fallback"
    assert "run_scm.py will use install/latest" in fallback["title"]


def test_selected_build_reports_missing_and_broken_defaults(tmp_path):
    missing = selected_build_info(tmp_path)
    assert missing["status"] == "missing"
    assert missing["name"] == "No build selected"

    install = tmp_path / "install"
    install.mkdir()
    (install / "selected").symlink_to(install / "deleted-build", target_is_directory=True)
    broken = selected_build_info(tmp_path)
    assert broken["status"] == "broken"
    assert broken["name"] == "deleted-build"
    assert "selected install target is missing" in broken["title"]


def test_execution_controls_leave_runner_selection_to_sidebar():
    run_ids = component_ids(build_run_action_section())
    tune_ids = component_ids(build_top_controls({"batch_size": 8, "max_workers": 4}))
    assert "run-button" in run_ids and "run-selected-build-badge" not in run_ids
    assert "tune-start-button" in tune_ids and "tune-selected-build-badge" not in tune_ids


def test_shared_picker_owns_one_set_of_runner_stores():
    ids = component_ids(runner_stores())
    assert {"compile-run-implementation", "compile-jax-runtime-info",
            "runner-options", "runner-selection-request"} <= ids
    assert "compile-build-selector-popover" not in ids


def test_fortran_inventory_reports_missing_and_selected_builds(monkeypatch):
    monkeypatch.setattr(runner_selector, "selected_build_info", lambda: {})
    monkeypatch.setattr(runner_selector, "build_implementation_capability", lambda *args: (True, ""))
    builds = [dict(name=name, path="/" + name, install_prefix="/install/" + name,
                   is_selected=index == 0, install_exists=index == 0)
              for index, name in enumerate(("installed", "missing"))]
    result = runner_selector.runner_options({"builds": builds}, {}, {}, {})["builds"]
    assert result[0]["available"] and result[0]["selected"]
    assert not result[1]["available"]
    assert result[1]["reason"] == "Install directory not found"


def test_picker_orders_cpu_first_and_omits_builds_requiring_configuration(monkeypatch):
    monkeypatch.setattr(runner_selector, "selected_build_info", lambda: {})
    monkeypatch.setattr(runner_selector, "build_implementation_capability", lambda *args: (True, ""))
    builds = [
        dict(name=name, path=name, gpu=gpu, install_exists=True, install_prefix_mismatch=name == "moved")
        for name, gpu in [("accelerated", "OpenACC"), ("changed", ""), ("normal", "none"), ("moved", "none")]
    ]
    statuses = {"statuses": {"changed": {"status": "needs_configure"},
                             "normal": {"status": "needs_rebuild", "label": "needs rebuild"}}}
    options = runner_selector.runner_options({"builds": builds}, statuses, {}, {})
    assert [(b["id"], b["gpu"]) for b in options["builds"]] == [
        ("normal", "none"), ("accelerated", "openacc"),
    ]
    assert options["builds"][0]["status"] == "needs_rebuild"


def test_build_capabilities_follow_installed_runtime_contents(tmp_path):
    install = tmp_path / "install" / "test"
    install.mkdir(parents=True)
    assert build_implementation_capability(install, "fortran", tmp_path)[0] is False
    (install / "clubb_standalone").touch()
    assert build_implementation_capability(install, "fortran", tmp_path)[0] is True

    assert build_implementation_capability(install, "jax", tmp_path)[0] is False
    jax_root = tmp_path / "clubb_jax"
    jax_driver = jax_root / "src" / "clubb_standalone.py"
    jax_driver.parent.mkdir(parents=True)
    jax_driver.touch()
    wrapper = jax_root / "run_jax.py"
    wrapper.touch(mode=0o755)
    (jax_root / "backends").mkdir()
    (jax_root / "backends" / "requirements.txt").touch()
    assert build_implementation_capability(install, "jax", tmp_path)[0] is True


def test_jax_launch_target_does_not_require_a_compiled_install(tmp_path):
    jax_root = tmp_path / "clubb_jax"
    (jax_root / "src").mkdir(parents=True)
    (jax_root / "src" / "clubb_standalone.py").touch()
    (jax_root / "backends").mkdir()
    (jax_root / "backends" / "requirements.txt").touch()
    (jax_root / "run_jax.py").touch(mode=0o755)

    target = selected_launch_target("jax", tmp_path)

    assert target == {
        "implementation": "jax",
        "jax_profile": "cpu",
        "install_dir": "",
        "build_name": "CPU environment",
    }


def test_jax_picker_reports_each_runtime_and_its_own_source_checks(monkeypatch):
    def capability(_install, _implementation, *, jax_profile):
        return (True, "") if jax_profile == "cpu" else (False, "Missing GPU requirements")
    monkeypatch.setattr(runner_selector, "build_implementation_capability", capability)
    info = {profile: {"selectable": True, "status": "setup_required"} for profile in ("cpu", "gpu")}
    cpu, gpu = runner_selector.runner_options({}, {}, {}, info)["devices"]
    assert cpu["id"] == "cpu" and cpu["available"] and cpu["reason"] == "setup required"
    assert gpu["id"] == "gpu" and not gpu["available"] and gpu["reason"] == "Missing GPU requirements"


def test_jax_picker_keeps_the_selected_gpu_distinct_from_the_first_device():
    info = {"gpu": {"selectable": True, "status": "ready",
                    "hardware": {"gpus": [{"index": 0, "uuid": "a", "name": "first"},
                                          {"index": 1, "uuid": "b", "name": "second"}]}}}
    choices = runner_selector.runner_options({}, {}, {}, info)["devices"]
    assert [item["id"] for item in choices] == ["gpu", "a", "b"]
    assert choices[2]["label"] == "GPU 1 · second"


def test_dash_runtime_inspection_accepts_only_wrapper_schema(tmp_path, monkeypatch):
    wrapper = tmp_path / "clubb_jax" / "run_jax.py"
    wrapper.parent.mkdir(parents=True)
    wrapper.touch(mode=0o755)

    def fake_run(command, **_kwargs):
        profile = command[1].split("=", 1)[1]
        payload = {
            "schema_version": 1,
            "profile": profile,
            "selectable": profile == "cpu",
            "status": "ready" if profile == "cpu" else "unavailable",
        }
        return subprocess.CompletedProcess(command, 0, json.dumps(payload), "")

    monkeypatch.setattr("dash_app.compile_tab.build_selector.subprocess.run", fake_run)

    info = inspect_jax_runtime_profiles(tmp_path)

    assert info["cpu"]["selectable"] is True
    assert info["gpu"]["selectable"] is False


def test_jax_gpu_capability_and_launch_target_use_native_requirements(tmp_path):
    import platform

    jax_root = tmp_path / "clubb_jax"
    (jax_root / "src").mkdir(parents=True)
    (jax_root / "src" / "clubb_standalone.py").touch()
    (jax_root / "backends").mkdir()
    (jax_root / "backends" / "requirements.txt").touch()
    (jax_root / "run_jax.py").touch(mode=0o755)

    available, reason = build_implementation_capability(
        "", "jax", tmp_path, jax_profile="gpu"
    )
    assert available is False
    assert "requirements" in reason.lower()

    requirements_name = (
        "requirements-metal.txt"
        if platform.system() == "Darwin"
        else "requirements-cuda13.txt"
    )
    (jax_root / "backends" / requirements_name).touch()
    target = selected_launch_target("jax", tmp_path, jax_profile="GPU")
    assert target["jax_profile"] == "gpu"
    assert target["build_name"] == "GPU environment"


@pytest.mark.parametrize("failure", ["exit", "timeout", "json", "schema"])
def test_dash_runtime_probe_failure_is_visible(tmp_path, monkeypatch, failure):
    wrapper = tmp_path / "clubb_jax" / "run_jax.py"
    wrapper.parent.mkdir()
    wrapper.touch(mode=0o755)

    def fake_run(command, **kwargs):
        if failure == "timeout":
            raise subprocess.TimeoutExpired(command, kwargs["timeout"])
        if failure == "exit":
            return subprocess.CompletedProcess(command, 1, "", "probe failed")
        return subprocess.CompletedProcess(command, 0, "not json" if failure == "json" else "{}", "")

    monkeypatch.setattr("dash_app.compile_tab.build_selector.subprocess.run", fake_run)
    for profile, info in inspect_jax_runtime_profiles(tmp_path).items():
        assert info["status"] == "unknown"
        assert info["selectable"] is False
        assert info["reason"]
        devices = runner_selector.runner_options({}, {}, {}, {profile: info})["devices"]
        assert not devices[0]["available"]
        assert info["reason"] in devices[0]["reason"]


def test_metal_preallocation_is_disabled():
    info = {"gpu": {"status": "setup_required", "selectable": True,
                    "runtime": {"accelerator": "metal"}}}
    assert not callbacks.jax_preallocation_available(info, "gpu", "")
