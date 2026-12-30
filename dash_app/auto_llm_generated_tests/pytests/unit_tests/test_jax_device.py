"""GPU choice stays physical, explicit and isolated across dashboard jobs."""

import json
import subprocess
from types import SimpleNamespace

import pytest
from dash_app.compile_tab import callbacks, build_selector, runner_selector
from clubb_jax.run_jax import runtime_selection
from dash_app.services.models import ScmRunBatchRequest
from dash_app.shared import actions


GPU_A = "GPU-aaaaaaaa-1111-2222-3333-000000000001"
GPU_B = "GPU-bbbbbbbb-1111-2222-3333-000000000002"


def gpu_settings(uuid=GPU_B):
    return {"implementation": "jax", "jax_profile": "gpu", "jax_gpu": uuid}


def inventory():
    return {"gpu": {"status": "ready", "selectable": True, "hardware": {"gpus": [
        {"index": 0, "uuid": GPU_A, "name": "Test GPU A", "memory_mib": 8192},
        {"index": 1, "uuid": GPU_B, "name": "Test GPU B", "memory_mib": 16384},
    ]}}}


def test_cpu_launch_ignores_remembered_gpu(monkeypatch):
    monkeypatch.setattr(build_selector, "build_implementation_capability", lambda *args, **kwargs: (True, ""))
    cpu = build_selector.selected_launch_target("jax", jax_profile="cpu", jax_gpu=GPU_B)
    gpu = build_selector.selected_launch_target("jax", jax_profile="gpu", jax_gpu=GPU_B)
    assert "jax_gpu" not in cpu
    assert gpu["jax_gpu"] == GPU_B


def test_device_choices_display_physical_indices_and_store_uuids():
    devices = runner_selector.runner_options({}, {}, {}, inventory())["devices"]
    assert [d["id"] for d in devices] == ["gpu", GPU_A, GPU_B]
    assert devices[1]["label"] == "GPU 0 · Test GPU A"
    assert devices[2]["label"] == "GPU 1 · Test GPU B"


def test_incompatible_gpu_does_not_disable_other_gpu_tile(monkeypatch):
    from clubb_jax.backends import cuda
    info = inventory()
    info["gpu"]["runtime"] = {"accelerator": "cuda13", "environment_ready": True}
    info["gpu"].update(status="unavailable", selectable=False, reason="Test incompatibility")
    monkeypatch.setattr(cuda, "compatibility", lambda devices, _: (
        (True, "") if devices[0]["uuid"] == GPU_B else (False, "Test incompatibility")
    ))
    _, first, second = runner_selector.runner_options({}, {}, {}, info)["devices"]
    assert not first["available"] and first["reason"] == "Test incompatibility"
    assert second["available"]


def test_preflight_uses_same_uuid_as_launch_without_changing_cpu(tmp_path, monkeypatch):
    wrapper = tmp_path / "clubb_jax" / "run_jax.py"
    wrapper.parent.mkdir()
    wrapper.touch(mode=0o755)
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0")
    seen = {}

    def inspect(command, **kwargs):
        selection = runtime_selection(command[1].split("=", 1)[1])
        profile = selection["profile"]
        seen[profile] = selection["device"]
        return subprocess.CompletedProcess(command, 0, json.dumps({
            "schema_version": 1, "profile": profile, "status": "ready", "selectable": True,
        }), "")

    monkeypatch.setattr(build_selector.subprocess, "run", inspect)
    build_selector.inspect_jax_runtime_profiles(tmp_path, jax_gpu=GPU_B)
    assert seen == {"cpu": "", "gpu": GPU_B}


def test_batch_children_and_provenance_retain_device(cuda_backend):
    request = ScmRunBatchRequest(request_id="test-gpu-batch", cases=["arm", "bomex"], **gpu_settings())
    child = actions._batch_child_request(request, {"job_id": "batch"}, "arm")
    assert child.jax_gpu == GPU_B
    assert actions._normalize_dashboard_cli_options(gpu_settings())["jax_gpu"] == GPU_B
    assert actions._scm_build_identity(gpu_settings())["environment"]["CUDA_VISIBLE_DEVICES"] == GPU_B


@pytest.mark.parametrize("prealloc", [False, True])
def test_run_process_receives_uuid(monkeypatch, tmp_path, prealloc):
    from dash_app.run_tab import runtime

    captured = {}
    def launch(command, **kwargs):
        captured.update(kwargs, command=command)
        assert any(arg.startswith("-jax=gpu,") for arg in command)
        return SimpleNamespace(pid=123)

    monkeypatch.setattr(runtime, "write_temp_settings", lambda *args: None)
    monkeypatch.setattr(runtime, "run_child_env", lambda: {"CUDA_VISIBLE_DEVICES": "0", "XLA_PYTHON_CLIENT_PREALLOCATE": "true"})
    monkeypatch.setattr(runtime, "mark_case_started", lambda proc: None)
    monkeypatch.setattr(runtime.subprocess, "Popen", launch)
    monkeypatch.setattr(runtime.tempfile, "NamedTemporaryFile", lambda **kwargs: (tmp_path / "run.log").open("w"))
    runtime.start_case_process("arm", "none", {}, {**gpu_settings(), "jax_xla_prealloc": prealloc})
    assert captured["env"]["CUDA_VISIBLE_DEVICES"] == "0"
    assert captured["env"]["XLA_PYTHON_CLIENT_PREALLOCATE"] == "true"
    assert f"-jax=gpu,device={GPU_B},prealloc_gpu_mem={str(prealloc).lower()}" in captured["command"]


@pytest.mark.parametrize("prealloc", [False, True])
def test_profile_process_and_preview_receive_uuid(monkeypatch, tmp_path, prealloc):
    from dash_app.profile_tab import runtime
    from dash_app.auto_llm_generated_tests.pytests.unit_tests.test_profile_tab import settings

    selected = {**settings(tmp_path), **gpu_settings(), "jax_xla_prealloc": prealloc}
    captured = {}
    def launch(command, **kwargs):
        captured.update(kwargs, command=command)
        assert any(arg.startswith("-jax=gpu,") for arg in command)
        return SimpleNamespace(pid=123)

    monkeypatch.setattr(runtime.subprocess, "Popen", launch)
    monkeypatch.setattr(runtime, "_process_started_at", lambda pid: 0)
    monkeypatch.setattr(runtime, "PROFILE_PROCESSES", {})
    monkeypatch.setattr(runtime.tempfile, "NamedTemporaryFile", lambda **kwargs: (tmp_path / "profile.log").open("wb"))
    job = runtime.start_profile_process(selected)
    assert "env" not in captured
    assert f"-jax=gpu,device={GPU_B},prealloc_gpu_mem={str(prealloc).lower()}" in captured["command"]
    assert job["settings"]["jax_gpu"] == GPU_B
    assert f"-jax=gpu,device={GPU_B},prealloc_gpu_mem={str(prealloc).lower()}" in job["command_display"]
    assert job["command_display"] == runtime.profile_command_display(selected)


@pytest.mark.parametrize("profile,status,selectable,selected_gpu,enabled", [
    ("gpu", "ready", True, GPU_B, True),
    ("gpu", "setup_required", True, GPU_B, True),
    ("cpu", "ready", True, GPU_B, False),
    ("gpu", "unavailable", False, GPU_B, False),
    ("gpu", "checking", True, GPU_B, False),
    ("gpu", "ready", True, GPU_A, False),
    ("gpu", "ready", True, None, False),
])
def test_preallocation_checkbox_requires_compatible_selected_gpu(profile, status, selectable, selected_gpu, enabled):
    info = inventory()
    info["gpu"].update(status=status, selectable=selectable)
    info["gpu"]["hardware"]["selected_gpu"] = {"uuid": selected_gpu}
    assert callbacks.jax_preallocation_available(info, profile, GPU_B) is enabled


def test_preallocation_is_validated_and_frozen_in_batch_children(cuda_backend):
    selected = {**gpu_settings(), "jax_xla_prealloc": False}
    request = ScmRunBatchRequest(request_id="test-prealloc", cases=["arm"], **selected)
    assert actions._batch_child_request(request, {"job_id": "batch"}, "arm").jax_xla_prealloc is False
    assert actions._normalize_dashboard_cli_options(selected)["jax_xla_prealloc"] is False
    assert actions._scm_build_identity(selected)["environment"]["XLA_PYTHON_CLIENT_PREALLOCATE"] == "false"
    with pytest.raises(ValueError):
        actions._normalize_dashboard_cli_options({**selected, "jax_xla_prealloc": "false"})
    cpu = build_selector.selected_launch_target("jax", jax_profile="cpu", jax_xla_prealloc=True)
    assert "jax_xla_prealloc" not in cpu

def test_metal_does_not_accept_an_explicit_cuda_uuid(monkeypatch):
    from clubb_jax import backends
    from clubb_jax.backends.common import LauncherError
    monkeypatch.setattr(backends, "native_gpu_accelerator", lambda: "metal")
    with pytest.raises(LauncherError, match="requires the CUDA GPU backend"):
        actions._scm_build_identity(gpu_settings())
