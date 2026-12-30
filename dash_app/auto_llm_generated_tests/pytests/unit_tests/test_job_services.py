"""Focused regression tests for local job service primitives."""

import json
import multiprocessing
import shutil
import stat
import threading
import time
from pathlib import Path

import pytest
from pydantic import ValidationError

from dash_app.services.jobs import ArtifactStore, JobStore, SubmissionConflict
from dash_app.services.models import ScmRunBatchRequest, ScmRunRequest, TuneRequest
from dash_app.services import profiles as profile_service
from dash_app.shared.runtime import atomic_write_json, private_runtime_dir, restrict_existing


@pytest.fixture(autouse=True)
def isolate_broker_activity(tmp_path, monkeypatch):
    """Keep service tests from publishing fake jobs to a live dashboard."""
    from dash_app.shared import activity

    monkeypatch.setattr(activity, "ACTIVITY_PATH", tmp_path / "activity.json")
    monkeypatch.setattr(activity, "LOCK_PATH", tmp_path / "activity.lock")
    activity.reset_activity()


def test_jax_build_identity_tracks_repository_runtime_not_fortran_install(tmp_path, monkeypatch):
    import platform

    from dash_app.shared import actions

    jax_root = tmp_path / "clubb_jax"
    (jax_root / "src").mkdir(parents=True)
    wrapper = jax_root / "run_jax.py"
    driver = jax_root / "src" / "clubb_standalone.py"
    requirements = jax_root / "backends" / (
        "requirements-metal.txt"
        if platform.system() == "Darwin"
        else "requirements-cuda13.txt"
    )
    wrapper.write_text("#!/usr/bin/env bash\n", encoding="utf-8")
    driver.write_text("def main(): pass\n", encoding="utf-8")
    requirements.parent.mkdir()
    requirements.write_text("jax GPU requirements\n", encoding="utf-8")
    monkeypatch.setattr(actions, "REPO_ROOT", tmp_path)
    monkeypatch.setenv("CLUBB_JAX_ACCELERATOR", "cpu")
    monkeypatch.setenv("CLUBB_JAX_PRECISION", "single")

    identity = actions._scm_build_identity(
        {
            "implementation": "jax",
            "jax_profile": "gpu",
            "install_dir": str(tmp_path / "install" / "selected"),
        }
    )

    assert identity["implementation"] == "jax"
    assert identity["runtime"] == "repository-managed"
    assert identity["install_directory"] is None
    assert identity["executable"]["path"] == str(wrapper)
    assert identity["driver"]["path"] == str(driver)
    assert identity["requirements"]["path"] == str(requirements)
    assert identity["precision"] == "single"
    assert identity["profile"] == "gpu"
    assert identity["accelerator"] == (
        "metal" if platform.system() == "Darwin" else "cuda13"
    )
    assert identity["driver"]["sha256"]


def _concurrent_job_submit(path, start, results):
    """Process target used to prove the persistent request lock, not threads."""
    store = JobStore(Path(path))
    start.wait(5)
    record, created = store.submit("scm", "concurrent-request-123", {"case": "arm"})
    results.put((record["job_id"], created))


def test_job_request_id_is_idempotent_and_conflicts(tmp_path):
    store = JobStore(tmp_path / "jobs.json")
    first, created = store.submit("scm", "request-123", {"case": "arm"})
    again, repeated = store.submit("scm", "request-123", {"case": "arm"})

    assert created is True
    assert repeated is False
    assert again["job_id"] == first["job_id"]
    with pytest.raises(SubmissionConflict):
        store.submit("scm", "request-123", {"case": "bomex"})


def test_job_request_id_lock_serializes_independent_processes(tmp_path):
    # CPython 3.14 defaults to forkserver here, but the test sandbox forbids
    # binding its private Unix socket.  The lock behavior itself is POSIX
    # process-level, so an explicit fork context tests the relevant boundary.
    context = multiprocessing.get_context("fork")
    start = context.Event()
    results = context.Queue()
    workers = [
        context.Process(target=_concurrent_job_submit, args=(str(tmp_path / "jobs.json"), start, results))
        for _ in range(2)
    ]
    for worker in workers:
        worker.start()
    start.set()
    received = [results.get(timeout=5) for _ in workers]
    for worker in workers:
        worker.join(timeout=5)
        assert worker.exitcode == 0
    assert {job_id for job_id, _created in received}
    assert len({job_id for job_id, _created in received}) == 1
    assert sum(created for _job_id, created in received) == 1


def test_strict_public_scm_request_rejects_paths_and_unknown_fields():
    with pytest.raises(ValidationError):
        ScmRunRequest(request_id="request-123", case="arm", stats_file="../../secret")
    with pytest.raises(ValidationError):
        ScmRunRequest(request_id="request-123", case="arm", unexpected=True)
    with pytest.raises(ValidationError):
        ScmRunRequest(
            request_id="request-123",
            case="arm",
            run_options={"max_iters": 0},
        )
    with pytest.raises(ValidationError):
        ScmRunRequest(
            request_id="request-123",
            case="arm",
            implementation="numpy",
        )
    with pytest.raises(ValidationError):
        ScmRunRequest(
            request_id="request-123",
            case="arm",
            implementation="jax",
            jax_profile="tpu",
        )


def test_strict_public_scm_batch_request_rejects_duplicate_cases_and_paths():
    with pytest.raises(ValidationError):
        ScmRunBatchRequest(request_id="batch-request-123", cases=["arm", "arm"])
    with pytest.raises(ValidationError):
        ScmRunBatchRequest(request_id="batch-request-123", cases=["arm"], stats_file="../secret")


def test_batch_output_dir_stays_below_repository_output_root(tmp_path, monkeypatch):
    from dash_app.shared import actions

    monkeypatch.setattr(actions, "REPO_ROOT", tmp_path)

    assert actions._resolve_batch_output_dir("dash_default") == tmp_path / "output" / "dash_default"
    assert actions._resolve_batch_output_dir("output/nested/run") == tmp_path / "output" / "nested" / "run"
    with pytest.raises(ValueError, match="inside the repository output"):
        actions._resolve_batch_output_dir("../outside")
    with pytest.raises(ValueError, match="inside the repository output"):
        actions._resolve_batch_output_dir(str(tmp_path / "outside"))


@pytest.mark.parametrize("profile,gpu,prealloc", [("cpu", "", None),
    ("gpu", "GPU-aaaaaaaa-1111-2222-3333-000000000001", False),
    ("gpu", "GPU-aaaaaaaa-1111-2222-3333-000000000001", True)])
def test_scm_batch_submission_uses_one_flat_output_and_is_idempotent(tmp_path, monkeypatch, profile, gpu, prealloc, cuda_backend):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    calls = []

    def fake_launch(case, stats, config, overrides, cli_options, *, job_id, run_id, batch_job_id):
        assert (tmp_path / "agent_artifacts" / job_id / "manifest.json").is_file()
        assert cli_options["implementation"] == "jax"
        assert cli_options["jax_profile"] == profile
        assert cli_options["jax_gpu"] == gpu
        assert cli_options["jax_xla_prealloc"] is prealloc
        output_dir = cli_options["out_dir"]
        Path(output_dir, f"{case}_stats.nc").write_bytes(b"CDF\x01batch-run")
        calls.append((case, output_dir, job_id, run_id, batch_job_id))
        return {
            "status": "started",
            "case": case,
            "log": str(tmp_path / f"{case}.log"),
            "output_directory": output_dir,
            "proc_data": {"pid": 100 + len(calls), "log": str(tmp_path / f"{case}.log")},
        }

    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output" / "dashboard_runs")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    monkeypatch.setattr(actions, "_launch_scm_process", fake_launch)
    monkeypatch.setattr(actions, "_background", lambda *_args: None)
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"runs": {}})
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)

    request = ScmRunBatchRequest(
        request_id="batch-request-123",
        cases=["arm", "bomex"],
        implementation="jax",
        jax_profile=profile,
        jax_gpu=gpu,
        jax_xla_prealloc=prealloc,
        max_workers=2,
    )
    first = actions.submit_scm_batch(request)
    assert calls == []
    actions._start_queued_scm_batch_children(first["job_id"])
    retry = actions.submit_scm_batch(request)

    assert first["status"] == "queued"
    assert retry["status"] == "existing"
    assert len(calls) == 2
    assert len({path for _case, path, _job, _run, _handoff in calls}) == 1
    assert all(batch_job_id == first["job_id"] for *_rest, batch_job_id in calls)
    output_directory = Path(calls[0][1])
    assert output_directory == tmp_path / "output" / "dashboard_runs" / first["batch_id"]
    assert not (output_directory / "arm").is_dir()
    assert {path.name for path in output_directory.glob("*_stats.nc")} == {"arm_stats.nc", "bomex_stats.nc"}
    assert not (output_directory / "batch_manifest.json").exists()
    manifest = artifacts.get_manifest(first["job_id"])
    assert manifest["batch_id"] == first["batch_id"]
    assert manifest["job"]["build_identity"]["implementation"] == "jax"
    assert manifest["job"]["build_identity"]["install_directory"] is None
    assert first["accepted_cases"] == ["arm", "bomex"]
    assert first["skipped_cases"] == []
    with pytest.raises(ValidationError):
        TuneRequest(
            request_id="request-123",
            cases=[{"case_name": "arm", "unrecognized": True}],
            parameter_ranges=[{"name": "c_K10", "min": 0.0, "max": 1.0}],
        )


def test_native_scm_batch_honors_selected_output_directory(tmp_path, monkeypatch):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    selected_output = tmp_path / "output" / "dash_default"
    calls = []

    def fake_launch(case, stats, config, overrides, cli_options, *, job_id, run_id, batch_job_id):
        calls.append((case, stats, config, overrides, cli_options, job_id, run_id))
        Path(cli_options["out_dir"]).mkdir(parents=True, exist_ok=True)
        Path(cli_options["out_dir"], f"{case}_stats.nc").write_bytes(b"CDF\x01native-run")
        return {
            "status": "started",
            "case": case,
            "output_directory": cli_options["out_dir"],
            "proc_data": {"pid": 100 + len(calls), "log": str(tmp_path / f"{case}.log")},
        }

    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    monkeypatch.setattr(actions, "resolve_output_dir", lambda value: tmp_path / "output" / str(value))
    monkeypatch.setattr(actions, "_launch_scm_process", fake_launch)
    monkeypatch.setattr(actions, "_background", lambda *_args: None)
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"runs": {}})
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)

    request = ScmRunBatchRequest(request_id="native-output-request", cases=["arm"], max_workers=1)
    result = actions.submit_scm_batch(
        request,
        native_overrides={},
        native_cli_options={"out_dir": "dash_default"},
    )
    assert calls == []
    actions._start_queued_scm_batch_children(result["job_id"])

    assert result["status"] == "queued"
    assert calls[0][4]["out_dir"] == str(selected_output)
    assert Path(result["output_directory"]) == selected_output
    assert (selected_output / "arm_stats.nc").is_file()
    assert not (selected_output / "batch_manifest.json").exists()


def test_fast_scm_completion_cannot_be_overwritten_as_running(tmp_path, monkeypatch):
    from dash_app.shared import actions

    class FinishedProcess:
        def poll(self):
            return 0

    store = JobStore(tmp_path / "jobs.json")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(
        actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "agent_artifacts")
    )
    monkeypatch.setattr(
        actions, "_public_scm_output_root", lambda: tmp_path / "output"
    )
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)
    monkeypatch.setattr(
        actions,
        "_launch_scm_process",
        lambda *_args, **_kwargs: {
            "status": "started",
            "proc_data": {
                "pid": 123,
                "log": str(tmp_path / "fast.log"),
                "temp_files": [],
            },
        },
    )
    monkeypatch.setattr(actions, "get_proc", lambda _pid: FinishedProcess())
    monkeypatch.setattr(actions, "_background", lambda target, *args: target(*args))

    batch = actions.submit_scm_batch(
        ScmRunBatchRequest(
            request_id="fast-batch",
            cases=["arm"],
            max_workers=1,
        )
    )
    actions._start_queued_scm_batch_children(batch["job_id"])

    assert store.get(batch["children"][0]["job_id"])["state"] == "finished"
    assert store.get(batch["job_id"])["state"] == "finished"


def test_scm_batch_honors_requested_output_directory(tmp_path, monkeypatch):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    selected_output = tmp_path / "output" / "batch_named"

    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    monkeypatch.setattr(actions, "_resolve_batch_output_dir", lambda value: selected_output)
    monkeypatch.setattr(actions, "_start_queued_scm_batch_children", lambda _job_id: None)
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)

    request = ScmRunBatchRequest(
        request_id="batch-output-request",
        cases=["arm", "bomex"],
        out_dir="batch_named",
    )
    result = actions.submit_scm_batch(request)

    assert result["status"] == "queued"
    assert Path(result["output_directory"]) == selected_output
    assert not (selected_output / "batch_manifest.json").exists()


def test_scm_batch_cancel_stops_active_children_and_cancels_the_whole_queue(tmp_path, monkeypatch):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    stopped = []
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output")
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)
    monkeypatch.setattr(
        actions,
        "_signal_scm_record",
        lambda record: stopped.append(
            str((record.get("request") or {}).get("case") or "")
        )
        or {"status": "stop_requested"},
    )

    batch = actions.submit_scm_batch(
        ScmRunBatchRequest(request_id="cancel-whole-batch", cases=["arm", "bomex"], max_workers=1)
    )
    first, second = batch["children"]
    store.update(
        first["job_id"],
        state="running",
        runtime={"proc_data": {"pid": 123}},
    )

    cancelled = actions.cancel_scm_batch(batch["job_id"])

    assert cancelled["state"] == "stopping"
    assert cancelled["cancellation_requested"] is True
    assert stopped == ["arm"]
    assert store.get(first["job_id"])["state"] == "stopping"
    assert store.get(second["job_id"])["state"] == "cancelled"


def test_scm_batch_cancel_finalizes_a_stale_active_child(tmp_path, monkeypatch):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(
        actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "agent_artifacts")
    )
    monkeypatch.setattr(
        actions, "_public_scm_output_root", lambda: tmp_path / "output"
    )
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _job_id: None)
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"runs": {}})

    batch = actions.submit_scm_batch(
        ScmRunBatchRequest(request_id="cancel-stale-batch", cases=["arm"])
    )
    child_job_id = batch["children"][0]["job_id"]
    store.update(child_job_id, state="running")

    cancelled = actions.cancel_scm_batch(batch["job_id"])

    assert cancelled["state"] == "cancelled"
    assert store.get(child_job_id)["state"] == "cancelled"


def test_scm_rejects_a_config_not_exposed_by_the_dashboard():
    from dash_app.shared import actions

    with pytest.raises(ValueError, match="unknown tunable configuration"):
        actions._canonical_scm_batch_request(ScmRunBatchRequest(
            request_id="bad-config", cases=["arm"], config="not_a_checked_in_config"
        ))


def test_run_options_are_normalized_for_the_native_process():
    from dash_app.shared import actions

    assert actions._normalize_dashboard_cli_options(
        {"max_iters": 2, "dt_main": 30.0, "tout": 60.0},
    ) == {"max_iters": "2", "dt_main": "30.0", "tout": "60.0"}


def test_batch_requests_apply_settings_consequences():
    """Batch submissions must apply the same implications as the form."""
    from dash_app.shared import actions

    scm, scm_resolution = actions._canonical_scm_request(
        ScmRunRequest(
            request_id="typed-scm-settings-123",
            case="arm",
            overrides={"iiPDF_type": 1, "l_predict_upwp_vpwp": True},
        )
    )
    assert scm.overrides["l_predict_upwp_vpwp"] is True
    assert scm_resolution["parameter_states"]["C_uu_shr"]["state"] == "active"
    assert actions._typed_override_text(scm.overrides).count(",") >= 1



def test_tune_range_normalization_follows_selected_config(monkeypatch):
    from dash_app.shared import actions
    monkeypatch.setattr(actions, "load_tunable_names", lambda _config: ["C_uu_shr"])
    ranges = actions._normalize_tune_ranges(
        [{"name": "C_uu_shr", "min": 0.1, "max": 0.9}],
        "default",
    )

    assert ranges == [{"name": "C_uu_shr", "targets": ["C_uu_shr"], "min": 0.1, "max": 0.9}]


def test_private_runtime_json_and_artifact_manifest_are_bounded(tmp_path, monkeypatch):
    runtime = private_runtime_dir(tmp_path)
    assert stat.S_IMODE(runtime.stat().st_mode) == 0o700
    payload_path = runtime / "state.json"
    atomic_write_json(payload_path, {"ok": True})
    assert stat.S_IMODE(payload_path.stat().st_mode) == 0o600
    assert json.loads(payload_path.read_text()) == {"ok": True}
    legacy = tmp_path / "legacy.json"
    legacy.write_text("{}")
    legacy.chmod(0o644)
    restrict_existing(legacy)
    assert stat.S_IMODE(legacy.stat().st_mode) == 0o600

    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    manifest = artifacts.create_manifest("artifact_123", {"result": {"state": "finished"}})
    assert stat.S_IMODE((tmp_path / "agent_artifacts").stat().st_mode) == 0o700
    assert stat.S_IMODE(manifest.parent.stat().st_mode) == 0o700
    assert stat.S_IMODE(manifest.stat().st_mode) == 0o600
    assert artifacts.get_manifest("artifact_123")["result"]["state"] == "finished"
    with pytest.raises(FileExistsError):
        artifacts.create_manifest("artifact_123", {})
    assert manifest.is_file()


def test_artifact_retention_prunes_only_completed_manifest_bundles(tmp_path, monkeypatch):
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "1")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    artifacts.create_manifest("first", {"state": "finished"})
    artifacts.create_manifest("second", {"state": "finished"})
    assert not (tmp_path / "agent_artifacts" / "first").exists()
    assert (tmp_path / "agent_artifacts" / "second" / "manifest.json").is_file()


def test_concurrent_active_manifest_creation_serializes_retention_cleanup(
    tmp_path, monkeypatch
):
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "10")
    artifacts.create_manifest("old_first", {})
    artifacts.create_manifest("old_second", {})
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "1")

    delete_started = threading.Event()
    allow_delete = threading.Event()
    second_started = threading.Event()
    errors = []
    original_rmtree = shutil.rmtree

    def blocked_rmtree(path):
        if not delete_started.is_set():
            delete_started.set()
            assert allow_delete.wait(timeout=2)
        original_rmtree(path)

    def create(artifact_id, started=None):
        if started is not None:
            started.set()
        try:
            artifacts.create_manifest(artifact_id, {}, active=True)
        except Exception as exc:  # captured for the parent test thread
            errors.append(exc)

    monkeypatch.setattr(shutil, "rmtree", blocked_rmtree)
    first = threading.Thread(target=create, args=("active_first",))
    second = threading.Thread(
        target=create, args=("active_second", second_started)
    )
    first.start()
    assert delete_started.wait(timeout=1)
    second.start()
    assert second_started.wait(timeout=1)
    time.sleep(0.05)
    allow_delete.set()
    first.join(timeout=2)
    second.join(timeout=2)

    assert not first.is_alive()
    assert not second.is_alive()
    assert errors == []
    for artifact_id in ("active_first", "active_second"):
        bundle = tmp_path / "agent_artifacts" / artifact_id
        assert (bundle / "manifest.json").is_file()
        assert (bundle / ".active").is_file()


def test_artifact_prune_treats_an_already_removed_bundle_as_success(
    tmp_path, monkeypatch
):
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "10")
    artifacts.create_manifest("old", {})
    artifacts.create_manifest("latest", {})
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "1")
    original_rmtree = shutil.rmtree

    def remove_then_report_missing(path):
        original_rmtree(path)
        raise FileNotFoundError(path)

    monkeypatch.setattr(shutil, "rmtree", remove_then_report_missing)

    assert artifacts.prune() == ["old"]
    assert not (tmp_path / "agent_artifacts" / "old").exists()


def test_active_artifact_bundle_survives_retention_until_released(tmp_path, monkeypatch):
    monkeypatch.setenv("CLUBB_AGENT_ARTIFACT_RETENTION_COUNT", "1")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    artifacts.create_manifest("active", {"state": "running"})
    artifacts.activate("active")
    artifacts.create_manifest("completed", {"state": "finished"})
    artifacts.create_manifest("latest", {"state": "finished"})

    assert (tmp_path / "agent_artifacts" / "active" / ".active").is_file()
    assert (tmp_path / "agent_artifacts" / "active" / "manifest.json").is_file()
    assert not (tmp_path / "agent_artifacts" / "completed").exists()
    assert (tmp_path / "agent_artifacts" / "latest").is_dir()

    artifacts.release("active")
    artifacts.prune()
    assert not (tmp_path / "agent_artifacts" / "active").exists()


def test_artifact_root_is_recreated_after_disposable_cleanup(tmp_path):
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    artifacts.create_manifest("first", {})
    import shutil

    shutil.rmtree(tmp_path / "agent_artifacts")
    manifest = artifacts.create_manifest("second", {})
    assert manifest.is_file()
    assert artifacts.get_manifest("second")["lifecycle"]["storage"] == "ephemeral_staging"


def test_typed_scm_submission_isolated_and_retries_without_relaunch(tmp_path, monkeypatch):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    calls = []

    def fake_launch(case, stats, config, overrides, cli_options, *, job_id, run_id, batch_job_id):
        assert (tmp_path / "agent_artifacts" / job_id / "manifest.json").is_file()
        output_dir = cli_options["out_dir"]
        Path(output_dir, f"{case}_stats.nc").write_bytes(b"CDF\x01public-run")
        calls.append((case, output_dir, job_id, batch_job_id))
        return {"status": "started", "case": case, "log": str(tmp_path / "run.log"), "output_directory": output_dir}

    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output" / "dashboard_runs")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    monkeypatch.setattr(actions, "_launch_scm_process", fake_launch)
    monkeypatch.setattr(actions, "_background", lambda *_args: None)
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"runs": {}})
    request = ScmRunBatchRequest(request_id="request-typed-scm", cases=["arm"])
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _id: None)
    batch = actions.submit_scm_batch(request)
    first = actions._start_queued_scm_batch_children(batch["job_id"])["children"][0]
    retry = actions.submit_scm_batch(request)

    assert batch["status"] == "queued"
    assert retry["status"] == "existing"
    assert len(calls) == 1
    batch_directory = Path(calls[0][1])
    assert batch_directory.name == batch["batch_id"]
    assert batch_directory.parent == tmp_path / "output" / "dashboard_runs"
    manifest = json.loads((tmp_path / "agent_artifacts" / first["job_id"] / "manifest.json").read_text())
    assert manifest["run_id"] == first["run_id"]
    assert manifest["inputs"]["case_setup"]["sha256"]
    assert manifest["execution"]["build_identity"]["precision"] == "double"
    assert manifest["execution"]["state"] == "planned"
    assert manifest["service"]["version"] == 3
    assert manifest["output_checksums"]["state"] == "pending"
    assert (tmp_path / "agent_artifacts" / first["job_id"] / "submission_result.json").is_file()
    assert not (batch_directory / "batch_manifest.json").exists()
    assert "batch_manifest_path" not in first
    discovered = profile_service.discover_output_directories(
        tmp_path / "output", selected_dirs=[calls[0][1]]
    )
    assert [item["path"] for item in discovered] == [calls[0][1]]


def test_same_case_submissions_get_distinct_durable_batch_roots(tmp_path, monkeypatch):
    from dash_app.shared import actions

    calls = []
    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output" / "dashboard_runs")
    store = JobStore(tmp_path / "jobs.json")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "agent_artifacts"))
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"runs": {}})
    monkeypatch.setattr(
        actions,
        "_launch_scm_process",
        lambda _case, _stats, _config, _overrides, cli_options, *, job_id, run_id, batch_job_id: calls.append((job_id, cli_options["out_dir"])) or {"status": "started", "output_directory": cli_options["out_dir"]},
    )
    monkeypatch.setattr(actions, "_background", lambda *_args: None)
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _id: None)

    def launch(request_id):
        batch = actions.submit_scm_batch(ScmRunBatchRequest(request_id=request_id, cases=["arm"]))
        return actions._start_queued_scm_batch_children(batch["job_id"])["children"][0]

    first = launch("case-isolation-one")
    store.update(first["job_id"], state="finished")
    second = launch("case-isolation-two")
    assert first["run_id"] != second["run_id"]
    assert calls[0][1] != calls[1][1]
    assert all(Path(path).name.startswith("batch_") for _job_id, path in calls)
    assert all(Path(path).parent == tmp_path / "output" / "dashboard_runs" for _job_id, path in calls)


def test_typed_scm_submission_respects_global_run_concurrency(monkeypatch, tmp_path):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    active, _ = store.submit("scm", "active-bomex", {"case": "bomex"})
    store.update(active["job_id"], state="running", runtime={"proc_data": {"pid": 1001}})
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "MAX_RUN_PROCS", 1)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "artifacts"))
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _id: None)
    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output")
    result = actions.submit_scm_batch(ScmRunBatchRequest(request_id="request-cap-123", cases=["arm"]))
    refreshed = actions._start_queued_scm_batch_children(result["job_id"])
    assert refreshed["state"] == "queued"


def test_scm_concurrency_counts_only_broker_owned_processes(monkeypatch, tmp_path):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    for case, pid in (("arm", 1001), ("bomex", 1002)):
        active, _ = store.submit("scm", f"active-{case}", {"case": case})
        store.update(active["job_id"], state="running", runtime={"proc_data": {"pid": pid}})
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "MAX_RUN_PROCS", 2)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "artifacts"))
    monkeypatch.setattr(actions, "_ensure_scm_batch_watcher", lambda _id: None)
    monkeypatch.setattr(actions, "_public_scm_output_root", lambda: tmp_path / "output")
    result = actions.submit_scm_batch(ScmRunBatchRequest(request_id="request-cap-union-123", cases=["rico"]))
    refreshed = actions._start_queued_scm_batch_children(result["job_id"])
    assert refreshed["state"] == "queued"


def test_process_launch_and_rebuild_use_the_durable_broker_lifecycle(tmp_path, monkeypatch):
    """Every native child is recorded by the broker that owns its process."""
    from dash_app.shared import actions

    events = []
    broker_compile = []
    watched = []
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"compile": None, "runs": {}})
    monkeypatch.setattr(actions, "publish_event", lambda *args, **kwargs: events.append((args, kwargs)) or {"id": 1})
    monkeypatch.setattr(actions, "set_broker_job", lambda kind, payload: broker_compile.append((kind, payload)))
    monkeypatch.setattr(actions, "_JOB_STORE", JobStore(tmp_path / "jobs.json"))
    monkeypatch.setattr(actions, "_background", lambda target, *args: watched.append((target.__name__, args)))
    monkeypatch.setattr(
        actions,
        "start_rebuild_job",
        lambda builds, discovery, label: {"pid": 91, "log": "/tmp/rebuild.log", "command": f"rebuild {label}", "status": "running"},
    )
    rebuild = actions.launch_rebuild_request([{"path": "/tmp/build", "name": "debug"}], {}, "debug")
    assert rebuild["status"] == "started"
    assert broker_compile[-1][0] == "compile"
    assert broker_compile[-1][1]["operation"] == "rebuild"
    assert events[-1][0][0] == "compile"
    assert "action" not in events[-1][1]

    monkeypatch.setattr(
        actions,
        "start_case_process",
        lambda *_args: {"pid": 92, "log": "/tmp/run.log", "start_time": 0.0, "temp_files": []},
    )
    launched = actions._launch_scm_process(
        "arm",
        "standard",
        "default",
        {"flags": {"l_test": ".true."}, "tunable": {}, "silhs": {}},
        {"max_iters": "2", "extra_args": ["-override", "iiPDF_type=1"]},
        job_id="scm-child",
        run_id="run-child",
        batch_job_id="scm-batch",
    )
    assert launched["proc_data"]["pid"] == 92
    assert launched["case"] == "arm"
    assert {name for name, _args in watched} == {"_watch_compile"}


def test_broker_domain_dispatch_revalidates_batch_requests(monkeypatch):
    from dash_app.shared import actions

    captured = {}

    def fake_submit(request, **kwargs):
        captured["request"] = request
        captured["kwargs"] = kwargs
        return {"status": "queued"}

    monkeypatch.setattr(actions, "submit_scm_batch", fake_submit)
    result = actions.dispatch(
        "domain_submit_scm_batch",
        {
            "request": {
                "request_id": "batch-dispatch-123",
                "cases": ["arm", "bomex"],
            }
        },
    )
    assert result["status"] == "queued"
    assert isinstance(captured["request"], ScmRunBatchRequest)
    assert captured["request"].cases == ["arm", "bomex"]
    assert captured["kwargs"] == {
        "native_overrides": None,
        "native_cli_options": None,
        "origin": "unknown",
    }
    with pytest.raises(ValidationError):
        actions.dispatch(
            "domain_submit_scm_batch",
            {"request": {"request_id": "batch-dispatch-123", "cases": ["arm", "arm"]}},
        )


def test_scm_recovery_restarts_monitoring_from_durable_broker_state(tmp_path, monkeypatch):
    from dash_app.shared import actions

    launched = []
    store = JobStore(tmp_path / "jobs.json")
    record, _ = store.submit("scm", "recover-arm", {"case": "arm"})
    store.update(
        record["job_id"],
        state="running",
        runtime={"proc_data": {"pid": 1234, "log": "/tmp/arm.log"}},
    )
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_pid_is_alive", lambda pid: pid == 1234)
    monkeypatch.setattr(actions, "_background", lambda target, *args: launched.append((target, args)))
    monkeypatch.setattr(actions, "publish_event", lambda *args, **kwargs: None)

    recovered = actions.recover_active_runs_from_state()

    assert recovered == [{"case": "arm", "pid": 1234, "job_id": record["job_id"]}]
    assert launched[0][0] is actions._watch_run


def test_scm_recovery_seals_a_dead_record_instead_of_leaving_it_running(monkeypatch, tmp_path):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    record, _created = store.submit(
        "scm",
        "dead-recovery-123",
        {"case": "arm"},
    )
    artifacts = ArtifactStore(tmp_path / "agent_artifacts")
    artifacts.create_manifest(record["job_id"], {"job_id": record["job_id"]})
    artifacts.activate(record["job_id"])
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", artifacts)
    store.update(
        record["job_id"],
        state="running",
        runtime={"proc_data": {"pid": 1234}},
    )
    monkeypatch.setattr(actions, "_pid_is_alive", lambda _pid: False)

    assert actions.recover_active_runs_from_state() == []
    assert store.get(record["job_id"])["error"]["code"] == "SCM_RECOVERY_EXIT_UNKNOWN"
    assert not (artifacts.bundle_dir(record["job_id"]) / ".active").exists()


def test_scm_watcher_keeps_log_progress_out_of_global_activity(monkeypatch, tmp_path):
    """Raw SCM output remains available to Run, not global activity history."""
    from dash_app.shared import actions

    events = []

    class FinishedProcess:
        def poll(self):
            return 0

    monkeypatch.setattr(actions, "get_proc", lambda _pid: FinishedProcess())
    monkeypatch.setattr(actions, "record_case_finish", lambda *_args: None)
    monkeypatch.setattr(actions, "cleanup_temp_files", lambda *_args: None)
    monkeypatch.setattr(actions, "publish_event", lambda *_args, **_kwargs: events.append(_args))

    actions._watch_run("arm", {"pid": 123, "log": str(tmp_path / "arm.log"), "temp_files": []})

    assert [event[1] for event in events] == ["arm finished"]


def test_scm_watcher_records_an_explicit_stop_as_cancelled(monkeypatch, tmp_path):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    record, _created = store.submit("scm", "cancelled-scm-123", {"case": "arm"})

    class StoppedProcess:
        def poll(self):
            return -15

    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "artifacts"))
    store.update(record["job_id"], state="stopping")
    monkeypatch.setattr(actions, "get_proc", lambda _pid: StoppedProcess())
    monkeypatch.setattr(actions, "record_case_finish", lambda *_args: None)
    monkeypatch.setattr(actions, "cleanup_temp_files", lambda *_args: None)
    monkeypatch.setattr(actions, "_write_run_result_summary", lambda *_args: None)
    monkeypatch.setattr(actions, "_read_log_tail", lambda *_args: "")
    monkeypatch.setattr(actions, "publish_event", lambda *_args, **_kwargs: None)

    actions._watch_run(
        "arm",
        {"pid": 123, "log": str(tmp_path / "arm.log"), "temp_files": []},
        record["job_id"],
    )

    assert store.get(record["job_id"])["state"] == "cancelled"


def test_compile_watcher_records_an_explicit_stop_as_cancelled(monkeypatch, tmp_path):
    from dash_app.shared import actions

    store = JobStore(tmp_path / "jobs.json")
    record, _created = store.submit("compile", "cancelled-compile-123", {"debug": True})
    broker_updates = []
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    monkeypatch.setattr(actions, "_ARTIFACT_STORE", ArtifactStore(tmp_path / "artifacts"))
    monkeypatch.setattr(actions, "broker_jobs", lambda: {"compile": {"state": "stopping"}})
    monkeypatch.setattr(actions, "read_compile_log_increment", lambda _path, _offset: ("", 0))
    monkeypatch.setattr(actions, "poll_compile_job", lambda _job: -15)
    monkeypatch.setattr(actions, "finish_compile_job", lambda job, _returncode: job)
    monkeypatch.setattr(actions, "_read_log_tail", lambda *_args: "")
    monkeypatch.setattr(actions, "update_broker_job", lambda kind, **values: broker_updates.append((kind, values)))
    monkeypatch.setattr(actions, "publish_event", lambda *_args, **_kwargs: None)

    actions._watch_compile({"log": str(tmp_path / "compile.log"), "command": "compile"}, record["job_id"])

    assert broker_updates[-1][1]["state"] == "stopped"
    assert store.get(record["job_id"])["state"] == "cancelled"
