import json
import stat
from pathlib import Path

from flask import Flask

from dash_app.shared import activity, broker, gateway
from dash_app.shared.provenance import runtime_source_fingerprint


def test_runtime_fingerprint_tracks_runtime_content_and_untracked_modules(tmp_path):
    runtime = tmp_path / "dash_app" / "shared"
    runtime.mkdir(parents=True)
    source = runtime / "runtime_module.py"
    source.write_text("VALUE = 1\n")
    first = runtime_source_fingerprint(tmp_path)

    source.write_text("VALUE = 2\n")
    second = runtime_source_fingerprint(tmp_path)
    assert second != first

    test_file = tmp_path / "dash_app" / "auto_llm_generated_tests" / "test_only.py"
    test_file.parent.mkdir()
    test_file.write_text("VALUE = 3\n")
    assert runtime_source_fingerprint(tmp_path) == second


def test_only_the_authenticated_dashboard_can_dispatch_actions(tmp_path, monkeypatch):
    monkeypatch.setattr(activity, "ACTIVITY_PATH", Path(tmp_path) / "activity.json")
    monkeypatch.setattr(activity, "LOCK_PATH", Path(tmp_path) / "activity.lock")
    monkeypatch.setattr(gateway, "CONNECTION_PATH", Path(tmp_path) / "connection.json")
    activity.reset_activity()
    server = Flask(__name__)
    gateway.configure_gateway(server, 24567)
    connection = json.loads(gateway.CONNECTION_PATH.read_text())
    assert stat.S_IMODE(gateway.CONNECTION_PATH.stat().st_mode) == 0o600
    headers = {"X-CLUBB-Dash-Token": connection["token"]}
    client = server.test_client()

    for path in ("connect", "actions", "heartbeat", "messages"):
        assert client.post("/api/agent-integration/" + path, headers=headers).status_code == 404
    assert client.get("/api/runtime/status").status_code == 403
    assert client.post("/api/runtime/actions", headers=headers).status_code == 403
    headers["X-CLUBB-Dash-Internal"] = "1"
    assert client.post("/api/runtime/actions", json=["bad"], headers=headers).status_code == 400
    assert client.post("/api/runtime/actions", json={"payload": "bad"}, headers=headers).status_code == 400
    for action in ("inspect_dashboard", "navigate_tab", "invoke_tab_operation", "plot_profiles"):
        response = client.post("/api/runtime/actions", json={"action": action}, headers=headers)
        assert response.status_code == 400
        assert response.json["error"]["code"] == "INVALID_REQUEST"


def test_gateway_status_exposes_broker_snapshot(tmp_path, monkeypatch):
    monkeypatch.setattr(activity, "ACTIVITY_PATH", Path(tmp_path) / "activity.json")
    monkeypatch.setattr(activity, "LOCK_PATH", Path(tmp_path) / "activity.lock")
    monkeypatch.setattr(gateway, "CONNECTION_PATH", Path(tmp_path) / "connection.json")
    activity.reset_activity()
    activity.set_broker_metadata(pid=77, state="running")
    activity.set_broker_job("compile", {"state": "running", "job": {"pid": 78}, "log_tail": "still building"})
    server = Flask(__name__)
    gateway.configure_gateway(server, 24568)
    connection = json.loads(gateway.CONNECTION_PATH.read_text())
    response = server.test_client().get(
        "/api/runtime/status",
        headers={"X-CLUBB-Dash-Token": connection["token"], "X-CLUBB-Dash-Internal": "1"},
    )

    assert response.status_code == 200
    assert response.json["broker"]["pid"] == 77
    assert response.json["jobs"]["compile"]["log_tail"] == "still building"


def test_gateway_rejects_oversized_payload(tmp_path, monkeypatch):
    monkeypatch.setattr(activity, "ACTIVITY_PATH", Path(tmp_path) / "activity.json")
    monkeypatch.setattr(activity, "LOCK_PATH", Path(tmp_path) / "activity.lock")
    monkeypatch.setattr(gateway, "CONNECTION_PATH", Path(tmp_path) / "connection.json")
    activity.reset_activity()
    server = Flask(__name__)
    gateway.configure_gateway(server, 24569)
    connection = json.loads(gateway.CONNECTION_PATH.read_text())
    response = server.test_client().post(
        "/api/runtime/actions",
        json={"action": "inspect_dashboard", "payload": {"value": "x" * (300 * 1024)}},
        headers={"X-CLUBB-Dash-Token": connection["token"], "X-CLUBB-Dash-Internal": "1"},
    )

    assert response.status_code == 413
    assert response.json["error"]["code"] == "REQUEST_ENTITY_TOO_LARGE"


def test_gateway_rejects_non_loopback_even_with_connection_token(tmp_path, monkeypatch):
    monkeypatch.setattr(activity, "ACTIVITY_PATH", Path(tmp_path) / "activity.json")
    monkeypatch.setattr(activity, "LOCK_PATH", Path(tmp_path) / "activity.lock")
    monkeypatch.setattr(gateway, "CONNECTION_PATH", Path(tmp_path) / "connection.json")
    activity.reset_activity()
    server = Flask(__name__)
    gateway.configure_gateway(server, 24570)
    connection = json.loads(gateway.CONNECTION_PATH.read_text())
    response = server.test_client().get(
        "/api/runtime/status",
        headers={"X-CLUBB-Dash-Token": connection["token"], "X-CLUBB-Dash-Internal": "1"},
        environ_overrides={"REMOTE_ADDR": "192.0.2.10"},
    )

    assert response.status_code == 403


def test_broker_stop_targets_only_the_recorded_sidecar(monkeypatch):
    calls = []
    monkeypatch.setattr(broker, "read_connection", lambda: {"pid": 901})
    states = iter((True, False, False))
    monkeypatch.setattr(broker, "_pid_is_alive", lambda _pid: next(states))
    monkeypatch.setattr(broker.os, "kill", lambda pid, signal: calls.append((pid, signal)))

    broker.stop_broker()

    assert calls == [(901, broker.signal.SIGTERM)]


def test_broker_protocol_marks_old_sidecar_incompatible():
    assert broker._connection_is_compatible({"version": broker.BROKER_PROTOCOL_VERSION})
    assert not broker._connection_is_compatible({"version": broker.BROKER_PROTOCOL_VERSION - 1})
    assert not broker._connection_is_compatible({})


def test_broker_runtime_fingerprint_staleness_requires_replacement():
    assert not broker._connection_is_stale({"runtime_fingerprint": "same"}, "same")
    assert broker._connection_is_stale({"runtime_fingerprint": "old"}, "new")
    assert broker._connection_is_stale({}, "new")


def test_broker_active_work_guard_includes_queued_and_submitting_jobs(monkeypatch):
    class Response:
        def __init__(self, payload):
            self.payload = payload

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        def read(self):
            return json.dumps(self.payload).encode("utf-8")

    monkeypatch.setattr(
        broker,
        "urlopen",
        lambda *_args, **_kwargs: Response({"jobs": {"runs": {"run-1": {"state": "queued"}}}}),
    )
    assert broker._broker_has_active_work({"url": "http://127.0.0.1:1", "token": "token"})


def test_require_fresh_preserves_active_stale_broker(monkeypatch, tmp_path):
    connection = {"version": broker.BROKER_PROTOCOL_VERSION, "runtime_fingerprint": "old", "pid": 901}
    monkeypatch.setattr(broker, "_existing_live_connection", lambda: connection)
    monkeypatch.setattr(broker, "_connection_is_compatible", lambda _connection: True)
    monkeypatch.setattr(broker, "_connection_is_stale", lambda _connection, _expected: True)
    monkeypatch.setattr(broker.dashboard_registry, "dashboard_is_live", lambda: False)
    monkeypatch.setattr(broker, "_broker_has_active_work", lambda _connection: True)
    monkeypatch.setattr(broker, "BROKER_LOCK_PATH", tmp_path / "broker.lock")

    import pytest

    with pytest.raises(RuntimeError, match="work is active"):
        broker.ensure_broker(expected_fingerprint="new", require_fresh=True)


def test_gateway_discovers_connection_from_another_private_runtime_root(tmp_path, monkeypatch):
    primary = tmp_path / "primary" / "connection.json"
    alternate = tmp_path / "alternate" / "connection.json"
    alternate.parent.mkdir(parents=True)
    alternate.write_text(json.dumps({"url": "http://127.0.0.1:24571/api", "token": "alternate"}))
    alternate.chmod(0o600)
    monkeypatch.setattr(gateway, "CONNECTION_PATH", primary)
    monkeypatch.setattr(gateway, "readable_private_paths", lambda _root, _name: [alternate])

    assert gateway.read_connection()["token"] == "alternate"

def test_upgrade_can_check_an_older_broker_before_replacing_it():
    legacy = {"url": "http://127.0.0.1:1234/api/agent-integration", "token": "old"}
    assert gateway.broker_headers(legacy)["X-CLUBB-Agent-Token"] == "old"
    current = {**legacy, "url": "http://127.0.0.1:1234/api/runtime"}
    assert "X-CLUBB-Agent-Token" not in gateway.broker_headers(current)
