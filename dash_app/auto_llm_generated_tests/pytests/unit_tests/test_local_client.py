"""Exercise the local browser bundle and live server routes without a Node installation."""

from pathlib import Path

from dash import Dash, html
import pytest

from dash_app.client import bundle, local


def test_local_renderer_uses_live_dash_and_serves_only_built_assets(monkeypatch):
    monkeypatch.setattr(local, "local_assets", lambda: ("123", b"test script", "test css"))
    app = Dash(__name__)
    app.layout = html.Div(id="local-workspace")
    local.register_client(app)
    client = app.server.test_client()
    page = client.get("/").get_data(as_text=True)
    assert page.count('id="_dash-renderer"') == 1
    assert 'data-local src="/port/client.js?v=123"' in page
    assert "/port/client.css?v=123" in page
    assert client.get("/port/client.js").data == b"test script"
    assert client.get("/port/client.css").data == b"test css"
    assert client.get("/_dash-layout").json["props"]["id"] == "local-workspace"
    report = client.get("/_clubb-machine")
    assert report.headers["Cache-Control"] == "no-store"
    assert 0 <= report.json["available_mib"] <= report.json["memory_mib"]
    assert 0 <= report.json["cpu_percent"] <= 100


def test_cached_local_bundle_survives_offline_launch_and_failed_build(monkeypatch, tmp_path):
    """Only a dependency change reinstalls npm packages. Publish complete bundles atomically."""
    monkeypatch.setattr(bundle, "CLIENT", tmp_path)
    source = tmp_path / "src"
    source.mkdir()
    entry = source / "main.ts"
    entry.write_text("initial")
    for name in bundle.STYLES:
        (source / name).write_text(name)
    for name in ("package.json", "package-lock.json"):
        (tmp_path / name).write_text("{}")
    calls = []

    def npm(argv, *, cwd, check):
        assert cwd == tmp_path and check
        calls.append(argv[1])
        if argv[1] == "ci":
            bin_dir = tmp_path / "node_modules" / ".bin"
            bin_dir.mkdir(parents=True, exist_ok=True)
            (bin_dir / "esbuild").touch()
        else:
            target = Path(argv[-1].removeprefix("--outfile="))
            target.write_text(entry.read_text())
            if entry.read_text() == "invalid":
                raise RuntimeError("compile error")

    monkeypatch.setattr(bundle.subprocess, "run", npm)
    monkeypatch.setattr(bundle.shutil, "which", lambda _: "npm")
    initial = bundle.local_assets()
    assert initial[1] == b"initial" and calls == ["ci", "run"]
    monkeypatch.setattr(bundle.shutil, "which", lambda _: None)
    assert bundle.local_assets() == initial
    (source / "sidebar.css").write_text("revised")
    assert bundle.local_assets()[0] != initial[0]
    assert calls == ["ci", "run"]
    monkeypatch.setattr(bundle.shutil, "which", lambda _: "npm")
    entry.write_text("invalid")
    with pytest.raises(RuntimeError, match="compile error"):
        bundle.local_assets()
    assert (tmp_path / ".local" / "client.js").read_bytes() == b"initial"
    entry.write_text("updated")
    assert bundle.local_assets()[1] == b"updated"
    assert calls == ["ci", "run", "run", "run"]
    (tmp_path / "package-lock.json").write_text("changed")
    bundle.local_assets()
    assert calls[-2:] == ["ci", "run"]


def test_output_library_is_local_read_only_and_excludes_file_metadata(tmp_path, monkeypatch):
    """List runs before Plots mounts, without exposing files outside the output root."""
    from dash_app.services import profiles

    monkeypatch.setattr(local, "local_assets", lambda: ("123", b"", ""))
    root = tmp_path / "output"
    run = root / "run-one"
    run.mkdir(parents=True)
    (run / "bomex_stats.nc").write_bytes(b"CDF\x01" + bytes(8))
    (run / "invalid_stats.nc").write_bytes(b"unfinished")
    (tmp_path / "outside_stats.nc").write_bytes(b"CDF\x01" + bytes(8))
    monkeypatch.setattr(profiles, "OUTPUT_ROOT", root)
    app = Dash(__name__)
    app.layout = html.Div()
    local.register_client(app)
    client = app.server.test_client()
    result = client.get("/_clubb-outputs", query_string={"root": str(tmp_path)})
    assert result.headers["Cache-Control"] == "no-store"
    row, = result.get_json()
    assert row["path"] == str(run.resolve()) and row["case_names"] == ["bomex"]
    assert "case_fingerprints" not in row and "cases" not in row
    assert client.post("/_clubb-outputs").status_code == 405


@pytest.fixture
def outputs(tmp_path, monkeypatch):
    """Keep deletion tests inside a disposable output root and job store."""
    from dash_app.services import jobs, profiles
    from dash_app.shared import actions

    root = tmp_path / "output"
    run = root / "les_compare"
    run.mkdir(parents=True)
    (run / "arm_stats.nc").write_bytes(b"CDF" + bytes(8))
    (run / "arm_log").write_text("log")
    monkeypatch.setattr(local, "local_assets", lambda: ("123", b"", ""))
    monkeypatch.setattr(profiles, "OUTPUT_ROOT", root)
    store = jobs.JobStore(tmp_path / "jobs.json")
    monkeypatch.setattr(actions, "_JOB_STORE", store)
    app = Dash(__name__)
    app.layout = html.Div()
    local.register_client(app)
    client = app.server.test_client()

    def request(folder=run, headers=None, **fields):
        return client.post("/_clubb-outputs/delete", json={"path": str(folder), **fields}, headers=headers)

    return request, run, store


def test_output_confirmation_and_refresh(outputs):
    """Only the reviewed direct folder is removed, never a neighboring run."""
    request, run, _ = outputs
    other = run.parent / "another"
    other.mkdir()
    (other / "arm_stats.nc").write_bytes(b"CDF" + bytes(8))
    preview = request().get_json()
    assert preview["files"] == ["arm_log", "arm_stats.nc"]
    assert preview["cases"] == ["arm"] and preview["bytes"] == 14
    assert run.exists()
    token = preview["confirmation"]
    assert request(other, confirmation=token).status_code == 409
    assert request(confirmation=token).get_json() == {"deleted": True}
    assert not run.exists() and other.is_dir()


def test_output_confirmation_rejects_unreviewed_changes_and_active_runs(outputs):
    """Changes, active reservations and invalid confirmations fail closed."""
    request, run, store = outputs
    token = request().get_json()["confirmation"]
    (run / "arm_log").write_text("changed")
    assert request(confirmation=token).status_code == 409
    assert request(confirmation="invalid").status_code == 409
    token = request().get_json()["confirmation"]
    store._write({"active": dict(kind="scm", state="running", output_directory=str(run))})
    response = request(confirmation=token)
    assert response.status_code == 409 and "still using" in response.get_json()["error"]
    assert (run / "arm_log").read_text() == "changed"


def test_output_confirmation_scope(outputs):
    """Reject protected, nested, linked and external paths and cross-origin actions."""
    request, run, _ = outputs
    assert request(headers={"Origin": "https://example.com"}).status_code == 403
    root = run.parent
    (root / "link").symlink_to(run, target_is_directory=True)
    for folder in (root, root.parent, root / "link", root / "missing"):
        assert request(folder).status_code == 409
    (run / "nested").mkdir()
    (run / "nested/arm_stats.nc").write_bytes(b"CDF" + bytes(8))
    assert request().status_code == request(run / "nested").status_code == 409
    assert run.is_dir()
