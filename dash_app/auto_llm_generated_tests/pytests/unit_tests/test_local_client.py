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
