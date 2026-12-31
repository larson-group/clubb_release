"""Exercise the hosted dashboard build without Node, a server or a model run.

Run with human_reviewed_tests/run_pytests.sh -dash -k hosted_client.
The separate Chromium check covers rendering and the live guest API.
"""

import argparse
import json
from pathlib import Path
import re
import subprocess

from dash import dcc
import pytest

from dash_app.client.__main__ import site_path, snapshot
from dash_app.client.catalogs import catalogs
from dash_app.client.export import _documents, _page
from dash_app.client.layout import build_layout, components, key
from dash_app.run_tab.tab import build_initial_run_state


@pytest.fixture(scope="module")
def dashboard():
    """Construct the actual tab factories once with the checkout's case catalog."""
    state = build_initial_run_state()
    root, study = build_layout(state)
    return root, state, study


def test_layout_keeps_shared_navigation_and_one_runtime_picker(dashboard):
    """Preserve workspace state and avoid competing build and executable selectors."""
    root, _, _ = dashboard
    tabs = root["dashboard-tabs"]
    assert tabs.value == "tutorial"
    assert tabs.persistence_type == "local"
    assert [tab.value for tab in tabs.children] == [
        "tutorial", "compile", "run", "profile", "tune", "plots", "atmoviewer", "reports", "misc",
    ]
    assert all(not tab.disabled and tab.children is not None for tab in tabs.children)
    names = {key(c) for c in components(root)}
    assert names.isdisjoint({
        "dashboard-mcp-endpoint", "run-selected-build-badge", "profile-selected-build-badge",
        "tune-selected-build-badge", "compile-native-env-field",
        "compile-lmod-panel", "compile-gpu-select", "compile-toolchain-select", "profile-executable",
    })
    assert all(c.disabled for c in components(root) if isinstance(c, dcc.Interval))
    for name in ("run", "plots", "tune"):
        assert getattr(root[f"{name}-tab-layout"], "data-sidebar") == "true"
    assert "clubb.hosted.les" in root["dashboard-workspace-meta"].data["extra_keys"]


def test_hosted_limits_and_outputs(dashboard):
    """The Run limit is independent of the scheduler's multi-machine study controls."""
    root, _, study = dashboard
    workers = root["run-max-tasks"]
    assert (workers.value, workers.disabled, workers.persistence) == ("1", True, False)
    assert root["run-batch-size"].max == 64
    assert (root["tune-machines"].value, root["tune-machines"].max) == (1, 3)
    assert root["tune-rerun-count"].value == 16
    assert root["tune-rerun-stats"].value == "fields"
    assert root["profile-output"].disabled
    assert root["plots-path-context"].data == {"repo": "", "home": "", "output": "/output", "hosted": True}
    for case in study["case_data"].values():
        assert "case_defaults_path" not in case and "les_stats_file" not in case


def test_catalog_templates(dashboard):
    """Every case and configuration should resolve to a bundled form."""
    root, state, study = dashboard
    data = catalogs(root, state, study)
    assert set(data["cases"]) == set(state["cases"]) | {"__defaults__"}
    for case in data["cases"].values():
        assert data[f"case{case['template']}"]["fields"]
    for config in data["run"]["configs"]:
        assert data["config-" + config["value"]]["pane"]
    stats = data["run"]["stats"]
    assert set(stats["Mixing length"]) == set(stats["standard"]) | {"rtm_old", "thlm_old"}
    assert set(stats["Mixing length"]) <= set(stats["all"])
    options = {item["flag"] for item in data["gallery"]["options"]}
    assert "-les" in options
    assert options.isdisjoint({"-h", "-help", "-clubb", "-output_dir"})


def test_page_uses_bundled_scripts_and_browser_callbacks(dashboard, tmp_path):
    """Use Dash's own routes to verify the browser can start under another site prefix."""
    root, state, _ = dashboard
    prefix = "/example/port/"
    _page(tmp_path, prefix, state["case_groups"])
    page = (tmp_path / "index.html").read_text(encoding="utf-8")
    assert page.count('id="_dash-renderer"') == 1
    assert "/sites/clubb/" not in page
    scripts = re.findall(r'<script src="/example/port/(_dash-component-suites/[^"]+)"', page)
    assert scripts and all((tmp_path / name).is_file() for name in scripts)
    assert (tmp_path / "_dash-component-suites/dash/dcc/async-slider.js").is_file()
    events = json.loads((tmp_path / "events.json").read_text(encoding="utf-8"))
    assert events and all(event["clientside_function"] for event in events)
    assert all("plots-output-catalog.data" not in event["output"] for event in events)
    assert any(event["clientside_function"]["function_name"] == "editDraft" for event in events)
    reports = _documents(tmp_path, prefix, root)
    pdfs = [view for name, view in reports.items() if name.lower().endswith(".pdf")]
    assert pdfs and all(pdf.src.startswith(prefix + "documents/") for pdf in pdfs)


@pytest.mark.parametrize("path", ["//host/", "/a/../", "https://example.org/", "/a", '/bad"/'])
def test_site_path_rejects_non_directory_urls(path):
    """Page assets must share the origin of the dashboard endpoint."""
    with pytest.raises(argparse.ArgumentTypeError):
        site_path(path)


def test_snapshot_excludes_private_files(tmp_path):
    """Verify that untracked documents and cases cannot enter the generated catalogs."""
    root = tmp_path.resolve() / "checkout"
    for folder in ("input", "doc", "output"):
        (root / folder).mkdir(parents=True)
    subprocess.run(["git", "init", "--quiet"], cwd=root, check=True)
    for file in ("input/cases.json", "input/private.case.json", "doc/private.md", "output/job.txt"):
        (root / file).write_text("test", encoding="utf-8")
    subprocess.run(["git", "add", "--", "input/cases.json"], cwd=root, check=True)
    target = tmp_path / "snapshot"
    snapshot(root, target)
    assert [p.relative_to(target) for p in target.rglob("*") if p.is_file()] == [Path("input/cases.json")]
