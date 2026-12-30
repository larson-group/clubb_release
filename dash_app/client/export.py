"""Render a static client in the build snapshot prepared by python -m dash_app.client.

Dash supplies the renderer configuration, libraries and browser callbacks.
Only the initial layout and browser dependencies are served as static JSON.
"""

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
from urllib.parse import unquote

from dash import Dash, dcc, html, dash_table
from plotly.offline import get_plotlyjs
from plotly.utils import PlotlyJSONEncoder

from dash_app.client.bundle import STYLES
from dash_app.plot_tab.output_chooser import register_output_chooser
from dash_app.reports_tab import layout as reports
from dash_app.run_tab import cases, stats
from dash_app.run_tab.tab import (
    build_initial_run_state, register_selection_callbacks, register_settings_callbacks,
)

from .catalogs import catalogs
from .layout import build_layout, components

# Native launch, task dispatch and process monitoring stay in the local dashboard.
SHARED_SCRIPTS = (
    "20_autoscroll.js", "30_run_ui_resize.js", "31_plots_ui_resize.js",
    "33_dashboard_title.js", "33_stats_tree.js", "34_case_editor.js",
    "34_plot_chooser.js", "34_run_param_clientside.js", "35_plot_slider_tooltips.js",
    "35_plots_keyboard.js", "36_tune_display.js", "36_tune_ui_resize.js",
    "37_workspace_persistence.js", "39_dashboard_tab_scroll.js",
)


def _write_controls(output: Path) -> None:
    """Load the shared assets in order and apply only the hosted style overrides."""
    shared = Path("dash_app/assets")
    client = Path("dash_app/client/src")
    styles = [p for p in sorted(shared.glob("*.css")) if p.name != "gradient_response.css"]
    styles.extend(client / name for name in STYLES)
    css = "\n".join(p.read_text(encoding="utf-8") for p in styles)
    scripts = "\n;\n".join((shared / name).read_text(encoding="utf-8") for name in SHARED_SCRIPTS)
    (output / "theme.css").write_text(css, encoding="utf-8")
    (output / "controls.js").write_text(scripts, encoding="utf-8")
    (output / "plotly.min.js").write_text(get_plotlyjs(), encoding="utf-8")


def _documents(output: Path, prefix: str, root) -> dict:
    """Copy only catalogued PDFs and inline images resolved by the document browser."""
    views = {}
    files = {}
    # The local file monitor versions files by inode and timestamps. A fresh
    # checkout changes those even when the documents are byte-for-byte equal.
    documents = []
    for doc in reports.discover_documents():
        path = reports.resolve_document(doc.path)
        version = hashlib.sha256(path.read_bytes()).hexdigest()[:16]
        document = replace(doc, version=version)
        documents.append(document)
        views[doc.path] = reports.document_view(document)
        if doc.path.lower().endswith(".pdf"):
            files[doc.path] = path
    root["reports-catalog-token"].data = reports.catalog_token(documents)
    if documents:
        root["reports-view"].children = views[documents[0].path]

    for item in components(list(views.values())):
        if isinstance(item, html.Iframe) and item.src.startswith("/documents/"):
            item.src = prefix + item.src.lstrip("/")
        if isinstance(item, dcc.Markdown):
            for url in re.findall(r"!\[[^]]*\]\(/document-images/([^\s)]+)", item.children):
                path = unquote(url)
                files[path] = reports.resolve_image(path)
            item.children = item.children.replace("/document-images/", prefix + "documents/")

    for name, source in files.items():
        if source is None:
            raise ValueError(f"Unavailable dashboard document: {name}")
        target = output / "documents" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    return views


def _write_json(output: Path, name: str, data) -> None:
    """Normalize repository paths in the generated view, never in the source files."""
    if not re.fullmatch(r"[\w.-]+", name):
        raise ValueError(f"Invalid catalog name: {name!r}")
    text = json.dumps(data, cls=PlotlyJSONEncoder, separators=(",", ":"), allow_nan=False)
    root = str(Path.cwd())
    text = text.replace(root + "/", "").replace(root, "CLUBB")
    if str(Path.home()) in text or str(output.parent) in text:
        raise ValueError(f"Unexpected build path in {name}")
    (output / f"{name}.json").write_text(text, encoding="utf-8")


class StaticPage(Dash):
    """Use Dash's index template and let the client start its renderer exactly once."""

    version: str

    def interpolate_index(self, **parts):
        """Load the hosted script after Dash has registered the native browser callbacks."""
        base = self.config.requests_pathname_prefix
        parts["favicon"] = '<link rel="icon" href="data:,">'
        parts["css"] = f'<link rel="stylesheet" href="{base}theme.css?v={self.version}">'
        parts["renderer"] = (
            f'<script src="{base}plotly.min.js?v={self.version}"></script>\n'
            f'<script src="{base}controls.js?v={self.version}"></script>\n'
            f'<script id="_dash-renderer" type="application/javascript" '
            f'src="{base}client.js?v={self.version}"></script>'
        )
        return super().interpolate_index(**parts)


def _page(output: Path, prefix: str, groups) -> None:
    """Use the installed Dash distribution for both startup scripts and lazy JS chunks."""
    app = StaticPage(__name__, title="CLUBB Dashboard", requests_pathname_prefix=prefix,
                     include_assets_files=False, update_title=None, suppress_callback_exceptions=True)
    app.layout = html.Div()
    # Skip local Plot broker callbacks. The hosted browser loads its own output catalog.
    app.worker_registry = True
    register_selection_callbacks(app, groups)
    stats.register_stats_callbacks(app)
    cases.register_case_callbacks(app)
    register_settings_callbacks(app)
    register_output_chooser(app)

    app.server.config["TESTING"] = True
    with app.server.test_client() as client:
        dependencies = client.get("/_dash-dependencies").get_json()
        # The client owns reset so that custom browser configurations are retained.
        events = [d for d in dependencies if d["clientside_function"]
                  and d["clientside_function"]["function_name"] != "resetRunConfigControls"]
        _write_json(output, "events", events)
        digest = hashlib.sha256()
        for path in sorted(output.iterdir()):
            if path.is_file():
                digest.update(path.name.encode())
                digest.update(path.read_bytes())
        app.version = digest.hexdigest()[:16]
        page = client.get("/").get_data(as_text=True)
        for src in re.findall(r'<script src="([^"]+)"', page):
            if not src.startswith(prefix + "_dash-component-suites/"):
                continue
            path = src.removeprefix(prefix)
            response = client.get("/" + path)
            if response.status_code != 200:
                raise ValueError(f"Missing Dash library: {path}")
            target = output / path
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(response.get_data())

    for package in (dcc, dash_table):
        directory = Path(package.__file__).parent
        for chunk in directory.glob("async-*.js"):
            shutil.copyfile(chunk, output / "_dash-component-suites/dash" / directory.name / chunk.name)
    (output / "index.html").write_text(page, encoding="utf-8")


def export(output: Path, prefix: str) -> None:
    """Generate the page after esbuild has placed client.js in the empty staging directory."""
    state = build_initial_run_state()
    root, study = build_layout(state)
    _write_controls(output)
    _write_json(output, "reports", _documents(output, prefix, root))
    _write_json(output, "layout", root)
    for name, data in catalogs(root, state, study).items():
        _write_json(output, name, data)
    _page(output, prefix, state["case_groups"])


if __name__ == "__main__":
    export(Path(sys.argv[1]), sys.argv[2])
