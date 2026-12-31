"""Compose the hosted dashboard from the same tab factories used by the local app.

build_layout returns the initial page and the Tune state for the browser row
templates. Hosted jobs get their targets and output paths from the service.
"""

from collections.abc import Iterator
from typing import Any

from dash import dcc, html
from dash.development.base_component import Component

from dash_app.compile_tab import layout as compile_layout
from dash_app.misc_tab import layout as misc
from dash_app.misc_tab.registry import discover_subtabs
from dash_app.persistence import enable_workspace_persistence, utility_drawer
from dash_app.plot_tab import layout as plots
from dash_app.plot_tab.tab import build_initial_plots_state
from dash_app.profile_tab import tab as profile
from dash_app.reports_tab import layout as reports
from dash_app.run_tab import layout as run, stats
from dash_app.tune_tab import layout as tune, tab as tune_tab
from dash_app.tutorial_tab import layout as tutorial


def components(node: Any) -> Iterator[Component]:
    """Visit concrete controls, including controls nested under a single child."""
    if isinstance(node, Component):
        yield node
        yield from components(getattr(node, "children", None))
    elif isinstance(node, (tuple, list)):
        for child in node:
            yield from components(child)


def key(node: Any) -> str:
    """Group pattern-matching controls by type while retaining plain IDs."""
    identifier = getattr(node, "id", "")
    return identifier.get("type", "") if isinstance(identifier, dict) else identifier


def _local_only(child: Component) -> bool:
    """Drop local endpoints and the fields now supplied by the machine picker."""
    if key(child) in {
        "compile-native-env-field", "compile-lmod-panel",
    }:
        return True
    classes = (getattr(child, "className", "") or "").split()
    if "compile-field" in classes or "profile-field" in classes:
        return any(key(c) in {"compile-gpu-select", "compile-toolchain-select", "profile-executable"}
                   for c in components(child))
    return False


def _output_controls() -> Component:
    """Choose which ranked candidates get complete output at the end of a study."""
    return html.Div([
        html.Label(["Top ", dcc.Input(id="tune-rerun-count", type="number", min=1,
                                     max=16, value=16, style={"width": "54px"})]),
        html.Div("Full-run output"),
        dcc.Dropdown(id="tune-rerun-stats", options=[
            {"label": "Tune fields", "value": "fields"},
            {"label": "Standard", "value": "standard"},
        ], value="fields", clearable=False, className="clubb-dropdown"),
        html.Small("Use fewer ranks for large outputs."),
    ], className="experiment-output")


def _machine_count() -> Component:
    """Allow automatic placement of a study on compatible machines."""
    return html.Div([
        html.Label("Machines", htmlFor="tune-machines",
                   title="Automatic placement can reserve several compatible machines for this study."),
        dcc.Input(id="tune-machines", type="number", min=1, max=3, step=1, value=1,
                  style={"width": "66px"}),
    ], className="experiment-width")


def _adapt_children(children: list) -> Iterator[Any]:
    """Keep local ordering and place hosted controls beside their native counterparts."""
    for child in children:
        if _local_only(child):
            continue
        name = key(child)
        if name == "tune-config-save-open":
            yield _output_controls()
        yield child
        if name == "tune-compute-values":
            yield _machine_count()


def _adapt_controls(root: Component) -> None:
    """Initialize hosted values without changing the shared Python layout factories."""
    for control in components(root):
        if isinstance(getattr(control, "children", None), list):
            control.children = list(_adapt_children(control.children))
        if isinstance(control, dcc.Interval):
            control.disabled = True
        if getattr(control, "className", "") == "profile-field profile-field-compact":
            fields = {key(c) for c in components(control)}
            if "profile-output" in fields:
                control.title = "Profiles are stored in the current visitor workspace."
        if key(control) in {"tune-range-member", "tune-case-name"}:
            control.clearable = False

    meta = root["dashboard-workspace-meta"].data
    meta["repo_name"] = "clubb"
    meta["extra_keys"].extend("clubb.hosted." + name for name in (
        "compute", "cases", "configs", "lists",
        "grid", "views", "les", "runSettings",
    ))
    root["plots-extra-dir-input"].placeholder = "output/<your folder name>"
    root["plots-path-context"].data = {"repo": "", "output": "/output", "home": "", "hosted": True}
    root["plots-output-dirs"].data = ["/output/dash_default"]
    root["plots-pyplotgen-options"].options = [{"value": "-les", "label": "-les"}]
    root["plots-tab-layout"].style["gridTemplateColumns"] = "minmax(0,1fr) 8px clamp(310px,28vw,520px)"
    root["run-tab-layout"].style.update(
        gridTemplateColumns="minmax(0,1fr) 8px clamp(232px,20vw,375px)", gap="12px",
    )
    root["run-stats-custom-open"].disabled = False
    root["run-stats-summary"].children = f"Standard · {len(stats.stats_selection_names('standard'))} stats"
    workers = root["run-max-tasks"]
    workers.value, workers.disabled, workers.persistence = "1", True, False
    root["run-batch-size"].max = 64

    output = root["profile-output"]
    output.value, output.disabled = "My profiles", True
    root["profile-extra-args"].placeholder = "-max_iters 120 -dt_main 60"
    root["tune-max-workers"].max = 4
    root["tune-batch-size"].max = 64
    root["tune-reset-delete-data"].children = "Remove revision"
    for control in components(root["tune-reset-dialog"]):
        if getattr(control, "className", "") == "tune-info-message":
            control.children = ("Keep this revision or remove it from this browser, then edit a copy. "
                                "Server files expire automatically.")


def navigation(tabs, *stores) -> Component:
    """Keep lazy local tabs and prebuilt hosted tabs in the same shell."""
    pages = enable_workspace_persistence(dcc.Tabs(id="dashboard-tabs", value="tutorial"))
    pages.children = tabs
    return html.Div([dcc.Store(id="dashboard-config-catalog"), *stores, pages])


def dashboard(content, *stores) -> Component:
    """Compose the shared navigation, workspace and theme controls."""
    drawer = enable_workspace_persistence(utility_drawer())
    drawer["dashboard-workspace-meta"].data["extra_keys"].extend(
        ["clubb.hosted.theme", "clubb.hosted.sidebarCompact"]
    )
    return html.Div([
        enable_workspace_persistence(dcc.Store(id="theme-store", data="dark")),
        *stores, content, drawer,
    ], id="app-root", className="theme-dark", style={"padding": "0px", "minHeight": "100vh"})


def build_layout(state: dict) -> tuple[Component, dict]:
    """Reuse the dashboard tabs and exclude labs that need unavailable private datasets."""
    labs = [module for module in discover_subtabs()
            if module.slug not in {"gradient-response", "sam-w-rt-neighborhood"}]
    study = tune_tab.build_initial_tune_state()
    study["max_workers"] = 2
    for case in study["case_data"].values():
        case.pop("case_defaults_path", None)
        case.pop("les_stats_file", None)

    pages = [
        ("Tutorial", "tutorial", tutorial.build_layout()),
        ("Compile", "compile", compile_layout.build_layout()),
        ("Run", "run", run.build_layout(state)),
        ("Profile", "profile", profile.build_layout(profile.discover_profile_state())),
        ("Tune", "tune", tune.build_layout(study)),
        ("Plots", "plots", plots.build_layout(build_initial_plots_state([]))),
        ("AtmoViewer", "atmoviewer", html.Div(id="atmoviewer-page")),
        ("Documents", "reports", reports.build_layout()),
        ("Misc", "misc", misc.build_layout(labs)),
    ]
    # Hosted studies and profiles restore their controls from the selected job.
    tabs = [dcc.Tab(label=label, value=name, id=f"dashboard-tab-{name}", disabled=False,
                    children=view if name in {"profile", "tune"} else enable_workspace_persistence(view))
            for label, name, view in pages]
    root = dashboard(navigation(tabs))
    _adapt_controls(root)
    return root, study
