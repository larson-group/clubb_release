"""Entrypoint for the consolidated Misc dashboard tab."""

from dash import dcc

from dash_app.misc_tab.registry import discover_subtabs, register_subtab_callbacks
from dash_app.lazy_tabs import LazyTabs

from .layout import build_layout


def build_tab(app, *, defer=False):
    """Register collected tool callbacks and build the final top-level tab."""
    subtabs = discover_subtabs()
    register_subtab_callbacks(app, subtabs)

    lazy = LazyTabs("misc-pages", parent=("dashboard-tabs", "misc")) if defer else None
    layout = build_layout(subtabs, lazy=lazy)
    children = [lazy.register(app), layout] if lazy is not None else layout
    return dcc.Tab(label="Misc", value="misc", children=children)
