"""Runner clicks paint locally and publish the exact intended target before Launch."""
import json
from pathlib import Path
from types import SimpleNamespace

from dash import Dash

from dash_app.compile_tab import callbacks, runner_selector

ROOT = Path(__file__).resolve().parents[4]


def test_batched_mount_and_click_resolve_the_positive_event_id(monkeypatch):
    """Reproduce the live request: a Fortran zero mount precedes the real JAX click."""
    first = {'type': 'compile-run-implementation-choice', 'index': 'fortran'}
    clicked = {'type': 'compile-run-implementation-choice', 'index': 'jax'}
    monkeypatch.setattr(callbacks, 'callback_context', SimpleNamespace(
        triggered_id=first, triggered=[
            {'prop_id': json.dumps(first) + '.n_clicks', 'value': 0},
            {'prop_id': json.dumps(clicked) + '.n_clicks', 'value': 1},
        ]))
    assert callbacks.clicked_trigger_id() == clicked


def test_metadata_rendering_has_no_selection_or_anchor_inputs():
    """Preference changes cannot queue a server render or a server selection mutation."""
    app = Dash(__name__)
    runner_selector.register_runner_selector(app)
    assert all(not any(key.startswith(name) for name in ['compile-run-implementation.data', 'compile-run-jax-profile.data', 'compile-run-jax-xla-prealloc.data']) for key in app.callback_map)
    entry = next(item for item in app.callback_map.values()
                 if item.get('callback') and item['callback'].__name__ == 'runner_options')
    assert {item['id'] for item in entry['inputs']} == {
        'compile-discovery', 'compile-build-statuses',
        'runner-compile-state', 'compile-jax-runtime-info'}
    options = entry["callback"].__wrapped__({}, {}, {}, {})
    assert set(options) == {"current", "builds", "devices"}


def test_build_selection_rechecks_browser_metadata_on_disk(monkeypatch):
    app = Dash(__name__)
    runner_selector.register_runner_selector(app)
    select = next(i["callback"].__wrapped__ for i in app.callback_map.values()
                  if i.get("callback") and i["callback"].__name__ == "choose_build")
    monkeypatch.setattr(runner_selector, "discover_existing_builds", lambda: [])
    forged = {"path": "/bogus", "install_exists": True, "install_prefix": "/bogus"}
    result, message, catalog = select({"operation": "select", "id": "/bogus"}, {"builds": [forged]})
    assert "unavailable" in message and not catalog["builds"]
