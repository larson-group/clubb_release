"""Focused coverage for the shared Plot state-transition service."""


import pytest

from dash_app.services import plots


def _case_data():
    return {
        "name": "arm",
        "profile_vars": [{"label": "wp2", "value": "wp2"}],
        "budget_groups": [
            {"label": "wp2 budget", "value": "wp2"},
            {"label": "rtm budget", "value": "rtm"},
        ],
        "time_slider_start_min_seconds": 0.0,
        "time_slider_start_max_seconds": 7200.0,
        "default_time_start_seconds": 1200.0,
        "time_slider_duration_min_minutes": 10.0,
        "time_slider_duration_max_minutes": 120.0,
        "loss_time_start_seconds": 600.0,
        "loss_time_duration_minutes": 20.0,
        "benchmarks": {"available_sources": ["sam"]},
    }


def test_budget_group_validation_is_case_and_output_specific():
    with pytest.raises(ValueError, match="unavailable"):
        plots.append_plot_instance(_case_data(), [], {}, 0, plot_type="budget", variable="wp3")


def test_native_append_transition_uses_the_same_budget_validator():
    transition = plots.append_plot_instance(
        _case_data(),
        [4],
        {"4": {"plot_type": "profile", "var": "wp2", "size": "normal"}},
        5,
        plot_type="budget",
        variable="wp2",
    )

    assert transition.plot_order == [4, 5]
    assert transition.plot_state["5"]["plot_type"] == "budget"
    assert transition.plot_state["5"]["var"] == "wp2"


def test_plot_instances_have_stable_ids_and_remove_preserves_next_id():
    order = [2, 5]
    state = {
        "2": {"plot_type": "profile", "var": "wp2", "size": "normal"},
        "5": {"plot_type": "budget", "var": "rtm", "size": "large"},
    }

    transition = plots.remove_plot_instance(2, order, state, 6)

    assert transition.plot_order == [5]
    assert transition.plot_state == {"5": state["5"]}
    assert transition.next_id == 6


def test_plot_remove_rejects_an_id_not_owned_by_current_state():
    with pytest.raises(ValueError, match="not an active Plot card"):
        plots.remove_plot_instance(9, [2], {"2": {"plot_type": "profile", "var": "wp2"}}, 3)


def test_benchmark_source_selection_and_removal():
    case_data = {"benchmarks": {"available_sources": ["sam"]}}
    assert plots.resolve_benchmark_sources(case_data, ["sam"], strict=True) == ["sam"]
    assert plots.toggle_benchmark_source(case_data, [], "sam") == ["sam"]
    assert plots.toggle_benchmark_source(case_data, ["sam"], "sam") == []
    with pytest.raises(ValueError, match="unavailable"):
        plots.resolve_benchmark_sources(case_data, ["wrf"], strict=True)
