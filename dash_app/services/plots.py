"""UI-neutral Plot selection and plot-grid state transitions.

Plot-family plugins provide the option catalogs and figure rendering.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from dash_app.plot_tab.benchmark_overlay import resolve_enabled_sources
from dash_app.plot_tab.plot_types.registry import PLOT_TYPES


@dataclass(frozen=True)
class PlotStateTransition:
    """The complete ordered plot-store update produced by one transition."""

    plot_order: list[int]
    plot_state: dict[str, dict[str, Any]]
    next_id: int


def resolve_benchmark_sources(
    case_data: dict[str, Any] | None,
    requested_sources=None,
    *,
    strict: bool = False,
) -> list[str]:
    """Resolve common Plot overlays through the Plot service boundary."""
    return resolve_enabled_sources(case_data or {}, requested_sources, strict=strict)


def toggle_benchmark_source(case_data: dict[str, Any] | None, current_sources, source: str) -> list[str]:
    """Apply the native benchmark-button transition used by Plots."""
    current = resolve_benchmark_sources(case_data, current_sources)
    value = str(source or "").strip().lower()
    if value in current:
        current.remove(value)
    else:
        current.append(value)
    return resolve_benchmark_sources(case_data, current, strict=True)


def _option_values(case_data: dict[str, Any] | None, plot_type: str) -> list[str]:
    module = PLOT_TYPES.get(str(plot_type or ""))
    if module is None:
        raise ValueError(f"unknown plot type: {plot_type}")
    return [
        str(option.get("value"))
        for option in module.case_data_options(case_data or {})
        if option.get("value") is not None
    ]


def next_plot_id(plot_order, plot_state, next_id) -> int:
    """Choose a plot id not already mounted in either persisted store."""
    used = {
        int(value)
        for value in list(plot_order or []) + list((plot_state or {}).keys())
        if str(value).lstrip("-").isdigit()
    }
    candidate = max(int(next_id or 0), 0)
    while candidate in used:
        candidate += 1
    return candidate


def normalize_plot_id(value) -> int:
    """Normalize one externally supplied Plot-card ID."""
    if isinstance(value, bool):
        raise ValueError("plot_id must be an integer")
    try:
        normalized = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError("plot_id must be an integer") from exc
    if normalized < 0 or str(normalized) != str(value).strip() and not isinstance(value, int):
        raise ValueError("plot_id must be a non-negative integer")
    return normalized


def remove_plot_instance(plot_id, plot_order, plot_state, next_id) -> PlotStateTransition:
    """Remove one card only when it belongs to the current Plot stores."""
    normalized_id = normalize_plot_id(plot_id)
    order = [int(value) for value in (plot_order or [])]
    state = {str(key): dict(value or {}) for key, value in (plot_state or {}).items()}
    if normalized_id not in order or str(normalized_id) not in state:
        raise ValueError(f"plot_id {normalized_id} is not an active Plot card owned by this dashboard")
    order = [value for value in order if value != normalized_id]
    state.pop(str(normalized_id), None)
    return PlotStateTransition(order, state, int(next_id or 0))


def append_plot_instance(
    case_data: dict[str, Any] | None,
    plot_order,
    plot_state,
    next_id,
    *,
    plot_type: str,
    state: dict[str, Any] | None = None,
    variable: str | None = None,
) -> PlotStateTransition:
    """Append one validated plot-family instance to the ordered grid."""
    module = PLOT_TYPES.get(str(plot_type or ""))
    if module is None:
        raise ValueError(f"unknown plot type: {plot_type}")
    options = _option_values(case_data, module.plot_type_id)
    if not options:
        raise ValueError(f"plot type '{module.plot_type_id}' is unavailable for this output")
    plot_id = next_plot_id(plot_order, plot_state, next_id)
    entry = dict(state or module.make_default_state(case_data or {}, plot_id))
    entry["plot_type"] = module.plot_type_id
    selected = str(variable if variable is not None else entry.get("var") or "").strip()
    if selected not in options:
        raise ValueError(
            f"{module.plot_type_id} selection '{selected}' is unavailable; available values: {', '.join(options)}"
        )
    entry["var"] = selected
    entry["size"] = entry.get("size") or "normal"
    updated_order = [int(value) for value in (plot_order or [])]
    updated_state = {str(key): dict(value or {}) for key, value in (plot_state or {}).items()}
    updated_order.append(plot_id)
    updated_state[str(plot_id)] = entry
    return PlotStateTransition(updated_order, updated_state, plot_id + 1)
