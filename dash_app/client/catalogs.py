"""Build static control templates from the checked-out model and dashboard code.

The client requests the large parameter panes and case templates only when
needed. No scientific calculations or model outputs are copied into the client.
"""

import json
from pathlib import Path

from dash_app.plot_tab.pyplotgen_runtime import _parse_help_options
from dash_app.run_tab import cases, layout as run, stats
from dash_app.run_tab.tab import build_tunable_config_state
from dash_app.tune_tab import discovery, layout as tune
from dash_app.tutorial_tab.clubb_equations_demo import app as equations
from pyplotgen.arguments import build_parser
from tuner.algorithm_registry import list_algorithms
from utilities.clubb_settings_validation import linked_flag_updates

from .layout import components, key


def stats_presets() -> dict:
    """Add the two previous-step variables needed by the mixing length diagnostics."""
    names = ["all", "standard", "core", *stats.list_stats_files()]
    presets = {name: sorted(stats.stats_selection_names(name)) for name in names}
    mixing = set(presets["standard"]) | {"rtm_old", "thlm_old"}
    if missing := mixing.difference(presets["all"]):
        raise ValueError(f"Missing mixing length variables: {sorted(missing)}")
    presets["Mixing length"] = sorted(mixing)
    return presets


def _case_templates(state: dict) -> dict:
    """Share a rendered form among cases with the same field schema."""
    catalog = cases.load_case_catalog()
    records = {"__defaults__": {"namelists": catalog["defaults"], "benchmark_case": None}}
    records.update({name: cases.case_definition_record(name) for name in state["cases"]})
    result = {"cases": records}
    templates = {}
    for name, record in records.items():
        fields = record["namelists"]
        schema = cases.field_schema(fields, catalog)
        signature = json.dumps(schema)
        if signature not in templates:
            number = len(templates)
            templates[signature] = number
            result[f"case{number}"] = {"schema": schema, "fields": cases.render_fields(fields, schema)}
        record.update(key=name, template=templates[signature])
    return result


def _config_templates(configs: list) -> dict:
    """Collect both linked and independent parameter rows for conditional settings."""
    rows = {}
    templates = {"tunable-rows": rows}
    for config in configs:
        name = config["value"]
        settings = build_tunable_config_state(name)
        pane = run.build_right_pane({**settings, "tunable_configs": configs})
        templates[f"config-{name}"] = {
            "pane": pane,
            **{k: v for k, v in settings.items()
               if k not in {"param_sections", "tunable_entries", "settings_schema"}},
        }
        controls = next(node for node in components(pane) if key(node) == "run-tunable-controls")
        for row in controls.children:
            rows.setdefault(row.id.get("group") or row.id["name"], row)
    return templates


def _study_templates(root, study: dict) -> dict:
    """Build Tune editor rows, option help and the algorithm catalog."""
    sections = {c.id["section"] for c in components(root) if key(c) == "tune-settings-help-open"}
    names = study["tunable_names"]
    return {
        "locked": tune.build_param_range_row({"id": 0, "targets": ["C4", "C8"], "locked": True}, names),
        "presets": json.loads(Path("tuner/presets.json").read_text(encoding="utf-8"))["presets"],
        "help": {name: tune.settings_help_notecard(name) for name in sorted(sections)},
        "cases": study["case_data"],
        "configs": {c["value"]: discovery.load_tunable_default_ranges(c["value"])
                    for c in study["tunable_configs"]},
        "case_row": tune.build_case_config_row(study["initial_case_rows"][0], study["cases"]),
        "param_row": tune.build_param_range_row(study["initial_param_rows"][0], names),
        "algorithms": list_algorithms(),
        "initial": study["initial_param_rows"],
        "initial_cases": study["initial_case_rows"],
    }


def catalogs(root, state: dict, study: dict) -> dict:
    """Return the browser's lazy resources indexed by filename stem."""
    help_text = build_parser("pyplotgen.py").format_help()
    return {
        "run": {
            "related": {k: linked_flag_updates(k, True) for k in state["settings_schema"]["flag_defaults"]},
            "groups": state["case_groups"],
            "configs": state["tunable_configs"],
            "stats": stats_presets(),
            "row": run.build_multicol_row({"id": -1}, state["tunable_names"]),
            "statsStyles": [run.stats_button_style(selected) for selected in (False, True)],
            "caseStyles": [run.case_button_style("COLOR", selected) for selected in (False, True)],
        },
        "gallery": {"text": help_text, "options": _parse_help_options(help_text)},
        "terms": {k: equations.term_inspector(v) for k, v in equations.TERM_OCCURRENCES.items()},
        "experiments": _study_templates(root, study),
        **_case_templates(state),
        **_config_templates(state["tunable_configs"]),
    }
