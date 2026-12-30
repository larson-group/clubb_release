"""Report local job activity without coupling the browser to the broker process."""

from __future__ import annotations

from dash import ClientsideFunction, Input, Output, State, dcc, html, no_update, set_props

from dash_app.shared.activity import broker_jobs, count_active_jobs


ACTIVE_STATES = {"queued", "submitting", "running", "stopping"}


def dashboard_tab_labels(jobs):
    """Describe broker work in the tab where its controls and output live."""
    jobs = dict(jobs or {})

    compile_job = dict(jobs.get("compile") or {})
    compile_state = str(compile_job.get("state") or "")
    compile_kind = str((compile_job.get("job") or {}).get("kind") or compile_job.get("kind") or "")
    compile_label = "Compile"
    if compile_state in ACTIVE_STATES:
        action = "rebuilding" if compile_kind == "rebuild" else "compiling"
        if compile_state == "stopping":
            action = "stopping"
        compile_label = f"Compile · {action}"

    run_summary = dict(jobs.get("run_summary") or {})
    run_parts = []
    for state in ("running", "queued", "stopping"):
        count = int(run_summary.get(state) or 0)
        if count:
            run_parts.append(f"{count} {state}")
    run_label = "Run" + (" · " + " · ".join(run_parts) if run_parts else "")

    profile = dict(jobs.get("profile") or {})
    profile_state = str(profile.get("state") or "")
    profile_label = "Profile"
    if profile_state in ACTIVE_STATES:
        profile_label = "Profile · stopping" if profile_state == "stopping" else "Profile · timing"

    tune = dict(jobs.get("tune") or {})
    tune_state = str(tune.get("state") or "")
    loss_count = sum(
        str((record or {}).get("state") or "") in ACTIVE_STATES
        for record in (jobs.get("loss_runs") or {}).values()
    )
    tune_parts = []
    if tune_state in ACTIVE_STATES:
        tune_parts.append("stopping" if tune_state == "stopping" else "tuning")
    if loss_count:
        tune_parts.append(f"{loss_count} result run{'s' if loss_count != 1 else ''}")
    tune_label = "Tune" + (" · " + " · ".join(tune_parts) if tune_parts else "")
    pyplotgen = dict(jobs.get("pyplotgen") or {})
    pyplotgen_state = str(pyplotgen.get("state") or "")
    plots_label = "Plots"
    if pyplotgen_state in ACTIVE_STATES:
        plots_label = "Plots · stopping" if pyplotgen_state == "stopping" else "Plots · generating"
    return compile_label, run_label, profile_label, tune_label, plots_label


def job_activity(base_title: str = "CLUBB Dash"):
    """Track job status and the browser title across tab changes."""

    return html.Div(
        [
            dcc.Store(id="dashboard-broker-jobs", data={}),
            dcc.Store(id="dashboard-active-process-count", data=0),
            dcc.Store(id="dashboard-base-title", data=str(base_title)),
            dcc.Store(id="dashboard-title-signal", data=None),
            dcc.Interval(id="dashboard-job-interval", interval=1500, n_intervals=0),
        ],
        style={"display": "none"},
    )


def register_job_activity_callbacks(app):
    """Restore running jobs after a browser reload."""

    @app.callback(
        Output("dashboard-broker-jobs", "data"),
        Output("dashboard-active-process-count", "data"),
        Input("dashboard-job-interval", "n_intervals"),
        State("dashboard-broker-jobs", "data"),
        State("dashboard-active-process-count", "data"),
        State("compile-jax-runtime-info", "data"),
        State("runner-environment-change", "data"),
        prevent_initial_call=True,
    )
    def refresh_job_activity(_ticks, current_jobs, current_active_count, runtime_info, environment):
        """Recover job/UI state and publish completed runtime setup without another poller."""
        from dash_app.compile_tab.runner_selector import environment_change
        changed_environment = environment_change(runtime_info, environment)
        if changed_environment is not no_update:
            set_props("runner-environment-change", {"data": changed_environment})
        jobs = broker_jobs()
        record = jobs.get("compile") or {}
        job = record.get("job") or {}
        if job.get("kind") == "rebuild" and record.get("state") in {"running", "stopping"}:
            from dash_app.compile_tab.runtime import read_rebuild_progress
            jobs["compile"] = {**record, "rebuild_progress": read_rebuild_progress(job)}
        active = count_active_jobs(jobs)
        return (
            jobs if jobs != dict(current_jobs or {}) else no_update,
            active if active != current_active_count else no_update,
        )

    app.clientside_callback(
        ClientsideFunction(namespace="dashboardTitle", function_name="sync"),
        Output("dashboard-title-signal", "data"),
        Input("dashboard-active-process-count", "data"),
        State("dashboard-base-title", "data"),
    )

    @app.callback(
        Output("dashboard-tab-compile", "label"),
        Output("dashboard-tab-run", "label"),
        Output("dashboard-tab-profile", "label"),
        Output("dashboard-tab-tune", "label"),
        Output("dashboard-tab-plots", "label"),
        Input("dashboard-broker-jobs", "data"),
    )
    def update_tab_activity_labels(jobs):
        return dashboard_tab_labels(jobs)
