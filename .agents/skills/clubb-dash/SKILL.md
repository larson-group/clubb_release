---
name: clubb-dash
description: "connect/use/open/control Dash; compile/run, show profiles/contours/plots/console, tune, navigate pages, or create/update/view an investigation report."
---

# CLUBB Dash-first workflow

Use this guidance when a request can be completed, demonstrated, or reviewed
through the local CLUBB Dash app.  Treat Dash as the preferred shared surface:
the user should be able to see the selected tab, inputs, job state, console
output, and plots while the work is happening.  Do not replace a suitable Dash
interaction with an invisible one-off shell workflow merely because it is
familiar.

This is workflow guidance, not permission to start processes, launch large
jobs, change model inputs, or overwrite user work beyond what the user asked
for.

## 1. Decide whether Dash is the right surface

Use Dash first for requests involving:

- compilation, SCM runs, output/profile plots, PDF contours, and saved plot
  images;
- Tune configuration, launch, status, stopping, or inspecting parameter and
  loss settings;
- opening Tutorial, Misc, Reports, or another dashboard page;
- an investigation whose useful evidence can be displayed in the app;
- a request to create or inspect a static report.

For a report, **always read `doc/reports/README.md` before authoring it**.
Follow its bundle contract and publication procedure.  A completed report uses
embedded, committed rendered figures plus the reproduction script and compact
provenance data.  After publishing, open the exact report through the active
dashboard’s **Documents** tab.

Do not force Dash on a purely conceptual question, a narrow source-code edit
with no useful interactive view, or a task the dashboard does not expose. A request to run a named Jenkins job
belongs to the [Jenkins workflow](../clubb-jenkins/SKILL.md). Say
briefly why the normal local workflow is necessary in those cases.

## 2. Discover before connecting or starting

First identify the user's checkout and its live browser tab. Check the
displayed checkout name, URL and port. The local broker can keep running
across a server reload, so a process or a connection record alone cannot
confirm an open browser. A Carson workspace is separate from a local checkout.
Use the dashboard controls in the browser. The former MCP adapter, server
and remote navigation commands have been retired.

Be explicit about ambiguity:

- **Exactly one live dashboard/browser for this checkout:** connect to it and
  use it.
- **More than one plausible live dashboard or checkout:** report the choices
  (at least checkout/path, port or PID if known, and whether a browser is
  active) and ask the user which one to use.  Do not connect or start a
  replacement by guesswork.
- **No confirmed open dashboard:** tell the user that none was found and ask
  permission before launching one.  Do not silently start your own Dash app.
  State the proposed command/configuration and why Dash would help.

Only after the user declines that launch permission may you fall back to a
non-Dash workflow for a request that otherwise belongs in Dash.  Make the
fallback visible in your reply and preserve useful artifacts so they can be
opened later.  If the user permits a launch, use the repository launcher
(`./launch_dashboard.sh`) rather than recreating its environment or starting
an ad-hoc server.

## 3. Check the workspace

Read the local and hosted workflow notes in [the dashboard README](../../../dash_app/README.md).
The sidebar identifies the active machine, build and runner. Inspect the
selected tab and job state before acting. The broker is private to the
checkout. Never copy its credentials into a worklog, report or commit.
A reload can leave jobs running. Recheck the visible status and logs before
resubmitting any work.

## 4. Use the visible dashboard controls

- For compile, run, plot and tune work, use the appropriate tab once.
  Keep the visible job identity and output location. Avoid duplicate commands.
- Check cases, fields, overrides, time windows and parameters in the form.
  Never send arbitrary shell text through the dashboard boundary.
- Before tuning, check the names and suggested bounds for the current config.
  The selected namelist is authoritative.

- For a running Tune request, inspect the displayed request/state before
  acting.  Stop it before asking Dash to change its immutable settings; then
  create a replacement request through normal controls.
- After work completes, open the requested plot, tab, or report and reply with
  the outcome plus any important limitation.  The dashboard UI action is part
  of completion, not an optional afterthought.

For multiple cases use one Run submission. The selected output directory
contains each case's stats file. Activate the directory in Plots. Keep
private manifests separate from scientific results.

After a successful request, inspect the active
browser's selected tab, figure and relevant settings before saying it was
shown; rapid updates may replace an earlier requested view. If browser checks
are unavailable, report scientific job/artifact completion separately from
unconfirmed presentation. Avoid launching another job to repair a view. Resolve conflicting status from
the current job/request ID, durable state and fresh logs before calling work
hung or complete; an old record or quiet browser is insufficient evidence.

For Dash code changes, keep model/job behavior in the existing UI-neutral
services and shared utilities documented in `dash_app/DEVELOPMENT.md`. Browser
callbacks and hosted operations should reuse the same domain logic.
Store user intent and clear stale derived/override state when its selection
changes. Preserve current cancellation/admission semantics in the broker/JobStore
rather than adding a UI-only runner or another public manifest. When changing
profiling/polling, check the actual live graphs as well as retained compact
timing data and failure logs; status updates alone do not establish a live view.

## 5. Reports: publish atomically, then show them

For static reports, `doc/reports/README.md` is authoritative.  In particular:

1. Complete the investigation and render final PNG/SVG evidence into the
   report bundle; do not make a report whose figures are generated on viewer
   load.
2. Use `ReportBuilder` to stage and publish a complete bundle atomically.
   Update an existing investigation using the same report ID with
   `replace=True`; choose a new ID only for a genuinely separate report.
3. Keep the reproduction script and compact metadata beside the embedded
   evidence.
4. After publication, find the exact report under **Documents** and verify
   the current version is visible.

Private job manifests are temporary. Keep final figures, compact data,
snippets and reproduction scripts in the report bundle. Retain raw runs
in a named output directory.

If no dashboard is active and the user declined permission to launch one,
still publish a valid report when requested, but state its ID and path and
that it was not opened in Dash.

## 6. Communication and safety checks

Keep the user oriented without narrating every low-level request.  Say which
dashboard was selected, what is about to run, and where the result is visible.
For a potentially expensive compile, long SCM run, or tuning job, confirm that
the requested scope matches the visible settings before starting it.  Do not
claim that a plot or report was displayed until the matching browser view was confirmed.

When Dash cannot satisfy a request, check its available controls, state the
gap and apply the discovery and fallback rules above.

## Scope boundaries

- Dash needs one unambiguous live browser view and matching broker. Read its
  discovery/permission/fallback rules; do not silently start a replacement or
  guess between instances. A named Jenkins request uses Jenkins.
