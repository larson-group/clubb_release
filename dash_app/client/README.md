# Dashboard browser client

The [local launcher](../README.md) and the Carson site use one TypeScript
entry point, shared tab layouts, styles and Dash component renderer. Both
use the same sidebar, compute picker, workspace controls and warning dialog.

## Local launch

Run `./launch_dashboard.sh` from the CLUBB root. Install Node.js and npm
before the first launch. The launcher installs the packages locked in this
directory and builds a local bundle automatically. A cached launch needs
neither npm nor Carson. After editing TypeScript, restart the launcher to
pick up the new bundle.

Local mode uses live Dash callbacks and checkout-specific worker processes.
The browser makes a credential-free reachability check for the Carson link.
Following that link starts a separate hosted session. No job settings,
outputs or local connection tokens are forwarded.

## Link to a tab

Append `?tab=plots` or `?tab=atmoviewer&case=bomex` to the dashboard URL.
A tab link takes precedence over the last saved tab. Back and Forward move
between tabs without reloading the dashboard. The optional case selects
the opening LES run when available.

## Use a saved output

Use **Outputs** in the left sidebar from any tab. Local sessions automatically
list readable `*_stats.nc` results in this checkout’s `output/` and its
immediate run folders. Use **+** in Plots to choose a deeper or external
folder explicitly. The sidebar refreshes as runs finish. The refresh button
also checks disk directly. Hosted sessions list the current visitor’s outputs
and the BOMEX example. Hover over a folder to see its cases or search by
folder or case name.

- **Plots** accepts multiple runs. Drag a folder onto the tab or hold it
  there to switch pages, then drop it on the highlighted controls or graph
  area. The colored markers match the selected folders in Plots.
- **Misc** accepts one run per tool. Hold a folder over Misc, then drop it
  onto **Mixing Length Trajectories**, **Affine Coherence Mixing Length**
  or **Fill Holes Viewer**. Each tool keeps the current case when available.
  Local mixing length tools skip files missing the required fields.
- **AtmoViewer** shows folders containing the current LES case in a separate
  **Suggested** list above all outputs. It scrolls independently and puts the
  most recently updated folders first. Click a folder to expand its cases,
  then select a case or drag it onto **Profiles**. Dragging the whole folder
  opens the same case chooser.

The arrow beside a folder lists its cases on any tab. Clicking the folder
name in Misc uses the active tool if it accepts outputs. Outside AtmoViewer
and those tools, clicking adds the folder to Plots. Check marks show the
active selection. The folder menu also offers **Add to Plots**.

Right-click a run or choose **…** to remove it from Plots, change its
display name, or hide it from the sidebar. Display names and hidden items
are saved in this browser. These actions leave the original files intact.

For a local run, choose **… → Delete folder…** to review the actual directory,
cases, filenames and total size. **Delete permanently** removes the entire
listed folder, including logs and inputs. This cannot be undone. The sidebar
refuses active runs, changed folders, nested directories and links. It never
deletes the output root, external folders or hosted results.

On desktop, drag the sidebar’s right edge to change its width. Drag the
divider above Outputs to change the list height. Both dividers also accept
arrow keys and remember their size in this browser. Double-click to reset.

## Open AtmoViewer

Select **AtmoViewer** next to **Plots**. The local dashboard opens the first
available SAM run. Use **Case** to switch runs or **Open files** to select
snapshots from one grid. Switching dashboard tabs preserves the view.

If no local 3D data is found, **Choose files** reads NetCDF or SAM snapshots
in your browser. You can drag files into the viewer too. **Browse online LES cases**
opens the Carson viewer with precomputed LES profiles. You can drag a local
output onto **Profiles** here too. **Back to local** restores your earlier
scene, files and comparison.
The hosted dashboard bundles the same viewer as the local dashboard and
reads 3D data and profiles from Carson’s existing `/sites/atmoviewer/` library.

Local discovery uses CLUBB’s benchmark search order under
`input/les_and_clubb_benchmark_runs`, `/home/pub/les_and_clubb_benchmark_runs`
and `~/les_and_clubb_benchmark_runs`. It checks known SAM `OUT_3D` and
`3D_output` directories for classic `*_micro.nc` snapshots. Time-height
benchmarks alone cannot provide a 3D scene. Discovery never downloads data.
Local files stay local. The joint PDF needs compatible W, RT, THL and RC
fields. For catalogued local cases, a browser worker computes the selected
profiles from each displayed snapshot. It reads just the fields those plots
need. The **Loaded** scale covers the frames already computed for that plot.
The online library provides precomputed profiles.

### Compare CLUBB and LES

1. Open `?tab=atmoviewer&case=bomex`. Without local snapshots, click
   **Browse online LES cases** and check that **Case** shows BOMEX.
   Choose a completed run with saved profile statistics in **Outputs**.
   Local comparisons read discovered `*_stats.nc` files under `output/`.
2. Drag the folder to **Profiles** or select a case from the expanded folder.
   Confirm the case, column if needed, experiment start and frame coverage.
   Check the original setup before accepting a case-name suggestion. Where
   available, the local dashboard checks the retained job manifest and
   completed batch checksum. This confirms the output file’s source.
   The LES forcing and physical setup still need review.
3. Select **Compare profiles**. Each open plot with a match gains a dashed
   CLUBB curve. If none match, the viewer opens the first compatible plot.
   Use **Add plot** and **CLUBB only** to see matches for that run. A solid
   line shows the resolved LES statistic. Hover for the nearest CLUBB level
   and its actual height. Each line uses its native levels, with breaks at
   missing values. Removing one plot keeps the comparison on the others.
   Switching LES cases clears it. A different case appears as **Exploratory**.

Both clocks use elapsed seconds since the experiment began. For a restarted
run, enter the original experiment start on the output’s model clock.
The viewer preserves the SAM step numbers, including any missing hours.
When the file declares `(start, end]` means, a frame at 60 s uses the first
minute and a frame at 90 s uses the second. Without interval metadata,
including the current hosted API, only coincident timestamps match. Gaps
leave the CLUBB curve blank. The viewer reads and caches each selected field
once per comparison. If you overwrite a local result, select it again before
adding more plots.

### Which profiles have a CLUBB counterpart?

The viewer checks the variables and units saved in the run. These 23 use the
same field names on both sides.

| Statistic | LES and CLUBB fields |
| --- | --- |
| Vertical velocity moments | `wp2`, `wp3`, `wp4` |
| Scalar means | `rtm`, `thlm`, `rcm` |
| Scalar moments | `rtp2`, `thlp2`, `rcp2`, `rtp3`, `thlp3` |
| Fluxes and covariances | `wprtp`, `wpthlp`, `wprcp`, `rtpthlp`, `rtprcp`, `thlprcp` |
| Mixed moments | `wp2rtp`, `wp2thlp`, `wp2rcp`, `wprtp2`, `wpthlp2`, `wprtpthlp` |

Three more plots explain the different diagnostics on the chart.

| LES | CLUBB | Interpretation |
| --- | --- | --- |
| `wm` | `wm_zt` or `wm` | The mean of saved SAM W can differ from prescribed large-scale motion. |
| `skw` | `Skw_zt` | The LES uses the PyPlotGen denominator (wp2 + 0.0016 m²/s²) raised to 1.5. CLUBB uses the run’s regularization and limits. |
| `liq_frac` | `cloud_frac` | LES counts cells with RC > 0. CLUBB integrates cloud probability over its PDF. |

Raw skewness (`skw_raw`) and the fourth scalar moments (`rtp4`, `thlp4`)
remain LES-only. The viewer never estimates a missing field from other
saved statistics.

Installed SAM snapshots supply W, RT, THL and RC as needed. The online
library supplies precomputed profiles. Both use instantaneous horizontal
population moments about each level’s mean. These exclude subgrid terms,
even where Plots or PyPlotGen can add subgrid contributions from a SAM
benchmark. THL uses the stored field without an ice correction.

The [versioned LES catalog](../atmoviewer/viewer/atmoviewer.json) records
dataset identity, grid shape, step duration, experiment offset and suggested
CLUBB preset. Each distinct realization gets a separate entry. An optional
`sam_benchmark_runs/atmoviewer.json` in the benchmark collection can supply
the same schema for an installed series. A conflicting entry disables
comparison for that series. Discovery still determines the available frames.
Manual file selections without a catalog entry remain viewable in 3D.

### How local outputs reach the online viewer

Open the local dashboard on a loopback address such as `127.0.0.1` or
`localhost`. The online frame reports its catalog ID, clock, frame times and
panel position over a browser message channel. The local dashboard validates
the clock, reads one column and matches it to the online frames. Confirming
the comparison shares the matched IDs, time labels and exploratory flag with
the Carson frame inside the browser. It can request the aligned values,
heights and scale for each matched ID in that selection. The local file,
path and job details stay on the local side. No result is uploaded to Carson.
Switching the scene invalidates the old selection. Playback reads the chosen
column from memory.

The companion is a copy of the hosted build's `dist/atmoviewer/` at
`/sites/atmoviewer/dashboard-v2/` on Carson. It uses the existing public LES
catalog, profiles and byte ranges. Keep this directory separate from the
standalone viewer. Publish an incompatible protocol under a new versioned
path so older dashboards retain their connection.

## Hosted export

Use a clean Git checkout with Python 3.12 or newer, Node.js and npm. Run
these commands from the repository root with the default CLUBB environment.

```sh
python3 utilities/setup_python_venv.py dash
npm ci --prefix dash_app/client
.venv-python/bin/python -m dash_app.client
```

The builder runs the TypeScript checks, bundles the client and generates
`dash_app/client/dist/`. It reads the working copies of Git-tracked files.
Add new layouts, case data and documents to Git before building. Review
changes to those files before publishing. Ignored cases, local outputs,
installed model builds and untracked documents stay out of the build.

The default site is `/sites/clubb/`. To use a different URL path, run
`.venv-python/bin/python -m dash_app.client -site /example/`. Use a leading
and trailing slash. The page requires these routes on the same origin.

| Path under the site | Purpose |
| --- | --- |
| `port/` | Serve the contents of `dist/`, including the Dash component libraries and documents. |
| `port/index.html` | Entry point. The site root can serve this page too. |
| `api?studio` | Existing dashboard service accepting JSON POST requests with the visitor's session cookie. |

Publish the generated files together. The build does not install or update
the service. A static file server alone cannot supply a session or run jobs.

## Changing a tab

1. Start with the shared tab factory. [layout.py](layout.py) applies hosted
   limits, keeps one machine picker and removes local process controls.
   [catalogs.py](catalogs.py) builds the editor templates, help and presets.
2. Add browser behavior in [src](src/) and register it in [main.ts](src/main.ts)
   or the tab's existing initializer. [export.py](export.py) includes shared
   styles and lists the JavaScript handlers used in both modes. It exports
   browser callbacks only. Python callbacks from the local broker need a
   corresponding service operation to run online.
3. Use [core.ts](src/core.ts) for requests. The `start` response supplies
   the visitor scope and available hardware. The client reads `jobs` and
   `detail`, submits a `dashboard` request with a unique key and form, and
   uses `cancel` for cancellation. The service must enforce ownership and
   resource limits on every request.

## Verify the client

Run the dashboard tests with `human_reviewed_tests/run_pytests.sh -dash`.
For just the hosted Python checks, append `-k hosted_client`.

Check the profile calculations, field matching and time alignment without
starting a server or opening any LES files.

```sh
node --test dash_app/auto_llm_generated_tests/integration_tests/atmoviewer.mjs
```

Install Chromium once, then run the local check against a running checkout.
Adjust the port if needed. To include real plots, set `CLUBB_LOCAL_TEST_OUTPUT`
to an available folder name containing a completed case with standard statistics.

```sh
dash_app/client/node_modules/.bin/playwright install chromium
CLUBB_LOCAL_TEST_SITE=http://127.0.0.1:23404/ \
  node dash_app/auto_llm_generated_tests/integration_tests/local_client.cjs
```

The local check uses a fresh browser context, blocks external requests and
submits no jobs. It checks the sidebar and runner preferences across lazy
tabs, local controls, a tutorial, themes and mobile navigation.

To exercise local output against online LES, use a dashboard with no installed
snapshots and a completed six-hour BOMEX run at one-minute intervals. Replace
`control` with that folder's name. If the folder also contains ARM, the check
opens its profile at 09:30 elapsed time. Set `CLUBB_TEST_STAGED=1` to simulate missing
local snapshots and test a freshly built companion before publication. Both
modes read real LES ranges from Carson.

```sh
CLUBB_LOCAL_TEST_OUTPUT=control \
  node dash_app/auto_llm_generated_tests/integration_tests/online_profiles.cjs
```

After building the hosted export, run its Chromium test against a compatible guest
site with the example BOMEX data. The URL path must match the build.

```sh
CLUBB_CLIENT_TEST_SITE=https://carson.math.uwm.edu/sites/clubb/ \
  node dash_app/auto_llm_generated_tests/integration_tests/hosted_client.cjs
```

The test loads the browser bundle from disk. It checks all nine tabs, the
Fortran and JAX picker, the profile command preview, slider labels, mixing
length charts, themes and mobile navigation. It intercepts the BOMEX form
and simulates a refusal to test the warning dialog. It submits no jobs.
