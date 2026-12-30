# CLUBB Dash App

The [Carson dashboard](https://carson.math.uwm.edu/sites/clubb/) and a local
checkout use the same browser interface. Open the Carson link to use Larson
Compute in a hosted workspace. Launch locally to work with your checkout's
source, installed builds, cases, output folders and saved Tune revisions.

## Quick start

Install Python 3.12 or newer and Node.js with npm. From the repository root run

```bash
./launch_dashboard.sh
```

The first launch installs Python dependencies, prepares the pinned browser
tools and caches the client. Keep the terminal open while using the dashboard.
It opens in a browser, normally on port 23404. Running the launcher again
reopens this checkout's dashboard. The local server is for a single user on
loopback. Use the hosted service to share access.

**Local Compute** is the default on a local launch. The sidebar shows CPU
usage, available memory, the runner and the current build. When the browser
can reach Carson, **Larson Compute ↗** opens a separate hosted workspace.
Your local files, settings and running jobs stay on this machine. The local
dashboard can run without Carson. See the [client guide](client/README.md)
to build the hosted files or test the browser interface.

Open **Compute settings** in the sidebar to set **Workers** and **Preferred
batch size**. The browser remembers CPU and GPU choices separately. Local CPU
jobs default to the physical core count minus two (at least one worker) and
a batch of 8. GPU jobs default to one worker and a batch of 4096. Run uses the
batch preference for multicolumn jobs. Editable Tune studies use these defaults.
Profile retains its own sweeps. On Carson, Run uses one worker, Tune can use
up to four, and batches are capped at 64.

1. Choose **Runner** in the sidebar and select Fortran or JAX.
2. For Fortran, choose a build or create one in **Compile** or with
   `./compile.py`. JAX prepares its own environment on first use.
3. Open **Run**, select one or more cases and a destination, then click
   **Run selected**. The local default folder is `output/dash_default/`.
4. In **Plots**, activate that output folder and choose the case. Existing
   NetCDF files work without a new compile or run.

### Creating and editing cases

The Run tab's **Create Case** button in the **Custom cases** row opens a model-settings editor.
Choose **Defaults**, a catalog case or a saved case in **Start from**, then
enter a case name. Edit the name/value rows under each namelist heading;
booleans use a **false | default | true** slider when a catalog default exists,
and **false | unset | true** otherwise. Orange markers show changes from the starting point.
Blank cells restore catalog defaults or omit fields without a catalog default;
enter `""` for an explicit empty string and JSON notation for arrays.
**Default** restores the catalog's explicit value.
**Unset** omits an optional boolean that has no catalog default and uses the model
default; **false** and **true** explicitly set it. Click or drag between the three
positions, or use the arrow keys while the slider is focused.
The optional **Namelist preview → Update preview** displays the generated input.
The editor/converter does not check model validity or whether input files exist;
model validation happens downstream when you run.
**Close** keeps the current draft ready for reopening. Selecting a different
starting point replaces it; reloading the page clears unsaved edits.

**Save case** writes overrides relative to the catalog defaults in
`input/<name>.case.json`, an ignored local file, and selects it for the next run.
Saved copies inherit later changes to shared defaults. They appear in the **Custom cases** row below the
catalog buttons. To replace a catalog or saved case, use its existing name
and confirm the before/after values in the replacement popup. Catalog replacement
updates that case's overrides; other cases and shared defaults are preserved.

The saved name identifies the run and output; **runtype** identifies its physical
inputs and case-specific behavior. A BOMEX copy can have a new name while keeping
`runtype = bomex`. Defaults can be saved with incomplete or invalid model settings.
For a runnable case, supply its physical runtype, inputs and timing. LES
comparison defaults are separate from diagnostic `setfields.datafile` inputs;
copies retain their source comparison defaults while the physical runtype stays
the same. Copies with a changed runtype require comparison configuration before
they can be tuned against a benchmark.

Normal runs resolve cases solely from saved custom JSON or the
catalog. Dash edits and saves JSON; native namelists are generated for each run. Case settings are resolved when a queued
run starts, so edits made while waiting affect that run. The generated namelist
is retained with its output. Reload other already-open workflow tabs after
creating cases to refresh their case dropdowns.

### Choosing statistics

The Run tab offers **All**, **Standard**, and **Core** from
[`input/stats.jsonc`](../input/stats.jsonc). **Custom…** opens its
checkbox tree, with all branches initially collapsed. Expand a category to
choose individual variables. Each compact row shows the variable, units, grid
(thermo, momentum or surface), and long name; long rows scroll horizontally.
Selecting a parent
includes every variable below it, and mixed parents show a dash. The tall,
scrollable editor previews the selected registry definitions.
Search refines the tree as you type, matching names, descriptions, units, grids
and category paths (case insensitive; multiple words must all match). Matching
branches open automatically. **Clear search** restores the previous expanded
branches. Filtering preserves selections; category checkboxes still select the
whole category, including hidden variables. Each popup opening starts with an
empty search.
Draft checkbox changes, previews and popup reopening run locally in the browser;
opening and closing branches uses native disclosures. Apply and Save use the
shared Python stats helpers.
**Clear all**, then **Use selection**, disables statistics.

**Saved lists & presets** selects a named JSON preset or saved snapshot. In the custom editor,
**Save stats config** writes a new variable-name list to `input/<name>.stats.json`
and adds it to that list. These local snapshots are ignored by Git.
Names may contain letters, numbers, underscores and
hyphens; existing files are never overwritten. Snapshots retain their exact
variables even if the catalog changes, and can also be passed to `-stats` on
the command line. Reload the dashboard after editing the JSON hierarchy or
changing a saved/named preset outside the app.

The Run tab defaults to the **Standard** category.
Presets select only their own fields; combining a preset and category selects
their union, with each variable emitted once. Shared `-config` settings do not
change the selected stats.

### Choosing CPU or GPU for JAX

In the runtime chooser, select JAX and then the CPU or a compatible GPU tile.
NVIDIA choices show the physical GPU index and model. The chooser
remembers your preference in this browser. The first run may install the
selected runtime; a missing or incompatible GPU produces an error.

A selected GPU is used for all cases in that job; selecting it does not spread
the cases across multiple GPUs. Leave **Preallocate GPU memory** off for a
shared NVIDIA GPU. Enable it when you want up-front memory reservation; it is
unavailable for CPU and Metal.
See the [JAX guide](../clubb_jax/README.md#gpu-running) for
hardware requirements and command-line equivalents.

Fortran uses the selected compiled build, which you can change or
rebuild through the chooser. New Tune jobs use the selected Fortran or JAX loss
backend. Each saved revision keeps its runtime choice; Continue and result
reruns use that saved choice even if the chooser changes later.

## Basic Workflows

- **Run tab:** choose benchmark cases and settings, launch CLUBB, and watch the
  run output in the browser.
- **Profile tab:** measure runtime across process counts and batch sizes, then
  compare saved profiles. See [profiling](#profiling) for details.
- **Plots tab:** load one or more CLUBB output directories and make profile,
  time-height, time-series, budget, and subcolumn plots from the NetCDF files.
- **Tune tab:** configure and monitor tuning runs. Choose JAX CPU/GPU in the
  runtime chooser, or use a [Fortran build with Python bindings](#fortran-tuning) for the
  Fortran loss backend. Taylor diagrams, parameter spread and the parameter
  landscape are always shown and update automatically as new results arrive.
  Correlations, sensitivity and interactions are optional under **Additional
  plots**. Plot calculations run in the background, separately from live status,
  uptime and best loss.
- **Tutorial tab:** explore CLUBB concepts through interactive lessons,
  including a guide to the model equations and the ADG1 two-Gaussian explorer.
- **Documents tab:** browse PDF, Markdown and plain-text (`.txt`) files under [`doc/`](../doc/),
  including `README.md` files. Search by filename or relative path.
- **Misc tab:** open focused diagnostics such as the SAM w–rₜ neighborhood
  viewer, Mixing Length Trajectories explorer, and
  [Affine Coherence Mixing Length](#examine-coherent-mixing-lengths) diagnostic.
  Setup and implementation
  notes are in [DEVELOPMENT.md](./DEVELOPMENT.md#misc-subtabs).

### Examine coherent mixing lengths

Open **Misc → Mixing length → Affine Coherence Mixing Length** to see how
parcel launch properties and energy barriers affect the mixing distance.
The [diagnostic](misc_tab/affine_mixing_length_trajectories/) recomputes lengths
from one saved column and compares them with saved CLUBB profiles. The
[method description](../doc/coherence_mixing_length.md) explains coherence as
the fraction of assumed launch energies able to reach a level.

To create suitable input, first build Fortran as described in the quick start,
then run from the repository root:

```bash
./run_scripts/run_scm.py -stats all arm
```

Launch Dash, select that run's **Output directory** and **Case**, then choose
the grid column and record. **Add file by path → Load** opens a compatible
NetCDF file outside the discovered output folders. **Refresh** rescans files.
The loader requires the thermodynamic/PDF fields and saved directional lengths
listed in [`REQUIRED_VARIABLES`](misc_tab/mixing_length_trajectories/analysis.py);
a reduced statistics list may omit them.

The plots show parcel energy/buoyancy, the greatest energy deficit encountered
along each path, survival weights, directional/final lengths, and changes
between nearby records. In each matrix, launch altitude is horizontal and
target altitude vertical. A weight is statistical survival, not retained
parcel material. The energy display continues past deterministic stopping
points so adverse work remains visible.

The four parcel controls initialize from saved parameters when available.
The **Overwrite method** control changes how the recomputed trajectories
are combined: keep local reaches, extend maximum endpoints, or average by
arrival coherence. This is separate from the model's `Lscale_method` flag.
Changing **Maximum calculated altitude** creates a shorter calculation with
a new upper boundary; it does not just zoom the figure.

Controls update the diagnostic, leaving the saved curves and model files as
recorded. Saved statistics can be time averages, and this reader estimates the
surface floor using a fixed 40 m grid scale. The comparison therefore helps
explore behavior; it does not establish numerical parity with a model timestep.

## Advanced usage

### Fortran tuning

Fortran-backed Tune jobs require CLUBB's Python/F2PY
interface. JAX tuning uses its managed environment and needs no Fortran build.
Build the Fortran interface with:

```bash
./compile.py -python
```

The build prepares and uses the shared Python environment automatically, so
the compiled interface matches Dash's NumPy version. The interface is not
needed just to open the dashboard or configure Tune controls.

### Launch options

Pass application options through the launcher, for example:

```bash
./launch_dashboard.sh --port 23404 -debug
```

The dashboard launcher installs Dash packages into that environment with uv on
first launch. Use `./launch_dashboard.sh --help` for host, port, debug, and
threading options.
Dash serializes ordinary callbacks to protect NetCDF/HDF5 access; use
`--threaded` only for diagnostics on a stack known to be thread-safe.
`-debug` enables developer tools and reloading without changing that threading
default. Leave it off when comparing interaction performance.

Pages load on their first visit and retain their state when you switch tabs.
Tutorial lessons and Misc tools initialize individually; Compile, Run, Profile,
and Tune initialize independently. Their shared runner chooser stays available
across tabs, opens immediately, and checks builds and JAX readiness in the
background once per page session. Compile and the chooser share one build
catalog; compilation and deletion update it. Opening the chooser or changing
CPU/GPU preferences reuses that state. Selection paints from cached panels
without waiting for dashboard callbacks. **Refresh** rescans changes made
outside Dash. Runtime setup updates readiness without rediscovering devices.
Unvisited pages do not scan outputs or generate figures during startup. Saved
tab and control selections still restore on refresh.

The launcher supervises Dash and attempts recovery after a crash. Lifecycle
and broker details are in the
[development notes](./DEVELOPMENT.md#local-runtime).

### Profiling

Use **Profile** to choose a case, process counts, batch sizes, and repetitions.
The batch-size sweep defaults to `1,2,3,4,5,6,7,8,12,16,32,64` columns per
process for CPU targets and `256,512,1024,2048,4096` for GPU targets. Switching
between CPU and GPU resets that field; switching within the same device type
preserves your edits. JAX uses its selected CPU/GPU target. Compiled builds
currently use their OpenACC/OpenMP GPU build setting as a heuristic, even if
that build is run on a CPU. An explicit executable override does not change
this chooser-based default. Process counts are a separate sweep.

Results appear after each measured repetition; warmups are excluded from the
default plots. Saved profiles can be overlaid, compared with a baseline, or
viewed as process distributions and exclusive-cost decompositions.
JAX does not yet emit the native timer files required by Profile.

Reusing a profile name asks for confirmation before replacing the existing
profile. **Export selected** downloads complete profiles as a ZIP; **Import**
loads those ZIPs on another machine or checkout. Profiles include run and build
metadata so Dash can flag potentially incomparable results. Storage and update
details are documented in the
[development notes](./DEVELOPMENT.md#profile-results).

### Documents

Save finished reports as PDF, Markdown or plain text (`.txt`) under [`doc/`](../doc/), for example
[`sam-heatmap-color-signals.pdf`](../doc/sam-heatmap-color-signals.pdf). The
Documents tab discovers them automatically; search matches filenames and paths
relative to `doc/`. Files are grouped as PDFs, Markdown, then Text, with paths
sorted alphabetically within each group. Markdown includes `README.md` files.
Hidden paths and other formats are excluded. Plain text preserves spacing and line breaks without interpreting
Markdown or HTML. Text files use UTF-8. No index, manifest or publisher is required.

Finish the research before writing the document. Embed figures in a PDF, or keep
Markdown images beside the document. Raw runs, logs and other generated research
artifacts belong in a named `output/` directory.

Relative links in Markdown open their target file in a new browser tab, resolved
from the Markdown file's folder. Linked source files such as `.F90` and `.py`
open as plain text; PDFs and images use the browser viewer. Files outside `doc/`
must be tracked by Git. External links keep their original destinations.

To open a document through the semantic browser interface, use
`reports/open_document` with `{"path": "sam-heatmap-color-signals.pdf"}`.

### Plot loading

Enable **SAM LES** or **COAMPS LES** to compare against that case's configured
benchmark data. Enabling a source starts the shared
[LES finder/downloader](../input/scripts/confirm_les_data.py) in the background,
even if no plots are open yet. The button shows a spinner and **Loading…** while
its files are being found or downloaded. Model plots and controls remain usable;
the overlay appears automatically when ready. A failed download shows an error
beside the button; toggle the source off and on to retry. Turning it off or
switching cases prevents a late result from adding an unwanted overlay. An
already running download may finish and remain cached for later use.

Shared files and local downloads in `input/les_and_clubb_benchmark_runs` are reused.
Opening a case with LES sources disabled or listing outputs does not download
data. Custom expressions referencing `les.<field>` also prepare their LES source
in the background, then update automatically.


Time-height comparisons stack one panel per selected output directory, followed
by any enabled LES benchmark panels. Panels share axes and a color scale and
use the selected averaging interval. In comparison mode, choose a variable
with time and height dimensions in every selected output.

The output chooser keeps **Available** and **Active** folders together inside
one box, separated by a vertical divider. Click an available folder to move it
into the active side as a bubble; remove a bubble to return the folder to the
available side. Active bubbles flow onto additional lines. The compact view has
a fixed height and shows five available entries. Click the **Output folders ▾**
heading to expand both sides downward over the content below, without resizing
the header or plot area; click again to collapse. The expanded view includes all
available entries and scrolls for longer lists.

The chooser discovers folders when it first loads or when **Refresh outputs**
is clicked. **Refresh outputs** and **Add extra folder** sit in the chooser's
top bar. Adding an extra folder opens a path field in the expanded overlay and
accepts paths outside the discovered list.
Moving folders updates the selection immediately; metadata and figures load in background workers.
Existing figures stay visible with an updating label until replacements are
ready. Rapid changes apply only the latest selection. The selected case, plot
cards, and view controls survive a browser refresh; older saved workspaces
migrate automatically.

### PyPlotGen export

The **PyPlotGen** section in the top bar creates a static plot gallery from the
active output folders. Search the options selector, press **Enter** to add an
option, and repeat to select more. For example, search for `pdf` to select
`-pdf`, or add `-cases` and enter `bomex arm` in its value field to limit the
gallery to those cases. Options that take values show an additional field;
quote paths containing spaces. `-les` is selected initially and can be removed.

Click **Generate PyPlotGen** to start; the same button cancels an active export.
The completed gallery opens in a new tab and is stored under `output/pyplotgen/`.
Click **(?)** to see what PyPlotGen does and its complete command-line help.
The option list and help come from
[`pyplotgen.py -h`](../pyplotgen/pyplotgen.py), including requirements and option
restrictions. Dash supplies `-clubb` and `-output_dir` from the active folders
and export destination, so those and the help flags are excluded from selection.

### JULY_2017 statistics vs. 3-D recreation viewer

For a deliberately small comparison of horizontally averaged fields only,
use the JULY_2017 viewer in Dash.

It overlays the original JULY_2017 SAM profile statistic with the matching
resolved horizontal average recalculated from each 3-D recreation snapshot.
The recreated curve does not include any native SAM SGS contribution.

### Local runtime and job recovery

The launcher supervises the local Dash server. A checkout-specific broker
runs and monitors jobs independently of the browser. Refreshing a tab or
reloading the server reconnects to that work. Stopping the foreground
manager requests cancellation of its workers. Use the tabs to check progress
and stop jobs before closing the launcher.

The old MCP server and remote browser controls have been retired. Remove
any manual dashboard MCP connection from your editor. The broker's private
connection file is for the local app and its manager.

### LES Benchmark Overlays

The plots tab can overlay LES benchmark data for cases that define SAM or
COAMPS benchmark files in:

```text
pyplotgen/config/Case_definitions.py
```

The app offers the sources configured for each case, even before their files
are available locally. Enable **SAM** or **COAMPS** to include that source in
the plots. A background worker uses the shared
[LES finder/downloader](../input/scripts/confirm_les_data.py) to reuse existing
files or download missing ones; an input symlink is optional. See
[plot loading](#plot-loading) for progress and retry behavior, and
[acquiring LES benchmark data](../input/README.md#acquiring-les-benchmark-data)
for search locations, download placement and standalone use.

### Shared UI components

Reusable themed overlay notecards live in `dash_app/shared/notecard.py`, with
their common styles in `dash_app/assets/05_shared_modal.css`. `notecard`
supports small, medium, large, and full-window panels with arbitrary Dash
content. Plot-card help and tutorial explanations use the same component as the
Compile tab source-check log; plot-family help text is centralized in
`dash_app/plot_tab/plot_types/help_content.py`.

### Development and tests

Run the Dash test suite with the dashboard environment:

```bash
bash human_reviewed_tests/run_pytests.sh -dash
```

To exercise both browser modes, see the [Chromium checks](client/README.md#verify-the-client).

The manual **Mixing Length Trajectories** check compares legacy parcels
(`Lscale_method=1`) with Fortran at saved record 612. ARM defaults to the
coherent method (`3`), which has a separate **Affine Coherence Mixing Length**
panel. To prepare the legacy reference, use a compiled Fortran build and
save all statistics for 625 timesteps.

```bash
mkdir -p output/tests/dash_arm
printf '%s\n' '{"model":{"Lscale_method":1}}' > output/tests/dash_arm/flags.json
python3 run_scripts/run_scm.py arm -stats all -max_iters 625 \
  -flags output/tests/dash_arm/flags.json -output_dir tests/dash_arm
python3 dash_app/auto_llm_generated_tests/integration_tests/run_dash_mixing_length_test.py \
  -stats_file output/tests/dash_arm/arm_stats.nc
```

The check compares the mixing-length profiles, parcel paths and figure data.
It does not generate the reference run, and missing input or a failed numerical
assertion fails the check. It is separate from the `clubb_dash` pytest job.

See [DEVELOPMENT.md](./DEVELOPMENT.md) for UI conventions, service boundaries,
and how runtime selections are recorded in jobs.
