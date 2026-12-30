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

After building the hosted export, run its Chromium test against a compatible guest
site with the example BOMEX data. The URL path must match the build.

```sh
CLUBB_CLIENT_TEST_SITE=https://carson.math.uwm.edu/sites/clubb/ \
  node dash_app/auto_llm_generated_tests/integration_tests/hosted_client.cjs
```

The test loads the browser bundle from disk. It checks all eight tabs, the
Fortran and JAX picker, the profile command preview, slider labels, mixing
length charts, themes and mobile navigation. It intercepts the BOMEX form
and simulates a refusal to test the warning dialog. It submits no jobs.
