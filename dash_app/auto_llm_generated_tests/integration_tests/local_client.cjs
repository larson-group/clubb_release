// Use a disposable browser context and an existing local checkout. No jobs are submitted.
const assert = require('node:assert/strict');
const { createRequire } = require('node:module');
const path = require('node:path');
const { chromium } = createRequire(path.resolve(__dirname, '../../client/package.json'))('playwright');
const url = new URL(process.env.CLUBB_LOCAL_TEST_SITE || 'http://127.0.0.1:23404/');
assert(['127.0.0.1', 'localhost', '[::1]'].includes(url.hostname));
const output = process.env.CLUBB_LOCAL_TEST_OUTPUT;

async function checkViewer(page, navigate) {
  // Leave installations with real SAM data untouched. Exercise both choices without a GPU.
  assert.equal(await page.locator('#atmoviewer-frame').count(), 0);
  await page.route('**/atmoviewer/examples.json', (route) => route.fulfill({ json: [] }));
  await navigate('atmoviewer');
  const viewer = page.frameLocator('#atmoviewer-frame');
  await viewer.getByText('No local 3D data found').waitFor();
  const selection = page.waitForEvent('filechooser');
  await viewer.getByRole('button', { name: 'Choose files' }).click();
  const picker = await selection;
  assert(picker.isMultiple());
  await picker.setFiles([]);

  await page.route('https://carson.math.uwm.edu/sites/atmoviewer/dashboard-v2/index.html*', (route) =>
    route.fulfill({ contentType: 'text/html', body: 'Hosted viewer' }),
  );
  await viewer.getByRole('button', { name: 'Browse online LES cases' }).click();
  await viewer.frameLocator('#carson iframe').getByText('Hosted viewer').waitFor();
  await viewer.getByRole('button', { name: 'Back to local' }).click();
  await viewer.locator('#carson').waitFor({ state: 'hidden' });
  await viewer.getByText('No local 3D data found').waitFor();
}

async function check(browser) {
  const page = await browser.newPage({ viewport: { width: 1480, height: 960 } });
  const errors = [];
  const id = (key) => page.locator('#' + key);
  const navigate = (tab) => page.locator('#nav [data-tab="' + tab + '"]').click();
  page.on('pageerror', (e) => errors.push(e.message));
  page.on('response', (r) => {
    if (r.status() >= 400) errors.push(r.status() + ' ' + r.url());
  });
  await page.route('**/*', (route) => {
    const request = route.request();
    const target = new URL(request.url());
    if (target.origin !== url.origin) {
      if (target.hostname !== 'carson.math.uwm.edu' || request.method() !== 'HEAD')
        errors.push('Unexpected remote request ' + target.pathname);
      return route.abort();
    }
    if (target.pathname === '/api') errors.push('Tried to submit a hosted request locally');
    return route.continue();
  });
  await page.goto(url.href);
  await id('side').waitFor();
  assert.equal(await id('nav').locator('button').count(), 9);
  assert.match(await id('target').innerText(), /Local/);
  await id('workers').filter({ hasText: /%/ }).waitFor();
  assert.equal(await id('open-carson').count(), 0);
  await id('target').click();
  const picker = id('picker');
  assert.equal(await id('pick-compiler').count(), 0);
  await picker.getByRole('button', { name: 'About workers' }).click();
  assert.match(await id('workers-help').innerText(), /separate tasks/);
  await picker.getByRole('button', { name: 'About batch size' }).click();
  assert(await id('workers-help').isHidden());
  assert.match(await id('batch-help').innerText(), /columns/);
  await page.keyboard.press('Escape');
  assert(await picker.isVisible());
  assert(await id('batch-help').isHidden());
  assert.equal(await id('compute-workers').inputValue(), await id('_dash-renderer').getAttribute('data-workers'));
  assert.equal(await id('compute-batch').inputValue(), '8');
  await id('compute-workers').fill('3');
  await id('compute-batch').fill('16');
  assert.equal(await picker.locator('[data-engine]').count(), 2);
  await picker.locator('[data-engine=jax]').click();
  await picker.locator('[data-device=cpu]').waitFor();
  // Exercise both preference sets on a CPU-only test machine without submitting work.
  const selectDevice = (data) => page.evaluate((data) =>
    window.dash_clientside.set_props('compile-run-jax-profile', { data }), data);
  await selectDevice('gpu');
  await page.waitForFunction(() => document.querySelector('#compute-batch').value === '4096');
  assert.equal(await id('compute-workers').inputValue(), '1');
  await selectDevice('cpu');
  await page.waitForFunction(() => document.querySelector('#compute-batch').value === '16');
  assert.equal(await id('compute-workers').inputValue(), '3');
  assert.doesNotMatch(await picker.innerText(), /Checking runners/);
  assert.equal(await picker.locator('[data-build]').count(), 0);
  await id('done').click();
  await navigate('run');
  await id('choices').filter({ hasText: 'JAX' }).waitFor();
  await id('target').click();
  await picker.locator('[data-engine=fortran]').click();
  await id('done').click();
  await id('choices').filter({ hasText: 'Fortran' }).waitFor();
  await page.waitForFunction(() => document.querySelector('#run-batch-size')?.value === '16');
  assert.equal(await id('run-max-tasks').inputValue(), '3');
  for (const name of ['run-max-tasks', 'run-batch-size']) assert(await id(name).isHidden());
  await page.getByRole('button', { name: 'bomex', exact: true }).first().click();
  await page.evaluate(() => {
    window.dashboardRunConsoleState.synchronizeInputs(
      ['bomex'],
      { action: 'error', cases: ['bomex'], message: 'Synthetic local submission failure' },
      null,
    );
  });
  await page.locator('#side [data-warning-open]').click();
  await id('warning-message').filter({ hasText: 'Synthetic local submission failure' }).waitFor();
  await id('warning-dismiss').click();
  await id('target').click();
  await id('picker-compile').click();
  await id('compile-start').waitFor();
  assert(await picker.isHidden());
  await navigate('profile');
  await id('profile-start').waitFor();
  await navigate('tune');
  await id('tune-tab-layout').waitFor();
  for (const name of ['tune-max-workers', 'tune-batch-size']) assert(await id(name).isHidden());
  assert.equal(await page.locator('[id$="-selected-build-badge"]').count(), 0);
  const traceback = Array.from({ length: 95 }, (_, i) => '  traceback line ' + i).join('\n');
  const job = {
    job_id: 'test-tuner', state: 'error', job: { log_path: '/example/worker.log' },
    status: { error_message: traceback, samples_evaluated: 7 },
  };
  const simulate = (tune) => page.evaluate((tune) => {
    window.dash_clientside.set_props('dashboard-broker-jobs', { data: { tune } });
  }, tune);
  await page.evaluate(() => window.dash_clientside.set_props('dashboard-job-interval', { disabled: true }));
  await simulate(job);
  const notice = page.locator('#side [data-warning-open]');
  await notice.filter({ hasText: 'Tune failed' }).click();
  assert.equal(await id('warning-message').textContent(), traceback);
  assert.match(await id('warning-context').innerText(), /7 samples/);
  assert.match(await id('warning-diagnostic').textContent(), /worker\.log/);
  assert.equal(await id('tune-tab-layout').getByText('traceback line', { exact: false }).count(), 0);
  await simulate(null);
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  assert.equal(await id('warning-dialog').isVisible(), true);
  await id('warning-dismiss').click();
  await simulate({ ...job, log_tail: 'another poll' });
  await page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  assert.equal(await notice.isVisible(), false);
  await simulate(null);
  await navigate('plots');
  await id('plots-tab-layout').waitFor();
  const spinner = await page.evaluate(async () => {
    const node = document.createElement('div');
    node.className = 'plots-load-message plots-load-message--busy';
    node.textContent = 'Updating…';
    document.body.append(node);
    const style = getComputedStyle(node);
    const states = [style.visibility, style.animationDelay];
    await new Promise((resolve) => setTimeout(resolve, 600));
    states.push(style.visibility);
    node.remove();
    return states;
  });
  assert.deepEqual(spinner, ['hidden', '0.5s', 'visible']);
  await page.locator('#plots-global-time-point [role=slider][aria-valuetext]').first().waitFor();
  if (output) {
    const run = page.locator('#output-list .output-pick').filter({ hasText: output }).first();
    await run.dragTo(id('plots-active-output-list'));
    await page.locator('.plots-output-active-item').filter({ hasText: output }).first().waitFor();
    await page.waitForFunction(
      () => {
        const graphs = [...document.querySelectorAll('#plots-plot-container .js-plotly-plot')];
        return (
          graphs.length >= 3 && graphs.every((g) => g._fullData?.some((t) => t.x?.length && t.y?.length))
        );
      },
      null,
      { timeout: 60000 },
    );
    console.log('Rendered three populated profiles from', output);
  }
  await checkViewer(page, navigate);
  await navigate('reports');
  await id('reports-view').waitFor();
  await navigate('misc');
  await id('misc-pages').waitFor();
  if (output) {
    const run = page.locator('#output-list .output-pick').filter({ hasText: output }).first();
    const folder = (await run.getAttribute('title')).split('\n').at(-1);
    const selection = () => page.evaluate(() => window.dash_component_api.getLayout('plots-output-dirs').props.data);
    const before = await selection();
    await run.dragTo(id('misc-pages').getByText('Fill Holes Viewer', { exact: true }));
    await id('hf-output-folder').waitFor();
    await page.waitForFunction((path) =>
      window.dash_component_api.getLayout('hf-output-folder').props.value === path, folder);
    await run.click();
    assert.equal(await id('nav').locator('[aria-current="page"]').getAttribute('data-tab'), 'misc');
    assert.deepEqual(await selection(), before);
  }
  await navigate('tutorial');
  await id('tutorial-start-equations').click();
  await id('equation-guide-groups').waitFor();
  await page.locator('#side .workspace-menu').click();
  await id('theme-toggle-button').click();
  await page.locator('#app-root.theme-light').waitFor();
  await page.locator('#side .workspace-menu').click();
  await page.setViewportSize({ width: 390, height: 844 });
  await id('burger').click();
  await navigate('run');
  await id('run-button').waitFor();
  assert.equal(await id('mobilePage').innerText(), 'Run');
  assert.equal(await id('side').isVisible(), false);
  // Simulate a two-build queue without touching either installed build.
  const inventory = {
    builds: [
      { name: 'accelerated', id: 'gpu', gpu: 'openacc', compiler: 'nvfortran', available: true,
        status: 'needs_rebuild', reason: 'needs rebuild' },
      { name: 'normal', id: 'cpu', gpu: 'none', compiler: 'gfortran', available: true,
        status: 'current', reason: 'current' },
    ],
  };
  await page.route('**/_dash-update-component', (route) => {
    if (route.request().postDataJSON()?.output !== 'runner-options.data') return route.fallback();
    return route.fulfill({ json: { multi: true, response: { 'runner-options': { data: inventory } } } });
  });
  const progress = (current) => page.evaluate((current) => {
    const compile = { state: current ? 'running' : 'finished',
      job: { kind: 'rebuild', build_paths: ['cpu', 'gpu'] },
      rebuild_progress: { current_path: current, completed_paths: current === 'cpu' ? [] : ['cpu'] } };
    const data = window.clubbRunnerCatalog.compileState({ compile }, null);
    window.dash_clientside.set_props('runner-compile-state', { data });
  }, current);
  await progress('cpu');
  await id('phoneTarget').click();
  await picker.locator('.picker-build.active [data-build=cpu]').waitFor();
  assert.deepEqual(await picker.locator('.build-kind').allTextContents(), ['CPU builds', 'GPU builds']);
  assert.equal(await picker.locator('.queued .build-state').innerText(), 'Queued');
  assert(await picker.locator('[data-rebuild=gpu]').isDisabled());
  assert.equal(await picker.evaluate((node) => node.scrollWidth <= node.clientWidth), true);
  await progress('gpu');
  await picker.locator('.picker-build.active [data-build=gpu]').waitFor();
  assert.match(await picker.locator('.active').evaluate((row) =>
    getComputedStyle(row, '::after').backgroundImage), /repeating-linear-gradient/);
  await progress(null);
  await picker.locator('.picker-build.stale [data-build=gpu]').waitFor();
  assert(await picker.locator('[data-rebuild=gpu]').isEnabled());
  assert.deepEqual(errors, []);
  console.log(
    'Local tabs, offline startup, runner choices, warnings, tutorial, theme and mobile navigation passed',
  );
}

(async () => {
  const browser = await chromium.launch();
  try {
    await check(browser);
  } finally {
    await browser.close();
  }
})().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
