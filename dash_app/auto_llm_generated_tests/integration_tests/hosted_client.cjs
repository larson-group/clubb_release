// Exercise the local bundle in a fresh guest browser against a compatible
// dashboard service. Only the explicitly listed read operations reach the server.
const assert = require('node:assert/strict');
const path = require('node:path');
const fs = require('node:fs');
const { createRequire } = require('node:module');
const client = path.resolve(__dirname, '../../client');
const { chromium } = createRequire(path.join(client, 'package.json'))('playwright');
const dist = path.join(client, 'dist');
const base = process.env.CLUBB_CLIENT_TEST_SITE;
assert(
  base && base.endsWith('/'),
  'Set CLUBB_CLIENT_TEST_SITE to the configured dashboard URL with a trailing slash',
);
const allowed = new Set([
  'start',
  'capabilities',
  'settings',
  'jobs',
  'labview',
  'preview',
  'adg',
  'plot',
  'meta',
  'data',
]);
const experiments = new Set(['catalog', 'settings', 'plan', 'compare']);

const intercepted = [];
const rejection = 'Test submission stopped inside Chromium';

async function routeRequest(route, failures) {
  const request = route.request();
  const url = new URL(request.url());
  if (url.href === base + 'api?studio' && request.method() === 'POST') {
    const { action, task, form } = request.postDataJSON();
    // Never forward a submission. Verify the form and simulate a service refusal.
    if (action === 'dashboard' && form?.job === 'run') {
      intercepted.push(form);
      return route.fulfill({ json: { error: rejection } });
    }
    if (allowed.has(action) || (action === 'experiment' && experiments.has(task))) {
      return route.continue();
    }
    failures.push('Unexpected API operation ' + action + ' ' + (task || ''));
    return route.abort();
  }
  url.search = '';
  if (request.method() === 'GET' && url.origin === new URL(base).origin &&
      /^\/sites\/atmoviewer\/(examples\.json|profiles\/bomex-[a-f0-9]+\.nc|runs\/bomex\/[0-9]+\.nc)$/.test(url.pathname))
    return route.continue();
  if (request.method() === 'GET' && (url.href === base || url.href.startsWith(base + 'port/'))) {
    const name =
      url.href === base ? 'index.html' : decodeURIComponent(url.href.slice((base + 'port/').length));
    const file = path.resolve(dist, name);
    if (file.startsWith(dist + path.sep) && fs.existsSync(file) && fs.statSync(file).isFile()) {
      return route.fulfill({ path: file });
    }
  }
  failures.push('Missing local resource ' + url.pathname);
  return route.abort();
}

async function tab(page, name) {
  await page.locator('#nav button').first().waitFor({ state: 'attached' });
  if ((await page.locator('#burger').isVisible()) && !(await page.locator('#side').isVisible()))
    await page.locator('#burger').click();
  return page.locator('#nav').getByRole('button', { name, exact: true }).click();
}

const ps = (page, id) => page.evaluate((id) => window.dash_component_api.getLayout(id)?.props, id);

async function checkViewer(page) {
  // Intercept the viewer itself. This suite never needs a GPU or LES files.
  const url = base + 'port/atmoviewer/index.html';
  const viewer = page.locator('#atmoviewer-frame');
  assert.equal(await viewer.count(), 0);
  let loads = 0;
  await page.route(url, (route) => {
    loads++;
    return route.fulfill({ contentType: 'text/html', body: '<input aria-label="Case">' });
  });
  await tab(page, 'AtmoViewer');
  const choice = page.frameLocator('#atmoviewer-frame').getByLabel('Case');
  await choice.fill('bomex');
  assert.equal(await viewer.getAttribute('src'), url);
  assert.equal(await viewer.getAttribute('referrerpolicy'), 'no-referrer');
  await tab(page, 'Plots');
  await viewer.waitFor({ state: 'hidden' });
  await tab(page, 'AtmoViewer');
  await viewer.waitFor();
  assert.equal(await choice.inputValue(), 'bomex');
  assert.equal(loads, 1);
  assert.equal(new URL(page.url()).searchParams.get('tab'), 'atmoviewer');
  await page.goBack();
  await viewer.waitFor({ state: 'hidden' });
  await page.goForward();
  await viewer.waitFor();
  assert.equal(await choice.inputValue(), 'bomex');
}

async function check(page) {
  const id = (s) => page.locator('#' + s);
  const key = await page.evaluate(async (base) => {
    const r = await fetch(base + 'api?studio', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: '{"action":"start"}',
    });
    const { capabilities, catalog, scope } = await r.json();
    if (
      catalog.builds.python ||
      capabilities.machines.some((m) => m.routes.some((r) => r.implementation === 'python'))
    )
      throw Error('Obsolete runner in dashboard inventory');
    const key = 'clubb.hosted.runner.' + scope;
    localStorage.setItem(key, JSON.stringify(['', 'python']));
    return key;
  }, base);
  await page.reload({ waitUntil: 'domcontentloaded', timeout: 45000 });
  await tab(page, 'Run');
  assert.deepEqual(await page.evaluate((k) => JSON.parse(localStorage.getItem(k)), key), [
    '',
    'fortran',
  ]);
  const colors = await page
    .locator('#nav button .ico:first-child')
    .evaluateAll((nodes) => nodes.map((x) => getComputedStyle(x).backgroundColor));
  assert.equal(new Set(colors).size, colors.length);
  await id('target').click();
  const picker = id('picker');
  await id('compute-workers').fill('3');
  await id('compute-batch').fill('4096');
  await id('compute-batch').blur();
  assert.equal(String((await ps(page, 'run-max-tasks')).value), '1');
  assert.equal(Number((await ps(page, 'run-batch-size')).value), 64);
  assert.deepEqual(await picker.locator('[data-engine]').allTextContents(), ['Fortran', 'JAX']);
  await picker.locator('[data-engine=jax]').click();
  assert.equal(await picker.locator('[data-build]').count(), 0);
  assert(await picker.locator('[data-device=gpu]').isDisabled());
  await id('done').click();
  await tab(page, 'Profile');
  await id('choices').filter({ hasText: 'JAX' }).waitFor();
  await page.getByText('Advanced runner options', { exact: true }).click();
  await id('profile-command-preview').filter({ hasText: '-jax=cpu' }).waitFor();
  await id('target').click();
  await picker.locator('[data-engine=fortran]').click();
  assert((await picker.locator('[data-build]').count()) > 0);
  await id('done').click();
  await tab(page, 'Run');
  await page.mouse.move(5, 5);
  await tab(page, 'Compile');
  await id('compile-start').waitFor();
  await tab(page, 'Tune');
  await id('tune-machines').waitFor();
  assert.equal((await ps(page, 'tune-max-workers')).value, 3);
  assert.equal((await ps(page, 'tune-batch-size')).value, 64);
  for (const name of ['tune-max-workers', 'tune-batch-size']) assert(await id(name).isHidden());
  await tab(page, 'Documents');
  await id('reports-view').locator('iframe').waitFor();
  // Use only this guest's example. Test the same drop as for a completed job.
  const example = page.locator('.output-pick').filter({ hasText: 'BOMEX' }).first();
  await example.waitFor();
  assert.equal(await example.innerText(), 'BOMEX');
  assert.match(await example.getAttribute('title'), /\nbomex\n/);
  const railWidth = async () => (await id('side').boundingBox()).width;
  const width = await railWidth();
  const grip = id('rail-grip');
  const box = await grip.boundingBox();
  await page.mouse.move(box.x + 5, box.y + 32);
  await page.mouse.down();
  await page.mouse.move(box.x + 85, box.y + 32, { steps: 8 });
  await page.mouse.up();
  assert.equal(await railWidth(), width + 80);
  assert.equal((await id('app-root').boundingBox()).x, width + 80);
  await id('fold').click();
  assert(await grip.isHidden());
  await id('fold').click();
  assert.equal(await railWidth(), width + 80);
  await grip.press('ArrowLeft');
  assert.equal(await railWidth(), width + 64);
  await grip.dblclick();
  assert.equal(await railWidth(), width);
  const plots = page.locator('#nav [data-tab="plots"]');
  await example.dragTo(plots);
  await id('plots-tab-layout').waitFor();
  await page.locator('.plots-output-active-item[data-output="/examples/bomex"]').waitFor();
  await grip.press('End');
  const header = page.locator('.plots-directory-case-selector');
  assert(await header.evaluate((el) => el.scrollWidth <= el.clientWidth));
  await grip.dblclick();
  await example.click();
  assert.equal((await ps(page, 'plots-output-dirs')).data.filter((s) => s === '/examples/bomex').length, 1);
  await id('output-search').click();
  await id('output-query').fill('nothing-matches-this-output');
  assert.equal(await example.count(), 0);
  await id('output-query').fill('bomex');
  await example.waitFor();
  await id('output-search').click();
  await id('output-fold').click();
  await example.waitFor({ state: 'hidden' });
  await id('output-fold').click();
  await example.waitFor();
  for (const slider of ['time-point', 'time-range', 'height-range']) {
    const handle = id('plots-global-' + slider)
      .locator('[role=slider][aria-valuetext]')
      .first();
    await handle.waitFor({ state: 'attached' });
    const label = await handle.getAttribute('aria-valuetext');
    assert(label && label !== 'NaN');
    assert.equal(
      await handle.evaluate((node) => getComputedStyle(node, '::after').content),
      JSON.stringify(label),
    );
  }
  await checkViewer(page);
  await tab(page, 'Tutorial');
  await id('tutorial-pages').waitFor();
  await id('fold').click();
  await tab(page, 'Misc');
  assert.equal(await id('nav').locator('[aria-current="page"]').getAttribute('data-tab'), 'misc');
  await id('fold').click();
  const charts = async (t, n) => {
    await id(t + '-metrics')
      .locator('.mlt-metric-card')
      .first()
      .waitFor({ timeout: 45000 });
    await page.waitForFunction(
      (n) => {
        const plots = [...document.querySelectorAll('.mlt-graph .js-plotly-plot')];
        return (
          plots.length === n &&
          plots.every(
            (x) => x.data?.length && x._fullLayout?._size?.w > 0 && x.querySelector('.gtitle'),
          )
        );
      },
      n,
      { timeout: 25000 },
    );
    const hidden = await page.locator('.mlt-graph').evaluateAll((nodes) =>
      nodes
        .filter((x) => {
          const layers = [...x.querySelectorAll('.svg-container > .main-svg')];
          return (
            x.clientWidth < 1 ||
            layers.length < 2 ||
            layers
              .slice(1)
              .some((layer) => getComputedStyle(layer).backgroundColor !== 'rgba(0, 0, 0, 0)')
          );
        })
        .map((x) => x.id),
    );
    assert.deepEqual(hidden, [], 'Plotly overlays cover ' + hidden.join(', '));
    assert.equal(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth), 0);
    console.log(t, n, 'visible graphs');
  };
  await charts('mlt', 8);
  await page.mouse.move(10, 8);
  const old = (await ps(page, 'mlt-record')).value;
  const record = id('mlt-record').getByRole('slider');
  await record.focus();
  await page.keyboard.press('ArrowLeft');
  await id('mlt-time-label')
    .filter({ hasText: 'record ' + (old - 1) + ' ' })
    .waitFor();
  const subtab = (s) => id('misc-pages').getByText(s, { exact: true }).click();
  const selected = (await ps(page, 'plots-output-dirs')).data;
  await example.click();
  assert.equal((await ps(page, 'dashboard-tabs')).value, 'misc');
  assert.equal((await ps(page, 'mlt-file')).value, 'example:bomex');
  await example.dragTo(id('misc-pages').getByText('Affine Coherence Mixing Length', { exact: true }));
  await id('amlt-case').waitFor();
  assert.equal((await ps(page, 'amlt-output-directory')).value, 'example');
  assert.equal((await ps(page, 'amlt-case')).value, 'example:bomex');
  assert.deepEqual((await ps(page, 'plots-output-dirs')).data, selected);
  await charts('amlt', 5);
  await id('amlt-parcel-matrix-figure')
    .locator('.heatmaplayer image')
    .first()
    .waitFor({ state: 'attached' });
  await id('amlt-parcel-matrix-figure').evaluate((e) => e.scrollIntoView({ block: 'center' }));
  await page.mouse.move(10, 10);
  const before = await id('amlt-metrics').innerText();
  await id('amlt-overwrite-mode').getByText('No overwrite', { exact: true }).click();
  await page.waitForFunction((v) => document.getElementById('amlt-metrics').innerText !== v, before, {
    timeout: 30000,
  });
  await subtab('Mixing Length Trajectories');
  await charts('mlt', 8);
  assert.equal((await ps(page, 'mlt-record')).value, old - 1);
  await page.locator('#side .workspace-menu').click();
  await id('theme-toggle-button').click();
  await page.locator('#side .workspace-menu').click();
  assert(await page.locator('#app-root.theme-light').count());
  await charts('mlt', 8);
  await subtab('Affine Coherence Mixing Length');
  await charts('amlt', 5);
  assert.equal((await ps(page, 'amlt-overwrite-mode')).value, 'no_overwrite');
  await page.setViewportSize({ width: 390, height: 844 });
  await charts('amlt', 5);
  await id('burger').click();
  assert(await grip.isHidden());
  await id('nav').waitFor();
  await tab(page, 'Run');
  assert.equal(await id('mobilePage').innerText(), 'Run');
  assert.equal(await id('side').isVisible(), false);
  await page.setViewportSize({ width: 1480, height: 960 });
  assert(await id('run-max-tasks').isDisabled());
  await page.getByRole('button', { name: 'bomex', exact: true }).first().click();
  await page.waitForFunction(() =>
    window.dash_component_api.getLayout('run-selected-cases').props.data.includes('bomex'),
  );
  await id('run-opt-out-dir').fill('browser_test');
  await id('run-opt-out-dir').press('Tab');
  await id('run-button').click();
  const notice = page.locator('#side [data-warning-open]');
  await notice.waitFor();
  assert.equal(intercepted.length, 1);
  const [run] = intercepted;
  assert.deepEqual(run.cases, ['bomex']);
  assert.equal(run.implementation, 'fortran');
  assert.equal(run.workers, 1);
  assert(run.batch > 0 && run.batch <= 64);
  assert.equal(run.output, 'browser_test');
  await notice.click();
  assert.equal(await id('warning-message').innerText(), rejection);
  await id('warning-dismiss').click();
  assert.equal(await notice.isVisible(), false);
  console.log(
    'Runner migration, chart layers, themes, mobile navigation, intercepted BOMEX form and warning passed',
  );
}

async function main() {
  const browser = await chromium.launch({ headless: true, args: ['--enable-unsafe-swiftshader'] });
  const failures = [];
  try {
    const page = await browser.newPage({
      viewport: { width: 1480, height: 960 },
      serviceWorkers: 'block',
    });
    page.on('pageerror', (error) => failures.push(error.message));
    page.on('response', (r) => {
      if (r.status() >= 400) failures.push(r.status() + ' ' + new URL(r.url()).pathname);
    });
    await page.route('**/*', (route) => routeRequest(route, failures));
    await page.goto(base, { waitUntil: 'domcontentloaded', timeout: 45000 });
    await page.locator('#nav button').first().waitFor({ timeout: 40000 });
    await check(page);
    const viewer = base + 'port/atmoviewer/index.html?case=bomex';
    await page.goto(base + '?tab=atmoviewer&case=bomex&other=private');
    const atmo = page.frameLocator('#atmoviewer-frame');
    await atmo.locator('#caseName').filter({ hasText: 'BOMEX' }).waitFor();
    await atmo.locator('[data-plot=wp2] .profileReadout strong').first().waitFor();
    await page.locator('#output-list .output-pick').filter({ hasText: 'BOMEX' }).first().click();
    await page.locator('.output-cases .suggested').first().click();
    await page.locator('#compare-output [type=submit]').click();
    await atmo.locator('#compareTime').filter({ hasText: 'exact time' }).waitFor();
    await atmo.locator('[data-plot=wp2] .clubb strong').waitFor();
    await atmo.locator('#addPlot').click();
    await atmo.locator('#matchesOnly').click();
    const second = atmo.locator('.choice:not([data-plot=wp2])').first();
    await second.locator('.matched').waitFor();
    const field = await second.getAttribute('data-plot');
    await second.click();
    await atmo.locator('#plotDone').click();
    await atmo.locator('[data-plot=' + field + '] .clubb strong').waitFor();
    console.log('Hosted profiles on native grids', 'wp2', field);
    await atmo.locator('#timeline').press('Home');
    await atmo.locator('#compareTime').filter({ hasText: /^60 s/ }).waitFor();
    await atmo.locator('#clearComparison').click();
    assert(await atmo.locator('.clubb').first().isHidden());
    console.log('Hosted BOMEX profile comparison, exact time and removal passed');
    assert.equal(await page.locator('#atmoviewer-frame').getAttribute('src'), viewer);
    assert.deepEqual(failures, []);
  } finally {
    await browser.close();
    if (failures.length) console.error(failures);
  }
}

main().catch((error) => {
  console.error(error);
  process.exitCode = 1;
});
