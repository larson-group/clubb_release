// Exercise the cross-origin viewer with an existing local BOMEX result.
// Only public viewer assets, LES metadata and bounded ranges may leave localhost.
const assert = require('node:assert/strict');
const path = require('node:path');
const { createRequire } = require('node:module');
const client = path.resolve(__dirname, '../../client');
const { chromium } = createRequire(path.join(client, 'package.json'))('playwright');
const site = new URL(process.env.CLUBB_LOCAL_TEST_SITE || 'http://127.0.0.1:23404/');
const output = process.env.CLUBB_LOCAL_TEST_OUTPUT;
const capture = process.env.CLUBB_TEST_CAPTURE;
const library = 'https://carson.math.uwm.edu/sites/atmoviewer/';
const viewer = library + 'dashboard-v2/';
assert(['127.0.0.1', 'localhost', '[::1]'].includes(site.hostname) && output);

async function main() {
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1480, height: 960 }, serviceWorkers: 'block' });
  const errors = [];
  let reads = 0, ranges = 0, result;
  page.on('pageerror', (err) => errors.push(err.message));
  page.on('response', (r) => {
    if (r.url() === site.href + 'atmoviewer/comparison' && r.request().postDataJSON().field) result = r.json();
    if (r.status() >= 400) errors.push(r.status() + ' ' + r.url());
  });
  await page.route('**/*', (route) => {
    const req = route.request(), url = new URL(req.url());
    if (url.origin === site.origin) {
      if (url.pathname === '/atmoviewer/comparison') reads++;
      if (url.pathname === '/atmoviewer/examples.json' && process.env.CLUBB_TEST_STAGED)
        return route.fulfill({ json: [] });
      return route.continue();
    }
    // Dash debug mode checks the installed version independently of the viewer.
    if (url.hostname === 'dash-version.plotly.com' && url.pathname === '/current_version')
      return route.fulfill({ json: {}, headers: { 'Access-Control-Allow-Origin': site.origin } });
    if (req.method() === 'HEAD' && url.href === 'https://carson.math.uwm.edu/sites/clubb/')
      return route.fulfill({ status: 200 });
    if (req.method() === 'GET' && !req.postData()) {
      if (url.href === library + 'examples.json') return route.continue();
      if (url.href.startsWith(viewer)) {
        const asset = url.pathname.split('/').pop();
        assert.match(asset, /^[a-zA-Z0-9_-]+\.(js|css|svg|json|html)$/);
        assert(!url.search || url.search === '?case=bomex');
        if (process.env.CLUBB_TEST_STAGED)
          return route.fulfill({ path: path.join(client, 'dist/atmoviewer', asset) });
        return route.continue();
      }
      if (url.href.startsWith(library) && /^(runs\/(arm|bomex)\/\d+|profiles\/(arm|bomex)-[a-f0-9]+)\.nc$/.test(url.href.slice(library.length))
          && /^bytes=\d+-\d+$/.test(req.headers().range)) {
        ranges++;
        return route.continue();
      }
    }
    errors.push('Unexpected request ' + req.method() + ' ' + url.pathname);
    return route.abort();
  });
  try {
    await page.goto(site.href + '?tab=atmoviewer&case=bomex');
    const local = page.frameLocator('#atmoviewer-frame');
    const remote = local.frameLocator('#carson iframe');
    const suggested = page.locator('#output-suggestions');
    const pick = suggested.locator('.output-pick').filter({ hasText: output }).first();
    await local.locator('#useCarson').click();
    await remote.locator('#caseName').filter({ hasText: 'BOMEX' }).waitFor();
    await remote.locator('[data-plot=wp2] .profileReadout strong').first().waitFor();
    await suggested.locator('summary').filter({ hasText: /suggested.*bomex/i }).waitFor();
    await page.locator('#output-folders .output-pick').filter({ hasText: output }).first().waitFor();
    const rect = await remote.locator('#profiles').boundingBox();
    await pick.hover();
    await page.mouse.down();
    await page.mouse.move(rect.x + 50, rect.y + 90, { steps: 18 });
    const target = page.locator('#atmo-drop');
    await target.waitFor();
    const area = await target.boundingBox();
    assert(Math.abs(rect.x - area.x) < 2 && Math.abs(rect.y - area.y) < 2, JSON.stringify({ rect, area }));
    await page.mouse.move(rect.x + 60, rect.y + 120);
    await page.mouse.up();
    await page.locator('#compare-output .clock').filter({ hasText: '360 of 360' }).waitFor();
    await page.locator('#compare-output button[type=submit]').click();
    await remote.locator('#compareTime').filter({ hasText: '10860]' }).waitFor();
    const line = remote.locator('[data-plot=wp2] .clubb strong');
    await line.waitFor();
    const data = await result;
    const index = data.times.indexOf(10860 + data.initial);
    const peak = Math.max(...data.v[index].filter(Number.isFinite));
    assert.equal(Number(await line.innerText()), Number(peak.toPrecision(4)));
    assert.equal(await remote.locator('[data-plot=wp2] .clubb .level').innerText(),
      data.z[data.v[index].indexOf(peak)] + ' m');
    console.log('BOMEX at 10860s', await line.innerText(), await local.locator('#onlineHint').innerText());
    assert.equal(reads, 2); // inventory + just the default plot
    const toggle = async id => {
      await remote.locator('#addPlot').click();
      const choice = remote.locator('.choice[data-plot=' + id + ']');
      if (id === 'wp3') {
        await choice.locator('.matched').waitFor();
        assert.equal(await remote.locator('.choice[data-plot=skw_raw] .matched').count(), 0);
      }
      await choice.click();
      await remote.locator('#plotDone').click();
    };
    await toggle('wp3');
    const third = remote.locator('article[data-plot=wp3] .clubb');
    await third.locator('strong').waitFor();
    const moment = await result;
    assert.equal(moment.field, 'wp3');
    assert.notDeepEqual(moment.z, data.z);
    const row = moment.v[index];
    const k = row.reduce((best, value, j) => Math.abs(value) > Math.abs(row[best]) ? j : best, 0);
    assert.equal(Number((await third.locator('strong').innerText()).replaceAll('−', '-')), Number(row[k].toPrecision(4)));
    assert.equal(await third.locator('.level').innerText(), moment.z[k] + ' m');
    console.log('wp3', await third.innerText(), 'on its native grid');
    if (capture) await page.screenshot({ path: capture });
    await toggle('wp2');
    await third.locator('strong').waitFor();
    await toggle('wp2');
    await line.waitFor();
    await toggle('wp3');
    await toggle('skw_raw');
    await remote.locator('article[data-plot=skw_raw] .lesOnly').waitFor();
    await toggle('skw_raw');
    await remote.locator('#timeline').press('Home');
    await remote.locator('#compareTime').filter({ hasText: '(0, 60]' }).waitFor();
    await remote.locator('#play').click();
    await remote.locator('#compareTime').filter({ hasText: /^\([1-9]/ }).waitFor();
    await remote.locator('#play').click();
    assert.equal(reads, 3); // reopening a plot and playing reuse its series
    assert(ranges > 1);
    await remote.locator('#clearComparison').click();
    await local.locator('#onlineHint').filter({ hasText: 'Drag a local output' }).waitFor();
    await remote.locator('#closeProfiles').click();
    await pick.click();
    await page.locator('.output-cases .suggested').first().click();
    await page.locator('#compare-output button[type=submit]').click();
    await line.waitFor();
    await remote.locator('#caseButton').click();
    await remote.locator('#examples button').filter({ hasText: 'ARM' }).first().click();
    await remote.locator('#caseName').filter({ hasText: 'ARM' }).waitFor();
    await remote.locator('#comparison').waitFor({ state: 'hidden' });
    await page.locator('.output-cases .suggested[title=bomex]').first().waitFor({ state: 'hidden' });
    const arm = page.locator('.output-cases button[title=arm]').first();
    if (await arm.count()) {
      assert.equal(await page.locator('.output-cases button').first().getAttribute('title'), 'arm');
      assert(await arm.evaluate((b) => b.classList.contains('suggested')));
      await arm.click();
      await page.locator('#compare-output .clock').filter({ hasText: 'LES frames covered' }).waitFor();
      console.log('ARM', await page.locator('#compare-output .clock').innerText());
      await page.locator('#compare-output button[type=submit]').click();
      await remote.locator('#compareTime').filter({ hasText: '34200]' }).waitFor();
      await line.waitFor();
      if (capture) await page.screenshot({ path: capture + '-arm.png' });
    }
    await local.locator('#backLocal').click();
    await local.locator('#emptyTitle').waitFor();
    assert.deepEqual(errors, []);
    console.log('Passed online drag, playback, removal, click, ARM switch and local return.');
  } catch (error) {
    console.error(errors, page.frames().map((f) => f.url()));
    if (capture) await page.screenshot({ path: capture + '-failure.png' });
    throw error;
  } finally {
    await browser.close();
  }
}
main().catch((err) => { console.error(err); process.exitCode = 1; });
