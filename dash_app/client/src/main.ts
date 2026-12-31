// Start the dashboard, restore the workspace and connect the tutorial and document tabs.

import {
  w,
  launch,
  local,
  props,
  put,
  val,
  data,
  set,
  show,
  save,
  watch,
  observe,
  click,
  json,
  api,
  session,
  saved,
  remember,
  debounce,
  group,
} from './core';
import { initExperiments } from './experiments';
import { initRuns } from './runs';
import { initLocal } from './local';
import { initOutputs } from './outputs';
import { initTabLinks } from './links';
import { initAtmoViewer } from './atmoviewer';
import { initPlots, installSliderLabels } from './plots';
import { initLabs } from './labs';
function utilities() {
  const apply = (t: string) => {
    save('theme-store', t);
    put('app-root', { className: 'theme-' + t });
    show('theme-toggle-button', 'Theme: ' + (t === 'dark' ? 'Dark' : 'Light'));
    remember('theme', t);
  };
  apply(saved('theme', 'dark'));
  click('theme-toggle-button', () => apply(data('theme-store') === 'dark' ? 'light' : 'dark'));
  click('dashboard-utility-toggle', () => {
    const open = !data('dashboard-utility-open');
    save('dashboard-utility-open', open);
    put('dashboard-utility-drawer', {
      className: 'dashboard-utility-drawer dashboard-utility-drawer-' + (open ? 'open' : 'closed'),
    });
  });
  const meta = data('dashboard-workspace-meta'),
    m = w.dash_clientside.dashboardWorkspace;
  const ready = m.initializeWorkspace(meta);
  if (typeof ready === 'string') show('dashboard-workspace-ready-status', ready);
  for (const k of ['export', 'reset'])
    click('dashboard-workspace-' + k, () => {
      if (k === 'reset' && confirm('Reset the saved workspace on this browser?'))
        Object.keys(localStorage)
          .filter((x) => x.startsWith('clubb.hosted.'))
          .forEach((x) => localStorage.removeItem(x));
      else if (k === 'reset') return;
      const v = k === 'reset' ? m.resetWorkspace(1, meta) : m.exportWorkspace(1, meta);
      if (typeof v === 'string') show('dashboard-workspace-' + k + '-status', v);
    });
  watch(
    'dashboard-workspace-import',
    (v: string) => {
      if (v)
        show(
          'dashboard-workspace-import-status',
          m.importWorkspace(v, props('dashboard-workspace-import').filename, meta),
        );
    },
    'contents',
  );
}
function tutorial() {
  for (const [key, page] of [
    ['equations', 'equations'],
    ['adg1-explorer', 'adg1-explorer'],
  ])
    click('tutorial-start-' + key, () => set('tutorial-pages', 'tutorial-' + page));
  if (local) return;
  click('equation-guide-term', async (id: any) => {
    const terms = await json('terms');
    show('equation-term-inspector', terms[id.index]);
    for (const p of group('equation-guide-groups', 'equation-guide-term')) {
      const chosen = p.id.index === id.index;
      if (p.className.includes('eq-term-selected') !== chosen)
        put(p.id, {
          className: p.className.replace(' eq-term-selected', '') + (chosen ? ' eq-term-selected' : ''),
        });
    }
  });
  const keys = [
    'var-w',
    'var-rt',
    'var-thl',
    'corr-w-rt',
    'corr-w-thl',
    'corr-rt-thl',
    'skew-w',
    'gamma',
    'beta',
  ];
  const base = 'notes-adg1-',
    defaults = [1, 1, 0.8, 0.55, -0.35, -0.15, 1.1, 0.4, 1.5];
  click(base + 'reset', () => keys.forEach((k, i) => set(base + k, defaults[i])));
  let ticket = 0;
  const diagnose = debounce(async (v: any) => {
    const n = ++ticket;
    const result = await api('adg', { values: v });
    if (ticket !== n) return;
    for (const [k, figure] of Object.entries(result.plots)) put(base + k + '-figure', { figure });
    show(base + 'component-summary', result.summary);
    show(base + 'gaussian-status', result.note);
  }, 100);
  observe(
    () => [val('tutorial-pages'), ...keys.map((k) => val(base + k))],
    ([page, ...vs]: any[]) => {
      if (page !== 'tutorial-adg1-explorer') return;
      keys.forEach((k, i) =>
        show(
          base + k + '-value',
          ((k.startsWith('corr') || k === 'skew-w') && vs[i] >= 0 ? '+' : '') + Number(vs[i]).toFixed(2),
        ),
      );
      diagnose(Object.fromEntries(keys.map((k, i) => [k, vs[i]])));
    },
    true,
  );
  const tabs = props('reports-pages').children;
  watch('reports-search', (v: string) => {
    const query = (v || '').trim().toLowerCase();
    const choices = tabs.filter(
      (tab: any) => !tab.props.disabled && tab.props.value.toLowerCase().includes(query),
    );
    const filtered = tabs.filter((tab: any, i: number) =>
      !tab.props.disabled
        ? choices.includes(tab)
        : choices.includes(tabs[i + 1]) ||
          choices.some((c: any) => c.props.value.endsWith('.' + tab.props.value.split('-').pop())),
    );
    put('reports-pages', {
      children: filtered,
      value:
        choices.find((c: any) => c.props.value === val('reports-pages'))?.props.value ||
        choices[0]?.props.value ||
        '',
    });
  });
  observe(
    () => [val('dashboard-tabs'), val('reports-pages')],
    async ([page, k]: any[]) => {
      if (page === 'reports')
        show('reports-view', (await json('reports'))[k] || 'No matching documents.');
    },
    true,
  );
}
launch(async () => {
  initTabLinks();
  utilities();
  tutorial();
  installSliderLabels();
  initAtmoViewer();
  if (local) {
    initLocal();
    return initOutputs('local.' + document.title);
  }
  const [model, seed] = await Promise.all([session, json('run')]);
  if (model.error) throw Error(model.error);
  initPlots();
  initLabs();
  await initRuns(seed, model);
  initOutputs(model.scope);
  await initExperiments(model);
});
