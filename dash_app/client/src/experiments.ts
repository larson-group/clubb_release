// Coordinate Profile and Tune jobs, including timing comparisons and profile imports.

import {
  api,
  click,
  watch,
  observe,
  val,
  show,
  put,
  props,
  el,
  remember,
  saved,
  json,
  set,
  debounce,
  studio,
  data,
} from './core';
import { jobs, refresh, experimentTarget, experimentLock, occupied } from './jobs';
import { clearWarning, reportJob, warn } from './warnings';
import { tuneTab } from './tune';

export const view = (task: string, options: any = {}) => api('experiment', { task, ...options });
export function hide(id: string, hidden: boolean) {
  const p = props(id),
    style = { ...p.style };
  if (hidden) style.display = 'none';
  else delete style.display;
  put(id, { style });
}
export const live = (j: any) =>
  !!j && !j.ended && !['failed', 'succeeded', 'cancelled'].includes(j.state);
export const action = (label: string, id: any, className: string, extra: any = {}) =>
  el('Button', label, { id, className, n_clicks: 0, ...extra });
export const describe = (j: any) =>
  [
    j.state === 'queued' && j.wait_reason ? 'Queued · ' + j.wait_reason : j.state,
    j.node,
    ...Object.keys(j.allocation?.peers || {}),
    j.seconds != null ? Number(j.seconds).toFixed(1) + ' s' : '',
  ]
    .filter(Boolean)
    .join(' · ');
const tabFor = (j: any) => (j.spec.kind === 'timing' ? 'profile' : 'tune');
export async function initExperiments(model: any) {
  const [meta, config] = await Promise.all([json('experiments'), view('catalog')]);
  const storage = (s: string) => s + '.' + model.scope;
  let active: any = null;
  const painters: Record<string, Function> = {};
  const error = (tab: string, e: any) => {
    const message = e.message || String(e);
    warn(tab, {
      severity: 'error',
      tab: tab === 'profile' ? 'Profile' : 'Tune',
      title: tab === 'profile' ? 'Profile request failed' : 'Tuning request failed',
      message,
    });
  };
  function paint(j: any, init = false) {
    reportJob(j);
    painters[tabFor(j)](j, init);
  }
  async function follow(j: any) {
    const tab = tabFor(j);
    active = j;
    experimentLock(true);
    put('profile-start', { disabled: true });
    let errors = 0;
    try {
      while (live(active)) {
        try {
          active = await api('detail', { id: j.id });
          errors = 0;
        } catch (e) {
          if (++errors > 3) throw e;
        }
        paint(active);
        if (live(active)) await new Promise((r) => setTimeout(r, 1200));
      }
      await refresh();
      paint(active);
    } catch (e: any) {
      error(tab, new Error('Could not refresh job status. Reload to reconnect. ' + e.message));
    } finally {
      active = null;
      experimentLock(false);
      put('profile-start', { disabled: false });
      put('profile-cancel', { disabled: true });
    }
  }
  async function submit(form: any, onStart: Function) {
    const tab = form.job === 'timing' ? 'profile' : 'tune';
    if (occupied()) {
      error(tab, Error('Wait for the active job to finish or cancel it first.'));
      return;
    }
    experimentLock(true);
    try {
      const req = await api('dashboard', { key: crypto.randomUUID().replaceAll('-', ''), form });
      clearWarning(tab);
      onStart(req);
      await follow(req);
    } catch (e) {
      experimentLock(false);
      error(tab, e);
    }
  }
  const cancel = async (tab: string) => {
    if (active && tabFor(active) === tab && live(active)) {
      const j = await api('cancel', { id: active.id });
      paint(j);
    }
  };
  click('profile-cancel', () => cancel('profile'));
  click('tune-stop-button', () => cancel('tune'));
  painters.profile = profileTab(config, storage, submit);
  painters.tune = tuneTab(meta, config, storage, submit);
  const list = jobs.filter((j) => ['timing', 'tune'].includes(j.spec.kind) && j.spec.experiment);
  for (const tab of ['profile', 'tune']) {
    const job = list.find((j) => tabFor(j) === tab);
    if (job && !live(job)) paint(await api('detail', { id: job.id }), true);
  }
  const pending = list.find(live);
  if (pending) void follow(pending);
  observe(
    () => [val('dashboard-tabs'), occupied()],
    ([, on]: any[]) => put('profile-start', { disabled: on }),
    true,
  );
}

function profileTab(config: any, key: Function, submit: Function) {
  const valp = (k: string) => val('profile-' + k);
  const reads = (s: string) => String(valp(s) ?? '').trim();
  const array = (s: string) =>
    reads(s)
      .split(',')
      .map((x) => Number(x.trim()));
  const names = [
    'case',
    'name',
    'processes',
    'columns',
    'warmups',
    'repeats',
    'timeout',
    'continue-on-error',
    'config',
    'override',
    'extra-args',
  ];
  const old = saved(key('profile-form'), {});
  for (const k of names) if (k in old) set('profile-' + k, old[k]);
  let hidden: string[] = saved(key('profile-hidden'), []),
    chosen: string[] = saved(key('profile-selected'), []);
  let incoming = config.imports || [],
    current: any = null,
    seq = 0,
    expanded = false;
  const profiles = () => {
    const list = [
      ...jobs.filter((j) => j.spec.kind === 'timing' && (j.state === 'succeeded' || j.partial_profile)),
      ...incoming,
    ];
    if (current && live(current) && !list.some((j) => j.id === current.id)) list.unshift(current);
    return list.filter((j) => !hidden.includes(j.id));
  };
  const name = (j: any) => j.label || j.spec.name;
  const label = (j: any) =>
    [
      name(j),
      j.node,
      j.spec?.implementation,
      j.partial_profile ? 'partial' : '',
      j.spec?.device === 'gpu' ? 'GPU' : '',
      j.created ? new Date(j.created * 1000).toLocaleTimeString() : '',
    ]
      .filter(Boolean)
      .join(' · ');
  function form() {
    return {
      ...experimentTarget(),
      job: 'timing',
      cases: [valp('case')],
      name: reads('name') || valp('case'),
      process_counts: array('processes'),
      batch_sizes: array('columns'),
      warmups: Number(valp('warmups')),
      repeats: Number(valp('repeats')),
      timeout: valp('timeout'),
      continue_on_error: valp('continue-on-error')?.includes('continue'),
      config: reads('config') || 'default',
      override: reads('override'),
      extra: reads('extra-args'),
    };
  }
  function preview() {
    const f = form(),
      taken = profiles().some((j) => name(j) === f.name);
    remember(key('profile-form'), Object.fromEntries(names.map((k) => [k, valp(k)])));
    const args = [
      'python3 utilities/time_clubb.py',
      f.cases[0],
      '-process_counts',
      f.process_counts.join(','),
      '-batch_sizes',
      f.batch_sizes.join(','),
      '-warmups',
      String(f.warmups),
      '-repeats',
      String(f.repeats),
      '-name',
      JSON.stringify(f.name),
      '-config',
      f.config,
    ];
    if (f.timeout) args.push('-timeout', String(f.timeout));
    if (f.continue_on_error) args.push('-continue_on_error');
    if (f.implementation === 'jax') args.push('-jax=cpu');
    if (f.override) args.push('-override', f.override);
    if (f.extra) args.push(f.extra);
    show('profile-command-preview', args.join(' '));
    put('profile-name-status', {
      className: 'profile-name-status profile-name-status-' + (taken ? 'exists' : 'available'),
      children: taken ? 'Already in this workspace' : 'Name available',
    });
    put('profile-name-control', {
      className: 'profile-name-control' + (taken ? ' profile-name-control-exists' : ''),
    });
  }
  observe(() => [...names.map(valp), experimentTarget()], preview, true);
  let pending: any;
  const close = () =>
    put('profile-overwrite-modal', {
      className: 'profile-overwrite-modal profile-overwrite-modal-hidden',
    });
  function start(replace = false) {
    close();
    const request = { ...pending };
    return submit(request, (j: any) => {
      if (replace)
        hidden.push(
          ...profiles()
            .filter((v) => name(v) === request.name)
            .map((v) => v.id),
        );
      current = j;
      chosen = [j.id, ...chosen.slice(0, 7)];
      render();
    });
  }
  click('profile-start', () => {
    pending = form();
    if (!profiles().some((j) => name(j) === pending.name)) return start();
    set('profile-overwrite-name', pending.name);
    show(
      'profile-overwrite-message',
      'This label is already in use. Replace its workspace entry or choose another label.',
    );
    put('profile-overwrite-modal', { className: 'profile-overwrite-modal' });
  });
  watch('profile-overwrite-name', (v: string) =>
    put('profile-rename-button', {
      disabled: !v?.trim() || profiles().some((j) => name(j) === v.trim()),
    }),
  );
  click('profile-overwrite-button', () => start(true));
  click('profile-overwrite-cancel-button', close);
  click('profile-rename-button', () => {
    pending.name = reads('overwrite-name');
    set('profile-name', pending.name);
    return start();
  });
  const chartKeys = [
    'result-timer',
    'result-metric',
    'baseline-run',
    'detail-run',
    'top-timers',
    'cost-percentage',
    'x-axis',
    'x-scale',
  ];
  function profileFigure(f: any) {
    const title = f.layout?.title;
    if (title?.text) {
      title.font = { ...title.font, size: 13 };
      if (title.text.length > 41) title.text = title.text.replace(' · ', '<br>');
    }
    return f;
  }
  const plot = debounce(async () => {
    const n = ++seq;
    if (val('dashboard-tabs') !== 'profile') return;
    const [timer, metric, baseline, detail, top, percentage, axis, scale] = chartKeys.map(valp);
    try {
      const r = await view('compare', {
        ids: chosen,
        timer,
        metric,
        baseline,
        detail,
        top,
        percentage,
        axis,
        scale,
        theme: data('theme-store'),
      });
      if (n !== seq) return;
      put('profile-result-timer', { options: r.options, value: r.timer });
      show('profile-result-summary', r.summary);
      ['graph', 'relative-graph', 'decomposition-graph', 'variability-graph'].forEach((k, i) =>
        put('profile-' + k, { figure: profileFigure(r.plots[i]) }),
      );
      clearWarning('profile-plot');
    } catch (e: any) {
      if (!live(current))
        warn('profile-plot', {
          tab: 'Profile',
          title: 'Could not compare profiles',
          message: e.message,
        });
    }
  }, 130);
  observe(() => [...chartKeys.map(valp), val('dashboard-tabs'), data('theme-store')], plot);
  function render() {
    const all = profiles(),
      selected = chosen.map((id) => all.find((v) => v.id === id)).filter(Boolean);
    chosen = selected.map((v) => v.id);
    remember(key('profile-selected'), chosen);
    remember(key('profile-hidden'), hidden);
    const option = (j: any) => ({ label: label(j), value: j.id });
    put('profile-selected-runs', { options: all.map(option), value: chosen });
    for (const k of ['baseline-run', 'detail-run']) {
      const prev = valp(k);
      put('profile-' + k, {
        options: selected.map(option),
        value: chosen.includes(prev) ? prev : chosen[0] || null,
      });
    }
    const del = (j: any) =>
      action('×', { type: 'profile-hide', id: j.id }, 'profile-delete-button', {
        title: 'Remove from workspace',
        'aria-label': 'Remove ' + name(j) + ' from workspace',
      });
    show(
      'profile-available-list',
      all
        .filter((j) => !chosen.includes(j.id))
        .map((j) =>
          el(
            'Div',
            [action(label(j), { type: 'profile-choose', id: j.id }, 'profile-available-button'), del(j)],
            { className: 'profile-available-row' },
          ),
        ),
    );
    show(
      'profile-active-list',
      selected.length
        ? selected.map((j) =>
            el(
              'Div',
              [
                el('Span', label(j), { className: 'profile-active-label' }),
                action('×', { type: 'profile-unpick', id: j.id }, 'profile-active-remove', {
                  title: 'Remove from comparison',
                }),
              ],
              { className: 'profile-active-item' },
            ),
          )
        : el('Div', 'No profiles selected', { className: 'profile-active-empty' }),
    );
    put('profile-library-export', {
      disabled: !selected.length || selected.some((j) => j.spec && live(j)),
    });
    show('profile-library-status', all.length + ' in this workspace · ' + chosen.length + ' selected');
    preview();
    plot();
  }
  click('profile-picker-toggle', () => {
    expanded = !expanded;
    put('profile-picker-menu', {
      className: 'profile-picker-menu' + (expanded ? ' profile-picker-menu-expanded' : ''),
    });
  });
  click('profile-choose', ({ id }: any) => {
    if (chosen.length >= 8) return show('profile-library-status', 'Compare up to eight profiles.');
    chosen = [...chosen, id];
    render();
  });
  click('profile-unpick', ({ id }: any) => {
    chosen = chosen.filter((v) => v !== id);
    render();
  });
  click('profile-hide', async ({ id }: any) => {
    if (!confirm('Remove this profile from your workspace?')) return;
    if (id.startsWith('import-')) incoming = (await view('remove', { id })).imports;
    else hidden.push(id);
    render();
  });
  click('profile-library-refresh', async () => {
    await refresh();
    incoming = (await view('catalog')).imports;
    render();
  });
  click('profile-library-export', async () => {
    const reply = await fetch(studio, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ action: 'experiment', task: 'export', ids: chosen }),
    });
    if (!reply.ok) throw Error((await reply.json()).error);
    const a = document.createElement('a');
    a.href = URL.createObjectURL(await reply.blob());
    a.download = 'clubb-profiles.zip';
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    show('profile-export-status', 'Exported ' + chosen.length + ' profiles.');
  });
  watch(
    'profile-library-import',
    async (contents: string) => {
      if (!contents) return;
      try {
        const raw = contents.split(',')[1];
        if (!raw || raw.length > 11184812) throw Error('Choose a profile ZIP under 8 MiB.');
        for (let i = 0; i < raw.length; i += 60000) {
          show('profile-export-status', 'Importing ' + Math.round((100 * i) / raw.length) + '%');
          const r = await view('import', {
            part: raw.slice(i, i + 60000),
            last: i + 60000 >= raw.length,
            offset: (i * 3) / 4,
          });
          if (r.ids) {
            incoming = r.imports;
            chosen = [...r.ids, ...chosen].slice(0, 8);
            render();
            show('profile-export-status', 'Imported ' + r.ids.length + ' profiles.');
          } else await new Promise((r) => setTimeout(r, 195));
        }
      } catch (e: any) {
        show('profile-export-status', '');
        warn('profile-import', { tab: 'Profile', title: 'Import unsuccessful', message: e.message });
      } finally {
        put('profile-library-import', { contents: null });
      }
    },
    'contents',
  );
  put('profile-cancel', { disabled: true });
  render();
  let count = 0;
  return (j: any, init: boolean) => {
    current = j;
    put('profile-cancel', { disabled: !live(j) });
    const use = j.usage || {};
    const interference =
      use.external_cpu_percent > 10 || use.memory_pressure > 0 || use.throttled_seconds > 1;
    const note = interference ? ' · Possible interference. Check the log.' : '';
    put('profile-status', {
      className:
        'profile-status profile-status-' +
        (live(j) ? 'running' : j.state === 'succeeded' ? 'success' : 'error'),
      children: describe(j) + note,
    });
    const extra = use.verified
      ? 'Other CPU activity on reserved cores ≈ ' +
        use.external_cpu_percent +
        '% · peak RAM ' +
        use.peak_mib +
        ' MiB · throttled ' +
        use.throttled_seconds +
        ' s'
      : '';
    show('profile-log', [j.log, j.error, j.warning?.message, extra].filter(Boolean).join('\n'));
    if (interference && j.state === 'succeeded')
      warn('profile', {
        tab: 'Profile',
        title: 'Possible timing interference',
        job: j.id,
        message: extra,
        advice: 'Repeat this profile on a quiet machine before drawing conclusions.',
        focus: 'profile-log',
      });
    if (!init && (live(j) || j.state === 'succeeded' || j.partial_profile) && !chosen.includes(j.id))
      chosen = [j.id, ...chosen.slice(0, 7)];
    if (!live(j) || count++ % 4 === 0) render();
  };
}
