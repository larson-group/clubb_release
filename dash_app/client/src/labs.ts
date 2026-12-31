// Populate the Misc file selectors and update diagnostic figures through the dashboard service.

import { warn, clearWarning } from './warnings';
import {
  el,
  local,
  save,
  walk,
  props,
  put,
  val,
  show,
  data,
  set,
  watch,
  observe,
  click,
  api,
  debounce,
} from './core';
import { files, refresh } from './jobs';
export const labPages = {
  mlt: 'misc-mixing-length-trajectories',
  amlt: 'misc-affine-mixing-length-trajectories',
  hf: 'misc-fill-holes-viewer',
};
export type Lab = keyof typeof labPages;
export const labs = Object.keys(labPages) as Lab[];
export const selectedLab = () => labs.find((t) => labPages[t] === val('misc-pages'));
export const activeLab = () => val('dashboard-tabs') === 'misc' ? selectedLab() : undefined;
const field = (t: string) => (({ hf: 'hf-case-file', amlt: 'amlt-case', mlt: 'mlt-file' }) as any)[t];
const folder = (t: string) => (t === 'hf' ? 'hf-output-folder' : 'amlt-output-directory');
const choose = (id: string, options: any[]) => {
  const value = options.some((x) => x.value === val(id)) ? val(id) : (options[0]?.value ?? null);
  put(id, { options, value });
};
function sources(t: string) {
  const list = t === 'mlt' ? files : files.filter((f) => f.id === val(folder(t)));
  choose(
    field(t),
    list.flatMap((f) =>
      f.case_names.map((k: string) => ({
        label: (t === 'mlt' ? f.label + ' / ' : '') + k + '_stats.nc',
        value: f.id + ':' + k,
      })),
    ),
  );
}
export function labSelection(t: Lab) {
  const value = val(field(t));
  if (!value) return;
  return local ? value.slice(0, value.lastIndexOf('/')) : value.split(':')[0];
}

function selectRun(t: Lab, file: { id: string; case_names: string[] }) {
  const previous = (val(field(t)) || '').split(':')[1];
  const name = file.case_names.includes(previous) ? previous : file.case_names[0];
  if (t !== 'mlt') set(folder(t), file.id);
  sources(t);
  set(field(t), file.id + ':' + name);
}

export function openLabOutput(t: Lab, run: { path: string; id?: string }) {
  if (local) {
    // The native callbacks check diagnostic compatibility in the selected directory.
    save(t + '-sidebar-folder', run.path);
  } else {
    const file = files.find((f) => f.id === run.id);
    if (file) selectRun(t, file);
  }
}

const populate = () => {
  for (const t of labs) {
    if (t !== 'mlt')
      choose(
        folder(t),
        files.map((f) => ({ label: f.label, value: f.id })),
      );
    sources(t);
  }
};
const form = (t: string) => {
  const [id, name] = (val(field(t)) || '').split(':');
  const get = (k: string) => val(t + '-' + k);
  return {
    id,
    case: name,
    lab: t,
    record: get('record'),
    column: get('column'),
    mu: get('mu'),
    altitude: get('altitude-max'),
    mode: get('overwrite-mode'),
    tke: get('tke-multiplier'),
    launch: get('pdf-launch-frac'),
    weight: get('up-weight'),
    moment: get('moment'),
    scale: get('field-scale'),
    theme: data('theme-store'),
  };
};
function notice(t: string, message: string, action = '') {
  if (t === 'hf') return;
  const controls = [];
  if (action === 'preset')
    controls.push(el('Button', 'Select Mixing length in Run', { id: t + '-select-stats' }));
  if (action === 'retry') controls.push(el('Button', 'Try again', { id: t + '-retry' }));
  if (action && form(t).id !== 'example')
    controls.push(el('Button', 'View BOMEX example', { id: t + '-example' }));
  show(
    t + '-metrics',
    el('Div', [el('Div', message), ...controls], { className: 'mlt-notice', role: 'status' }),
  );
}
function ready(t: string, enabled: boolean) {
  if (t === 'hf') return;
  walk(props('misc-pages').children, (p, n) => {
    if (typeof p.id !== 'string' || !p.id.startsWith(t + '-')) return;
    if (!enabled && n.type === 'Graph')
      put(p.id, {
        figure: {
          data: [],
          layout: {
            xaxis: { visible: false },
            yaxis: { visible: false },
            paper_bgcolor: 'transparent',
            plot_bgcolor: 'transparent',
          },
        },
      });
    // Mouseup-only sliders move on arrow keys without committing their value.
    // Use the existing debounced request for both keyboard and pointer edits.
    if (n.type === 'Slider') put(p.id, { disabled: !enabled, updatemode: 'drag' });
    else if (p.id === t + '-column' || p.id === t + '-tke-multiplier') put(p.id, { disabled: !enabled });
  });
  if (!enabled) for (const part of ['metrics', 'time-label', 'mu-label']) show(t + '-' + part, '');
}
// Each lab keeps its own record and parameter overrides across tab switches.
const blank = () => ({ last: '', key: '', column: 0, unavailable: '' });
const views: Record<string, ReturnType<typeof blank>> = {};
let inflight = false,
  retry = false;
async function run() {
  const t = activeLab();
  if (!t) return;
  if (inflight) {
    retry = true;
    return;
  }
  const view = (views[t] ??= blank());
  const values = form(t);
  const id = [t, values.id, values.case].join(':');
  const signature = JSON.stringify(values);
  if (!values.id) {
    ready(t, false);
    show(
      t + '-file-status',
      t === 'hf'
        ? 'Choose a run.'
        : 'Run a case with the Mixing length statistics preset to get started.',
    );
    notice(t, 'Select a NetCDF file to see diagnostics.', 'preset');
    views[t] = blank();
    return;
  }
  if (view.unavailable === id || view.last === signature) return;
  const init = id !== view.key,
    muInit = t !== 'hf' && !init && values.column !== view.column;
  if (!init && t === 'amlt' && !muInit && values.tke == null) return;
  if (!init && t === 'hf' && !values.moment) return;
  if (init) {
    Object.assign(view, blank());
    ready(t, false);
    notice(t, 'Reading ' + values.case + '_stats.nc…');
    show(t + '-file-status', 'Checking ' + values.case + '_stats.nc…');
  }
  inflight = true;
  try {
    const r = await api('labview', { ...values, init, muInit });
    if (
      activeLab() !== t ||
      form(t).id !== values.id ||
      form(t).case !== values.case ||
      (!init && JSON.stringify(form(t)) !== signature)
    ) {
      retry = true;
      return;
    }
    clearWarning('misc');
    if (r.unavailable) {
      view.unavailable = id;
      show(t + '-file-status', r.unavailable);
      notice(t, r.unavailable, r.missingFields ? 'preset' : 'retry');
      return;
    }
    view.key = id;
    view.column = init ? 0 : values.column;
    if (init) {
      ready(t, true);
      notice(t, 'Calculating mixing lengths…');
    }
    for (const [k, v] of Object.entries(r)) put(k, v);
    view.last = init || muInit ? '' : signature;
    if (init || muInit) retry = true;
  } catch (e: any) {
    if (activeLab() === t && form(t).id === values.id && form(t).case === values.case) {
      ready(t, false);
      views[t] = blank();
      show(t + '-file-status', e.message);
      notice(t, e.message, 'retry');
      warn('misc', { tab: 'Misc', title: 'Data could not load', message: e.message });
    }
  } finally {
    inflight = false;
    if (retry) {
      retry = false;
      void run();
    }
  }
}
export function initLabs() {
  window.addEventListener('clubb-output', populate);
  window.addEventListener('clubb-run-finished', (event) => {
    const fresh = files.find((f) => f.id === (event as CustomEvent).detail);
    if (!fresh) return;
    for (const t of labs) selectRun(t, fresh);
  });
  if (files.length) populate();
  for (const t of labs) {
    if (t !== 'mlt') watch(folder(t), () => sources(t));
    if (t !== 'hf') {
      const pick = (file: any, name: string) => {
        if (t !== 'mlt') set(folder(t), file.id);
        sources(t);
        const target = file.id + ':' + name;
        if (val(field(t)) === target) {
          views[t] = blank();
          void run();
        } else set(field(t), target);
      };
      click(t + '-example', () => {
        const sample = files.find((f) => f.id === 'example');
        if (sample) pick(sample, 'bomex');
      });
      click(t + '-select-stats', () => {
        set('run-stats-list', 'Mixing length');
        set('dashboard-tabs', 'run');
      });
      click(t + '-retry', () => {
        views[t] = blank();
        void run();
      });
      put(t + '-custom-path', { placeholder: 'output/folder/case_stats.nc' });
      click(t + '-load-path', () => {
        // Resolve aliases against the same owner-scoped files as the dropdown.
        const s = String(val(t + '-custom-path') || '')
          .trim()
          .replace(/^\/?/, '/')
          .replace(/\/+$/, '');
        const matches = files.flatMap((f) =>
          f.case_names.flatMap((name: string) => {
            const aliases = [f.path, '/' + f.label];
            const ok = aliases.some(
              (base) =>
                s === base + '/' + name + '_stats.nc' ||
                s === base + '/' + name ||
                (s === base && name === f.case_names[0]),
            );
            return ok || s === '/' + name + '_stats.nc' ? [{ f, name }] : [];
          }),
        );
        if (matches.length !== 1)
          return show(
            t + '-file-status',
            matches.length
              ? 'Several runs match. Include the folder name or use the dropdown.'
              : 'Choose a hosted run or enter output/folder/case_stats.nc.',
          );
        pick(matches[0].f, matches[0].name);
      });
    }
    click(t + (t === 'hf' ? '-refresh-outputs' : '-refresh-files'), async () => {
      views[t] = blank();
      await refresh();
      await run();
    });
  }
  observe(() => (activeLab() ? form(activeLab()) : null), debounce(run, 130), true);
  let playing = false;
  const tick = () => {
    if (!playing || activeLab() !== 'hf') {
      playing = false;
      show('hf-play', 'Play');
      return;
    }
    if (!inflight) set('hf-record', (Number(val('hf-record')) + 1) % (props('hf-record').max + 1));
    setTimeout(tick, Number(val('hf-speed')) || 500);
  };
  click('hf-play', () => {
    playing = !playing;
    show('hf-play', playing ? 'Pause' : 'Play');
    if (playing) tick();
  });
}
