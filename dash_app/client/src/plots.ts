// Restore Plots selections, request figures and synchronize the global controls with each plot.

import { warn, clearWarning } from './warnings';
import {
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
  api,
  saved,
  remember,
  debounce,
  group,
  walk,
  el,
} from './core';
import { files, refresh, forget } from './jobs';
import { initGallery } from './gallery';
const start = 'plots-global-time-point',
  duration = 'plots-global-time-range',
  height = 'plots-global-height-range',
  dirs = 'plots-output-dirs',
  grid = 'plots-plot-container';
const kinds = ['profile', 'custom', 'pdf_contour', 'budget', 'timeseries', 'timeheight', 'subcolumn'];
const vars: any = { pdf_contour: 'pdf-projection', custom: 'custom-expression' };
const status = (msg: string) => show('plots-load-status', msg);
const active = () =>
  (data(dirs) || []).map((k: string) => files.find((f) => f.path === k)).filter(Boolean);
let selected = '',
  choices: string[] = [],
  ids: string[] = [],
  preferred: string[] = [],
  bench: string[] = [],
  meta: any,
  records: any[] = [],
  counter = 0,
  addCard: any,
  sequence = 0,
  parameterRequest = 0,
  fixed: Record<string, any> = {},
  panelState = '',
  panelMode = '',
  column = 0,
  indices: any = null;
let speed = 1,
  playing = false,
  timer = 0,
  busy = false,
  rerun = false,
  last = '',
  preset = '',
  shown = '',
  loading = false;
function controls(n: string, index: number) {
  return val({ type: n, index });
}
function state(c: any) {
  const s = { ...c.state },
    kind = s.plot_type;
  const read = (n: string) => controls(n, c.index);
  const v = read(vars[kind] || kind + '-var');
  if (v !== undefined) s[kind === 'custom' ? 'expression' : 'var'] = v;
  if (kind === 'pdf_contour') {
    s.height = read('pdf-height');
    s.color_signal = read('pdf-color-signal');
    s.contour_smoothing_bins = read('pdf-contour-smoothing');
  }
  return s;
}
const snapshot = () => Object.fromEntries(records.map((c) => [c.index, state(c)]));
function persist() {
  if (!meta || loading) return;
  const view = current();
  save('plots-case-selection', {
    name: selected,
    output_dirs: data(dirs),
    average_minutes: view.duration,
    time_start_seconds: view.start,
    height_range: view.height,
    selected_column: column,
    column_mode: view.mode,
  });
  save('plots-enabled-benchmarks', bench);
  save('plots-plot-state', view.items);
  save('plots-next-id', counter);
  remember('views', { ...view, sourceNames: data(dirs) });
}
const current = () => ({
  case: selected,
  ids,
  theme: data('theme-store'),
  start: val(start),
  height: val(height),
  duration: val(duration),
  mode: val('plots-column-mode'),
  column,
  filters: fixed,
  indices,
  benchmarks: bench,
  items: snapshot(),
});
function palette(available: boolean, selected: boolean) {
  return {
    padding: '6px 10px',
    margin: '4px',
    borderRadius: '4px',
    fontSize: '16px',
    backgroundColor: available ? '#2563eb' : '#c9c9c9',
    color: available ? '#ffffff' : '#5f5f5f',
    border: selected ? '2px solid #f59e0b' : '1px solid transparent',
    cursor: available ? 'pointer' : 'not-allowed',
  };
}
function buttons() {
  show(
    'plots-case-button-container',
    choices.length
      ? choices.map((name) =>
          el('Button', name, {
            id: { type: 'plots-case-button', name },
            style: palette(true, selected === name),
          }),
        )
      : 'No cases found in the active outputs.',
  );
  show(
    'plots-benchmark-button-container',
    ['sam', 'coamps'].map((source) => {
      const yes = meta?.benchmarks?.includes(source);
      return el('Button', source.toUpperCase() + ' LES', {
        id: { type: 'plots-benchmark-button', source },
        disabled: !yes,
        style: palette(yes, bench.includes(source)),
      });
    }),
  );
}
function playback() {
  show('plots-playback-toggle', (playing ? 'Pause' : 'Play') + ' (' + speed + 's)');
  put('plots-playback-toggle', {
    style: {
      ...props('plots-playback-toggle').style,
      color: '#fff',
      border: 'none',
      minWidth: '110px',
      fontSize: '16pt',
      backgroundColor: playing ? '#dc2626' : '#16a34a',
    },
    disabled: !meta,
  });
  clearTimeout(timer);
  if (playing && meta)
    timer = window.setTimeout(() => {
      if (busy || loading) return playback();
      const s = props(start),
        v = s.value + s.step;
      set(start, v > s.max + 0.00001 ? s.min : v);
      playback();
    }, 1000 * speed);
}
function decorate(r: any) {
  if (!meta) return;
  show('plots-time-heading', r.heading + (preset ? ' [' + preset + ']' : ''));
  show('plots-time-start-label', 'Start time: ' + val(start) + ' (seconds)');
  show('plots-time-average-label', 'Average Length: ' + val(duration) + ' (minutes)');
  show('plots-height-heading', 'Height: ' + val(height).join(' - '));
  put(start, { max: r.maxStart, marks: r.marks, step: val(duration) * 60 });
}
function mount(c: any) {
  walk(c.layout, (p, n) => {
    if (p.id?.type === c.graph.type && p.id?.index === c.index) p.figure = c.figure;
    if (p.id?.type === c.errorId?.type && p.id?.index === c.index && c.errorId) p.children = c.errors;
    if (n.type === 'Interval') p.disabled = true;
  });
  return c.layout;
}
function draw() {
  const cards = records.map((c) => {
    const node = props({ type: 'plots-card', index: c.index });
    if (node.id && !c.fresh) return { ...c.layout, props: node };
    c.fresh = false;
    return mount(c);
  });
  show(grid, [...cards, addCard]);
  save(
    'plots-plot-order',
    records.map((c) => c.index),
  );
  save('plots-plot-state', snapshot());
  for (const k of kinds) {
    const id = 'plots-add-' + k.replace('_', '-');
    put(id, {
      disabled:
        !meta ||
        records.length >= 24 ||
        (k !== 'custom' && !meta.enabled[k]) ||
        (ids.length > 1 && ['budget', 'subcolumn'].includes(k)),
    });
  }
  last = JSON.stringify(current());
  persist();
}
const panelValues = (type: string) =>
  Object.fromEntries(group('plots-param-panel', type).map((p) => [p.id.name, p.value]));
const panelControls = () =>
  ['plots-param', 'plots-column-filter-enabled', 'plots-column-filter-slider'].map(panelValues);
function panel(r: any) {
  column = r.column;
  indices = r.indices;
  show('plots-param-panel', r.panel);
  panelState = JSON.stringify(panelControls());
  panelMode = val('plots-column-mode');
  show('plots-column-heading', r.headingColumn || 'Column: ' + (column + 1));
  save('plots-selected-column', column);
}
async function choose(name?: string, force = false) {
  if (!selected) selected = data('plots-case-selection')?.name || '';
  choices = Array.from(new Set<string>(active().flatMap((x: any) => x.case_names))).sort();
  name = choices.includes(name || '') ? name : choices.includes(selected) ? selected : choices[0];
  const sources = active()
    .filter((f: any) => f.case_names.includes(name))
    .map((f: any) => f.id);
  const key = [name, ...sources].join('.');
  if (!force && shown === key && meta) return;
  const n = ++sequence;
  selected = name || '';
  ids = sources;
  meta = null;
  records = [];
  counter = 0;
  bench = [];
  column = 0;
  fixed = {};
  indices = null;
  preset = '';
  playing = false;
  buttons();
  draw();
  playback();
  if (!selected) {
    loading = false;
    status('');
    return;
  }
  loading = true;
  status('Loading ' + selected + '…');
  try {
    const view = saved('views', {});
    const restoring = selected === view.case && JSON.stringify(view.ids) === JSON.stringify(ids);
    let r;
    if (restoring) {
      try {
        r = await api('plot', {
          ...view,
          ids,
          benchmarks: preferred,
          case: selected,
          theme: data('theme-store'),
        });
      } catch {
        remember('views', {});
        return choose(selected, true);
      }
    } else
      r = await api('plot', { ids, benchmarks: preferred, case: selected, theme: data('theme-store') });
    if (n !== sequence) return;
    clearWarning('plots');
    meta = r;
    // A missing dataset only hides the overlay for this case.
    bench = preferred.filter((k) => r.benchmarks.includes(k));
    shown = key;
    if (restoring) {
      r.start.value = view.start;
      r.duration.value = view.duration;
      r.height.value = view.height;
      column = view.column;
      indices = view.indices;
      fixed = view.filters || {};
    }
    put(start, r.start);
    put(duration, r.duration);
    put(height, r.height);
    set('plots-column-mode', restoring ? view.mode : 'single');
    for (const k of ['pyplotgen', 'loss'])
      put('plots-use-' + k + '-window', { disabled: r.windows[k].some((x: any) => x == null) });
    records = r.cards.map((x: any) => ({ ...x, fresh: true }));
    counter = 1 + Math.max(-1, ...records.map((c) => c.index));
    panel(r);
    buttons();
    draw();
    decorate(r);
    status('');
    playback();
  } catch (e: any) {
    if (n === sequence) {
      warn('plots', { severity: 'error', tab: 'Plots', title: 'Plot could not load', message: e.message });
      status('');
    }
  } finally {
    if (n === sequence) {
      loading = false;
      persist();
    }
  }
}
async function render() {
  if (!meta || loading || val('dashboard-tabs') !== 'plots') return;
  if (busy) {
    rerun = true;
    return;
  }
  const p = current(),
    sig = JSON.stringify(p),
    n = sequence;
  if (sig === last) return;
  busy = true;
  last = sig;
  try {
    const r = await api('plot', { ...p, op: 'figures' });
    if (n !== sequence || sig !== JSON.stringify(current())) return;
    clearWarning('plots');
    for (const c of r.cards) {
      put(c.graph, { figure: c.figure });
      if (c.errorId) show(c.errorId, c.errors);
      if (c.message) status(c.message);
    }
    decorate(r);
    save('plots-plot-state', p.items);
    persist();
  } catch (e: any) {
    if (n !== sequence || sig !== JSON.stringify(current())) return;
    warn('plots', { severity: 'error', tab: 'Plots', title: 'Plot update failed', message: e.message });
    status('');
  } finally {
    busy = false;
    if (rerun) {
      rerun = false;
      void render();
    }
  }
}
async function parameters(adjust?: any) {
  if (!meta || loading) return;
  const n = sequence,
    ticket = ++parameterRequest;
  const r = await api('plot', { op: 'params', ...current(), adjust });
  if (n === sequence && ticket === parameterRequest) {
    panel(r);
    await render();
  }
}
// Dash's always-visible tooltips mount in separate portals. When a tab is
// removed before the next frame, those portals can target an unmounted slider.
// Keep each label on the handle, using the same time formatters as local Plots.
export function installSliderLabels() {
  const formats = (window as any).dccFunctions;
  const sliders = [
    [start, formats.formatPlotSeconds],
    [duration, formats.formatPlotMinutes],
    [height, String],
  ] as const;
  let frame = 0;
  const observer = new MutationObserver((changes) => {
    const changed = new Set(changes.map((c) => (c.target as Element).closest('.plots-slider-block')));
    changed.forEach(label);
  });
  function label(block: Element | null) {
    if (!block) return;
    for (const [id, format] of sliders) {
      block.querySelectorAll('#' + id + ' [role=slider]').forEach((handle) => {
        const value = handle.getAttribute('aria-valuenow');
        if (value !== null) handle.setAttribute('aria-valuetext', format(value));
      });
    }
  }
  function attach() {
    if (val('dashboard-tabs') !== 'plots') return;
    const blocks = document.querySelectorAll('#plots-tab-layout .plots-slider-block');
    if (blocks.length < sliders.length) {
      frame = requestAnimationFrame(attach);
      return;
    }
    blocks.forEach((block) => {
      label(block);
      observer.observe(block, { childList: true, subtree: true, attributeFilter: ['aria-valuenow'] });
    });
  }
  watch(
    'dashboard-tabs',
    () => {
      observer.disconnect();
      cancelAnimationFrame(frame);
      attach();
    },
    'value',
    true,
  );
}
export function initPlots() {
  const initial = saved('les', saved('views', {}).benchmarks || data('plots-enabled-benchmarks'));
  preferred = Array.isArray(initial) ? initial.filter((k) => ['sam', 'coamps'].includes(k)) : [];
  addCard = props(grid).children.find((c: any) => c.props?.id === 'plots-add-card');
  const scan = () => {
    save('plots-output-catalog', files);
    const filtered = (data(dirs) || []).filter((k: string) => files.some((f) => f.path === k));
    if (filtered.length !== (data(dirs) || []).length)
      save(dirs, filtered.length ? filtered : files.slice(0, 1).map((f) => f.path));
    if (val('dashboard-tabs') === 'plots') void choose();
  };
  window.addEventListener('clubb-output', scan);
  if (files.length) scan();
  observe(
    () => [val('dashboard-tabs'), data(dirs)],
    async ([tab]: any[]) => {
      if (tab !== 'plots') {
        playing = false;
        playback();
        return;
      }
      if (files.length) await choose();
    },
    true,
  );
  click('plots-output-refresh', async () => {
    await refresh();
    await choose(undefined, true);
  });
  click('plots-delete-output-dir', (id: any) => {
    const f = files.find((f) => f.path === id.path);
    if (!f || f.id === 'example') return;
    if (data('plots-output-delete-confirm')?.path === id.path) {
      forget([f.id]);
      save('plots-output-delete-confirm', null);
    } else {
      save('plots-output-delete-confirm', { path: id.path });
      setTimeout(() => save('plots-output-delete-confirm', null), 3000);
    }
  });
  watch(
    dirs,
    (selected: string[]) => {
      if (!files.length) return;
      const valid = selected.filter((x) => files.some((f) => f.path === x));
      if (valid.length !== selected.length) {
        save(dirs, valid);
        show('plots-extra-dir-message', 'Choose one of your completed output folders.');
      }
    },
    'data',
  );
  click('plots-case-button', (id: any) => choose(id.name));
  click('plots-benchmark-button', (id: any) => {
    if (!meta?.benchmarks.includes(id.source)) return;
    preferred = preferred.includes(id.source)
      ? preferred.filter((x) => x !== id.source)
      : [...preferred, id.source];
    remember('les', preferred);
    bench = preferred.filter((k) => meta.benchmarks.includes(k));
    buttons();
    void render();
  });
  click('plots-close', (id: any) => {
    records = records.filter((c) => c.index !== id.index);
    draw();
  });
  click('plots-help-open', (id: any) =>
    show('plots-help-modal', records.find((c) => c.index === id.index)?.help),
  );
  click('plots-help-close', () => show('plots-help-modal', null));
  click('plots-size-toggle', (id: any) => {
    const c = records.find((c) => c.index === id.index);
    if (!c) return;
    const big = c.state.size !== 'large',
      size = big ? 'large' : 'normal';
    c.state.size = size;
    put({ type: 'plots-card', index: id.index }, { className: 'plots-card plots-card-size-' + size });
    put({ type: 'plots-graph-shell', index: id.index }, { style: { height: big ? '700px' : '450px' } });
    save({ type: 'plots-size-store', index: id.index }, size);
    put(id, {
      children: big ? '-' : '+',
      className: 'plots-card-size-toggle plots-card-size-toggle-' + size,
    });
    void render();
  });
  for (const kind of kinds)
    click('plots-add-' + kind.replace('_', '-'), async () => {
      if (!meta) return;
      const n = sequence,
        r = await api('plot', { ...current(), op: 'add', kind, index: counter++ });
      if (n !== sequence) return;
      records.push({ ...r.cards[0], fresh: true });
      draw();
    });
  const schedule = debounce(render, 100);
  observe(() => (meta && val('dashboard-tabs') === 'plots' ? current() : null), schedule);
  watch(duration, (mins: number) => {
    if (!meta) return;
    const s = props(start),
      step = mins * 60,
      max = Math.max(s.min, meta.end - step);
    put(start, {
      step,
      max,
      value: Math.max(s.min, Math.min(max, s.min + Math.round((s.value - s.min) / step) * step)),
    });
  });
  for (const k of ['loss', 'pyplotgen'])
    click('plots-use-' + k + '-window', () => {
      const [s, d] = meta.windows[k];
      if (s == null || d == null) return;
      set(duration, d);
      set(start, s);
      preset = k === 'loss' ? 'Loss' : 'PyPlotGen';
    });
  click('plots-playback-toggle', () => {
    playing = !playing;
    playback();
  });
  for (const dir of ['faster', 'slower'])
    click('plots-playback-' + dir, () => {
      speed = Math.min(5, Math.max(0.1, Math.round(speed * 10 + (dir === 'faster' ? -1 : 1)) / 10));
      playback();
    });
  watch('plots-column-mode', (mode: string) => {
    if (mode === panelMode) return;
    fixed = {};
    indices = null;
    return parameters();
  });
  watch('plots-column-index-slider', (v: number) => {
    // The desktop slider is numbered 1..N. The model and Plotly take 0..N-1.
    if (meta && v >= 1 && v <= meta.columns && column !== v - 1) {
      column = v - 1;
      return parameters();
    }
  });
  const update = debounce(() => {
    if (!meta || loading || panelMode !== val('plots-column-mode')) return;
    const all = panelControls();
    if (JSON.stringify(all) === panelState) return;
    const [adjust, enabled, sliders] = all;
    if (Object.keys(enabled).length || Object.keys(adjust).length) {
      fixed = Object.fromEntries(Object.keys(enabled).map((k) => [k, [enabled[k], sliders[k]]]));
      return parameters(adjust);
    }
  }, 170);
  observe(panelControls, update);
  // Match the desktop variable chooser's token, prefix, and substring order.
  const search = () =>
    records.map((c) => [
      c.index,
      props({ type: vars[c.state.plot_type] || c.state.plot_type + '-var', index: c.index })
        .search_value,
    ]);
  observe(search, (terms: any[]) => {
    for (const [i, phrase] of terms) {
      const c = records.find((x) => x.index === i);
      if (!c || c.state.plot_type === 'custom') continue;
      const id = { type: vars[c.state.plot_type] || c.state.plot_type + '-var', index: i },
        p = props(id);
      const original = c.original || p.options;
      if (!original) continue;
      c.original = original;
      const q = String(phrase || '')
        .toLowerCase()
        .trim();
      if (!q) {
        if (p.options !== original) put(id, { options: original });
        continue;
      }
      const words = (s: string) => s.split(/[_\s-]+/).filter(Boolean);
      const score = (o: any) => {
        const label = String(o.label || o.value).toLowerCase(),
          v = String(o.value).toLowerCase(),
          tokens = words(label);
        return label === q || v === q
          ? 0
          : tokens.includes(q)
            ? 1
            : words(q).every((k) => tokens.includes(k))
              ? 2
              : label.startsWith(q) || v.startsWith(q)
                ? 3
                : tokens.some((k) => k.startsWith(q))
                  ? 4
                  : label.includes(q) || v.includes(q)
                    ? 5
                    : words(q).every((k) => label.includes(k))
                      ? 6
                      : 99;
      };
      const opts = [...original].sort(
        (a, b) =>
          score(a) - score(b) || a.label.length - b.label.length || a.label.localeCompare(b.label),
      );
      const match = opts.filter((x) => score(x) < 99 || x.value === p.value);
      put(id, { options: match.length ? match : opts });
    }
  });
  initGallery(active);
}
