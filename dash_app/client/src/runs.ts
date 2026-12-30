// Manage the Run editor, including case drafts, linked settings, statistics and column grids.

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
  json,
  api,
  saved,
  remember,
  group,
  walk,
  el,
} from './core';
import { initJobs, launchRun } from './jobs';
const custom = saved('cases', {}),
  configs = saved('configs', {}),
  lists = saved('lists', {});
const text = (x: string) => String(val(x) ?? '').trim();
const goodName = (s: string) =>
  /^[A-Za-z][A-Za-z0-9_]{0,55}$/.test(s) && !Object.hasOwn(Object.prototype, s);
let seed: any,
  stats: any,
  base: string,
  dirty: any = { flags: {}, params: {} },
  latest: any,
  config: any;
const pane = (name: string) => group('run-right-pane', 'run-' + name);
const selector = (type: string, name: string) => ({ type: 'run-' + type, name });
function paintCases() {
  const active = data('run-selected-cases') || [];
  for (const p of group('run-tab-layout', 'run-case-button')) {
    const width = active.includes(p.id.name) ? '3px solid #f59e0b' : '1px solid transparent';
    if (p.style.border !== width) put(p.id, { style: { ...p.style, border: width } });
  }
}
function showCases() {
  const prototype = group('run-case-buttons', 'run-case-button')[0];
  show(
    'run-custom-case-buttons',
    Object.keys(custom).map((k) =>
      el('Button', k, { ...prototype, id: selector('case-button', k), children: k, n_clicks: 0 }),
    ),
  );
  paintCases();
}
function statOptions() {
  put('run-stats-list', {
    options: [
      ...Object.keys(seed.stats)
        .filter((k) => !['standard', 'core', 'all'].includes(k))
        .map((k) => ({ label: 'Preset · ' + k, value: k })),
      ...Object.keys(lists).map((k) => ({ label: 'Saved · ' + k, value: k })),
    ],
  });
}
function selectStats(key: any) {
  const preset = ['standard', 'all', 'core'].includes(key);
  const fields = Array.isArray(key) ? key : seed.stats[key] || lists[key] || [];
  stats = preset ? key : fields;
  save('run-selected-stats-file', key);
  show(
    'run-stats-summary',
    fields.length
      ? (preset
          ? key[0].toUpperCase() + key.slice(1)
          : key === 'Mixing length'
            ? key
            : 'Custom selection') +
          ' · ' +
          fields.length +
          ' stats'
      : 'Statistics disabled',
  );
  save('run-stats-seed', { names: [...fields].sort(), missing: [] });
  for (const name of ['all', 'standard', 'core'])
    put(selector('stats-button', name), { style: seed.statsStyles[Number(name === key)] });
  put('run-stats-custom-open', { disabled: false, style: seed.statsStyles[Number(!preset)] });
  set('run-stats-list', preset || Array.isArray(key) ? null : key);
}
function statistics() {
  statOptions();
  selectStats(data('run-selected-stats-file') || 'standard');
  click('run-stats-button', (id: any) => selectStats(id.name));
  watch('run-stats-list', (v: string) => {
    if (v) selectStats(v);
  });
  click('run-stats-apply', () => selectStats(data('run-stats-draft') || []));
  click('run-stats-save', () => {
    const name = text('run-stats-save-name'),
      fields = data('run-stats-draft');
    if (!goodName(name) || Object.hasOwn(seed.stats, name) || !fields?.length)
      return show('run-stats-save-feedback', 'Choose a new name and at least one field.');
    if (lists[name] && !confirm('Replace ' + name + '?')) return;
    lists[name] = fields;
    remember('lists', lists);
    statOptions();
    show('run-stats-save-feedback', 'Saved ' + name);
  });
}
function caseEditor() {
  let current = '',
    load = 0;
  async function edit(source: string) {
    const n = ++load,
      records = await json('cases');
    if (!source || !(records[source] || custom[source])) source = '__defaults__';
    if (source === current) return;
    current = source;
    const sample = records[custom[source]?.base || source],
      baseline = structuredClone(sample);
    baseline.key = source;
    for (const [path, value] of Object.entries(custom[source]?.changes || {})) {
      const [part, key] = path.split('.');
      baseline.namelists[part][key] = value;
    }
    const t = await json('case' + sample.template);
    if (n !== load) return;
    const fields = structuredClone(t.fields);
    walk(fields, (p) => {
      if (p.id?.type !== 'run-case-value') return;
      const path = p.id.path,
        s = t.schema[path],
        v = path.split('.').reduce((v: any, k: string) => v?.[k], baseline.namelists);
      p.value =
        s.kind === 'logical'
          ? v == null
            ? 1
            : v
              ? 2
              : 0
          : v == null
            ? ''
            : Array.isArray(v) || v === ''
              ? JSON.stringify(v)
              : String(v);
    });
    save('run-case-schema', t.schema);
    show('run-case-fields', fields);
    set('run-case-name', source === '__defaults__' ? '' : source);
    put('run-case-source', {
      options: [...Object.keys(records), ...Object.keys(custom)].map((k) => ({
        label: k === '__defaults__' ? 'Defaults' : (custom[k] ? 'Saved' : 'Case') + ' · ' + k,
        value: k,
      })),
      value: source,
    });
    save('run-case-baseline', baseline);
    show('run-case-feedback', '');
    show('run-case-preview-text', '');
  }
  const draft = () => {
    const x = data('run-case-draft'),
      old = custom[x.source];
    const changes = { ...old?.changes };
    for (const path of x.changed || []) {
      const [g, k] = path.split('.');
      if (!['fname_prefix', 'stats_output_filename'].includes(k)) changes[path] = x.namelists[g]?.[k];
    }
    return { base: old?.base || x.source, changes };
  };
  const store = async (overwrite = false) => {
    const name = text('run-case-name'),
      records = await json('cases');
    if (!goodName(name) || Object.hasOwn(records, name))
      return show('run-case-feedback', 'Use a distinct case name with letters, digits and underscores.');
    if (custom[name] && !overwrite) {
      show('run-case-overwrite-details', 'Replace ' + name + '?');
      return put('run-case-confirm', { hidden: false });
    }
    try {
      const record = draft();
      await api('preview', { case: record });
      custom[name] = record;
      remember('cases', custom);
      showCases();
      save('run-selected-cases', [name]);
      put('run-case-confirm', { hidden: true });
      put('run-case-modal', { className: 'shared-notecard-overlay run-case-modal--hidden' });
      current = '';
    } catch (e: any) {
      show('run-case-feedback', e.message);
    }
  };
  click('run-case-custom-open', () => {
    const s = data('run-selected-cases');
    return edit(s?.length === 1 ? s[0] : val('run-case-source'));
  });
  watch('run-case-source', edit);
  click('run-case-preview', () =>
    show('run-case-preview-text', JSON.stringify(data('run-case-draft')?.namelists || {}, null, 2)),
  );
  click('run-case-save', () => store());
  click('run-case-overwrite-confirm', () => store(true));
  click('run-case-overwrite-cancel', () => put('run-case-confirm', { hidden: true }));
}
function edits() {
  const flags: any = {},
    params: any = {};
  if (!config) return { params, flags };
  const d = config.settings_resolution;
  for (const p of pane('flag')) {
    const name = p.id.name,
      v = !!p.value?.includes('on');
    if (v !== !!d.normalized_flags[name]) flags[name] = v;
  }
  const add = (file: string, k: string, v: any) => {
    const orig = d.normalized_parameters[file]?.[k] ?? d.normalized_parameters[file + ':' + k];
    if (orig == null || String(v) === String(orig) || (String(v).trim() && Number(v) === Number(orig)))
      return;
    params[file + ':' + k] = v;
  };
  for (const p of pane('param')) {
    if (p.className !== 'run-linked-param-shadow') add(p.id.file, p.id.name, p.value);
  }
  for (const p of pane('linked-param'))
    for (const key of p.id.group.split('=')) add('tunable', key, p.value);
  return { flags, params };
}
let lastRequest = 0;
let tunableRows: Record<string, any>;
// A flag can group or split physical parameters. Keep the current values and
// leave the focused input in place on edits that don't change the grouping.
function refreshLinks(r: any) {
  const names = config.tunable_names as string[];
  const groups = r.linked_parameter_groups.filter((g: string[]) => g.every((k) => names.includes(k)));
  if (JSON.stringify(groups) === JSON.stringify(data('run-linked-parameter-groups'))) return;
  const values: Record<string, any> = {};
  for (const p of pane('param')) if (p.id.file === 'tunable') values[p.id.name] = p.value;
  for (const p of pane('linked-param')) for (const key of p.id.group.split('=')) values[key] = p.value;
  Object.assign(values, r.forced_parameters);
  const controls = [];
  for (const name of names) {
    const group = groups.find((g: string[]) => g.includes(name));
    if (group && name !== group[0]) continue;
    const row = structuredClone(tunableRows[group?.join('=') || name]);
    if (!row) throw Error('Missing tunable control for ' + name);
    walk(row, (p) => {
      if (p.id?.type === 'run-param' || p.id?.type === 'run-linked-param') p.value = values[name];
    });
    controls.push(row);
  }
  save('run-linked-parameter-groups', groups);
  show('run-tunable-controls', controls);
}
async function resolve() {
  const id = ++lastRequest;
  dirty = edits();
  if (!config) return;
  try {
    const resolution =
      Object.keys(dirty.flags).length + Object.keys(dirty.params).length
        ? await api('settings', { config: base, ...dirty })
        : config.settings_resolution;
    if (id !== lastRequest) return;
    latest = resolution;
    refreshLinks(resolution);
    save('run-settings-resolution', resolution);
    for (const p of pane('param')) {
      const forced = resolution.forced_parameters[p.id.name];
      if (forced != null && p.id.file === 'tunable' && String(forced) !== String(p.value))
        set(p.id, String(forced));
    }
    const problems = (resolution.issues || [])
      .filter((x: any) => x.severity === 'error' || x.code?.startsWith('forced_'))
      .map((x: any) => x.message || String(x))
      .join(' ');
    if (problems)
      warn('settings', {
        title: 'Check run settings',
        tab: 'Run',
        message: problems,
      });
    else clearWarning('settings');
    for (const p of pane('flag')) {
      const forced = resolution.forced_flags[p.id.name];
      if (typeof forced === 'boolean' && forced !== p.value?.includes('on'))
        set(p.id, forced ? ['on'] : []);
    }
  } catch (e: any) {
    if (id === lastRequest) {
      warn('settings', { severity: 'error', title: 'Settings check failed', tab: 'Run', message: e.message });
    }
  }
}
let originalConfigButtons: any;
function configButtons(selected: string) {
  originalConfigButtons ??= props('run-config-buttons').children;
  if (!originalConfigButtons?.props) return;
  const copy = structuredClone(originalConfigButtons),
    arr = copy.props.children;
  const active = arr.find((n: any) => n.props.id?.name === 'default')?.props.style;
  const idle = arr.find((n: any) => n.props.id?.name && n.props.id.name !== 'default')?.props.style;
  for (const n of arr)
    if (n.props.id?.name) n.props.style = n.props.id.name === selected ? active : idle;
  for (const name of Object.keys(configs))
    arr.splice(
      -1,
      0,
      el('Button', name, {
        id: selector('config-button', name),
        style: name === selected ? active : idle,
        title: configs[name].note,
        n_clicks: 0,
      }),
    );
  show('run-config-buttons', copy);
}
let configSeq = 0;
async function choose(name: string, replace = true) {
  const id = ++configSeq;
  const loaded = configs[name],
    src = loaded?.base || name;
  if (!seed.configs.find((c: any) => c.value === src)) return choose('default');
  const cfg = await json('config-' + src);
  if (id !== configSeq) return;
  base = src;
  config = cfg;
  if (replace) {
    remember('grid', {});
    next = 0;
    const children = structuredClone(cfg.pane);
    if (loaded)
      walk(children, (p) => {
        const i = p.id;
        if (i?.type === 'run-flag' && Object.hasOwn(loaded.flags, i.name))
          p.value = loaded.flags[i.name] ? ['on'] : [];
        if (i?.type === 'run-param') p.value = loaded.params[i.file + ':' + i.name] ?? p.value;
        if (i?.type === 'run-linked-param')
          p.value = loaded.params['tunable:' + i.group.split('=')[0]] ?? p.value;
      });
    show('run-right-pane', children);
  }
  save('run-selected-config', name);
  save('run-rendered-config', name);
  for (const k of [
    'tunable_names',
    'tunable_default_ranges',
    'param_meta',
    'linked_parameter_groups',
    'settings_resolution',
  ])
    save('run-' + k.replaceAll('_', '-'), cfg[k]);
  configButtons(name);
  await resolve();
}
let next = 0;
function rows() {
  const rows = pane('hr-param');
  return rows.map((p) => [
    p.value,
    ...['min', 'max', 'npoints'].map((t) => val({ type: 'run-hr-' + t, index: p.id.index })),
  ]);
}
function grid() {
  const ret = rows();
  save(
    'run-multicol-rows-state',
    ret.map(([param, min, max, npoints], id) => ({ id, param, min, max, npoints })),
  );
  remember('grid', { base, rows: ret });
}
function addRow(initial?: any[]) {
  const idx = next++,
    row = structuredClone(seed.row);
  const claimed = rows().flatMap(
    (r) => data('run-linked-parameter-groups').find((g: string[]) => g.includes(r[0])) || [r[0]],
  );
  const name =
    initial?.[0] ||
    config.tunable_names.find((x: string) => !claimed.includes(x)) ||
    config.tunable_names[0];
  const defaults = config.tunable_default_ranges[name] || {};
  walk(row, (p) => {
    if (!p.id?.type?.startsWith('run-hr-')) return;
    p.id.index = idx;
    const k = p.id.type.slice(7);
    if (k === 'param') p.value = name;
    if (k === 'min' || k === 'max') p.value = initial?.[k === 'min' ? 1 : 2] ?? defaults[k] ?? '';
    if (k === 'npoints') p.value = initial?.[3] ?? '4';
  });
  show('run-multicol-rows', [...(props('run-multicol-rows').children || []), row]);
}
function setupConfigs() {
  click('run-config-button', (id: any) => choose(id.name));
  click('run-config-save', () => {
    put('run-config-save-modal', { className: 'shared-notecard-overlay run-config-save-modal' });
    set('run-config-save-name', '');
    set('run-config-save-note', '');
    show('run-config-save-feedback', '');
  });
  const close = () =>
    put('run-config-save-modal', { className: 'shared-notecard-overlay run-config-save-modal--hidden' });
  click('run-config-save-cancel', close);
  click('run-config-save-submit', async () => {
    const name = text('run-config-save-name');
    if (!goodName(name) || seed.configs.some((c: any) => c.value === name))
      return show('run-config-save-feedback', 'Use a distinct configuration name.');
    if (configs[name] && !confirm('Replace ' + name + '?')) return;
    await resolve();
    if (latest.issues?.length)
      return show('run-config-save-feedback', 'Resolve the configuration warnings first.');
    configs[name] = { base, ...edits(), note: text('run-config-save-note') };
    remember('configs', configs);
    close();
    await choose(name);
  });
  let priorFlags: Record<string, boolean> = {};
  let seen = '';
  observe(
    () => pane('flag').map((p) => [p.id.name, !!p.value?.length]),
    (pairs: any[]) => {
      const flags = Object.fromEntries(pairs),
        cfg = data('run-selected-config');
      if (seen === cfg)
        for (const [k, value] of pairs) {
          if (!value || priorFlags[k]) continue;
          for (const [key, v] of Object.entries(seed.related[k] || {})) {
            if (flags[key] !== v) set(selector('flag', key), v ? ['on'] : []);
          }
        }
      priorFlags = flags;
      seen = cfg;
    },
    true,
  );
  observe(() => ['param', 'linked-param', 'flag'].map((t) => pane(t).map((p) => p.value)), resolve);
  click('run-multicol-add', () => {
    addRow();
    grid();
  });
  observe(rows, () => {
    if (base) grid();
  });
  click('run-hr-remove', (id: any) => {
    show(
      'run-multicol-rows',
      props('run-multicol-rows').children.filter(
        (r: any) => !r.props.children.some((c: any) => c.props?.id?.index === id.index),
      ),
    );
    grid();
  });
  let prior: any = {};
  observe(
    () => pane('hr-param').map((p) => [p.id.index, p.value]),
    (pairs: any[]) => {
      for (const [index, name] of pairs) {
        if (prior[index] && prior[index] !== name)
          for (const k of ['min', 'max'])
            set({ type: 'run-hr-' + k, index }, config.tunable_default_ranges[name]?.[k] ?? '');
        prior[index] = name;
      }
      grid();
    },
  );
}
function request() {
  const cases = data('run-selected-cases') || [],
    options: any = {};
  for (const k of ['max_iters', 'debug', 'dt_main', 'dt_rad', 'tout']) {
    const v = text('run-opt-' + k.replaceAll('_', '-'));
    if (v) options[k] = v;
  }
  const columns = rows();
  return {
    job: 'run',
    cases,
    config: base,
    stats,
    custom: Object.fromEntries(
      cases.filter((x: string) => custom[x]).map((k: string) => [k, custom[k]]),
    ),
    ...edits(),
    grid: columns,
    batch: columns.length
      ? Math.min(64, Number(val('run-batch-size')), columns.reduce((n, row) => n * Number(row[3]), 1))
      : 8,
    workers: 1,
    options,
    output: text('run-opt-out-dir') || 'dash_default',
    extra: text('run-opt-extra-args'),
  };
}
export async function saveTuned(
  name: string,
  baseConfig: string,
  values: any,
  override: string,
  note: string,
) {
  if (!goodName(name) || name in Object.prototype || seed.configs.some((c: any) => c.value === name))
    throw Error('Choose a new configuration name.');
  if (configs[name] && !confirm('Replace ' + name + '?')) return false;
  const params: any = {},
    flags: any = {};
  const fields = (await json('config-' + baseConfig)).settings_resolution.normalized_parameters;
  for (const entry of (override || '').split(/[ ,]+/).filter(Boolean)) {
    const [key, value] = entry.split('=');
    if (/^\.(true|false)\.$/i.test(value)) flags[key] = value.toLowerCase() === '.true.';
    else {
      const group = Object.keys(fields).find((k) => Object.hasOwn(fields[k], key));
      if (!group) throw Error('Unknown parameter ' + key);
      params[group + ':' + key] = value;
    }
  }
  for (const [key, v] of Object.entries(values)) params['tunable:' + key] = String(v);
  configs[name] = { base: baseConfig, params, flags, note };
  remember('configs', configs);
  configButtons(data('run-selected-config'));
  return true;
}
export async function initRuns(catalog: any, model: any) {
  seed = catalog;
  tunableRows = await json('tunable-rows');
  showCases();
  watch('run-selected-cases', paintCases, 'data', true);
  statistics();
  caseEditor();
  setupConfigs();
  const initial = data('run-selected-config') || 'default';
  const draft = saved('grid', {});
  await choose(initial, initial !== 'default');
  if (draft.base === base && Array.isArray(draft.rows)) {
    draft.rows.slice(0, 16).forEach((row: any[]) => addRow(row));
    grid();
  }

  await initJobs(model);
  click('run-button', () => launchRun(request()));
}
