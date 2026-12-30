// Edit Tune revisions, preview trial plans and display study results and rerun controls.

import {
  w,
  click,
  observe,
  watch,
  group,
  walk,
  val,
  data,
  props,
  el,
  show,
  put,
  set,
  save,
  debounce,
  saved,
  remember,
} from './core';
import { describe, live, action, hide, view } from './experiments';
import { experimentTarget, jobs, occupied, launchBest } from './jobs';
import { saveTuned } from './runs';
import { warn, clearWarning } from './warnings';

const t = (k: string) => 'tune-' + k,
  v = (k: string) => val(t(k));
const option = (value: string) => ({ label: value, value });
const required = (x: any) => (x == null || x === '' ? null : Number(x));
const cases = 'tune-case-rows',
  ranges = 'tune-range-rows';
const defaults = ['mean', 'std', 'corr'];
const axes = ['x-param', 'y-param', 'metric', 'case', 'field', 'window', 'mode', 'aggregation'];
const graphKeys = [
  'taylor-diagram',
  'parameter-box-plot',
  'landscape-plot',
  'parameter-correlation-plot',
  'field-sensitivity-plot',
  'field-interaction-plot',
  'runtime-best-loss-graph',
];
const algorithmField = (algorithm: string, name: string) => ({
  type: t('algorithm-option'),
  algorithm,
  name,
});
function button(id: any, enabled: boolean, color = '#2563eb') {
  if (typeof id === 'string') id = t(id);
  put(id, {
    disabled: !enabled,
    style: {
      ...props(id).style,
      backgroundColor: enabled ? color : '#9ca3af',
      color: enabled ? 'white' : '#f3f4f6',
      cursor: enabled ? 'pointer' : 'not-allowed',
    },
  });
}
function accent(id: any, on: boolean) {
  put(id, {
    style: {
      ...props(id).style,
      backgroundColor: on ? '#2563eb' : '#374151',
      border: on ? '2px solid #f59e0b' : '1px solid transparent',
    },
  });
}
export function tuneTab(meta: any, site: any, key: Function, submit: Function) {
  let config = 'default',
    method = 'random',
    caseOrder: string[] = [],
    members: string[][] = [];
  let open = false,
    job: any = null,
    rows: any[] = [],
    valid = '',
    planSeq = 0,
    viewSeq = 0,
    ticks = 0;
  const stored = key('study');
  let hidden: string[] = saved(stored + '.hidden', []);
  const list = () =>
    jobs.filter((j) => j.spec.kind === 'tune' && j.spec.experiment && !hidden.includes(j.id));
  const available = (name: string) => site.cases.includes(name);
  const field = (type: string, index: number) => val({ type: t(type), index });
  const selected = () => group(cases, t('case-name')).map(({ value }) => value);
  function caseValues() {
    return selected().map((case_name, i) => {
      const read = (k: string) => required(field('case-' + k, i));
      return {
        case_name,
        time_average_range: [read('time-start'), read('time-end')],
        average_time_seconds: read('average-time'),
        altitude_comparison_range: [read('altitude-min'), read('altitude-max')],
      };
    });
  }
  function drawCases(items: any[], fields = v('field-selector')) {
    const names = items.map((c) => c.case_name);
    caseOrder = names;
    const all = Object.keys(meta.cases);
    show(
      cases,
      items.map((item, index) => {
        const name = item.case_name,
          c = { ...meta.cases[name], ...item };
        const row = structuredClone(meta.case_row);
        const values: any = {
          name,
          'time-start': c.time_average_range[0],
          'time-end': c.time_average_range[1],
          'average-time':
            c.average_time_seconds ??
            ((c.time_average_range[1] - c.time_average_range[0]) % 3600 === 0
              ? 3600
              : c.time_average_range[1] - c.time_average_range[0]),
          'altitude-min': c.altitude_comparison_range[0],
          'altitude-max': c.altitude_comparison_range[1],
        };
        walk(row, (p) => {
          if (!p.id?.type) return;
          p.id.index = index;
          const k = p.id.type.slice('tune-case-'.length);
          if (k in values) p.value = values[k];
          if (k === 'name') p.clearable = false;
          if (k === 'name')
            p.options = all
              .filter((x) => x === name || !names.includes(x))
              .map((x) => ({
                ...option(x),
                ...(available(x) ? {} : { label: x + ' · LES unavailable', disabled: true }),
              }));
          if (k === 'remove') p.disabled = items.length === 1;
        });
        return row;
      }),
    );
    put(t('case-add'), { disabled: items.length >= site.limits.case_count });
    const common = meta.cases[names[0]].clubb_fields.filter((f: string) =>
      names.every((n: string) => meta.cases[n].clubb_fields.includes(f)),
    );
    const keep = (fields || []).filter((f: string) => common.includes(f));
    put(t('field-selector'), {
      options: common.map(option),
      value: keep.length
        ? keep
        : meta.cases[names[0]].default_clubb_fields.filter((f: string) => common.includes(f)),
    });
  }
  observe(selected, (names: string[]) => {
    if (job || !open || names.every((n, i) => n === caseOrder[i])) return;
    drawCases(
      caseValues().map((c, i) => (caseOrder[i] === c.case_name ? c : { case_name: c.case_name })),
    );
  });
  click(t('case-add'), () => {
    const next = Object.keys(meta.cases).find((n) => available(n) && !caseOrder.includes(n));
    if (next && !job && caseOrder.length < site.limits.case_count)
      drawCases([...caseValues(), { case_name: next }]);
  });
  click(t('case-remove'), ({ index }: any) => {
    if (!job && caseOrder.length > 1) drawCases(caseValues().filter((_, i) => i !== index));
  });
  observe(caseValues, (items: any[]) =>
    items.forEach((c, index) => {
      const [a, b] = c.time_average_range,
        step = c.average_time_seconds;
      const invalid =
        ![a, b, step].every(Number.isInteger) || step < 1 || b <= a || (b - a) % step !== 0;
      const id = { type: t('case-average-time'), index };
      put(id, { className: 'tune-average-time-input' + (invalid ? ' invalid' : '') });
    }),
  );
  const names = () => Object.keys(meta.configs[config]);
  let inactive: Record<string, string> = {};
  const paramOption = (name: string) => ({
    ...option(name),
    disabled: !!inactive[name],
    title: inactive[name] || name,
  });
  const restrictions = debounce(async (c: string, override: string) => {
    let next = {};
    try {
      next = (await view('settings', { config: c, override })).inactive;
    } catch {
      /* the request preview displays detailed validation errors */
    }
    if (c !== config || override !== (v('scm-override') || '')) return;
    inactive = next;
    for (const p of group(ranges, t('range-member')))
      put(p.id, { options: p.options.map((o: any) => paramOption(o.value)) });
  }, 80);
  observe(
    () => [open, config, v('scm-override') || ''],
    ([on, c, o]: any[]) => {
      if (on) restrictions(c, o);
    },
    true,
  );

  const bounds = (name: string) => {
    const x = meta.configs[config][name] || {};
    return { min: required(x.min), max: required(x.max) };
  };
  function rangeValues() {
    const controls = group(ranges, t('range-member'));
    return group(ranges, t('range-min')).map(({ id: { index }, value }) => {
      const targets = controls.filter((p) => p.id.row === index).map((p) => p.value);
      return {
        name: targets[0],
        targets,
        min: required(value),
        max: required(field('range-max', index)),
      };
    });
  }
  function drawRanges(items: any[]) {
    members = items.map((x) => x.targets || [x.name || x.param]);
    const used = members.flat();
    show(
      ranges,
      items.map((item, i) => {
        const targets = members[i],
          row = structuredClone(targets.length > 1 ? meta.locked : meta.param_row);
        const values = { ...bounds(targets[0]), ...item };
        walk(row, (p) => {
          const template = p.children?.[0]?.props?.children?.[0];
          if (template?.props?.id?.type === t('range-member')) {
            p.children = targets.map((_, k) => {
              const node = structuredClone(p.children[0]);
              walk(node, (a) => {
                if (a.id?.type) a.id.member = k;
              });
              return node;
            });
          }
          if (!p.id?.type) return;
          const id = p.id;
          if ('index' in id) id.index = i;
          if ('row' in id) id.row = i;
          if (id.type === t('range-member')) {
            p.clearable = false;
            p.value = targets[id.member];
            p.options = names()
              .filter((k) => k === p.value || !used.includes(k))
              .map(paramOption);
          } else if (id.type === t('range-min')) p.value = values.min;
          else if (id.type === t('range-max')) p.value = values.max;
          else if (id.type === t('range-member-remove')) p.disabled = targets.length <= 2;
          else if (id.type === t('range-remove')) p.disabled = items.length === 1;
        });
        return row;
      }),
    );
  }
  observe(
    () => rangeValues().map((r) => r.targets),
    (next: any) => {
      if (job || !open || JSON.stringify(next) === JSON.stringify(members)) return;
      drawRanges(
        rangeValues().map((r, i) => (r.name === members[i]?.[0] ? r : { ...r, ...bounds(r.name) })),
      );
    },
  );
  function addRange(n: number, row?: number) {
    if (job) return;
    const items = rangeValues(),
      used = items.flatMap((r) => r.targets);
    const targets = names()
      .filter((x) => !used.includes(x) && !inactive[x])
      .slice(0, n);
    if (targets.length < n) return;
    if (row != null) items[row].targets.push(...targets);
    else items.push({ name: targets[0], targets, ...bounds(targets[0]) });
    drawRanges(items);
  }
  click(t('range-add'), () => addRange(1));
  click(t('range-add-locked'), () => addRange(2));
  click(t('range-member-add'), ({ index }: any) => addRange(1, index));
  click(t('range-member-remove'), ({ row, member }: any) => {
    const items = rangeValues();
    if (!job && items[row].targets.length > 2) {
      items[row].targets.splice(member, 1);
      drawRanges(items);
    }
  });
  click(t('range-remove'), ({ index }: any) => {
    if (!job && members.length > 1) drawRanges(rangeValues().filter((_, i) => i !== index));
  });
  function preset(name: string) {
    const p = meta.presets.find((x: any) => x.name === name);
    drawCases(p.case_configs, p.selected_fields);
    drawRanges(p.parameter_ranges);
    set(t('scm-override'), p.override || '');
  }
  click(t('preset'), ({ name }: any) => {
    if (!job) preset(name);
  });
  function selectConfig(name: string) {
    config = name;
    save(t('selected-config'), name);
    for (const c of group(t('config-buttons'), t('config-button'))) accent(c.id, c.id.name === name);
  }
  click(t('config-button'), ({ name }: any) => {
    if (!job) {
      const items = rangeValues();
      selectConfig(name);
      drawRanges(items.map((r) => ({ ...r, ...bounds(r.name) })));
    }
  });
  click(t('settings-help-open'), ({ section }: any) =>
    show(t('settings-help-modal'), meta.help[section]),
  );
  click(t('settings-help-close'), () => show(t('settings-help-modal'), null));
  function strategy(name: string) {
    method = name;
    save(t('strategy-mode'), method);
    for (const a of meta.algorithms) {
      const on = a.name === method,
        id = { type: t('algorithm-panel'), name: a.name };
      accent({ type: t('algorithm-button'), name: a.name }, on);
      put(id, { style: { ...props(id).style, display: on ? 'block' : 'none' } });
      if (on) put(t('gradient-mode'), { disabled: !a.requires_gradients });
    }
  }
  click(t('algorithm-button'), ({ name }: any) => {
    if (!job) strategy(name);
  });
  function form() {
    const options: any = {};
    for (const x of meta.algorithms.find((a: any) => a.name === method).options) {
      const value = val(algorithmField(method, x.name));
      if (value !== null && value !== '' && value !== undefined) options[x.name] = value;
    }
    const case_configs = caseValues();
    return {
      ...experimentTarget(),
      name: (v('workspace-name') || '').trim(),
      config,
      override: v('scm-override') || '',
      cases: case_configs.map((x) => x.case_name),
      machines: v('machines'),
      request: {
        case_configs,
        selected_fields: v('field-selector'),
        parameter_ranges: rangeValues(),
        strategy: { name: method, options },
        gradient_mode: v('gradient-mode'),
        loss_weights: Object.fromEntries(defaults.map((k) => [k, v('loss-weight-' + k)])),
        aggregation_mode: 'quantile_weighted',
        aggregation_weights: [1, 2, 3, 4].map((i) => v('aggregation-weight-' + i)),
        batch_size: v('batch-size'),
        max_workers: v('machines') > 1
          ? Math.min(4, Math.max(v('max-workers'), case_configs.length))
          : v('max-workers'),
      },
    };
  }
  const editable = () => open && !job;
  function updateButtons() {
    const busy = occupied(),
      done = job?.state === 'succeeded' && rows.length > 0;
    button('start-button', editable() && !busy && !!valid, '#15803d');
    button('stop-button', live(job), '#b91c1c');
    button('reset-button', !!job && !live(job), '#475569');
    button('workspace-new-revision', !!job && !live(job), '#7c3aed');
    button('config-save-open', !!done, '#0f766e');
    for (const mode of ['window', 'complete'])
      button({ type: t('loss-run-button'), action: mode }, !!done && !busy, '#2563eb');
  }
  const validate = debounce(async (seq: number, f: any) => {
    if (!editable() || seq !== planSeq) return;
    try {
      if (!f.name) throw Error('Enter a workspace name.');
      const plan = await view('plan', { form: { kind: 'tune', ...f } });
      if (!editable() || seq !== planSeq) return;
      valid = JSON.stringify(f);
      show(t('settings-resolution-note'), '');
      show(
        t('algorithm-summary'),
        plan.samples +
          ' samples · ' +
          plan.workers +
          ' workers on ' +
          plan.machines +
          (plan.machines === 1 ? ' machine' : ' machines'),
      );
      clearWarning('tune-settings');
    } catch (e: any) {
      if (!editable() || seq !== planSeq) return;
      const message = e.message || String(e);
      warn('tune-settings', { tab: 'Tune', title: 'Check tuning settings', message });
      show(t('algorithm-summary'), 'Review tuning settings');
    }
    updateButtons();
  }, 220);
  observe(
    () => [val('dashboard-tabs'), editable() ? form() : null],
    ([tab, f]: any[]) => {
      if (!f) return;
      remember(stored + '.draft', f);
      valid = '';
      updateButtons();
      if (tab === 'tune') {
        show(t('algorithm-summary'), 'Checking settings…');
        validate(++planSeq, f);
      }
    },
    true,
  );
  observe(() => occupied(), updateButtons, true);
  click(t('start-button'), async () => {
    const f = form();
    if (!editable() || !valid || JSON.stringify(f) !== valid) return;
    await submit({ job: 'tune', ...f }, (j: any) => {
      openJob(j);
      remember(stored + '.draft', null);
    });
  });

  function revisions() {
    const records = list().filter((j) => j.spec.name === v('workspace-name'));
    if (job && !records.find((j) => j.id === job.id)) records.unshift(job);
    const options = records.map((j, i) => ({
      label: 'Revision ' + (records.length - i) + ' · ' + j.state,
      value: j.id,
    }));
    if (!job) options.unshift({ label: 'New revision', value: 'draft' });
    put(t('workspace-revision-selector'), { options, value: job?.id || 'draft', disabled: live(job) });
    put(t('workspace-change'), { disabled: live(job) });
    show(t('workspace-summary'), job ? describe(job) : 'Editable revision');
  }
  function workspace(on: boolean) {
    open = on;
    valid = '';
    planSeq++;
    viewSeq++;
    rows = [];
    ticks = 0;
    hide(t('workspace-picker'), on);
    hide(t('results-view'), !on);
    for (const k of ['top-controls', 'right-pane']) {
      put(t(k), {
        style: { ...props(t(k)).style, opacity: on ? 1 : 0.45, pointerEvents: on ? 'auto' : 'none' },
      });
    }
    for (const k of [
      'loss-run-message',
      'settings-resolution-note',
      'config-save-status',
      'postprocessing-status',
      'runtime-status',
      'algorithm-summary',
      'results-container',
    ])
      show(t(k), '');
    for (const k of graphKeys)
      put(t(k), {
        figure: {
          data: [],
          layout: {
            paper_bgcolor: 'rgba(0,0,0,0)',
            plot_bgcolor: 'rgba(0,0,0,0)',
            xaxis: { visible: false },
            yaxis: { visible: false },
            annotations: [
              { text: 'Waiting for tuning results', showarrow: false, font: { color: '#94a3b8' } },
            ],
          },
        },
      });
    put(t('workspace-name'), { disabled: !!job });
    put(t('configure-content'), {
      style: {
        ...props(t('configure-content')).style,
        opacity: job ? 0.85 : 1,
        pointerEvents: job ? 'none' : 'auto',
      },
    });
    for (const id of [
      'batch-size',
      'max-workers',
      'machines',
      'loss-weight-mean',
      'loss-weight-std',
      'loss-weight-corr',
      ...[1, 2, 3, 4].map((n) => 'aggregation-weight-' + n),
    ])
      put(t(id), { disabled: !!job });
    put(t('tab-layout'), { className: 'tune-tab-layout' + (job ? ' study-started' : '') });
    hide(t('reset-dialog'), true);
    updateButtons();
  }
  function picker() {
    job = null;
    workspace(false);
    remember(stored + '.active', '');
    const all = list(),
      draft = saved(stored + '.draft', null);
    const cards: any[] = [action('New workspace', t('workspace-new'), 'study-create')];
    if (draft)
      cards.push(action('Continue editing · ' + draft.name, { type: t('draft') }, 'study-draft'));
    for (const name of new Set(all.map((j) => j.spec.name))) {
      const revisions = all.filter((j) => j.spec.name === name),
        latest = revisions[0];
      cards.push(
        el(
          'Div',
          [
            action(name, { type: t('open'), id: latest.id }, 'study-open'),
            el(
              'Small',
              revisions.length +
                ' revision' +
                (revisions.length === 1 ? '' : 's') +
                ' · ' +
                latest.state +
                ' · ' +
                new Date(latest.created * 1000).toLocaleString(),
            ),
            action('×', { type: t('forget'), id: latest.id }, 'study-remove', {
              title: 'Remove workspace from this browser',
            }),
          ],
          { className: 'study-item' },
        ),
      );
    }
    show(t('workspace-picker-list'), cards);
  }
  function populate(f: any = {}) {
    const r = f.request || {};
    set(t('workspace-name'), f.name || 'Study ' + (list().length + 1));
    selectConfig(f.config || 'default');
    strategy(r.strategy?.name || 'random');
    for (const a of meta.algorithms) {
      put({ type: t('algorithm-button'), name: a.name }, { disabled: !!job });
      for (const x of a.options) put(algorithmField(a.name, x.name), { disabled: !!job });
    }
    for (const a of meta.algorithms)
      for (const x of a.options)
        set(
          algorithmField(a.name, x.name),
          a.name === method ? (r.strategy?.options?.[x.name] ?? x.ui_default) : x.ui_default,
        );
    put(t('gradient-mode'), {
      disabled: !!job || !meta.algorithms.find((a: any) => a.name === method).requires_gradients,
      value: r.gradient_mode || 'auto',
    });
    set(t('scm-override'), f.override || '');
    if (job) {
      set(t('batch-size'), r.batch_size ?? 8);
      set(t('max-workers'), r.max_workers ?? 2);
    }
    set(t('machines'), f.machines ?? 1);
    for (const k of defaults) set(t('loss-weight-' + k), r.loss_weights?.[k] ?? 1);
    [0.1, 0.4, 0.4, 0.1].forEach((d, i) =>
      set(t('aggregation-weight-' + (i + 1)), r.aggregation_weights?.[i] ?? d),
    );
    drawCases(
      r.case_configs || [{ case_name: meta.initial_cases[0].case_name }],
      r.selected_fields || ['cloud_frac'],
    );
    drawRanges(r.parameter_ranges || meta.initial);
    show(t('settings-resolution-note'), '');
    set(t('right-tabs'), job ? 'runtime' : 'configure');
    revisions();
  }
  const specForm = (s: any) => ({
    ...s,
    request: s.options.request,
    config: s.options.config,
    override: s.options.override,
  });
  function draft(f: any = {}) {
    job = null;
    workspace(true);
    populate(f);
    remember(stored + '.active', 'draft');
    remember(stored + '.draft', form());
  }
  function openJob(j: any) {
    job = j;
    workspace(true);
    populate(specForm(j.spec));
    remember(stored + '.active', j.id);
    show(t('algorithm-summary'), j.spec.samples + ' samples · ' + j.spec.workers + ' workers');
    refreshStudy();
  }
  function select(j: any) {
    if (j && j.id !== job?.id) openJob(j);
  }
  const branch = () => {
    if (job && !live(job)) draft(specForm(job.spec));
  };
  click(t('workspace-change'), picker);
  click(t('workspace-new'), () => draft());
  click(t('draft'), () => draft(saved(stored + '.draft', {})));
  click(t('workspace-new-revision'), branch);
  click(t('open'), ({ id }: any) => select(list().find((j) => j.id === id)));
  click(t('forget'), ({ id }: any) => {
    const all = list(),
      name = all.find((j) => j.id === id)?.spec.name;
    if (!name || !confirm('Remove “' + name + '” and its revisions from this browser?')) return;
    hidden.push(...all.filter((j) => j.spec.name === name).map((j) => j.id));
    remember(stored + '.hidden', hidden);
    picker();
  });
  watch(t('workspace-name'), () => {
    if (editable()) revisions();
  });
  watch(t('workspace-revision-selector'), (id: string) => {
    if (open && id && id !== 'draft') select(list().find((j) => j.id === id));
  });
  click(t('reset-button'), () => hide(t('reset-dialog'), false));
  click(t('reset-cancel'), () => hide(t('reset-dialog'), true));
  click(t('reset-new-revision'), branch);
  click(t('reset-delete-data'), () => {
    if (!job || live(job)) return;
    hidden.push(job.id);
    remember(stored + '.hidden', hidden);
    branch();
  });
  const closeSave = () =>
    put(t('config-save-modal'), { className: 'shared-notecard-overlay tune-config-save-modal--hidden' });
  click(t('config-save-open'), () => {
    put(t('config-save-result'), {
      options: rows.map((r, i) => ({
        label: '#' + (i + 1) + ' · Loss ' + Number(r.total_loss).toPrecision(5),
        value: i,
      })),
      value: 0,
    });
    set(t('config-save-name'), job.spec.name.replace(/[^a-zA-Z0-9_]+/g, '_') + '_best');
    show(t('config-save-feedback'), '');
    put(t('config-save-modal'), { className: 'shared-notecard-overlay' });
  });
  click(t('config-save-cancel'), closeSave);
  click(t('config-save-submit'), async () => {
    const name = (v('config-save-name') || '').trim(),
      row = rows[v('config-save-result')];
    try {
      if (
        await saveTuned(
          name,
          config,
          row.params,
          job.spec.options.override,
          job.spec.name + ' · loss ' + row.total_loss,
        )
      ) {
        show(t('config-save-status'), 'Saved ' + name + ' in Run.');
        closeSave();
      }
    } catch (e: any) {
      show(t('config-save-feedback'), e.message);
    }
  });
  click(t('loss-run-button'), async ({ action }: any) => {
    if (!job || occupied()) return;
    const id = job.id;
    const limit = Number(v('rerun-count'));
    if (!Number.isInteger(limit) || limit < 1 || limit > 16)
      return show(t('loss-run-message'), 'Select between 1 and 16 results.');
    show(
      t('loss-run-message'),
      'Submitting ' + Math.min(limit, rows.length) + ' parameter sets. Follow progress in Run.',
    );
    const result = await launchBest(id, action, limit, v('rerun-stats'));
    if (job?.id === id)
      show(
        t('loss-run-message'),
        result?.state === 'succeeded' ? 'Ready in Plots · ' + result.spec.name : 'See Run for details.',
      );
  });
  function choices() {
    return {
      theme: data('theme-store'),
      enabled: ['taylor', 'parameters', 'landscape', ...(v('postprocessing') || [])],
      windows: v('taylor-window-display'),
      groups: v('parameter-box-groups'),
      scale: v('parameter-box-scale'),
      ...Object.fromEntries(axes.map((k) => [k, v('landscape-' + k)])),
    };
  }
  const activeTab = () => val('dashboard-tabs') === 'tune';
  const refreshStudy = debounce(async () => {
    if (!activeTab() || !job) return;
    const seq = ++viewSeq,
      opts = choices();
    const full = !live(job) || ticks % 4 === 0;
    if (full) show(t('postprocessing-status'), 'Updating diagnostics…');
    try {
      const r = await view('study', { id: job.id, ...opts, enabled: full ? opts.enabled : [] });
      if (seq !== viewSeq || !job) return;
      show(t('runtime-status'), r.status);
      put(t('runtime-best-loss-graph'), { figure: r.loss });
      w.clubbTuneDisplay?.clock({ state: job.state, job_dir: job.id, elapsed_seconds: r.elapsed });
      rows = r.rows;
      show(t('results-container'), r.table);
      if (full) {
        for (const k of Object.keys(r.plots)) {
          const figure = r.plots[k];
          const layout = figure.layout || {};
          if (k === 'taylor-diagram' && layout.title?.text) {
            layout.title = {
              ...layout.title,
              text: 'Taylor diagnostics',
              font: { ...layout.title.font, size: 14 },
              y: 0.975,
            };
            layout.legend = {
              ...layout.legend,
              orientation: 'h',
              yanchor: 'top',
              xanchor: 'left',
              x: 0,
              y: -0.18,
            };
            layout.margin = { ...layout.margin, b: 92, t: 48 };
          } else if (layout.title?.text) {
            layout.title.font = { ...layout.title.font, size: 13 };
          }
          put(t(k), { figure });
        }
        for (const [k, patch] of Object.entries(r.controls)) put(t('landscape-' + k), patch);
        show(
          t('postprocessing-status'),
          rows.length ? 'Showing ' + rows.length + ' top results.' : 'Waiting for evaluated samples.',
        );
      }
      clearWarning('tune-plot');
      updateButtons();
    } catch (e: any) {
      if (seq !== viewSeq) return;
      show(t('postprocessing-status'), e.message);
      if (!live(job))
        warn('tune-plot', {
          tab: 'Tune',
          title: 'Could not load tuning diagnostics',
          message: e.message,
        });
    }
  }, 140);
  const plot = () => {
    if (!activeTab()) return;
    w.clubbTuneDisplay?.visibility(choices().enabled);
    ticks = 0;
    refreshStudy();
  };
  observe(() => [activeTab(), choices()], plot, true);
  click(t('postprocessing-refresh'), plot);
  const restored = saved(stored + '.active', '');
  if (restored === 'draft' && saved(stored + '.draft', null)) draft(saved(stored + '.draft', {}));
  else {
    const record = list().find((j) => j.id === restored);
    if (record) openJob(record);
    else picker();
  }
  return (j: any, init: boolean) => {
    if (live(j) && j.id !== job?.id) openJob(j);
    if (j.id !== job?.id) return;
    job = j;
    revisions();
    updateButtons();
    if (!init) ticks++;
    refreshStudy();
  };
}
