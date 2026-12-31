// Submit and monitor Run and Compile jobs and expose the current session’s outputs to other tabs.

import { initWarnings, reportJob, warn, clearWarning } from './warnings';
import {
  targets,
  isRunner,
  forRunner,
  runTarget,
  buildTarget,
  discover,
  hasRunner,
  canCompile,
  canRebuild,
  canUseBuild,
  usingGPU,
  sharedBuilds,
  compilePrefix,
} from './targets';
import {
  w,
  props,
  put,
  val,
  set,
  show,
  save,
  watch,
  observe,
  click,
  api,
  saved,
  remember,
  el,
} from './core';
export let jobs: any[] = [],
  files: any[] = [];
let scope = '',
  active = '',
  busy = false,
  install = '',
  engine = 'fortran',
  list: any[] = [],
  pending: any;
const opt = (j: any) => j?.spec?.options || {};
const terminal = (j: any) => ['succeeded', 'failed', 'cancelled'].includes(j.state);
const successful = (j: any) => j.state === 'succeeded';
const isBuild = (j: any) => ['compile', 'ctest'].includes(opt(j).port);
const buildName = (o: any, spec: any) =>
  (spec.stack?.module || 'gcc') +
  (spec.device === 'gpu' ? '_GPUopenacc' : '') +
  (o.features?.includes('debug') ? '_DEBUG' : '') +
  '_PREC' +
  o.precision +
  (o.features || [])
    .filter((s: string) => s !== 'debug')
    .map((s: string) => '_' + s.toUpperCase())
    .join('');
const status = (j: any) =>
  (
    ({
      queued: j.wait_reason ? 'Queued · ' + j.wait_reason : 'Queued',
      starting: 'Starting',
      running: 'Running',
      succeeded: 'Completed',
      cancelled: 'Cancelled',
      cancelling: 'Cancelling',
      failed: 'Failed',
    }) as any
  )[j.state] || j.state;
// As in the desktop copy button, show the public CLI, never private job paths.
const quoted = (arg: string) =>
  /^[a-zA-Z0-9_.\/,:=+-]+$/.test(arg) ? arg : "'" + arg.replaceAll("'", "'\\''") + "'";
const cmd = (o: any, name: string, device: string) =>
  [
    'python3',
    '-u',
    'run_scripts/run_scm.py',
    '-workers',
    '1',
    '-stats',
    Array.isArray(o.stats) ? o.stats.map((n: string) => 'var:' + n).join(',') : o.stats || 'standard',
    '-config',
    o.config || 'default',
    o.build === 'jax' ? '-jax=' + (device || 'cpu') : o.build === 'python' ? '-python' : '',
    ...(o.grid?.length
      ? [
          '-multicol',
          o.grid.map(([k, a, b, n]: any[]) => k.split('=')[0] + '/' + a + ':' + b + '/' + n).join(','),
          '-batch_size',
          o.batch,
        ]
      : []),
    ...Object.entries(o.inputs || {}).flatMap(([k, v]) => ['-' + k, String(v)]),
    '-output_dir',
    o.output || 'dash_default',
    name,
  ]
    .filter((x) => x !== '')
    .map((x) => quoted(String(x)))
    .join(' ');
function duration(seconds: number) {
  const t = Math.max(0, Math.round(seconds)),
    h = Math.floor(t / 3600),
    m = Math.floor((t % 3600) / 60);
  return (h ? h + 'h ' : '') + (h || m ? m + 'm ' : '') + (t % 60) + 's';
}
const rates = new Map<string, { fraction: number; time: number; rate: number; count: number }>();
function progress(id: string, log: string, done: boolean, active: boolean, elapsed: number) {
  const step = Array.from(log.matchAll(/iteration:\s*(\d+)\s*\/\s*(\d+)/gi)).pop();
  const time = performance.now() / 1000;
  let prev = rates.get(id);
  const fraction = done
    ? 1
    : step && +step[2] > 0
      ? Math.min(1, +step[1] / +step[2])
      : prev?.fraction || 0;
  if (!prev || fraction < prev.fraction) prev = { fraction, time, rate: 0, count: 0 };
  if (fraction > prev.fraction && time > prev.time) {
    const rate = (fraction - prev.fraction) / (time - prev.time);
    prev = {
      fraction,
      time,
      rate: prev.count ? 0.3 * rate + 0.7 * prev.rate : rate,
      count: prev.count + 1,
    };
  }
  rates.set(id, prev);
  const eta =
    prev.count >= 2 && prev.rate > 0 && elapsed >= 2 ? duration((1 - fraction) / prev.rate) : '--';
  return el(
    'Div',
    [
      el('Span', 'eta ' + eta, { className: 'run-muted-text run-console-eta', hidden: !active }),
      el(
        'Div',
        el('Div', null, {
          className: 'run-progress-fill',
          style: { width: Math.round(100 * fraction) + '%' },
        }),
        { className: 'run-progress-track' },
      ),
    ],
    { className: 'run-progress-block' },
  );
}
const log = (j: any) =>
  String(j.log || '')
    .replace(/\x1b\[[0-9;]+m/g, '')
    .replace(/^Starting \[.*\]\s*/gm, '')
    .replace(/\b[a-f0-9]{32}\b/g, '')
    .trim();
const key = (name: string) => name + '.' + scope;
const removed = () => saved(key('removed'), []);
export function forget(ids: string[]) {
  remember(key('removed'), [...removed(), ...ids]);
  catalog();
}
const getButton = (label: string, action: string, id: string, extra = '', disabled = false) =>
  el('Button', action === 'rebuild' ? '↻' : '×', {
    id: { type: action, job: id },
    title: label,
    'aria-label': label,
    n_clicks: 0,
    disabled,
    className: 'compile-build-row-button ' + extra,
  });
function chooseBuild(id: string, impl: string) {
  const pref = key(usingGPU() ? 'gpuInstall' : 'cpuInstall');
  install = id === '@restore' ? saved(pref, '') : id;
  remember(pref, install);
  engine = impl;
  remember(key('runner'), [install, impl]);
  loadBuilds();
}
export function experimentTarget() {
  const build = selectedInstall();
  return {
    ...runTarget(),
    implementation: engine,
    shared: build?.shared,
    install: build?.shared ? null : build?.id || null,
  };
}
export function experimentLock(on: boolean) {
  lock(on);
  put('run-cancel', { disabled: true });
}
export const occupied = () => busy;
function selectedInstall() {
  if (engine === 'jax') return null;
  const selected = list.find((x) => x.id === install);
  return selected || list[0];
}
function paintBuilds() {
  if (!list.length) return;
  if (!list.some((x) => x.id === install)) install = '';
  forRunner(engine, install, list, selectedInstall());
  limits();
  show(
    'compile-build-list',
    list.map((x) => {
      const selected = engine === 'fortran' && install === x.id;
      const summary = x.shared
        ? 'Shared · Lmod · CPU'
        : x.id
          ? new Date(x.created * 1000).toLocaleString() + ' · ' + x.node
          : usingGPU()
            ? 'Shared NVIDIA · OpenACC · CUDA 12.9'
            : 'Shared GCC · CPU';
      const badges = [el('Span', 'installed', { className: 'compile-badge' })];
      if (selected)
        badges.unshift(el('Span', 'selected', { className: 'compile-badge compile-badge-selected' }));
      return el(
        'Div',
        [
          el(
            'Button',
            [
              el(
                'Div',
                [
                  el('Span', x.name, { className: 'compile-build-name' }),
                  el('Span', badges, { className: 'compile-badges' }),
                ],
                { className: 'compile-build-card-header' },
              ),
              el('Div', summary, { className: 'compile-muted' }),
            ],
            {
              id: { type: 'select-build', job: x.id },
              n_clicks: 0,
              disabled: selected || !canUseBuild(x),
              title: 'Use this build for run_scm.py',
              className:
                'compile-build-card compile-build-card-button compile-build-card-current' +
                (selected ? ' compile-build-card-selected' : ''),
            },
          ),
          el(
            'Div',
            [
              getButton(
                'Rebuild ' + x.name,
                'rebuild',
                x.id,
                'compile-build-rebuild-button',
                busy || !canRebuild(x.compiler),
              ),
              getButton(
                'Delete ' + x.name,
                'delete-build',
                x.id,
                'compile-build-delete-button',
                busy || !x.id || !!x.shared,
              ),
            ],
            { className: 'compile-build-actions' },
          ),
        ],
        { className: 'compile-build-row' },
      );
    }),
  );
  show('compile-build-status-summary', list.length + ' installed');
  put('compile-delete-all-request', { disabled: !list.some((x) => x.id && !x.shared) });
  limits();
}
function loadBuilds() {
  const hidden = removed();
  list = [
    usingGPU()
      ? { id: '', name: 'nvhpc_GPUopenacc_PRECdouble', compiler: 'nvhpc' }
      : { id: '', name: 'gcc_PRECdouble_PYTHON', compiler: 'gfortran' },
    ...(usingGPU() ? [] : sharedBuilds()),
    ...jobs
      .filter(
        (j) =>
          successful(j) &&
          !hidden.includes(j.id) &&
          isBuild(j) &&
          (j.spec.device === 'gpu') === usingGPU(),
      )
      .map((j) => ({
        id: j.id,
        name: buildName(opt(j), j.spec),
        compiler: j.spec.compiler || 'gfortran',
        module: j.spec.stack?.module,
        abi: j.allocation?.abi,
        node: j.node || 'Carson',
        created: j.created,
      })),
  ];
  paintBuilds();
}
function catalog() {
  const hidden = removed();
  loadBuilds();
  const byDir = new Map<string, any>();
  for (const j of jobs.filter(
    (j) => !hidden.includes(j.id) && (successful(j) || (j.ended && j.cases)),
  )) {
    const o = opt(j);
    if (isBuild(j) || j.spec.kind !== 'scm' || o.stats === 'none' || o.port === 'gallery') continue;
    const name = o.output || j.spec.name;
    const cases = successful(j)
      ? o.names || j.spec.cases
      : Object.keys(j.cases || {}).filter((n) => j.cases[n].state === 'succeeded');
    if (cases.length && !byDir.has(name))
      byDir.set(name, {
        path: '/output/' + name,
        label: name,
        id: j.id,
        case_names: cases,
        modified: j.ended || j.created || 0,
        available: true,
      });
  }
  files = [
    ...byDir.values(),
    { path: '/examples/bomex', label: 'BOMEX', case_names: ['bomex'], available: true, id: 'example' },
  ];
  window.dispatchEvent(new Event('clubb-output'));
}
export async function refresh() {
  const r = await api('jobs');
  jobs = r.jobs;
  catalog();
  return jobs;
}
function paint(j: any) {
  reportJob(j);
  const text = log(j);
  if (isBuild(j)) {
    show(
      'compile-job-summary',
      status(j) +
        (j.node ? ' · ' + j.node : '') +
        ' · ' +
        buildName(opt(j), j.spec) +
        (j.seconds ? ' · ' + j.seconds.toFixed(1) + ' s' : ''),
    );
    show(
      'compile-console',
      [text || j.error || status(j), j.warning?.message].filter(Boolean).join('\n\n'),
    );
    requestAnimationFrame(() => {
      const c = document.getElementById('compile-console');
      if (c) c.scrollTop = c.scrollHeight;
    });
    return;
  }
  const names = opt(j).names || j.spec.cases || [];
  const scroll = new Map(
    Array.from(document.querySelectorAll('.run-console')).map((node) => [
      node.closest('details')?.id,
      { top: node.scrollTop, follow: node.scrollHeight - node.scrollTop - node.clientHeight <= 32 },
    ]),
  );
  const items = names.map((name: string, i: number) => {
    const current = j.cases?.[name];
    const s =
      current?.log || text.split('=== Running ' + name + ' ===')[1]?.split('=== Running ')[0] || '';
    const done = current?.state === 'succeeded' || s.includes('=== ' + name + ' finished ==='),
      failed = current?.state === 'failed' || s.includes('=== ' + name + ' failed ===');
    const explanation =
      !done && j.warning && (!j.warning.case || j.warning.case === name) ? j.warning.message : '';
    const title = done
      ? 'finished'
      : failed
        ? 'failed'
        : !s && i && !terminal(j) && !current
          ? 'queued'
          : status(j).toLowerCase();
    const running = title === 'running';
    const state = running
      ? {
          backgroundImage: 'linear-gradient(90deg,#dc2626,#16a34a)',
          WebkitBackgroundClip: 'text',
          WebkitTextFillColor: 'transparent',
        }
      : {
          color: done
            ? '#16a34a'
            : failed || title === 'cancelled'
              ? '#dc2626'
              : title === 'queued'
                ? '#d97706'
                : '#2563eb',
        };
    const elapsed = Number(
      current?.seconds ??
        (current?.started && !terminal(j) ? Date.now() / 1000 - current.started : j.seconds) ??
        0,
    );
    const id = 'run-console-' + name;
    const command = cmd(opt(j), name, j.spec.device);
    return el(
      'Details',
      [
        el(
          'Summary',
          [
            el(
              'Div',
              [
                el('Span', name, { className: 'run-console-case-name' }),
                el('Span', title, { className: 'run-lifecycle-status', style: state }),
                el(
                  'Span',
                  [
                    j.node,
                    j.spec.accelerator === 'openacc'
                      ? 'OpenACC · ' + (j.allocation?.device || 'GPU')
                      : j.spec.stack?.module,
                    current?.started ? (running ? 'elapsed: ' : 'runtime: ') + duration(elapsed) : '',
                  ]
                    .filter(Boolean)
                    .join(' · '),
                  { className: 'run-muted-text run-console-runtime' },
                ),
              ],
              { className: 'run-summary-left' },
            ),
            progress(j.id + '-' + name, s, done, running, elapsed),
          ],
          { className: 'run-console-summary' },
        ),
        el(
          'Div',
          [
            el('Div', command, { className: 'run-command-text' }),
            el('Button', 'Copy run command', {
              className: 'run-copy-command-button',
              id: { type: 'copy-run', name },
              n_clicks: 0,
            }),
          ],
          { className: 'run-command-row' },
        ),
        el(
          'Pre',
          [s.trim() || (!i ? text : '') || j.error || title, explanation].filter(Boolean).join('\n\n'),
          { className: 'run-console' },
        ),
      ],
      {
        id,
        key: id,
        open: (document.getElementById(id) as HTMLDetailsElement)?.open ?? (i === 0 || failed),
        className: 'run-console-panel',
      },
    );
  });
  show('run-console-container', items);
  requestAnimationFrame(() =>
    document.querySelectorAll('.run-console').forEach((p) => {
      const prev = scroll.get(p.closest('details')?.id);
      p.scrollTop = !prev || prev.follow ? p.scrollHeight : prev.top;
    }),
  );
}
let queue: any[] = [];
function lock(on: boolean, build = false) {
  if (on !== busy) w.dash_clientside.dashboardTitle?.sync(on ? 1 : 0, 'CLUBB Dashboard');
  busy = on;
  limits();
  put('run-cancel', { disabled: !on || build });
  put('compile-cancel', { disabled: !on || !build });
}
function limits() {
  const compile = busy || !canCompile();
  for (const k of [
    'compile-start',
    'compile-start-fresh',
    'compile-start-tests',
    'compile-rebuild-all',
  ]) {
    const off = compile || (k === 'compile-rebuild-all' && list.some((x) => !canRebuild(x.compiler)));
    if (props(k).disabled !== off) put(k, { disabled: off });
  }
  syncFeatures();
  const disabled = busy || !hasRunner(engine);
  if (props('run-button').disabled !== disabled)
    put('run-button', {
      disabled,
      title:
        disabled && !busy
          ? 'Choose a compatible machine, runner and build in Larson Compute.'
          : 'Run selected cases',
    });
  for (const item of list) {
    put({ type: 'rebuild', job: item.id }, { disabled: busy || !canRebuild(item.compiler) });
    put(
      { type: 'select-build', job: item.id },
      { disabled: !canUseBuild(item) || (engine === 'fortran' && item.id === install) },
    );
    put({ type: 'delete-build', job: item.id }, { disabled: busy || !item.id || !!item.shared });
  }
}
async function follow(j: any) {
  active = j.id;
  lock(true, isBuild(j));
  let fails = 0;
  try {
    do {
      try {
        j = await api('detail', { id: active });
        fails = 0;
        paint(j);
      } catch (e) {
        if (++fails > 3) throw e;
      }
      if (!terminal(j)) await new Promise((r) => setTimeout(r, isBuild(j) ? 1800 : 850));
    } while (!terminal(j));
    await refresh();
    if (successful(j) || Object.values(j.cases || {}).some((x: any) => x.state === 'succeeded')) {
      if (isBuild(j)) {
        if ((j.spec.device === 'gpu') === usingGPU()) chooseBuild(j.id, 'fortran');
      } else if (opt(j).output) {
        save('plots-output-dirs', ['/output/' + opt(j).output]);
        window.dispatchEvent(new CustomEvent('clubb-run-finished', { detail: j.id }));
      }
    }
  } finally {
    active = '';
    lock(false);
  }
  if (queue.length && successful(j)) await send(queue.shift());
  else queue = [];
  return j;
}
async function send(form: any) {
  if (busy) return;
  const build = form.job !== 'run',
    message = build ? 'compile-warnings' : 'run-output-dir-warning';
  if (build && !canRebuild(form.compiler)) {
    warn('compile', {
      tab: 'Compile',
      title: 'Build host unavailable',
      message: 'Choose an available build host in Larson Compute.',
    });
    queue = [];
    return;
  }
  lock(true, build);
  const slot = build ? 'compile' : 'run';
  let submitted = false;
  show(message, '');
  try {
    const j = await api('dashboard', { key: crypto.randomUUID().replaceAll('-', ''), form });
    submitted = true;
    clearWarning(slot);
    return await follow(j);
  } catch (e: any) {
    lock(false);
    queue = [];
    warn(slot, {
      severity: 'error',
      tab: build ? 'Compile' : 'Run',
      title: submitted ? 'Job status unavailable' : 'Request unsuccessful',
      message: e.message,
      advice: submitted ? 'Refresh to check the job before submitting again.' : undefined,
    });
  }
}
function closeDialog() {
  put('run-overwrite-modal', { className: 'run-overwrite-modal run-overwrite-modal-hidden' });
}
export function launchBest(study: string, mode: string, limit: number, statistics: string) {
  return send({ job: 'run', best: { study, mode, limit, statistics }, ...experimentTarget() });
}
export function launchRun(form: any) {
  if (!form.cases.length) {
    warn('run', {
      tab: 'Run',
      title: 'No cases selected',
      message: 'Select one or more cases in Run before starting the model.',
    });
    return;
  }
  const target = runTarget();
  if (!target.device || !target.target || !hasRunner(engine)) {
    warn('run', {
      tab: 'Run',
      title: 'No compatible machine',
      message: 'Check the runner and device or switch to Automatic in Larson Compute.',
    });
    return;
  }
  pending = {
    ...form,
    ...target,
    implementation: engine,
    install: selectedInstall()?.shared ? null : selectedInstall()?.id || null,
    shared: selectedInstall()?.shared,
  };
  const exists = files.find((f) => f.path === '/output/' + form.output);
  if (!exists) return send(pending);
  show('run-overwrite-message', 'Output folder ' + form.output + ' already exists.');
  const existing = jobs.find((j) => j.id === exists.id),
    count = exists.case_names.length;
  const stamp = (t: number) => (t ? new Date(t * 1000).toLocaleString() : 'Unknown');
  show(
    'run-overwrite-details',
    [
      ['Folder', exists.path],
      ['Created', stamp(existing?.created)],
      ['Last edited', stamp(existing?.ended)],
      ['Cases', count + (count === 1 ? ' case' : ' cases') + ' with *_stats.nc output'],
    ].map(([key, value]) =>
      el(
        'Div',
        [
          el('Span', key, { className: 'run-overwrite-fact-label' }),
          el('Span', value, { className: 'run-overwrite-fact-value' }),
        ],
        { className: 'run-overwrite-fact' },
      ),
    ),
  );
  set('run-overwrite-name', form.output);
  put('run-overwrite-modal', { className: 'run-overwrite-modal' });
}
let featureMode = '';
let wantedFeatures: string[] = [];
const allowedFeature = (k: string) =>
  !(k === 'python' && buildTarget().compiler !== 'gfortran') && !(usingGPU() && k === 'openmp');
function syncFeatures() {
  const id = 'compile-feature-flags',
    options = props(id).options;
  if (!options?.length) return;
  const mode = (buildTarget().compiler || '') + '-' + usingGPU();
  if (featureMode === mode) return;
  if (!featureMode) wantedFeatures = val(id) || [];
  featureMode = mode;
  put(id, {
    options: options.map((o: any) => ({ ...o, disabled: !allowedFeature(o.value) })),
    value: wantedFeatures.filter(allowedFeature),
  });
}
function compilation() {
  syncFeatures();
  watch('compile-feature-flags', (v: string[]) => {
    wantedFeatures = [
      ...wantedFeatures.filter((k) => !allowedFeature(k)),
      ...(v || []).filter(allowedFeature),
    ];
  });
  put('compile-extra-args', { placeholder: '-skip_source_checks or -run_tests' });
  put('compile-command-copy', { target_id: 'compile-command-preview' });

  const form = (what = 'compile') => ({
    ...buildTarget(),
    job: what === 'ctest' ? 'ctest' : 'compile',
    precision: val('compile-precision-select'),
    features: (val('compile-feature-flags') || []).filter(allowedFeature),
    extra: val('compile-extra-args') || '',
    fresh: what === 'fresh',
  });
  observe(
    () => form(),
    (f: any) =>
      show(
        'compile-command-preview',
        !canCompile()
          ? 'Select a compatible build host to preview the command.'
          : [
              compilePrefix(),
              f.device === 'cpu' ? '' : '-gpu openacc',
              '-precision ' + f.precision,
              ...f.features.map((k: string) => '-' + k),
              f.extra,
            ]
              .filter(Boolean)
              .join(' '),
      ),
    true,
  );
  for (const [id, k] of [
    ['start', 'compile'],
    ['start-fresh', 'fresh'],
    ['start-tests', 'ctest'],
  ])
    click('compile-' + id, () => send(form(k)));
  click('compile-clear', () => {
    clearWarning('compile');
    remember(key('clearBuild'), jobs.find(isBuild)?.id || '');
    show('compile-console', 'No compile jobs yet.');
    show('compile-warnings', '');
    show('compile-job-summary', '');
  });
  click('select-build', (id: any) => chooseBuild(id.job, 'fortran'));
  click('delete-build', (id: any) => {
    if (
      id.job &&
      !id.job.startsWith('shared-') &&
      confirm('Remove this private build from the workspace?')
    )
      forget([id.job]);
  });
  click('compile-delete-all-request', () => {
    if (confirm('Remove all private ' + (usingGPU() ? 'GPU' : 'CPU') + ' builds from this workspace?'))
      forget(list.filter((x) => x.id && !x.shared).map((x) => x.id));
  });
  const rebuild = (id: string) => {
    const prev = jobs.find((x) => x.id === id);
    const compiler = list.find((x) => x.id === id)?.compiler;
    const o = opt(prev);
    const target = buildTarget();
    return {
      ...target,
      compiler,
      job: 'compile',
      precision: o.precision || 'double',
      features: o.features || (compiler === 'gfortran' ? ['python'] : []),
      extra: (o.extra || []).join(' '),
      fresh: true,
    };
  };
  click('rebuild', (id: any) => send(rebuild(id.job)));
  click('compile-rebuild-all', () => {
    queue = list.map((x) => rebuild(x.id));
    return send(queue.shift());
  });
  click('compile-refresh', () => Promise.all([discover(), refresh()]));
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') closeDialog();
  });
}
export async function initJobs(model: any) {
  scope = model.scope;
  const pref = saved(key('runner'), null);
  if (Array.isArray(pref)) {
    install = typeof pref[0] === 'string' ? pref[0] : '';
    engine = isRunner(pref[1]) ? pref[1] : 'fortran';
  }
  targets(model.capabilities, chooseBuild, limits);
  initWarnings(scope);
  if (usingGPU()) engine = 'fortran';
  if (pref && pref[1] !== engine) remember(key('runner'), [install, engine]);
  remember(key(usingGPU() ? 'gpuInstall' : 'cpuInstall'), install);
  compilation();
  lock(false);
  watch('run-overwrite-name', (v: string) =>
    put('run-rename-button', { disabled: !v?.trim() || v.trim() === pending?.output }),
  );
  click('run-overwrite-button', () => {
    closeDialog();
    return send(pending);
  });
  click('run-overwrite-cancel-button', closeDialog);
  click('run-rename-button', () => {
    closeDialog();
    const v = val('run-overwrite-name').trim();
    set('run-opt-out-dir', v);
    return launchRun({ ...pending, output: v });
  });
  for (const id of ['compile-cancel', 'run-cancel'])
    click(id, async () => {
      queue = [];
      if (active) paint(await api('cancel', { id: active }));
    });
  click('copy-run', (_id: unknown, e: MouseEvent) => {
    e.preventDefault();
    const line = (e.target as HTMLElement)
      .closest('.run-command-row')
      ?.querySelector('.run-command-text')?.textContent;
    if (line) return navigator.clipboard.writeText(line);
  });
  click('run-clear', () => {
    clearWarning('run');
    remember(key('clearRun'), jobs.find((x) => opt(x).port === 'run')?.id || '');
    show('run-console-container', el('Div', 'No runs yet.', { id: 'run-console-empty' }));
    show('run-output-dir-warning', '');
    save('run-selected-cases', []);
  });
  observe(
    () => [val('run-opt-out-dir'), files.map((f) => f.path)],
    ([v, dirs]: any[]) => {
      show(
        'run-output-dir-warning',
        dirs.includes('/output/' + v) ? 'Output folder already exists.' : '',
      );
    },
  );
  await refresh();
  const gallery = jobs.find((j) => opt(j).port === 'gallery');
  if (gallery?.state === 'failed') reportJob(await api('detail', { id: gallery.id }));
  const current = jobs.find((j) => !terminal(j) && !!opt(j).port && opt(j).port !== 'gallery');
  if (current)
    void follow(current).catch((e) =>
      warn('run', { tab: 'Run', title: 'Could not resume job', message: e.message }),
    );
  else
    for (const build of [true, false]) {
      const j = jobs.find((x) => isBuild(x) === build && opt(x).port && opt(x).port !== 'gallery');
      if (j && saved(key(build ? 'clearBuild' : 'clearRun'), '') !== j.id)
        paint(await api('detail', { id: j.id }));
    }
}
