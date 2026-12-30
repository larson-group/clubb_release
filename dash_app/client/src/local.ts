// Local jobs and file access stay with the checkout's Dash callbacks.
// The sidebar owns preferences and reads the same inventory as Compile.
import { data, observe, props, save, val, watch } from './core';
import { discover, esc, targets, type LocalPicker } from './targets';
import { clearWarning, initWarnings, warn } from './warnings';

const catalog = () => data('runner-options') || {};
const engine = () => (data('compile-run-implementation') === 'jax' ? 'jax' : 'fortran');
const device = () =>
  data('compile-run-jax-profile') === 'gpu' ? data('compile-run-jax-gpu') || 'gpu' : 'cpu';
const prealloc = 'compile-run-jax-xla-prealloc';
const selection = () => (catalog().devices || []).find((d: any) => d.id === device());
const current = () => catalog().current || {};
const compile = () => data('runner-compile-state')?.compile || {};
const gpuBuild = (b: any) => !!b.gpu && b.gpu.toLowerCase() !== 'none';
const accelerator = (gpu: string) =>
  ({ openacc: 'OpenACC', openmp: 'OpenMP' }[gpu.toLowerCase()] || gpu);

function installedBuilds(button: Parameters<LocalPicker['details']>[0]) {
  const builds = catalog().builds || [];
  const { state, job, progress } = compile();
  const busy = ['running', 'stopping'].includes(state);
  const paths: string[] = job?.kind === 'rebuild' ? job.build_paths || [] : [];
  const active = progress?.current_path || (paths.length === 1 ? paths[0] : undefined);
  let html = '<div id="pick-build">';
  for (const gpu of [false, true]) {
    const group = builds.filter((b: any) => gpuBuild(b) === gpu);
    if (!group.length) continue;
    html += gpu
      ? '<h4 class="build-kind gpu">GPU builds</h4>'
      : '<h4 class="build-kind cpu">CPU builds</h4>';
    for (const b of group) {
      const complete = progress?.completed_paths?.includes(b.id);
      const pending = busy && paths.includes(b.id) && !complete;
      const rebuilding = pending && active === b.id;
      const failed = ['error', 'failed'].includes(state) && active === b.id && b.status !== 'current';
      const status = rebuilding ? (state === 'stopping' ? 'Stopping' : 'Rebuilding')
        : pending ? 'Queued' : complete ? 'Current' : failed ? 'Rebuild failed' : b.reason;
      const tone = rebuilding ? 'active' : pending ? 'queued' : failed ? 'failed'
        : complete || (b.available && b.status === 'current') ? 'ready'
        : ['needs_rebuild', 'needs_install', 'toolchain_dirty'].includes(b.status) ? 'stale'
        : b.available ? 'checking' : 'failed';
      const label = [gpu && accelerator(b.gpu), b.compiler].filter(Boolean).join(' · ');
      html += '<div class="picker-build ' + tone + '">' +
        button('build', b.id, b.name, label, b.selected, pending || !b.available) +
        '<span class="build-state" role="status">' + esc(status) + '</span>' +
        '<button class="picker-rebuild" data-rebuild="' + esc(b.id) +
        '" aria-label="Rebuild ' + esc(b.name) + '"' + (busy ? ' disabled' : '') + '>Rebuild</button></div>';
    }
  }
  if (!builds.length) html += '<div class="help">No builds available. Open Compile to configure one.</div>';
  return html + '</div>';
}
const machine = {
  name: 'Local',
  online: true,
  paused: false,
  busy: false,
  status: 'Ready',
  cpu: '',
  available_mib: 0,
  memory_mib: 0,
  routes: [
    { kind: 'run', device: 'cpu', implementation: 'fortran' },
    { kind: 'run', device: 'cpu', implementation: 'jax' },
    { kind: 'compile', device: 'cpu' },
  ],
};

const picker: LocalPicker = {
  engine,
  gpu: () => engine() === 'jax' ? device() !== 'cpu' : gpuBuild(current()),
  async machine() {
    const result = await fetch('/_clubb-machine', { signal: AbortSignal.timeout(5000) });
    if (!result.ok) throw Error('Local machine readings unavailable');
    return { ...machine, ...(await result.json()) };
  },
  choices(row) {
    const runner = row('Runner', engine() === 'jax' ? 'JAX' : 'Fortran');
    if (engine() === 'jax')
      return (
        row('Device', selection()?.label || device().toUpperCase(), !selection()?.available) + runner
      );
    return (
      row('Device', gpuBuild(current()) ? 'GPU · ' + accelerator(current().gpu) : 'CPU') +
      runner +
      row('Build', current().name || 'Choose build', !current().target)
    );
  },
  details(button) {
    let html = '';
    if (engine() === 'jax') {
      html += '<h4 id="pick-device">Device</h4>';
      const devices = catalog().devices || [];
      if (!devices.length)
        html += '<div class="help">Waiting for JAX runtime information. Use Refresh to retry.</div>';
      for (const d of devices)
        html += button(
          'device',
          d.id,
          d.label,
          [d.accelerator, d.reason].filter(Boolean).join(' · '),
          device() === d.id,
          !d.available,
        );
      if (selection()?.preallocate)
        html += button(
          'allocation',
          'toggle',
          'Preallocate GPU memory',
          data(prealloc) ? 'On' : 'Off',
          !!data(prealloc),
        );
      html +=
        '<div class="help">The first run prepares the selected JAX environment if needed. Profile requires a Fortran build with timers.</div>';
    } else {
      html += '<div id="pick-device">' + installedBuilds(button) + '</div>';
    }
    const status = data('runner-message') || props('runner-loading').children;
    if (status) html += button('message', '', String(status), '', false, true);
    return html;
  },
  select(d) {
    if (d.engine === 'fortran' || d.engine === 'jax') save('compile-run-implementation', d.engine);
    else if (d.device) {
      if (d.device !== 'cpu') save('compile-run-jax-gpu', d.device === 'gpu' ? '' : d.device);
      save('compile-run-jax-profile', d.device === 'cpu' ? 'cpu' : 'gpu');
    } else if (d.allocation && selection()?.preallocate) save(prealloc, !data(prealloc));
    else if (d.build || d.rebuild) {
      save('runner-message', d.build ? 'Selecting build…' : 'Submitting rebuild…');
      save('runner-selection-request', {
        operation: d.build ? 'select' : 'rebuild',
        id: d.build || d.rebuild,
        revision: Date.now(),
      });
    }
  },
  refresh() {
    save('runner-message', '');
    save('runner-refresh', (data('runner-refresh') || 0) + 1);
  },
};

async function offerCarson() {
  // Keep local files, choices and credentials out of the hosted session.
  const site = 'https://carson.math.uwm.edu/sites/clubb/';
  try {
    await fetch(site, {
      method: 'HEAD',
      credentials: 'omit',
      mode: 'no-cors',
      referrerPolicy: 'no-referrer',
      signal: AbortSignal.timeout(3500),
    });
    const link = document.createElement('a');
    link.href = site;
    link.target = '_blank';
    link.rel = 'noopener noreferrer';
    link.textContent = 'Larson Compute ↗';
    link.title = 'Open a separate hosted workspace on Carson';
    link.id = 'open-carson';
    document.getElementById('hardware')!.append(link);
  } catch {
    // An offline checkout is fully usable.
  }
}

export function initLocal() {
  const redraw = targets(
    { machines: [machine] },
    () => {},
    () => {},
    picker,
  );
  initWarnings('local-' + document.title);
  window.addEventListener('clubb-run-errors', (event) => {
    const failures = (event as CustomEvent).detail;
    if (!failures.length) return clearWarning('run');
    const failure = failures[0];
    warn('run', {
      severity: 'error',
      tab: 'Run',
      title: failures.length > 1 ? failures.length + ' runs failed' : 'Run failed',
      message: failures
        .map((run: any) =>
          [run.case, run.message || 'See the run log for details.'].filter(Boolean).join(' · '),
        )
        .join('\n'),
      job: failure.run_id,
      focus: 'run-console-container',
    });
  });
  void offerCarson();
  void discover();
  observe(
    () => [
      catalog(),
      engine(),
      device(),
      data(prealloc),
      compile(),
      data('runner-message'),
      props('runner-loading').children,
    ],
    redraw,
    true,
  );
  for (const tab of ['compile', 'run', 'profile', 'tune', 'plots']) {
    watch(
      'dashboard-tab-' + tab,
      (label: string) => {
        const node = document.querySelector<HTMLButtonElement>('#nav [data-tab="' + tab + '"]');
        if (!node || !label) return;
        node.querySelector('span')!.textContent = label;
        node.title = label;
        if (val('dashboard-tabs') === tab) document.getElementById('mobilePage')!.textContent = label;
      },
      'label',
      true,
    );
  }
  function message(value: any): string {
    if (typeof value === 'string') return value.trim();
    if (Array.isArray(value)) return value.map(message).filter(Boolean).join('\n');
    return value?.props ? message(value.props.children) : '';
  }
  for (const [id, tab, title] of [
    ['run-output-dir-warning', 'Run', 'Check output folder'],
    ['tune-validation-message', 'Tune', 'Check tuning settings'],
    ['compile-warnings', 'Compile', 'Check build settings'],
  ] as const)
    watch(id, (value: any) => {
      const text = message(value);
      if (text) warn(id, { tab, title, message: text });
      else clearWarning(id);
    }, 'children', true);

  watch('run-settings-resolution', (settings: any) => {
    const errors = settings?.issues?.filter((item: any) => item.severity === 'error') || [];
    if (!errors.length) return clearWarning('settings');
    warn('settings', {
      severity: 'error', title: 'Check run settings', tab: 'Run',
      message: errors.map((item: any) => item.message).join('\n'),
    });
  }, 'data', true);

  for (const [key, tab, title] of [
    ['profile-action', 'Profile', 'Profile request failed'],
    ['plots-pyplotgen-action', 'Plots', 'PyPlotGen request failed'],
  ] as const)
    watch(key, (action: any) => {
      if (action?.kind === 'error')
        warn(key, { tab, severity: 'error', title, message: action.message || title });
      else clearWarning(key);
    }, 'data', true);

  for (const [key, tab] of [
    ['compile', 'Compile'],
    ['profile', 'Profile'],
    ['tune', 'Tune'],
    ['pyplotgen', 'Plots'],
  ] as const) {
    observe(() => {
      const job = data('dashboard-broker-jobs')?.[key];
      const selected = key === 'tune' ? data('tune-status') : null;
      const failed = ['error', 'failed'].includes(job?.state);
      if (selected?.state === 'error' && !failed && !['running', 'stopping'].includes(job?.state))
        return { state: 'error', status: selected };
      return failed ? job : { state: job?.state || selected?.state };
    }, (job: any) => {
      if (!['failed', 'error'].includes(job.state)) {
        if (job.state && job.state !== 'idle') clearWarning(key);
        return;
      }
      const status = job.status || {};
      const log = job.job?.log_path || status.log_path || job.log_path || job.log || job.job?.log;
      const name = key === 'pyplotgen' ? 'PyPlotGen' : tab;
      const title = name + ' failed';
      const reason = status.error_message || job.recovery_error || job.error || job.message;
      const context = [
        job.run_id || job.job_id || status.job_dir,
        status.samples_evaluated != null && status.samples_evaluated + ' samples evaluated',
        job.returncode != null && 'Exit code ' + job.returncode,
      ].filter(Boolean).join(' · ');
      warn(key, {
        tab, title, context, severity: 'error',
        job: job.job_id || (job.finished_at && key + '-' + job.finished_at),
        message: reason || job.log_tail || title + '. Check the job log for details.',
        detail: [log && 'Log: ' + log, reason && job.log_tail].filter(Boolean).join('\n\n'),
      });
    }, true);
  }
}
