// Match machine, device, compiler and build choices to the routes advertised by Larson Compute.

import { api, el, props, remember, saved, set, show, val, watch, click } from './core';
import { icon, markup } from './rail';
import { setupLimits } from './limits';

type Route = {
  kind: string;
  device: string;
  implementation?: string;
  compiler?: string;
  toolchain?: string;
  module?: string;
  netcdf?: string;
  netcdf_c?: string;
  cuda?: string;
};
type Device = {
  id: string;
  name: string;
  type: string;
  available_mib?: number;
  memory_mib?: number;
  utilization?: number;
  driver?: string;
  compute_jobs?: number;
  wait_reason?: string;
  compute_cap?: string;
};
type Machine = {
  name: string;
  cpu: string;
  cpu_percent?: number;
  memory_mib: number;
  available_mib: number;
  online: boolean;
  paused: boolean;
  busy: boolean;
  status: string;
  netcdf_fortran?: boolean;
  abi?: Record<string, string>;
  devices?: Device[];
  routes: Route[];
  lmod_available?: string[];
  modules?: {
    id: string;
    module: string;
    lmod: string;
    shared?: boolean;
    cuda: string[];
    netcdf: string;
    netcdf_c: string;
  }[];
  compilers?: { id: string; version: string }[];
};
type Build = {
  module?: string;
  shared?: string;
  id: string;
  name: string;
  abi?: Record<string, string>;
  created?: number;
  node?: string;
};
type Selection = { target: string; device: string; compiler: string; alternate: boolean };
const defaults: Selection = { target: 'auto', device: 'cpu', compiler: 'auto', alternate: false };
export const runnerLabels: Record<string, string> = { fortran: 'Fortran', jax: 'JAX' };
export const isRunner = (id: string) => Object.hasOwn(runnerLabels, id);
const one = (id: string) => document.getElementById(id)!;
const narrow = () => matchMedia('(max-width:900px)').matches;
export const esc = (text: unknown) =>
  String(text ?? '')
    .replaceAll('&', '&amp;')
    .replaceAll('<', '&lt;')
    .replaceAll('>', '&gt;')
    .replaceAll('"', '&quot;')
    .replaceAll("'", '&#39;');
export type LocalPicker = {
  machine: () => Promise<Machine>;
  engine: () => string;
  gpu: () => boolean;
  choices: (row: typeof item) => string;
  details: (button: typeof option) => string;
  select: (data: DOMStringMap) => void;
  refresh: () => void;
};
let local: LocalPicker | undefined;
let hosts: Machine[] = [],
  choice = { ...defaults },
  engine = 'fortran',
  selected = '',
  builds: Build[] = [],
  used: Build | undefined;
let change: (id: string, runtime: string) => void, notify: () => void;
let broken = false,
  lastReport = 0,
  ramLimit = 2048;
let dialog: HTMLDialogElement;
const host = () => hosts.find((m) => m.name === choice.target);
function pool(target = choice.target) {
  return broken ? [] : hosts.filter((m) => target === 'auto' || target === m.name);
}
export const usingGPU = () => choice.device !== 'cpu';
const activeCompiler = () => (usingGPU() ? 'nvhpc' : choice.compiler);
const sameDevice = (device: string, route: string) =>
  device === route || (device === 'gpu' && route.startsWith('gpu:'));
const supports = (m: Machine, b?: Build) =>
  (!b?.module || m.modules?.some((p) => p.module === b.module && (!b.shared || p.shared))) &&
  Object.entries(b?.abi || {}).every(([k, v]) => m.abi?.[k] === v);
function runs(m: Machine, impl = engine, device = choice.device, b?: Build) {
  return (
    m.routes.some(
      (r) => r.kind === 'run' && sameDevice(device, r.device) && r.implementation === impl,
    ) && supports(m, b)
  );
}
export function sharedBuilds() {
  const all = new Map<string, any>();
  for (const m of hosts)
    for (const pair of m.modules || []) {
      if (pair.shared)
        all.set(pair.id, {
          id: 'shared-' + pair.id,
          shared: pair.id,
          compiler: pair.id,
          module: pair.module,
          name: pair.module + '_PRECdouble',
        });
    }
  return [...all.values()];
}
export function canUseBuild(b: Build) {
  return pool().some((m) => runs(m, 'fortran', choice.device, b));
}
export function hasRunner(impl: string) {
  return pool().some((m) => runs(m, impl, choice.device, impl === 'jax' ? undefined : used));
}
export function runTarget() {
  return { target: choice.target, device: choice.device };
}
const buildHost = () => (choice.alternate ? 'auto' : choice.target);
function compilers(target: string, compiler = 'auto') {
  return pool(target).flatMap((m) =>
    m.routes
      .filter(
        (r) =>
          r.kind === 'compile' &&
          sameDevice(choice.alternate && usingGPU() ? 'gpu' : choice.device, r.device) &&
          (compiler === 'auto' || r.compiler === compiler),
      )
      .map((r) => ({ m, r })),
  );
}
function matches() {
  const all = compilers(buildHost(), activeCompiler());
  const selected = all.find((x) => x.r.compiler === 'gfortran') || all[0];
  return all.filter((x) => x.r.compiler === selected?.r.compiler);
}
export function canRebuild(compiler?: string) {
  return compiler ? compilers(buildHost(), compiler).length > 0 : canCompile();
}
export function canCompile() {
  return matches().length > 0;
}
export function compilePrefix() {
  const r = matches()[0]?.r;
  if (!r?.toolchain) return '';
  const setup = r.module ? 'module load ' + r.module + ' ' + r.netcdf + ' && ' : '';
  return setup + './compile.py -toolchain "$PWD/' + r.toolchain + '"';
}
export function buildTarget() {
  return {
    target: buildHost(),
    device: choice.alternate && usingGPU() ? 'gpu' : choice.device,
    compiler: matches()[0]?.r.compiler,
  };
}
export function plotTarget() {
  if (!pool().some((m) => m.routes.some((r) => r.kind === 'pyplotgen')))
    throw Error('Select an available machine for PyPlotGen.');
  return { target: choice.target, device: 'cpu' };
}
export function forRunner(impl: string, id: string, list: Build[], current?: Build) {
  engine = impl;
  selected = id;
  builds = list;
  used = current;
  paint();
}
function version(m: Machine, c: string) {
  const pair = m.modules?.find((p) => p.id === c);
  if (pair)
    return (
      ({ gcc: 'GNU Fortran', intel: 'Intel ifx', nvhpc: 'NVIDIA' } as Record<string, string>)[c] +
      ' ' +
      pair.module.split('/')[1]
    );
  return c === 'gfortran' && m.abi?.gfortran
    ? 'GNU Fortran ' + m.abi.gfortran
    : m.compilers?.find((t) => t.id === c)?.version || c;
}
function summary() {
  const match = matches()[0];
  if (!match) return 'Unavailable';
  const versions = new Set(matches().map(({ r, m }) => version(m, r.compiler!)));
  return versions.size === 1 ? [...versions][0] : match.r.compiler + ' · multiple versions';
}
const size = (mib?: number) =>
  mib == null ? '—' : String(Number((mib / 1024).toFixed(mib < 10240 ? 1 : 0)));
function hostButton(m: Machine, detail = false) {
  const on = m.name === choice.target,
    available = m.online && !broken,
    ok = available && !m.paused && m.routes.some((r) => r.kind === 'run');
  const cpu = available && m.cpu_percent != null ? Math.round(m.cpu_percent) : null;
  const idle = ok && m.status === 'Ready',
    runOnly = ok && !m.routes.some((r) => r.kind === 'compile');
  const gpu = m.devices?.find((d) => d.type === 'gpu');
  const busyGpu = gpu?.wait_reason;
  const gpuMeter = usingGPU() && !detail;
  const load = gpuMeter ? (available ? (gpu?.utilization ?? null) : null) : cpu;
  const free = gpuMeter ? gpu?.available_mib : m.available_mib;
  const state = broken
    ? 'Unknown'
    : idle && usingGPU() && busyGpu
      ? busyGpu === 'GPU unavailable'
        ? 'No GPU'
        : 'GPU busy'
      : idle && runOnly
        ? 'Run only'
        : m.status;
  const tip = [
    m.name,
    state,
    available ? m.cpu : '',
    cpu != null ? cpu + '% CPU' : '',
    available ? size(m.available_mib) + ' GiB available' : '',
    runOnly ? 'Compilation unavailable' : '',
    usingGPU() ? busyGpu : '',
    gpu ? gpu.name + ' · ' + gpu.utilization + '% GPU · ' + size(gpu.available_mib) + ' GiB free' : '',
  ]
    .filter(Boolean)
    .join(' · ');
  return (
    '<button class="' +
    (detail ? 'option-host' : 'meter') +
    (on ? ' current chosen' : '') +
    '" data-host="' +
    esc(m.name) +
    '" aria-pressed="' +
    on +
    '" title="' +
    esc(tip) +
    '" ' +
    (!ok ? 'disabled' : '') +
    '><span><i class="led ' +
    (!ok ? 'off' : idle && !(usingGPU() && busyGpu) ? '' : 'occupied') +
    '"></i>' +
    esc(m.name) +
    '</span><span class="usage"><span class="bar"><i class="' +
    ((load || 0) > 65 ? 'high' : '') +
    '" style="width:' +
    (load || 0) +
    '%"></i></span>' +
    (load === null ? '—' : load + '%') +
    '</span><span>' +
    (available && free != null
      ? size(free) + (detail ? ' / ' + size(m.memory_mib) : '') + ' GiB'
      : '—') +
    '</span>' +
    (detail ? '<span>' + esc(state) + '</span>' : '') +
    '</button>'
  );
}
function item(key: string, text: string, warn = false) {
  return (
    '<button data-settings="' +
    key +
    '" class="short' +
    (warn ? ' caution' : '') +
    '"><span>' +
    key +
    '</span><b title="' +
    esc(text) +
    '">' +
    esc(text) +
    '</b>' +
    icon('right') +
    '</button>'
  );
}
function option(
  field: string,
  value: string,
  text: string,
  sub: string,
  current: boolean,
  disable = false,
) {
  return (
    '<button class="option' +
    (current ? ' chosen' : '') +
    '" aria-pressed="' +
    current +
    '" data-' +
    field +
    '="' +
    esc(value) +
    '" ' +
    (disable ? 'disabled' : '') +
    '>' +
    esc(text) +
    (sub ? '<small>' + esc(sub) + '</small>' : '') +
    '</button>'
  );
}
function conflict() {
  const m = host();
  if (broken) return 'Machine reports are unavailable. Refresh before submitting.';
  if (m && !m.online) return m.name + ' is offline.';
  if (m?.paused) return m.name + ' is paused.';
  if (m?.netcdf_fortran === false && activeCompiler() === 'gfortran')
    return (
      m.name + ' needs Lmod for NetCDF Fortran. Choose an available compiler or a different build host.'
    );
  if (m && compilers(m.name, activeCompiler()).length) return 'This target can also build CLUBB.';
  return 'No compatible compiler is available on this target.';
}
function buildInfo() {
  const choices = matches(),
    automatic = buildHost() === 'auto';
  const alternate = choice.target !== 'auto' && compilers('auto', activeCompiler()).length > 0;
  if (!choices.length)
    return el(
      'Div',
      [
        conflict(),
        alternate
          ? el('Button', 'Use automatic build host', {
              className: 'fix',
              id: 'automatic-build',
              title: 'Keep runs on ' + choice.target,
            })
          : null,
      ],
      { className: 'warn' },
    );
  const route = choices[0].r;
  return [
    el('Strong', automatic ? 'Automatic' : choice.target),
    (usingGPU() ? ' · OpenACC · CUDA ' + route.cuda + ' · ' : ' · CPU · ') +
      summary() +
      (route.module ? ' · Lmod · ' + route.module + ' · ' + route.netcdf : ' · System NetCDF'),
    el('Br', null),
    automatic
      ? 'Eligible hosts · ' + [...new Set(choices.map(({ m }) => m.name))].join(', ')
      : 'Build and run on ' + choice.target,
    choice.alternate ? ' · Run target · ' + choice.target : '',
  ];
}
function detail() {
  let html =
    '<h4>Machine</h4>' +
    (local
      ? ''
      : option(
          'host',
          'auto',
          'Automatic',
          'Choose an eligible worker at dispatch',
          choice.target === 'auto',
        ));
  html +=
    '<div class="host"><button disabled><span>Machine</span><span>CPU</span><span>Avail. / total</span><span>Status</span></button>' +
    hosts.map((m) => hostButton(m, true)).join('') +
    '</div>';
  const m = host();
  if (m?.online && !broken) html += '<div class="help">' + esc(m.cpu) + '</div>';
  html +=
    '<h4 id="pick-runner">Run with</h4><div class="segment">' +
    Object.entries(runnerLabels)
      .map(([id, label]) => {
        const enabled = pool().some((m) =>
          m.routes.some((r) => r.kind === 'run' && r.implementation === id),
        );
        return (
          '<button data-engine="' +
          id +
          '" aria-pressed="' +
          (engine === id) +
          '" class="' +
          (id === engine ? 'chosen' : '') +
          '" ' +
          (enabled ? '' : 'disabled') +
          '>' +
          label +
          '</button>'
        );
      })
      .join('') +
    '</div>';
  if (local) return replace('inside', html + local.details(option));
  html +=
    '<h4 id="pick-device">Device</h4>' +
    option(
      'device',
      'cpu',
      'CPU',
      '1 worker · ' + size(ramLimit) + ' GiB job limit',
      choice.device === 'cpu',
      !pool().some((x) => runs(x, engine, 'cpu')),
    );
  const devices = (m?.devices || []).filter((d) => d.type === 'gpu');
  if (!m)
    html += option(
      'device',
      'gpu',
      'NVIDIA GPU · OpenACC',
      engine !== 'fortran'
        ? 'Fortran only'
        : pool().some((h) => runs(h, engine, 'gpu'))
          ? 'Automatic · CUDA 12.9 · Prefer the most free GPU memory'
          : 'No compatible GPU runtime',
      choice.device === 'gpu',
      !pool().some((h) => runs(h, engine, 'gpu')),
    );
  for (const d of devices) {
    const ok = pool().some((x) => runs(x, engine, d.id));
    const why = ok
      ? ''
      : m!.routes.some((r) => r.device === d.id)
        ? ' · Switch runner'
        : ' · No compatible GPU runtime';
    const usage = [
      ok ? 'OpenACC · CUDA 12.9' : '',
      d.utilization != null ? d.utilization + '% GPU' : '',
      d.available_mib != null ? size(d.available_mib) + ' / ' + size(d.memory_mib) + ' GiB free' : '',
    ]
      .filter(Boolean)
      .join(' · ');
    const wait = d.wait_reason;
    html += option(
      'device',
      d.id,
      d.name + ' · ' + d.id,
      usage + why + (wait && ok ? ' · ' + wait : ''),
      d.id === choice.device,
      !ok,
    );
  }
  if (m?.online && !devices.length) html += '<div class="help">No GPU reported by this machine.</div>';
  if (engine === 'fortran')
    html +=
      '<h4 id="pick-build">Installed build</h4>' +
      builds
        .map((b) => {
          const ok = pool().some((x) => runs(x, engine, choice.device, b));
          return option(
            'build',
            b.id,
            b.name,
            ok
              ? b.id && !b.shared
                ? b.node + ' · ' + new Date(b.created! * 1000).toLocaleString()
                : 'Shared'
              : 'Incompatible with this target',
            b.id === selected,
            !ok,
          );
        })
        .join('');
  else html += '<div class="help">JAX uses its own runtime.</div>';
  if (!hasRunner(engine))
    html += '<div class="warn">Run unavailable. Choose a compatible machine, runner or build.</div>';
  const all = compilers('auto'),
    matching = compilers(buildHost());
  html += '<h4 id="pick-compiler">Compiler for new builds</h4>';
  if (!usingGPU())
    html += option(
      'compiler',
      'auto',
      'Automatic',
      matching.length ? 'Prefer system GNU, then a compatible Lmod stack' : 'No compiler on this target',
      activeCompiler() === 'auto',
    );
  for (const id of new Set(all.map(({ r }) => r.compiler!))) {
    const available = matching.find((x) => x.r.compiler === id),
      pair = available || all.find((x) => x.r.compiler === id)!;
    html += option(
      'compiler',
      id,
      version(pair.m, id),
      available
        ? pair.r.module
          ? 'Lmod · ' +
            [pair.r.module, pair.r.netcdf, pair.r.netcdf_c, pair.r.cuda ? 'CUDA ' + pair.r.cuda : '']
              .filter(Boolean)
              .join(' · ')
          : 'System · NetCDF Fortran'
        : 'Unavailable on this target',
      activeCompiler() === id,
      !available,
    );
  }
  if (m?.online && m.modules?.length)
    html +=
      '<div class="help">' +
      esc(
        'Lmod ' +
          m.modules[0].lmod +
          ' · ' +
          m.name +
          ' · ' +
          (m.lmod_available?.length ? m.lmod_available : m.modules.map((p) => p.module)).join(', '),
      ) +
      '</div>';
  if (
    choice.target !== 'auto' &&
    (choice.alternate || !canCompile() || (!usingGPU() && m?.netcdf_fortran === false))
  ) {
    html +=
      '<div class="warn">' +
      esc(
        canCompile() && m?.netcdf_fortran === false
          ? 'System GNU needs another build host. Lmod builds can run here.'
          : conflict(),
      ) +
      (choice.alternate && canCompile() ? ' New builds use a compatible worker.' : '') +
      '</div><h4 id="pick-build-host">Build host</h4>' +
      option(
        'allow',
        'auto',
        'Automatic',
        'Keep runs on ' + choice.target,
        choice.alternate,
        !all.length,
      ) +
      option(
        'allow',
        'same',
        'Same as run target',
        compilers(choice.target, activeCompiler()).length ? choice.target : 'Compilation unavailable',
        !choice.alternate,
      );
  } else
    html +=
      '<div class="help">' +
      esc(
        choice.target === 'auto'
          ? 'Automatic selects a compatible build host.'
          : 'New builds use ' + choice.target + '.',
      ) +
      (m?.busy ? ' Pinned jobs wait for the selected worker.' : '') +
      '</div>';
  if (usingGPU())
    html += '<div class="help">OpenACC uses NVIDIA Fortran. Python API and OpenMP builds use CPU.</div>';
  else if (matches()[0]?.r.module)
    html += '<div class="help">Choose system GNU Fortran for the Python API.</div>';
  replace('inside', html);
}
function replace(id: string, html: string) {
  const node = one(id);
  if (node.innerHTML === html) return;
  const focused = document.activeElement as HTMLElement;
  const key = node.contains(focused) && focused?.dataset ? Object.keys(focused.dataset)[0] : '';
  const scroll = dialog.scrollTop,
    rail = one('side').scrollTop;
  node.innerHTML = html;
  if (key)
    Array.from(node.querySelectorAll<HTMLElement>('button'))
      .find((b) => b.dataset[key] === focused.dataset[key])
      ?.focus({ preventScroll: true });
  dialog.scrollTop = scroll;
  one('side').scrollTop = rail;
}
let updateLimits: ReturnType<typeof setupLimits>;
let lastSummary = '';
function paint() {
  if (local) engine = local.engine();
  updateLimits(local ? local.gpu() : usingGPU());
  const m = host(),
    auto = choice.target === 'auto',
    where = auto ? 'Automatic' : choice.target;
  const pinnedWait = usingGPU()
    ? m?.devices?.find((d) => d.id === choice.device)?.wait_reason
    : undefined;
  const sub = broken
    ? 'Reports unavailable'
    : auto
      ? hosts.filter((m) => m.online).length +
        ' online · ' +
        hosts.filter(
          (m) =>
            m.status === 'Ready' &&
            (!usingGPU() || m.devices?.some((d) => d.type === 'gpu' && !d.wait_reason)),
        ).length +
        ' idle'
      : !m
        ? 'Not reported'
        : m.busy
          ? 'Busy · jobs will queue'
          : pinnedWait ||
            (m.status === 'Ready'
              ? 'Ready · ' +
                (m.routes.some((x) => x.kind === 'compile') ? choice.device.toUpperCase() : 'run only')
              : m.status);
  replace(
    'target',
    icon(auto ? 'auto' : 'pin') +
      '<span><strong>' +
      esc(where) +
      '</strong><small>' +
      esc(sub) +
      '</small></span>' +
      icon('right'),
  );
  replace(
    'usageKeys',
    usingGPU()
      ? '<span>Machine</span><span>GPU</span><span>Free VRAM</span>'
      : '<span>Machine</span><span>CPU</span><span>Avail. RAM</span>',
  );
  replace('workers', hosts.map((m) => hostButton(m)).join(''));
  const build = used?.name || '',
    short =
      (used?.module ? used.module.split('/')[0] + ' · ' : '') +
      (build.includes('DEBUG') ? 'Debug · ' : '') +
      (build.includes('double') ? 'Double' : 'Single') +
      (build.includes('PYTHON') ? ' · Python API' : '');
  const compiler = local
    ? ''
    : (activeCompiler() === 'auto' ? 'Auto · ' : '') +
      summary()
        .replace('GNU Fortran ', 'GNU ')
        .replace(/(\d+\.\d+)\.0$/, '$1');
  replace(
    'choices',
    local
      ? local.choices(item)
      : item('Device', usingGPU() ? 'OpenACC · ' + choice.device.toUpperCase() : 'CPU') +
          item('Runner', runnerLabels[engine], !hasRunner(engine)) +
          item('Compiler', canCompile() ? compiler : !auto ? 'Run only' : 'Unavailable', !canCompile()) +
          (engine === 'fortran' ? item('Build', short, !hasRunner(engine)) : '') +
          (choice.alternate ? item('Build host', 'Automatic') : ''),
  );
  replace(
    'phoneTarget',
    esc(where) + ' · ' + esc(runnerLabels[engine]) + (usingGPU() ? ' · GPU' : '') + icon('right'),
  );
  const info = local ? null : buildInfo(),
    key = JSON.stringify(info);
  if (!local && key !== lastSummary) {
    show('compile-detection-summary', info);
    lastSummary = key;
  }
  const feed = broken ? 'Reports unavailable' : 'Updated ' + new Date(lastReport).toLocaleTimeString();
  one('feed').textContent = feed;
  one('feed-detail').textContent =
    feed + (usingGPU() ? ' · Sidebar shows GPU use and free VRAM' : ' · Host RAM includes all users');
  if (dialog.open) detail();
}

let loading = false;
function report(catalog: any) {
  hosts = catalog?.machines || [];
  ramLimit = catalog?.limits?.memory_mib || 2048;
  lastReport = Date.now();
  broken = !hosts.length;
}
export async function discover() {
  if (loading) return;
  loading = true;
  try {
    report(
      local
        ? { machines: [await local.machine()] }
        : await api('capabilities', {}, AbortSignal.timeout(10000)),
    );
  } catch {
    broken = true;
  } finally {
    loading = false;
  }
  paint();
  notify();
}
function commit() {
  remember('compute', choice);
  paint();
  notify();
}
function toggleDrawer(open: boolean) {
  document.body.classList.toggle('rail-open', open);
  one('burger').setAttribute('aria-expanded', String(open));
  if (open) one('fold').focus();
}
function collapse(fold: boolean) {
  document.body.classList.toggle('rail-compact', fold && !narrow());
  const b = one('fold');
  b.title = narrow() ? 'Close sidebar' : fold ? 'Expand sidebar' : 'Collapse sidebar';
  b.setAttribute('aria-label', b.title);
  b.innerHTML = icon(fold && !narrow() ? 'right' : 'left');
}
function setupRailWidth() {
  const grip = one('rail-grip');
  const side = one('side');
  const min = 228;
  const max = () => Math.max(min, Math.min(520, Math.floor(innerWidth * 0.4)));
  const limit = (px: number) => Math.max(min, Math.min(max(), Math.round(px)));
  let preferred = Number(saved('sidebarWidth', 248)) || 248;
  function apply() {
    const width = limit(preferred);
    document.documentElement.style.setProperty('--clubb-rail', width + 'px');
    grip.setAttribute('aria-valuemin', String(min));
    grip.setAttribute('aria-valuemax', String(max()));
    grip.setAttribute('aria-valuenow', String(width));
    grip.setAttribute('aria-valuetext', width + ' pixels');
  }
  function commit() {
    remember('sidebarWidth', preferred);
    window.dispatchEvent(new Event('resize'));
  }
  grip.onpointerdown = (event) => {
    if (!event.isPrimary || event.button !== 0) return;
    const start = event.clientX;
    const width = side.offsetWidth;
    grip.setPointerCapture(event.pointerId);
    document.body.classList.add('rail-resizing');
    grip.onpointermove = (move) => {
      preferred = limit(width + move.clientX - start);
      apply();
    };
  };
  grip.onlostpointercapture = () => {
    grip.onpointermove = null;
    document.body.classList.remove('rail-resizing');
    commit();
  };
  grip.onkeydown = (event) => {
    const widths: Record<string, number> = {
      ArrowLeft: side.offsetWidth - 16, ArrowRight: side.offsetWidth + 16,
      Home: min, End: max(),
    };
    if (!(event.key in widths)) return;
    event.preventDefault();
    preferred = limit(widths[event.key]);
    commit();
  };
  grip.ondblclick = () => {
    preferred = 248;
    commit();
  };
  window.addEventListener('resize', apply);
  apply();
}
function navigate(value: string) {
  const buttons = one('nav').querySelectorAll<HTMLButtonElement>('button');
  buttons.forEach((b) => {
    const active = b.dataset.tab === value;
    b.setAttribute('aria-current', active ? 'page' : 'false');
    if (active) {
      one('mobilePage').textContent = b.querySelector('span')!.textContent;
      one('mobilebar').dataset.tab = value;
    }
  });
}
function showPicker(section = '') {
  toggleDrawer(false);
  detail();
  dialog.showModal();
  dialog.scrollTop = 0;
  if (section) {
    const heading = document.getElementById('pick-' + section.toLowerCase().replace(' ', '-'));
    if (heading) dialog.scrollTop = Math.max(0, heading.offsetTop - 70);
  }
  if (broken || Date.now() - lastReport > 4500) void discover();
}
function handle(e: MouseEvent) {
  const element = e.target as Element;
  if (!element.closest('#side,#mobilebar,#picker')) toggleDrawer(false);
  const b = element.closest<HTMLButtonElement>('#side button,#picker button,#mobilebar button');
  if (!b || b.disabled || b.closest('#outputs,#output-menu')) return;
  const d = b.dataset;
  if (b.classList.contains('workspace-menu')) {
    toggleDrawer(false);
    one('dashboard-utility-toggle').click();
    return;
  }
  if (d.tab) {
    toggleDrawer(false);
    set('dashboard-tabs', d.tab);
    navigate(d.tab);
    return;
  }
  if (d.settings) return showPicker(d.settings);
  if (b.closest('footer,.compute-limits')) return;
  if (local) {
    if (d.host !== undefined) return showPicker();
    local.select(d);
    paint();
    return;
  }
  if (d.host !== undefined) {
    if (choice.target !== d.host) {
      choice.alternate = false;
      choice.target = d.host;
      if (usingGPU())
        choice.device =
          d.host === 'auto'
            ? 'gpu'
            : host()?.devices?.find((x) => x.type === 'gpu' && runs(host()!, engine, x.id))?.id || 'gpu';
    }
    if (narrow() && !dialog.open) toggleDrawer(false);
  } else if (d.device) {
    const before = usingGPU();
    choice.device = d.device;
    if (before !== usingGPU()) {
      remember('compute', choice);
      return change('@restore', engine);
    }
  } else if (d.compiler && !usingGPU()) choice.compiler = d.compiler;
  else if (d.allow) choice.alternate = d.allow === 'auto';
  else if (d.engine && isRunner(d.engine)) {
    const before = usingGPU();
    if (d.engine !== 'fortran') choice.device = 'cpu';
    remember('compute', choice);
    return change(before !== usingGPU() ? '@restore' : selected, d.engine);
  } else if (d.build !== undefined) return change(d.build, 'fortran');
  else return;
  commit();
}
export function targets(
  catalog: any,
  onChange: (id: string, impl: string) => void,
  update: () => void,
  adapter?: LocalPicker,
) {
  local = adapter;
  if (local) choice.target = 'Local';
  change = onChange;
  notify = update;
  report(catalog);
  const previous = !local && saved('compute', null);
  if (
    previous &&
    typeof previous.target === 'string' &&
    typeof previous.compiler === 'string' &&
    typeof previous.device === 'string' &&
    /^[\w-]{1,64}$/.test(previous.target) &&
    /^(cpu|gpu(?::\d{1,3})?)$/.test(previous.device) &&
    /^[\w-]{1,32}$/.test(previous.compiler) &&
    typeof previous.alternate === 'boolean'
  )
    choice = {
      target: previous.target,
      device: previous.device,
      compiler: previous.compiler,
      alternate: previous.alternate && previous.target !== 'auto',
    };
  document.body.insertAdjacentHTML('afterbegin', markup);
  setupRailWidth();
  if (local) {
    one('side').querySelector('header b')!.textContent = 'Local Compute';
  }
  dialog = one('picker') as HTMLDialogElement;
  updateLimits = setupLimits();
  document
    .querySelectorAll<HTMLElement>('#side [data-i],#picker [data-i],#mobilebar [data-i]')
    .forEach((i) => (i.outerHTML = icon(i.dataset.i!)));
  const tabs = props('dashboard-tabs').children;
  one('nav').innerHTML = tabs
    .map((tab: any) => {
      const { value, disabled } = tab.props;
      const label = String(tab.props.label).split(' · ')[0];
      return (
        '<button aria-label="' +
        esc(label) +
        '" title="' +
        esc(label) +
        (disabled ? ' · disabled' : '') +
        '" data-tab="' +
        esc(value) +
        '" ' +
        (disabled ? 'disabled' : '') +
        '>' +
        icon(label) +
        '<span>' +
        esc(label) +
        '</span>' +
        (disabled ? icon('lock') : '') +
        '</button>'
      );
    })
    .join('');
  navigate(val('dashboard-tabs'));
  watch('dashboard-tabs', navigate);
  collapse(saved('sidebarCompact', false));
  one('fold').onclick = () => {
    if (narrow()) {
      toggleDrawer(false);
      one('burger').focus();
      return;
    }
    const folded = !document.body.classList.contains('rail-compact');
    remember('sidebarCompact', folded);
    collapse(folded);
    window.dispatchEvent(new Event('resize'));
  };
  one('burger').onclick = () => toggleDrawer(!document.body.classList.contains('rail-open'));
  matchMedia('(max-width:900px)').addEventListener('change', () => {
    toggleDrawer(false);
    collapse(saved('sidebarCompact', false));
  });
  for (const id of ['target', 'phoneTarget', 'smallTarget']) one(id).onclick = () => showPicker();
  for (const id of ['done', 'close']) one(id).onclick = () => dialog.close();
  one('picker-compile').onclick = () => {
    dialog.close();
    set('dashboard-tabs', 'compile');
  };
  dialog.addEventListener('click', (e) => {
    if (e.target !== dialog) return;
    const rect = dialog.getBoundingClientRect();
    if (
      e.clientX < rect.left ||
      e.clientX > rect.right ||
      e.clientY < rect.top ||
      e.clientY > rect.bottom
    )
      dialog.close();
  });
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && document.body.classList.contains('rail-open')) {
      toggleDrawer(false);
      one('burger').focus();
    }
  });
  document.addEventListener('click', handle);
  click('automatic-build', () => {
    choice.alternate = true;
    commit();
  });
  one('fleet-refresh').onclick = () => {
    local?.refresh();
    void discover();
  };
  document.addEventListener('visibilitychange', () => {
    if (!document.hidden) void discover();
  });
  setInterval(() => {
    if (!document.hidden) void discover();
  }, 6000);
  paint();
  return paint;
}
