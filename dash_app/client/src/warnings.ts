// Keep warnings available in the sidebar and show their details in a shared dialog.

import { icon } from './rail';

type Tab = 'Profile' | 'Tune' | 'Run' | 'Compile' | 'Plots' | 'Misc';
type Notice = {
  severity?: 'warning' | 'error';
  title: string;
  message: string;
  tab?: Tab;
  advice?: string;
  detail?: string;
  context?: string;
  job?: string;
  focus?: string;
  heading?: string;
};

const pending = new Map<string, Notice>();
let storageKey = '',
  current = '';
let dialog: HTMLDialogElement | undefined;
const byId = (id: string) => document.getElementById(id)!;
const buttons = () => document.querySelectorAll<HTMLButtonElement>('[data-warning-open]');
function suppressed() {
  try {
    const data = JSON.parse(localStorage.getItem(storageKey) || '[]');
    return Array.isArray(data) ? data : [];
  } catch {
    return [];
  }
}
function refresh() {
  if (!dialog) return;
  const count = pending.size;
  const [latest, notice] = Array.from(pending).at(-1) || [];
  const errors = Array.from(pending.values()).filter((n) => n.severity === 'error').length;
  const label = [
    errors && (errors === 1 ? '1 error' : errors + ' errors'),
    count !== errors && (count - errors === 1 ? '1 warning' : count - errors + ' warnings'),
  ].filter(Boolean).join(' · ');
  buttons().forEach((button) => {
    button.hidden = !notice;
    if (!notice) return;
    button.dataset.severity = errors ? 'error' : 'warning';
    button.title = notice.title + ' · View details';
    button.setAttribute('aria-label', label + ' · ' + notice.title + ' · View details');
    button.querySelector('strong')!.textContent = label;
    button.querySelector('small')!.textContent = notice.title;
  });
  byId('warnings-status').textContent = notice ? label + '. ' + notice.title : '';
  if (!notice) {
    if (dialog.open) dialog.close();
    return;
  }
  if (dialog.open) render(pending.has(current) ? current : latest!);
}
export function clearWarning(slot: string) {
  if (pending.delete(slot)) refresh();
}
export function warn(slot: string, notice: Notice) {
  if (notice.job && storageKey && suppressed().includes(notice.job)) return;
  if (JSON.stringify(pending.get(slot)) === JSON.stringify(notice)) return;
  pending.delete(slot);
  pending.set(slot, notice);
  refresh();
}

export function reportJob(j: any) {
  const opts = j.spec.options || {};
  const isBuild = ['compile', 'ctest'].includes(opts.port);
  const gallery = opts.port === 'gallery';
  const tab: Tab =
    j.spec.kind === 'timing'
      ? 'Profile'
      : j.spec.kind === 'tune'
        ? 'Tune'
        : gallery
          ? 'Plots'
          : isBuild
            ? 'Compile'
            : 'Run';
  const slot = gallery ? 'gallery' : tab.toLowerCase();
  if (j.state !== 'failed' && j.state !== 'error') {
    if (j.state === 'succeeded' || j.state === 'cancelled') clearWarning(slot);
    return;
  }
  const issue = j.warning;
  const device =
    j.spec.device === 'gpu'
      ? 'OpenACC'
      : j.spec.implementation === 'jax'
        ? 'JAX'
        : isBuild
          ? j.spec.compiler
          : 'CPU';
  const count = opts.grid?.reduce((n: number, row: any[]) => n * Number(row[3]), 1);
  const context = [
    issue?.case || opts.names?.[0],
    j.node,
    device,
    count > 1 ? count + ' columns' : '',
    typeof opts.stats === 'string' ? opts.stats + ' statistics' : '',
  ]
    .filter(Boolean)
    .join(' · ');
  const operation = gallery ? 'PyPlotGen' : opts.port === 'ctest' ? 'CTest' : tab;
  warn(slot, {
    severity: 'error',
    job: j.id,
    tab,
    context: [context, j.id && 'Job ' + j.id].filter(Boolean).join(' · '),
    heading: operation + ' failed',
    title: issue?.title || operation + ' failed',
    message: issue?.message || j.error || 'The job could not finish. Check the console for details.',
    detail: [...new Set([issue?.detail, issue?.message && j.error, j.log])]
      .filter((value) => typeof value === 'string' && value.trim() && value !== (issue?.message || j.error))
      .join('\n\n'),
    advice: issue?.advice,
    focus:
      issue?.code === 'file_limit' && tab === 'Run'
        ? 'run-stats-summary'
        : isBuild
          ? 'compile-job-summary'
          : tab === 'Profile'
            ? 'profile-log'
            : tab === 'Tune'
              ? 'tune-top-controls'
              : gallery
                ? 'plots-pyplotgen-status'
                : 'run-console-container',
  });
}
function render(key: string) {
  const notice = pending.get(key);
  if (!notice) return;
  const changed = current !== key || !dialog?.open;
  current = key;
  const entries = Array.from(pending.keys()).reverse();
  const text = (part: string, value?: string) => {
    const element = byId('warning-' + part);
    element.hidden = !value;
    element.textContent = value || '';
  };
  const severity = notice.severity || 'warning';
  dialog!.dataset.severity = severity;
  text('type', notice.heading || (notice.tab || 'Dashboard') + ' ' + severity);
  text('title', notice.title);
  text('context', notice.context);
  text('message', notice.message);
  text('advice', notice.advice);
  text('diagnostic', notice.detail);
  byId('warning-help').hidden = !notice.advice;
  byId('warning-more').hidden = !notice.detail;
  if (changed) (byId('warning-more') as HTMLDetailsElement).open = false;
  byId('warning-pager').hidden = entries.length < 2;
  text('position', entries.indexOf(key) + 1 + ' of ' + entries.length);
  text('visit', notice.tab ? 'Go to ' + notice.tab : undefined);
  if (changed) byId('warning-body').scrollTop = 0;
}
function dismiss() {
  const notice = pending.get(current);
  if (notice?.job) {
    try {
      localStorage.setItem(storageKey, JSON.stringify([notice.job, ...suppressed()].slice(0, 50)));
    } catch {}
  }
  clearWarning(current);
  if (!pending.size) {
    const focus = matchMedia('(max-width:900px)').matches
      ? byId('burger')
      : document.querySelector<HTMLButtonElement>('#nav [aria-current=page]');
    focus?.focus({ preventScroll: true });
  }
}

export function initWarnings(scope: string) {
  storageKey = 'clubb.hosted.dismissedWarnings.' + scope;
  const button =
    '<button hidden data-warning-open aria-haspopup="dialog" aria-controls="warning-dialog">' +
    icon('warning') +
    '<span><strong></strong><small></small></span>' +
    icon('right') +
    '</button>';
  byId('nav').insertAdjacentHTML('afterend', button);
  byId('phoneTarget').insertAdjacentHTML('afterend', button);
  document.body.insertAdjacentHTML(
    'beforeend',
    '<div role="status" aria-live="polite" aria-atomic="true" id="warnings-status"></div>' +
      '<dialog id="warning-dialog" aria-labelledby="warning-title" aria-describedby="warning-message">' +
      '<header><span>' +
      icon('warning') +
      '<b id="warning-type"></b></span><button id="warning-close" aria-label="Close notice" autofocus>' +
      icon('x') +
      '</button></header>' +
      '<div id="warning-body"><h2 id="warning-title"></h2><p id="warning-context"></p><p id="warning-message"></p>' +
      '<section id="warning-help"><h3>What to try</h3><p id="warning-advice"></p></section>' +
      '<details id="warning-more"><summary>Technical details</summary><pre id="warning-diagnostic"></pre></details></div>' +
      '<footer><div id="warning-pager"><span id="warning-position"></span><button id="warning-next">Next notice</button></div>' +
      '<button id="warning-dismiss">Dismiss</button><button id="warning-visit"></button></footer></dialog>',
  );
  dialog = byId('warning-dialog') as HTMLDialogElement;
  buttons().forEach(
    (button) =>
      (button.onclick = () => {
        const key = Array.from(pending.keys()).at(-1);
        if (!key) return;
        render(key);
        dialog!.showModal();
      }),
  );
  byId('warning-close').onclick = () => dialog!.close();
  byId('warning-next').onclick = () => {
    const keys = Array.from(pending.keys()).reverse();
    render(keys[(keys.indexOf(current) + 1) % keys.length]);
  };
  byId('warning-dismiss').onclick = dismiss;
  byId('warning-visit').onclick = () => {
    const notice = pending.get(current);
    dialog!.close();
    if (!notice?.tab) return;
    document
      .querySelector<HTMLButtonElement>('#nav [data-tab="' + notice.tab.toLowerCase() + '"]')
      ?.click();
    requestAnimationFrame(() =>
      requestAnimationFrame(() => {
        if (notice.focus) byId(notice.focus)?.scrollIntoView({ block: 'center', behavior: 'instant' });
      }),
    );
  };
  dialog.onclick = (e) => {
    if (e.target !== dialog) return;
    const b = dialog!.getBoundingClientRect();
    if (e.clientX < b.left || e.clientX > b.right || e.clientY < b.top || e.clientY > b.bottom)
      dialog!.close();
  };
  refresh();
}
