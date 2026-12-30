// Translate the PyPlotGen controls into an export request and display the resulting gallery.

import { warn, clearWarning, reportJob } from './warnings';
import { plotTarget } from './targets';
import { api, json, click, el, put, show, val, watch } from './core';
const flags = [
  'les',
  'show_alphabetic_id',
  'thin',
  'no_legends',
  'plot_budgets',
  'lumped_buoy_budgets',
  'background_rcm',
  'plot_subcolumns',
  'time_height_plots',
  'bu_morr',
  'priority_variables',
  'sam_style_budgets',
  'serial',
  'high_quality',
  'cases',
];
const status = (s: any) => show('plots-pyplotgen-status', s);
async function gallery(result: any, win: Window) {
  const doc = win.document;
  const { labels } = await api('gallery', { id: result.id });
  doc.title = 'CLUBB · PyPlotGen';
  doc.body.replaceChildren();
  doc.body.style.cssText =
    'font:16px system-ui;max-width:1450px;margin:auto;padding:16px;display:grid;grid-template-columns:repeat(auto-fit,minmax(min(450px,100%),1fr));gap:16px';
  const observer = new IntersectionObserver(
    (items) => {
      for (const item of items)
        if (item.isIntersecting) {
          observer.unobserve(item.target);
          const image = item.target as HTMLImageElement;
          queue.push(image);
          pump();
        }
    },
    { rootMargin: '600px' },
  );
  const queue: HTMLImageElement[] = [];
  let loading = false;
  async function pump() {
    if (loading) return;
    loading = true;
    while (queue.length && !win.closed) {
      const image = queue.shift()!;
      try {
        const r = await api('gallery', { id: result.id, index: Number(image.dataset.n) });
        image.src = 'data:image/png;base64,' + r.data;
        image.onclick = () => {
          const link = doc.createElement('a');
          link.download = image.alt + '.png';
          link.href = image.src;
          link.click();
        };
        await new Promise((r) => setTimeout(r, 190));
      } catch (e: any) {
        image.alt = e.message;
      }
    }
    loading = false;
  }
  labels.forEach((name: string, n: number) => {
    const img = doc.createElement('img');
    img.style.cssText = 'width:100%;min-height:300px;object-fit:contain;cursor:pointer';
    img.alt = name;
    img.title = name + ' · Download PNG';
    img.dataset.n = String(n);
    doc.body.appendChild(img);
    observer.observe(img);
  });
}
export function initGallery(active: Function) {
  const id = 'plots-pyplotgen-options';
  let help = '';
  void json('gallery').then((r) => {
    help = r.text;
    put(id, {
      options: r.options.map((o: any) => ({
        label: o.flag,
        value: o.flag,
        title: o.description,
        disabled: !flags.includes(o.flag.slice(1)),
      })),
    });
  });
  watch(id, (opts: string[]) =>
    show(
      'plots-pyplotgen-option-values',
      opts?.includes('-cases')
        ? {
            type: 'Input',
            namespace: 'dash_core_components',
            props: { id: 'gallery-cases', placeholder: 'bomex rico', value: '' },
          }
        : [],
    ),
  );
  click('plots-pyplotgen-help-open', () =>
    show(
      'plots-pyplotgen-help-modal',
      el(
        'Div',
        el(
          'Div',
          [
            el('Button', 'Close', { id: 'gallery-close' }),
            el('H3', 'PyPlotGen'),
            el(
              'P',
              'Generate a gallery from the active output folders. Select -cases to restrict the gallery to named cases. Comparisons use available LES files on Carson.',
            ),
            el('Pre', help, { className: 'plots-pyplotgen-help-text' }),
          ],
          { className: 'shared-notecard-panel', style: { padding: '24px' } },
        ),
        { className: 'shared-notecard-overlay' },
      ),
    ),
  );
  click('gallery-close', () => show('plots-pyplotgen-help-modal', null));
  let completed: any;
  click('gallery-open', async () => {
    const w = window.open('about:blank', '_blank');
    if (w) await gallery(completed, w);
  });
  click('plots-pyplotgen-run', async () => {
    if (!active().length) return status('Select an output folder first.');
    const win = window.open('about:blank', '_blank');
    if (win) win.document.body.textContent = 'Running PyPlotGen…';
    const button = 'plots-pyplotgen-run';
    put(button, { disabled: true });
    clearWarning('gallery');
    try {
      const opts = val(id) || [],
        form = {
          job: 'gallery',
          ...plotTarget(),
          sources: active().map((x: any) => x.id),
          options: opts.filter((k: string) => k !== '-cases'),
          cases: opts.includes('-cases')
            ? (val('gallery-cases') || '').split(/[\s,]+/).filter(Boolean)
            : [],
        };
      let job = await api('dashboard', { key: crypto.randomUUID().replaceAll('-', ''), form });
      do {
        const line =
          'PyPlotGen · ' + job.state + ' ' + (job.log?.match(/Progress:\s*\d+ of \d+/g)?.pop() || '');
        status(line);
        if (win && !win.closed) win.document.body.textContent = line;
        await new Promise((r) => setTimeout(r, 1500));
        job = await api('detail', { id: job.id });
      } while (!job.ended);
      if (job.state !== 'succeeded') {
        reportJob(job);
        status('');
        if (win && !win.closed) win.close();
        return;
      }
      completed = job;
      status(el('Button', 'Open gallery', { id: 'gallery-open' }));
      if (win && !win.closed) await gallery(job, win);
    } catch (e: any) {
      warn('gallery', { tab: 'Plots', title: 'PyPlotGen request failed', message: e.message });
      status('');
      if (win && !win.closed) win.close();
    } finally {
      put(button, { disabled: false });
    }
  });
}
