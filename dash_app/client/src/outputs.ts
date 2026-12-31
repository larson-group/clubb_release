// Plots owns its ordered selection. Each Misc tool independently selects one source.
// Never transfer paths, job IDs, or files through the browser drag clipboard.
import { props, data, local, observe, remember, saved, save, set, val, watch } from './core';
import { activeLab, labPages, labs, labSelection, openLabOutput, selectedLab, type Lab } from './labs';
import { chooseProfile, preferredCase, sceneProblem, showProfileTarget } from './compare';
import { refresh } from './jobs';
import { confirmOutputDeletion } from './outputDeletion';
import { icon } from './rail';

type Run = {
  path: string;
  label: string;
  case_names: string[];
  id?: string;
  modified?: number;
  available?: boolean;
  catalog_origin?: string;
};
const byId = (id: string) => document.getElementById(id)!;
const dirs = 'plots-output-dirs';
const catalog = 'plots-output-catalog';
const active = (): string[] => data(dirs) || [];
const key = (run: Run) => run.id || run.path;
const palette = ['#66ddcd', '#92baff', '#ffbc79', '#c9a6ff', '#78da91', '#f69db7', '#f5d168'];
function color(run: Run) {
  let index = 0;
  for (const c of key(run)) index = (index * 31 + c.charCodeAt(0)) >>> 0;
  return palette[index % palette.length];
}

function button(title: string, glyph: string) {
  const b = document.createElement('button');
  b.type = 'button';
  b.title = title;
  b.setAttribute('aria-label', title);
  b.innerHTML = icon(glyph);
  return b;
}

export function initOutputs(scope: string) {
  const side = byId('side');
  const nav = (page: string) => byId('nav').querySelector<HTMLButtonElement>('[data-tab="' + page + '"]')!;
  const labName = (t: Lab) => props('misc-pages').children
    .find((tab: any) => tab.props.value === labPages[t]).props.label;
  const panel = document.createElement('section');
  panel.id = 'outputs';
  panel.setAttribute('aria-label', 'Outputs');
  panel.innerHTML = `
    <div id="output-grip" role="separator" tabindex="0" aria-label="Resize outputs" aria-orientation="horizontal"></div>
    <div class="output-tools">
      <button id="output-fold" aria-controls="output-body" title="Toggle outputs">${icon('folders')}<b>Outputs</b><span></span>${icon('down')}</button>
      <button id="output-search" aria-label="Search outputs" title="Search outputs">${icon('search')}</button>
      <button id="output-refresh" aria-label="Refresh outputs" title="Refresh outputs">${icon('refresh')}</button>
      ${local ? '<button id="output-extra" aria-label="Add external folder in Plots" title="Add external folder in Plots">'+icon('plus')+'</button>' : ''}
    </div>
    <div id="output-body">
      <input type="search" id="output-query" placeholder="Find a run or case" aria-label="Find a run or case" hidden>
      <div id="output-list">
        <div id="output-suggestions" aria-label="Suggested outputs" role="region" hidden></div>
        <div id="output-folders" aria-label="All outputs" role="region"></div>
      </div>
      <div id="output-note" role="status"></div>
    </div>`;
  side.querySelector('.workspace-menu')!.before(panel);
  const list = byId('output-folders');
  const suggestions = byId('output-suggestions');
  const filter = byId('output-query') as HTMLInputElement;
  const note = byId('output-note');
  const fold = byId('output-fold');
  const storage = 'outputs.' + scope;
  const preferences = saved(storage, {});
  const names = new Map<string, string>(preferences.names || []);
  const hidden = new Set<string>(preferences.hidden || []);
  const groupState = new Map<string, boolean>();
  const opened = new Set<string>();
  const inViewer = () => val('dashboard-tabs') === 'atmoviewer';
  const target = document.createElement('div');
  target.id = 'atmo-drop';
  target.hidden = true;
  document.body.append(target);
  window.addEventListener('atmo-change', () => {
    render();
    suggestions.scrollTop = 0;
  });
  let draggingCase: string | undefined;
  let library: Run[] = [], dragging: Run | undefined;
  let pending: { run: Run | 'extra'; lab?: Lab } | undefined;
  let busy = false, failure = '';
  let refreshTicket = 0;
  const title = (run: Run) => names.get(key(run)) || run.label.replace(/^output\//, '') || run.label;
  function persist() {
    remember(storage, { names: [...names], hidden: [...hidden] });
  }
  function expanded(open: boolean) {
    panel.classList.toggle('closed', !open);
    fold.setAttribute('aria-expanded', String(open));
    remember('outputOpen', open);
  }
  expanded(saved('outputOpen', true));
  fold.onclick = () => {
    if (document.body.classList.contains('rail-compact')) {
      byId('fold').click();
      expanded(true);
    } else expanded(panel.classList.contains('closed'));
  };
  byId('output-search').onclick = () => {
    filter.hidden = !filter.hidden;
    if (filter.hidden) { filter.value = ''; render(); }
    else filter.focus();
  };
  filter.oninput = render;
  filter.onkeydown = (e) => {
    if (e.key === 'Escape') {
      e.stopPropagation();
      byId('output-search').click();
      byId('output-search').focus();
    }
  };

  // The local tab is created lazily. Commit a pending drop only after Dash
  // supplies its stores, including any restored workspace selection.
  function deliver() {
    if (!pending) return;
    const { run, lab } = pending;
    if (val('dashboard-tabs') !== (lab ? 'misc' : 'plots') || lab !== activeLab()) {
      pending = undefined;
      return;
    }
    if (lab && run !== 'extra') {
      if (local && !props(lab + '-sidebar-folder').id) return;
      pending = undefined;
      openLabOutput(lab, run);
      return;
    }
    if (!Array.isArray(data(dirs))) return;
    if (run === 'extra') {
      const add = document.getElementById('plots-show-extra-dir');
      if (!add) return;
      pending = undefined;
      const field = byId('plots-extra-dir-input') as HTMLInputElement;
      if (!field.offsetWidth) add.click();
      requestAnimationFrame(() => field.focus());
      return;
    }
    pending = undefined;
    const current = active();
    if (current.includes(run.path)) return;
    const selected = current.filter((path) =>
      !path.endsWith('/dash_default') || library.some((r) => r.path === path));
    save(dirs, [...selected, run.path]);
  }
  function open(run: Run | 'extra', lab?: Lab) {
    pending = { run, lab };
    nav(lab ? 'misc' : 'plots').click();
    if (lab && selectedLab() !== lab) set('misc-pages', labPages[lab]);
    deliver();
  }
  if (local) byId('output-extra').onclick = () => open('extra');
  observe(() => {
    const lab = activeLab();
    return [val('dashboard-tabs'), data(dirs), lab, lab && labSelection(lab),
      lab && props(lab + '-sidebar-folder').id];
  }, () => { deliver(); render(); }, true);

  function beginDrag(e: DragEvent, run: Run, name?: string) {
    if (!e.dataTransfer) return;
    e.dataTransfer.effectAllowed = 'copy';
    e.dataTransfer.setData('application/x-clubb-output', 'selection');
    dragging = run;
    draggingCase = name;
    document.body.classList.add('output-drag');
    document.body.classList.toggle('case-drag', !!name);
    note.textContent = inViewer() && preferredCase() ? 'Drop on Profiles' : 'Drop on Plots or a Misc tool';
    function position() {
      if (!dragging) return;
      showProfileTarget(target);
      requestAnimationFrame(position);
    }
    position();
  }

  function row(run: Run, lab: Lab | undefined, selected: boolean, tool: string, suggested: boolean) {
    const expansionKey = (suggested ? 'suggested:' : 'all:') + key(run);
    const item = document.createElement('div');
    const label = title(run);
    item.className = 'output-item' + (selected ? ' selected' : '');
    item.style.setProperty('--run', color(run));
    item.draggable = true;
    const viewer = inViewer();
    const action = viewer ? 'Show cases' : lab ? 'Open in ' + tool : selected ? 'View in Plots' : 'Add to Plots';
    const pick = button(action + ': ' + label, 'grip');
    pick.className = 'output-pick';
    pick.title += '\n' + run.case_names.join(', ') + '\n' + run.path;
    if (run.modified) pick.title += '\nUpdated ' + new Date(run.modified * 1000).toLocaleString();
    const text = document.createElement('span');
    text.textContent = label;
    pick.append(text);
    if (selected) pick.insertAdjacentHTML('beforeend', icon('check'));
    pick.onclick = () => viewer ? toggleCases() : open(run, lab);
    const more = button('Options for ' + label, 'more');
    more.className = 'output-more';
    more.onclick = () => options(run, more);
    item.oncontextmenu = (e) => { e.preventDefault(); options(run, more); };
    item.ondragstart = (e) => beginDrag(e, run);
    const container = document.createElement('div');
    const cases = document.createElement('div');
    cases.className = 'output-cases';
    const expand = button('Cases in ' + label, 'right');
    expand.className = 'output-expand';
    function toggleCases() {
      if (opened.has(expansionKey)) opened.delete(expansionKey);
      else opened.add(expansionKey);
      showCases();
    }
    function showCases() {
      const visible = opened.has(expansionKey);
      expand.setAttribute('aria-expanded', String(visible));
      if (viewer) pick.setAttribute('aria-expanded', String(visible));
      cases.hidden = !visible;
      if (!visible || cases.childElementCount) return;
      const preset = viewer && preferredCase();
      const sorted = [...run.case_names].sort((a, b) => Number(b === preset) - Number(a === preset));
      for (const name of sorted) {
        const option = document.createElement(preset ? 'button' : 'span');
        option.textContent = name;
        option.title = name;
        if (preset) {
          option.draggable = true;
          option.ondragstart = (e) => beginDrag(e, run, name);
          option.onclick = () => chooseProfile(run, label, name);
          if (name === preset) {
            option.className = 'suggested';
            option.insertAdjacentHTML('beforeend', '<small>Suggested</small>');
          }
        }
        cases.append(option);
      }
    }
    expand.onclick = toggleCases;
    showCases();
    item.append(pick, expand, more);
    container.append(item, cases);
    return container;
  }

  function render() {
    if (dragging) return;
    const runs = library.filter((r) => !hidden.has(key(r)));
    const query = filter.value.trim().toLowerCase();
    const matches = runs.filter((r) =>
      [title(r), r.label, ...r.case_names].some((v) => v.toLowerCase().includes(query)));
    fold.querySelector('span')!.textContent = String(runs.length);
    const groups = new Map<string, Run[]>();
    const today = new Date().setHours(0, 0, 0, 0);
    const preset = inViewer() && preferredCase();
    const recommended = preset ? matches.filter(r => r.case_names.includes(preset))
      .sort((a, b) => (b.modified || 0) - (a.modified || 0) || title(a).localeCompare(title(b))) : [];
    for (const run of matches) {
      const group = run.id === 'example' ? 'Examples' :
        run.catalog_origin === 'external' ? 'External folders' :
        !local ? 'Larson Compute' : (run.modified || 0) * 1000 >= today ? 'Today' : 'Local runs';
      if (!groups.has(group)) groups.set(group, []);
      groups.get(group)!.push(run);
    }
    const scroll = list.scrollTop, suggestedScroll = suggestions.scrollTop;
    const focused = document.activeElement;
    const section = suggestions.contains(focused) ? suggestions : list;
    const pos = Array.from(section.querySelectorAll('button')).indexOf(focused as HTMLButtonElement);
    const lab = activeLab();
    const tool = lab ? labName(lab) : '';
    const selected = new Set(inViewer() ? [] : lab ? [labSelection(lab)] : active());
    function groupRows(group: string, rows: Run[], suggested: boolean) {
      const block = document.createElement('details');
      block.open = !!query || groupState.get(group) !== false;
      const summary = document.createElement('summary');
      summary.textContent = group;
      block.ontoggle = () => { if (!query && block.isConnected) groupState.set(group, block.open); };
      block.append(summary, ...rows.map((run) =>
        row(run, lab, selected.has(lab ? key(run) : run.path), tool, suggested)));
      return block;
    }
    suggestions.replaceChildren();
    suggestions.hidden = !recommended.length;
    if (recommended.length) suggestions.append(groupRows('Suggested · ' + preset, recommended, true));
    list.replaceChildren(...Array.from(groups, ([group, rows]) => groupRows(group, rows, false)));
    if (hidden.size) {
      const restore = document.createElement('button');
      restore.className = 'output-restore';
      restore.textContent = 'Show hidden outputs (' + hidden.size + ')';
      restore.onclick = () => { hidden.clear(); persist(); render(); };
      list.append(restore);
    }
    list.scrollTop = scroll;
    suggestions.scrollTop = suggestedScroll;
    if (pos >= 0) section.querySelectorAll('button')[pos]?.focus({ preventScroll: true });
    note.textContent = failure || (busy ? 'Refreshing…' : query && !matches.length ? 'No matching runs' :
      !matches.length ? 'No outputs yet' : preset ? 'Expand a folder or drag it to Profiles' :
      inViewer() ? sceneProblem || 'Choose a catalogued LES case to compare' : '');
    markActive();
  }

  function markActive() {
    for (const item of Array.from(document.querySelectorAll<HTMLElement>('.plots-output-active-item'))) {
      const path = item.dataset.output;
      const run = library.find((r) => r.path === path);
      if (!run) continue;
      item.style.setProperty('--run', color(run));
      item.dataset.runLabel = title(run);
      const chip = item.querySelector<HTMLElement>('.plots-output-active-label');
      if (chip) chip.textContent = title(run) + ' · ' + run.case_names.length;
    }
  }

  // A popover stays above both the scrolling rail and any embedded viewer.
  const menu = document.createElement('div');
  menu.id = 'output-menu';
  menu.popover = 'manual';
  document.addEventListener('pointerdown', (e) => {
    if (menu.matches(':popover-open') && !menu.contains(e.target as Node)) menu.hidePopover();
  });
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && menu.matches(':popover-open')) {
      e.stopPropagation();
      menu.hidePopover();
    }
  }, true);
  side.append(menu);
  function options(run: Run, anchor: HTMLElement) {
    menu.replaceChildren();
    const heading = document.createElement('strong');
    heading.textContent = title(run);
    const cases = document.createElement('small');
    cases.textContent = run.case_names.join(', ');
    menu.append(heading, cases);
    function action(label: string, fn: () => void) {
      const b = document.createElement('button');
      b.textContent = label;
      b.onclick = () => { menu.hidePopover(); fn(); };
      menu.append(b);
    }
    const selected = active().includes(run.path);
    const lab = activeLab();
    if (lab) action('Open in ' + labName(lab), () => open(run, lab));
    action(selected ? 'View in Plots' : 'Add to Plots', () => open(run));
    if (selected) action('Remove from Plots', () => save(dirs, active().filter((p) => p !== run.path)));
    action('Rename for this browser', () => {
      const form = document.createElement('form');
      const field = document.createElement('input');
      field.setAttribute('aria-label', 'Display name');
      field.value = title(run);
      field.maxLength = 100;
      field.placeholder = 'Use original name';
      const submit = document.createElement('button');
      submit.textContent = 'Save name';
      form.append(field, submit);
      form.onsubmit = (e) => {
        e.preventDefault();
        if (field.value.trim()) names.set(key(run), field.value.trim());
        else names.delete(key(run));
        menu.hidePopover();
        persist(); render();
      };
      heading.textContent = 'Display name';
      menu.replaceChildren(heading, form);
      menu.showPopover();
      field.select();
    });
    action('Hide from sidebar', () => { hidden.add(key(run)); persist(); render(); });
    if (local && run.catalog_origin === 'output' && /^output\/[^/]+$/.test(run.label)) {
      action('Delete folder…', () => confirmOutputDeletion(run.path, () => {
        names.delete(key(run));
        hidden.delete(key(run));
        opened.delete('all:' + key(run));
        opened.delete('suggested:' + key(run));
        persist();
        if (pending?.run === run) pending = undefined;
        if (active().includes(run.path)) save(dirs, active().filter(p => p !== run.path));
        update(library.filter(r => r.path !== run.path));
        refreshOutputs();
      }));
      menu.lastElementChild!.classList.add('output-delete');
    }
    if (!menu.matches(':popover-open')) menu.showPopover();
    const bounds = anchor.getBoundingClientRect();
    menu.style.left = Math.max(6, Math.min(innerWidth - menu.offsetWidth - 8, bounds.right + 6)) + 'px';
    menu.style.top = Math.max(6, Math.min(innerHeight - menu.offsetHeight - 8, bounds.top - 8)) + 'px';
  }

  function update(records: Run[]) {
    library = records.filter((r) => r.available !== false && r.case_names?.length);
    failure = '';
    render();
  }
  async function reload() {
    const ticket = ++refreshTicket;
    busy = true;
    note.textContent = 'Refreshing…';
    try {
      if (local) {
        const response = await fetch('/_clubb-outputs', { cache: 'no-store' });
        if (!response.ok) throw Error();
        const records: Run[] = await response.json();
        if (ticket !== refreshTicket) return;
        if (records[0]?.path !== library[0]?.path || records[0]?.modified !== library[0]?.modified) {
          suggestions.scrollTop = list.scrollTop = 0;
        }
        update(records);
      } else await refresh();
    } catch {
      if (ticket === refreshTicket) failure = 'Could not refresh. Try again.';
    } finally {
      if (ticket === refreshTicket) { busy = false; render(); }
    }
  }
  function refreshOutputs() {
    // Plots is lazy and may still have a restored catalog. Run the sidebar's
    // direct scan even if the Plots worker returns no change or is not mounted.
    if (local) document.getElementById('plots-output-refresh')?.click();
    void reload();
  }
  byId('output-refresh').onclick = refreshOutputs;
  watch(catalog, (rows: Run[]) => {
    if (!rows) return;
    if (local) {
      // Explicit selections in Plots can be anywhere. Only local run folders
      // discovered under this checkout's output/ belong in the sidebar.
      const direct = rows.filter(r => r.available !== false && r.catalog_origin === 'output' &&
        /^output(\/[^/]+)?$/.test(r.label));
      if (direct.length !== library.length || direct.some((r, i) =>
        r.path !== library[i].path || r.modified !== library[i].modified)) void reload();
      return;
    }
    update(rows);
  }, 'data', true);
  if (local) {
    void reload();
    window.addEventListener('clubb-output-ready', refreshOutputs);
    let previous = 0;
    watch('dashboard-active-process-count', (count: number) => {
      if (count < previous) refreshOutputs();
      previous = count;
    }, 'data', true);
  }
  observe(() => [val('dashboard-tabs'), props('plots-active-output-list').children],
    () => requestAnimationFrame(markActive), true);

  let hover = 0, over: HTMLElement | null = null;
  function hoverTab(button: HTMLElement | null) {
    if (over === button) return;
    clearTimeout(hover);
    over?.classList.remove('output-over');
    over = button;
    if (!button) return;
    button.classList.add('output-over');
    if (val('dashboard-tabs') !== button.dataset.tab)
      hover = window.setTimeout(() => button.click(), 420);
  }
  function endDrag() {
    if (!dragging) return;
    hoverTab(null);
    dragging = undefined;
    draggingCase = undefined;
    target.hidden = true;
    document.body.classList.remove('output-drag', 'case-drag');
    render();
  }
  const navTarget = '#nav [data-tab=plots],#nav [data-tab=misc],#nav [data-tab=atmoviewer]';
  function destination(target: Element): 'plots' | 'profiles' | Lab | undefined {
    if (target.closest('#atmo-drop') && inViewer() && preferredCase()) return 'profiles';
    if (draggingCase) return;
    const page = target.closest<HTMLElement>(navTarget)?.dataset.tab;
    if (page === 'misc') return selectedLab() || 'mlt';
    if (page === 'plots' || target.closest('#plots-output-chooser-surface,#plots-plot-container'))
      return 'plots';
    if (val('dashboard-tabs') !== 'misc') return;
    if (target.closest('.misc-report-content')) return selectedLab();
    return labs.find((t) => target.closest('.' + labPages[t]));
  }
  document.addEventListener('dragover', (e) => {
    if (!dragging) return;
    const target = e.target as Element;
    if (!draggingCase) hoverTab(target.closest<HTMLElement>(navTarget));
    if (!destination(target)) return;
    e.preventDefault();
    if (e.dataTransfer) e.dataTransfer.dropEffect = 'copy';
  });
  document.addEventListener('drop', (e) => {
    if (!dragging) return;
    e.preventDefault();
    const run = dragging;
    const dest = destination(e.target as Element);
    const name = draggingCase;
    endDrag();
    if (!dest || !library.some((r) => key(r) === key(run))) return;
    if (dest === 'profiles') chooseProfile(run, title(run), name);
    else open(run, dest === 'plots' ? undefined : dest);
  });
  document.addEventListener('dragend', endDrag);
  window.addEventListener('blur', endDrag);

  // Resize the lower section without hiding the navigation on short screens.
  const grip = byId('output-grip');
  function resize(height: number) {
    const h = Math.max(124, Math.min(height, innerHeight * .62));
    panel.style.setProperty('--outputs-height', h + 'px');
    grip.setAttribute('aria-valuemin', '124');
    grip.setAttribute('aria-valuemax', String(Math.round(innerHeight * .62)));
    grip.setAttribute('aria-valuenow', String(Math.round(h)));
  }
  const height = saved('outputHeight', 0);
  if (height) resize(height);
  else grip.setAttribute('aria-valuenow', String(panel.offsetHeight));
  grip.onpointerdown = (e) => {
    grip.setPointerCapture(e.pointerId);
    const start = e.clientY, size = panel.offsetHeight;
    grip.onpointermove = (move) => resize(size + start - move.clientY);
  };
  grip.onlostpointercapture = () => {
    grip.onpointermove = null;
    remember('outputHeight', panel.offsetHeight);
  };
  grip.onkeydown = (e) => {
    if (!['ArrowUp', 'ArrowDown'].includes(e.key)) return;
    e.preventDefault();
    resize(panel.offsetHeight + (e.key === 'ArrowUp' ? 20 : -20));
    remember('outputHeight', panel.offsetHeight);
  };
  grip.ondblclick = () => {
    panel.style.removeProperty('--outputs-height');
    remember('outputHeight', 0);
  };
}
