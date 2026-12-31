// The shell owns output identifiers and API access. The viewer requests
// plots by LES field ID, scoped to the case and column the user accepted.
import { api, local } from './core';

type Clock = ({ index: number; label: string } | null)[];
type Dataset = {
  clockFor: (profile: unknown) => Clock;
  matches: (variables: unknown) => Record<string, string>;
  align: (clock: Clock, id: string, data: unknown, count: number) => unknown;
  profileRect?: () => DOMRect;
  label: string;
  clubb: { suggested_preset: string; runtype: string; reference_time_initial_s: number; reason: string };
};
type Source = { path: string; id?: string; case_names: string[] };
let frame: HTMLIFrameElement;
let scene: Dataset | undefined;
export let sceneProblem: string | undefined;
let dialog: HTMLDialogElement | undefined;

export function setScene(viewer: HTMLIFrameElement, dataset: Dataset | {problem?: string}) {
  dialog?.close();
  frame = viewer;
  scene = 'align' in dataset ? dataset : undefined;
  sceneProblem = 'problem' in dataset ? dataset.problem : undefined;
  window.dispatchEvent(new Event('atmo-change'));
}

export const preferredCase = () => scene?.clubb.suggested_preset;

// Native cross-frame drops do not carry our private drag state. Align a target
// in the parent with the docked panel, in whichever position the user chose.
export function showProfileTarget(zone: HTMLElement) {
  const panel = scene && frame.contentDocument?.getElementById('profiles');
  zone.hidden = !panel || !frame.offsetWidth;
  if (zone.hidden) return;
  const outer = frame.getBoundingClientRect();
  const rect = scene.profileRect?.() ?? panel.getBoundingClientRect();
  const visible = rect.width && rect.height;
  const hint = visible ? (scene.profileRect ? 'Compare local CLUBB profiles with online LES' : 'Compare CLUBB profiles')
    : 'Open Profiles and compare CLUBB';
  if (zone.textContent !== hint) zone.textContent = hint;
  Object.assign(zone.style, {
    left: outer.x + (visible ? rect.x : 0) + 'px',
    top: outer.y + (visible ? rect.y : 0) + 'px',
    width: (visible ? rect.width : outer.width) + 'px',
    height: (visible ? rect.height : outer.height) + 'px',
  });
}

async function readLocal(run: Source, name: string, column: number | undefined, signal: AbortSignal,
                         field: string | null, version?: string) {
  const result = await fetch('/atmoviewer/comparison', {
    method: 'POST', signal, headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ path: run.path, case: name, column, field, version }),
  });
  const data = await result.json();
  if (!result.ok) throw Error(data.error || 'Could not open this result.');
  return data;
}

export function chooseProfile(run: Source, label: string, selected?: string) {
  if (!scene) return;
  const dataset = scene;
  const preset = dataset.clubb.suggested_preset;
  dialog?.close();
  const box = dialog = document.createElement('dialog');
  box.id = 'compare-output';
  box.setAttribute('aria-labelledby', 'compare-title');
  box.innerHTML = `
    <form>
      <small>PROFILES · CLUBB AND LES</small>
      <h2 id="compare-title"></h2>
      <p class="source"></p>
      <label>CLUBB case<select name="case"></select></label>
      <label hidden>Column<input type="number" name="column" min="1" value="1"></label>
      <p class="evidence"></p>
      <label hidden>CLUBB experiment start (model seconds)<input type="number" name="start" step="any"></label>
      <p class="fields"></p>
      <p class="clock" role="status"></p>
      <div><button type="button">Cancel</button><button type="submit" disabled>Compare profiles</button></div>
    </form>`;
  document.body.append(box);
  const form = box.querySelector('form')!;
  const choices = form.querySelector('select')!;
  const col = form.querySelector<HTMLInputElement>('[name=column]')!;
  const start = form.querySelector<HTMLInputElement>('[name=start]')!;
  const evidence = form.querySelector<HTMLElement>('.evidence')!;
  const fields = form.querySelector<HTMLElement>('.fields')!;
  const status = form.querySelector<HTMLElement>('.clock')!;
  const submit = form.querySelector<HTMLButtonElement>('button[type=submit]')!;
  box.querySelector('h2')!.textContent = 'Compare with ' + dataset.label + ' LES';
  box.querySelector('.source')!.textContent = label;
  if (dataset.profileRect) {
    const note = document.createElement('p');
    note.textContent = 'The online viewer draws this column in your browser. The CLUBB file stays local.';
    form.querySelector('div')!.before(note);
  }
  box.querySelector('button')!.onclick = () => box.close();
  const names = [...run.case_names].sort((a, b) => Number(b === preset) - Number(a === preset));
  for (const name of names) choices.add(new Option(name + (name === preset ? ' · suggested' : ''), name));
  choices.value = selected || names[0];
  let task: AbortController;
  async function load(column?: number) {
    task?.abort();
    const { signal } = task = new AbortController();
    const name = choices.value;
    submit.disabled = true;
    start.parentElement!.hidden = true;
    start.required = false;
    start.oninput = null;
    if (column == null) { col.parentElement!.hidden = true; col.value = '1'; }
    evidence.textContent = fields.textContent = '';
    status.textContent = 'Reading output…';
    try {
      const selection = { id: run.id, case: name };
      const profile = local ? await readLocal(run, name, column, signal, null)
        : await api('meta', selection, signal);
      if (signal.aborted || !box.open) return;
      if (profile.columns > 1 && column == null) {
        col.parentElement!.hidden = false;
        col.max = String(profile.columns);
        col.value = '';
        col.required = true;
        status.textContent = 'Choose a column from 1 to ' + profile.columns + '.';
        col.focus();
        return;
      }
      const matches = dataset.matches(profile.variables);
      const available = Object.keys(matches);
      if (!available.length) throw Error('No compatible profiles. Check the saved statistics and units in Run.');
      fields.textContent = available.length + (available.length === 1 ? ' matching profile' : ' matching profiles') +
        ' · Use Add plot to choose fields.';
      fields.title = available.join(', ');
      if (!local) profile.initial = profile.model_time_initial ?? null;
      const conflict = profile.runtype && profile.runtype !== dataset.clubb.runtype;
      const suggested = name === preset && !conflict;
      const expected = dataset.clubb.reference_time_initial_s;
      const startDiffers = suggested && profile.initial != null && profile.initial !== expected;
      evidence.dataset.warning = String(!suggested || startDiffers);
      const source = profile.evidence ? 'File matches the dashboard job record. ' : 'Suggested by case name. ';
      evidence.textContent = suggested
        ? source + dataset.clubb.reason
        : 'Different setup · expected ' + preset + (conflict ? ', file reports ' + profile.runtype : '') +
          '. This will be marked exploratory.';
      if (profile.evidence) evidence.title = 'Job ' + profile.evidence.job + ' · SHA-256 ' + profile.evidence.sha256;
      else evidence.removeAttribute('title');
      const assumed = profile.initial == null;
      const clock = assumed ? 'No recorded start. Confirm the experiment start.' :
        'File start ' + profile.initial + ' s.' + (startDiffers ? ' Preset start ' + expected + ' s.' : '');
      evidence.textContent += ' ' + clock;
      start.parentElement!.hidden = false;
      start.required = true;
      start.value = assumed ? (suggested ? String(expected) : '') : String(profile.initial);
      let clockFrames: Clock;
      function preview() {
        submit.disabled = true;
        try {
          if (!Number.isFinite(start.valueAsNumber)) throw Error('Enter the original experiment start.');
          clockFrames = dataset.clockFor({ ...profile, initial: start.valueAsNumber });
          const count = clockFrames.filter(Boolean).length;
          status.textContent = count + ' of ' + clockFrames.length + ' LES frames covered · ' +
            (profile.bounds ? '(start, end] means' : 'exact timestamps only');
          submit.disabled = false;
        } catch (error) {
          status.textContent = (error as Error).message;
        }
      }
      start.oninput = preview;
      preview();
      form.onsubmit = (event) => {
        event.preventDefault();
        if (signal.aborted || scene !== dataset || submit.disabled) return;
        const adjusted = assumed || start.valueAsNumber !== profile.initial || startDiffers;
        const tag = (suggested ? '' : 'Exploratory · ') + 'CLUBB ' + name +
          (profile.columns > 1 ? ' · col ' + (column! + 1) : '') +
          (adjusted ? ' · start ' + start.valueAsNumber + ' s' : '') + ' · ' + label;
        const controller = new AbortController();
        const clock = clockFrames;
        const readPlot = async (id: string) => {
          const { signal } = controller;
          signal.throwIfAborted();
          if (!Object.hasOwn(matches, id)) throw Error('Unknown profile.');
          const field = matches[id];
          let values;
          if (local) {
            values = await readLocal(run, name, column ?? 0, signal, field, profile.version);
            if (values.field !== field || values.version !== profile.version ||
                values.times.length !== profile.times.length ||
                values.times.some((t: number, i: number) => t !== profile.times[i]))
              throw Error('Result changed. Select the output again.');
          } else {
            const data = await api('data', { ...selection, fields: [field], column: column ?? 0 }, signal);
            if (!data[field]) throw Error('No saved ' + field + ' in this column.');
            values = { ...data[field], units: profile.variables[field].units };
          }
          return dataset.align(clock, id, values, profile.times.length);
        };
        // Opening several saved plots together must not start concurrent
        // NetCDF reads of the same result in the local server.
        let pending = Promise.resolve();
        const load = (id: string) => {
          const next = pending.then(() => readPlot(id));
          pending = next.then(() => {}, () => {});
          return next;
        };
        frame.contentDocument?.dispatchEvent(new CustomEvent('atmo-compare', {
          detail: { label: tag, available, labels: clock.map(f => f?.label ?? null),
            load, dispose: () => controller.abort(), exploratory: !suggested },
        }));
        box.close();
      };
    } catch (error) {
      if (!signal.aborted) status.textContent = (error as Error).message;
    }
  }
  choices.onchange = () => void load();
  col.oninput = () => {
    task.abort();
    submit.disabled = true;
    if (col.validity.valid) void load(col.valueAsNumber - 1);
  };
  box.onclose = () => {
    task.abort();
    box.remove();
    if (dialog === box) dialog = undefined;
  };
  box.showModal();
  void load();
}
