// Keep per-device preferences independent of limits imposed by a particular task.
import { data, local, observe, props, remember, saved, set } from './core';

type Limits = { workers: number; batch: number };

function positive(value: unknown, fallback: number) {
  return typeof value === 'number' && Number.isSafeInteger(value) && value > 0 ? value : fallback;
}

export function setupLimits() {
  const field = (id: string) => document.getElementById(id) as HTMLInputElement;
  const workers = field('compute-workers');
  const batch = field('compute-batch');
  const picker = document.getElementById('picker')!;
  const workerHelp = document.getElementById('workers-help')!;
  const batchHelp = document.getElementById('batch-help')!;
  const buttons = Array.from(picker.querySelectorAll<HTMLButtonElement>('.limit-info'));
  function explain(active?: HTMLButtonElement) {
    for (const button of buttons) {
      const card = document.getElementById(button.getAttribute('aria-controls')!)!;
      card.hidden = button !== active;
      button.setAttribute('aria-expanded', String(!card.hidden));
    }
  }
  buttons.forEach((button) => {
    button.onclick = () => explain(button.getAttribute('aria-expanded') === 'true' ? undefined : button);
  });
  picker.addEventListener('close', () => explain());
  picker.addEventListener('cancel', (event) => {
    if (workerHelp.hidden && batchHelp.hidden) return;
    event.preventDefault();
    explain();
  });
  const cpuWorkers = local ? Number(document.getElementById('_dash-renderer')?.dataset.workers) : 2;
  let key = '';
  let preference: Limits;

  function sync() {
    if (!preference) return;
    const size = local ? preference.batch : Math.min(64, preference.batch);
    function send(id: string, value: number | string) {
      const control = props(id);
      if (control.id && control.value !== value) set(id, value);
    }
    send('run-max-tasks', String(local ? preference.workers : 1));
    send('run-batch-size', String(size));
    // A saved revision owns its original parameters, even while another tab is active.
    if (!props('tune-max-workers').disabled && data('tune-workspace-selection')?.mode !== 'readonly') {
      send('tune-max-workers', local ? preference.workers : Math.min(4, preference.workers));
      send('tune-batch-size', size);
    }
  }

  // Run and Tune may mount after startup, or hydrate a different revision.
  observe(() => [
    props('run-max-tasks').value, props('run-batch-size').value,
    props('tune-max-workers').value, props('tune-batch-size').value,
    props('tune-max-workers').disabled, data('tune-workspace-selection')?.mode,
  ], sync);
  for (const input of [workers, batch]) {
    input.onchange = () => {
      const name = input === workers ? 'workers' : 'batch';
      const value = input.valueAsNumber;
      if (input.validity.valid && positive(value, 0)) {
        preference[name] = value;
        remember(key, preference);
        sync();
      }
      input.value = String(preference[name]);
    };
    input.onkeydown = (event) => {
      if (event.key === 'Enter') input.blur();
    };
  }
  return (gpu: boolean) => {
    const next = gpu ? 'compute.gpu' : 'compute.cpu';
    if (key === next) return;
    key = next;
    const stored = saved(key, {});
    preference = {
      workers: positive(stored?.workers, gpu ? 1 : positive(cpuWorkers, 1)),
      batch: positive(stored?.batch, gpu ? 4096 : 8),
    };
    workers.value = String(preference.workers);
    batch.value = String(preference.batch);
    workerHelp.textContent = 'Workers run separate tasks at the same time. More workers use more memory. ' +
      (local
        ? gpu ? 'GPU default is 1 worker to avoid competing for device memory.'
              : 'CPU default is ' + cpuWorkers + ' workers, based on physical cores minus two.'
        : 'On Carson, Run uses one worker and Tune allows up to four.');
    batchHelp.textContent = 'The number of columns to process together in one task. Larger batches use more memory. ' +
      (gpu ? 'GPU default is 4096.' : 'CPU default is 8.') +
      (local ? ' Smaller jobs can use fewer columns.' : ' Carson limits batches to 64.');
    sync();
  };
}
