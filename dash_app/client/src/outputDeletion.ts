// Ask the local server for the real contents. A browser nickname or a
// previously expanded list of cases cannot identify what is on disk now.
export async function confirmOutputDeletion(path: string, deleted: () => void) {
  const dialog = document.createElement('dialog');
  dialog.id = 'delete-output';
  dialog.setAttribute('aria-labelledby', 'delete-output-title');
  dialog.innerHTML = `
    <h2 id="delete-output-title">Delete output folder?</h2>
    <p role="status">Checking the folder…</p>
    <ul hidden></ul>
    <footer><button autofocus>Cancel</button><button disabled>Delete permanently</button></footer>`;
  document.body.append(dialog);
  const status = dialog.querySelector('p')!;
  const files = dialog.querySelector('ul')!;
  const [cancel, confirm] = Array.from(dialog.querySelectorAll('button'));
  cancel.onclick = () => dialog.close();
  dialog.onclose = () => dialog.remove();
  dialog.oncancel = (e) => { if (cancel.disabled) e.preventDefault(); };
  dialog.showModal();

  async function request(confirmation?: string) {
    const response = await fetch('/_clubb-outputs/delete', {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ path, confirmation }),
    });
    const result = await response.json();
    if (!response.ok) throw Error(result.error || 'Unable to remove this folder.');
    return result;
  }
  function failure(error: unknown) {
    status.textContent = (error as Error).message;
    files.hidden = confirm.hidden = true;
    cancel.disabled = false;
    cancel.textContent = 'Close';
  }
  try {
    const preview = await request();
    if (!dialog.open) return;
    dialog.querySelector('h2')!.textContent = 'Delete ' + preview.label + '?';
    const size = (preview.bytes / 1024 ** 2).toLocaleString(undefined, { maximumFractionDigits: 1 });
    status.textContent = 'This permanently deletes ' + preview.files.length + ' files (' + size + ' MiB) for ' +
      preview.cases.join(', ') + ' from disk. This cannot be undone.';
    for (const filename of preview.files) {
      const item = document.createElement('li');
      item.textContent = filename;
      files.append(item);
    }
    files.hidden = false;
    confirm.disabled = false;
    confirm.onclick = async () => {
      cancel.disabled = confirm.disabled = true;
      try {
        await request(preview.confirmation);
        dialog.close();
        deleted();
      } catch (error) { failure(error); }
    };
  } catch (error) { failure(error); }
}
