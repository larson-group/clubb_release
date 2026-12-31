// Restore the workspace when the URL has no valid tab. Give explicit links
// precedence, and let Back and Forward select tabs without reloading Dash.
import { props, set, val, watch } from './core';

export function initTabLinks() {
  const id = 'dashboard-tabs';
  const available = new Set(
    props(id).children.filter((t: any) => !t.props.disabled).map((t: any) => t.props.value),
  );
  const restore = () => {
    const url = new URL(location.href);
    const tab = url.searchParams.get('tab');
    if (tab && available.has(tab)) {
      if (tab !== val(id)) set(id, tab);
    } else {
      url.searchParams.set('tab', val(id));
      url.searchParams.delete('case');
      history.replaceState(history.state, '', url);
    }
  };
  restore();
  window.addEventListener('popstate', restore);
  watch(id, (tab: string) => {
    const url = new URL(location.href);
    if (!available.has(tab) || url.searchParams.get('tab') === tab) return;
    url.searchParams.set('tab', tab);
    url.searchParams.delete('case');
    history.pushState(null, '', url);
  });
}
