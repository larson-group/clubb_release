// Bridge Dash component state, static catalogs and the session-scoped dashboard service.

import { warn } from './warnings';
// The entry page can also be served at the parent URL of the static bundle.
const script = new URL((document.currentScript as HTMLScriptElement).src);
const version = script.search;
export const local = document.currentScript!.hasAttribute('data-local');
export const w = window as any,
  studio = new URL('../api', script).pathname + '?studio',
  prefix = new URL('.', script).pathname;
export type Id = string | Record<string, any>;
export const props = (id: Id) => {
  try {
    return w.dash_component_api.getLayout(id)?.props || {};
  } catch {
    return {};
  }
};
export const val = (id: Id) => props(id).value,
  data = (id: Id) => props(id).data;
export const put = (id: Id, patch: any) => {
  if (props(id).id) w.dash_clientside.set_props(id, patch);
};
export const show = (id: Id, children: any) => put(id, { children });
export const set = (id: Id, value: any) => put(id, { value }),
  save = (id: Id, x: any) => put(id, { data: x });
export const el = (type: string, children: any, props: any = {}) => ({
  type,
  namespace: 'dash_html_components',
  props: { ...props, children },
});
export function walk(node: any, visit: (p: any, n: any) => void) {
  if (Array.isArray(node)) node.forEach((c) => walk(c, visit));
  else if (node?.props) {
    visit(node.props, node);
    walk(node.props.children, visit);
  }
}
export function group(parent: Id, type: string) {
  const nodes: any[] = [];
  walk(props(parent).children, (p) => {
    if (p.id?.type === type) nodes.push(p);
  });
  return nodes;
}
const files = new Map<string, Promise<any>>();
export async function json(file: string) {
  if (!files.has(file))
    files.set(
      file,
      fetch(prefix + file + '.json' + version)
        .then((r) => {
          if (!r.ok) throw Error('Could not load ' + file);
          return r.json();
        })
        .catch((error) => {
          files.delete(file);
          throw error;
        }),
    );
  return files.get(file)!;
}
export async function api(action: string, args: any = {}, signal?: AbortSignal) {
  const r = await fetch(studio, {
    method: 'POST',
    credentials: 'same-origin',
    signal,
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ action, ...args }),
  });
  const o = await r
    .json()
    .catch(() => ({ error: 'Server unavailable. Check the connection and retry.' }));
  if (!r.ok || (o?.error && !o.id)) throw Error(o.error || 'Unable to process this choice.');
  return o;
}
export const session = local
  ? Promise.resolve({} as any)
  : api('start').catch((e) => ({ error: e.message }));
export const saved = (key: string, fallback: any) => {
  try {
    return JSON.parse(localStorage.getItem('clubb.hosted.' + key) ?? 'null') ?? fallback;
  } catch {
    return fallback;
  }
};
export const remember = (key: string, v: any) =>
  localStorage.setItem('clubb.hosted.' + key, JSON.stringify(v));
const actions = new Map<string, Function[]>();
export function click(id: string, fn: Function) {
  actions.set(id, [...(actions.get(id) || []), fn]);
}
export function fail(e: any) {
  warn('dashboard', { severity: 'error', title: 'Dashboard request failed', message: e.message || String(e) });
  console.error(e);
}
const invoke = (fn: Function, ...args: any[]) => {
  try {
    Promise.resolve(fn(...args)).catch(fail);
  } catch (e) {
    fail(e);
  }
};
type Watch = { get: Function; fn: Function; last: any };
const watches: Watch[] = [];
export function observe(get: Function, fn: Function, init = false) {
  watches.push({ get, fn, last: init ? undefined : JSON.stringify(get()) });
}
export function watch(id: Id, fn: Function, prop = 'value', init = false) {
  observe(() => props(id)[prop], fn, init);
}
export function debounce(fn: Function, ms: number) {
  let t: number;
  return (...a: any[]) => {
    clearTimeout(t);
    t = window.setTimeout(() => invoke(fn, ...a), ms);
  };
}
let pending = false;
function schedule() {
  if (!pending) {
    pending = true;
    requestAnimationFrame(() => {
      pending = false;
      for (const event of watches) {
        const v = event.get(),
          s = JSON.stringify(v);
        if (s !== event.last) {
          event.last = s;
          invoke(event.fn, v);
        }
      }
    });
  }
}
export function launch(setup: Function) {
  // Dash asks for two fixed routes at startup. Map only those requests to
  // the versioned static files, then give the page its original fetch back.
  const initial = new Map([
    [prefix + '_dash-layout', 'layout.json'],
    [prefix + '_dash-dependencies', 'events.json'],
  ]);
  const original = window.fetch;
  const native = original.bind(window);
  const bootstrap: typeof fetch = (req, init) => {
    const url = new URL(req instanceof Request ? req.url : req, location.href);
    if (url.origin === location.origin && initial.has(url.pathname)) {
      const file = initial.get(url.pathname)!;
      initial.delete(url.pathname);
      if (!initial.size && window.fetch === bootstrap) window.fetch = original;
      return native(prefix + file + version, init);
    }
    return native(req, init);
  };
  if (!local) window.fetch = bootstrap;
  new w.DashRenderer();
  const timer = setInterval(async () => {
    if (!document.getElementById('dashboard-tabs') || !props('dashboard-tabs').id) return;
    clearInterval(timer);
    document.addEventListener('click', (e) => {
      const node = (e.target as Element)?.closest('button[id],a[id],[role=button][id]');
      if (!node) return;
      const id = node.id.startsWith('{') ? JSON.parse(node.id) : node.id;
      for (const fn of actions.get(id.type || id) || []) invoke(fn, id, e);
    });
    w.dash_stores[0].subscribe(schedule);
    try {
      await setup();
      schedule();
    } catch (e) {
      fail(e);
    }
  }, 25);
}
