// Provide the sidebar, mobile navigation and compute dialog markup used by the target picker.

const shapes: Record<string, string> = {
  folders: 'M3 6h7l2 2h9v12H3zM5 3h6l2 2h6',
  more: 'M5 12h.3M12 12h.3M19 12h.3',
  grip: 'M9 5h.2M15 5h.2M9 12h.2M15 12h.2M9 19h.2M15 19h.2',
  down: 'm6 9 6 6 6-6',
  check: 'm5 12 4 4L19 6',
  refresh: 'M20 10a8 8 0 1 0-2 8M20 4v6h-6',
  search: 'M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0Zm-2 5 6 6',
  plus: 'M5 12h14M12 5v14',
  tools: 'M3 6h5m4 0h9M3 12h10m4 0h4M3 18h2m4 0h12M8 4v4h4V4zM13 10v4h4v-4zM5 16v4h4v-4z',
  chip: 'M5 5h14v14H5z M9 9h6v6H9z M9 2v3m6-3v3M9 19v3m6-3v3M2 9h3m-3 6h3m14-6h3m-3 6h3',
  auto: 'M4 6h3c4 0 6 12 10 12h3m-3-3 3 3-3 3M4 18h3c1 0 2-1 3-3m4-6c1-2 2-3 3-3h3m-3-3 3 3-3 3',
  pin: 'm8 4 9 0-1 7 4 4H5l4-4zM12 15v6',
  Tutorial: 'm2 8 10-5 10 5-10 5zM6 11v6q6 5 12 0v-6M22 8v7',
  Compile: 'm8 6-6 6 6 6m8-12 6 6-6 6M14 4l-4 16',
  Run: 'M6 4 20 12 6 20Z',
  Profile: 'M2 13h5l3-9 4 16 3-7h5',
  Tune: 'M4 6h3m4 0h9M4 12h10m4 0h2M4 18h5m4 0h7M7 4v4h4V4zM14 10v4h4v-4zM9 16v4h4v-4z',
  Plots: 'M3 3v17h18M6 15l5-6 4 3 6-8',
  AtmoViewer: 'M12 2 3 7v10l9 5 9-5V7L12 2ZM3 7l9 5 9-5M12 12v10M7.5 4.5l9 5',
  Documents: 'M3 4q5-1 9 2 4-3 9-2v15q-5-1-9 2-4-3-9-2zM12 6v15',
  Misc: 'M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z',
  warning: 'M10.4 4a1.85 1.85 0 0 1 3.2 0l8 14a1.85 1.85 0 0 1-1.6 2.8H4A1.85 1.85 0 0 1 2.4 18ZM12 9v4.6M12 17v.1',
  lock: 'M5 10h14v11H5zM8 10V7a4 4 0 0 1 8 0v3',
  right: 'm9 6 6 6-6 6',
  left: 'M4 4h16v16H4zM10 4v16m6-11-3 3 3 3',
  x: 'M6 6l12 12M6 18 18 6',
  menu: 'M4 6h16M4 12h16M4 18h16',
};
export function icon(k: string) {
  return '<svg class="ico" viewBox="0 0 24 24" aria-hidden="true"><path d="' + shapes[k] + '"/></svg>';
}
export const markup = `<aside id="side">
<div id="rail-grip" role="separator" aria-controls="side" aria-orientation="vertical" aria-label="Resize sidebar" tabindex="0" title="Drag to resize sidebar. Double-click to reset."></div>
<div id="rail-top"><header><i data-i="chip"></i><b>Larson Compute</b><button class="square" id="fold" aria-label="Collapse sidebar" title="Collapse sidebar"><i data-i="left"></i></button></header>
<button id="smallTarget" aria-label="Compute settings" title="Compute settings"><i data-i="chip"></i></button>
<div id="hardware"><button id="target" aria-haspopup="dialog" aria-label="Choose hardware and runtime"></button>
<div id="usageKeys" class="meters"><span>Machine</span><span>CPU</span><span>Avail. RAM</span></div>
<div id="workers"></div><div id="choices"></div></div>
<nav id="nav" aria-label="Dashboard tabs"></nav></div>
<button class="workspace-menu" title="Workspace and theme" aria-label="Workspace and theme"><i data-i="menu"></i><span>Workspace</span></button><footer><span id="feed"></span><button id="fleet-refresh" title="Refresh machines">Refresh</button></footer>
</aside>
<div id="mobilebar"><button id="burger" aria-controls="side" aria-expanded="false"><i data-i="menu"></i><span id="mobilePage">Run</span></button><button id="phoneTarget"></button><button class="workspace-menu" title="Workspace and theme" aria-label="Workspace and theme"><i data-i="tools"></i></button></div>


<dialog id="picker" aria-label="Compute settings"><header><i data-i="chip"></i><b>Compute settings</b><button id="close" class="square" aria-label="Close"><i data-i="x"></i></button></header><div class="content">
<div class="compute-limits">
<div><label for="compute-workers">Workers</label><button type="button" class="limit-info" aria-label="About workers" aria-expanded="false" aria-controls="workers-help">i</button>
<input id="compute-workers" type="number" inputmode="numeric" min="1" step="1" required aria-describedby="workers-help"></div>
<div><label for="compute-batch">Preferred batch size</label><button type="button" class="limit-info" aria-label="About batch size" aria-expanded="false" aria-controls="batch-help">i</button>
<input id="compute-batch" type="number" inputmode="numeric" min="1" step="1" required aria-describedby="batch-help"></div>
<div id="workers-help" class="limit-card" hidden></div>
<div id="batch-help" class="limit-card" hidden></div></div>
<div id="inside"></div></div><footer><small><span id="feed-detail"></span></small><button id="picker-compile"><i data-i="Compile"></i>Compile</button><button id="done">Done</button></footer></dialog>
`;
