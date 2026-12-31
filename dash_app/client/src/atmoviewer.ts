// Dash replaces the selected tab's children on navigation. Mount the frame
// beside Tabs once, so its camera, playback position and open files survive.
import { local, prefix, watch } from './core';
import { setScene } from './compare';

export function initAtmoViewer() {
  let frame: HTMLIFrameElement;
  watch('dashboard-tabs', (tab: string) => {
    if (tab !== 'atmoviewer' || frame) return;
    const tabs = document.getElementById('dashboard-tabs-parent')!;
    frame = document.createElement('iframe');
    frame.id = 'atmoviewer-frame';
    frame.title = 'AtmoViewer · Interactive 3D LES';
    frame.referrerPolicy = 'no-referrer';
    frame.allowFullscreen = true;
    frame.addEventListener('atmo-scene', (event: CustomEvent) => setScene(frame, event.detail));
    const url = new URL(local ? '/atmoviewer/' : prefix + 'atmoviewer/index.html', location.href);
    const run = new URL(location.href).searchParams.get('case');
    if (run && /^[a-z0-9-]{1,64}$/.test(run)) url.searchParams.set('case', run);
    frame.src = local ? url.pathname + url.search : url.href;
    tabs.after(frame);

    new ResizeObserver(() => {
      if (!frame.offsetWidth) return;
      const top = frame.getBoundingClientRect().top + window.scrollY;
      frame.style.height = 'calc(100dvh - ' + top + 'px)';
    }).observe(frame);
  }, 'value', true);
}
