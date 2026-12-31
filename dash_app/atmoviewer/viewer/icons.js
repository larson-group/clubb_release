const paths={
  scatter:'M3 3v18h18M7 15h.1M10 17h.1M10 10h.1M14 12h.1M17 6h.1M20 9h.1M15 16h.1',
  chart:'M3 3v18h18M6 16l4-7 4 4 6-9',
  grip:'M9 5h.1M15 5h.1M9 12h.1M15 12h.1M9 19h.1M15 19h.1',
  layout:'M3 4h18v16H3zM13 4v16M16.5 8h1.5m-1.5 4h1.5m-1.5 4h1.5',
  download:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',
  layers:'M3 7 12 3 21 7 12 11zM3 12 12 16 21 12M3 17 12 21 21 17',
  database:'M4 6a8 3 0 1 0 16 0a8 3 0 1 0-16 0M4 6v12a8 3 0 0 0 16 0V6M4 12a8 3 0 0 0 16 0',
  chevron:'M6 9l6 6 6-6',
  folder:'M3 18V5a1 1 0 0 1 1-1h5l2 3h8a1 1 0 0 1 1 1v2M3 19l3-8h16l-3 8z',
  help:'M22 12a10 10 0 1 1-20 0a10 10 0 1 1 20 0M9 9a3 3 0 1 1 5 2.2Q12 12 12 14m0 3v.1',
  sun:'M12 2v2M12 20v2M2 12h2M20 12h2M5 5l1.5 1.5M17.5 17.5L19 19M5 19l1.5-1.5M17.5 6.5L19 5M17 12a5 5 0 1 1-10 0a5 5 0 0 1 10 0',
  zoom:'M16 16l4 4M17 10a7 7 0 1 1-14 0a7 7 0 1 1 14 0',
  plus:'M5 12h14M12 5v14',minus:'M5 12h14',x:'M6 6l12 12M6 18 18 6',
  fit:'M4 9V4h5M15 4h5v5M20 15v5h-5M9 20H4v-5M8.5 12a3.5 3.5 0 1 1 7 0a3.5 3.5 0 1 1-7 0',
  expand:'M4 9V4h5M15 4h5v5M20 15v5h-5M9 20H4v-5',
  shrink:'M9 4v5H4M20 9h-5V4M15 20v-5h5M4 15h5v5',
  orbit:'M4 10C-1 13 3 17 12 17S25 12 19 10M5 14l-2-4 4-1M6 15a7 7 0 1 1 12 0M7 17a7 7 0 0 0 10 0',
  wheel:'M5 10a7 7 0 0 1 14 0v4a7 7 0 0 1-14 0zM12 7v4',
  move:'M12 2v20M2 12h20M9 5l3-3 3 3M19 9l3 3-3 3M9 19l3 3 3-3M5 9l-3 3 3 3',
  sliders:'M3 5h4m4 0h10M3 12h11m4 0h3M3 19h4m4 0h10M7 3h4v4H7zM14 10h4v4h-4zM7 17h4v4H7z',
  restore:'M4 5v5h5M4 10a8 8 0 1 1 1.5 7',
  box:'M12 2 3 7v10l9 5 9-5V7zM3 7l9 5 9-5M12 12v10',
  unlock:'M5 10h14v11H5zM8 10V7a4 4 0 1 1 8 0M12 14v3',
  lock:'M5 10h14v11H5zM8 10V7a4 4 0 1 1 8 0v3M12 14v3',
  play:'M7 4l12 8-12 8z',pause:'M6 4h4v16H6zM14 4h4v16h-4z',
  next:'M5 5l10 7L5 19zM18 5h1v14h-1z',prev:'M19 5 9 12l10 7zM5 5h1v14H5z',
  check:'M5 12l4 4L19 6',
  eye:'M2 12Q12-4 22 12Q12 28 2 12ZM9 12a3 3 0 1 1 6 0a3 3 0 1 1-6 0'
};
export function icon(name) {
  const svg=document.createElementNS('http://www.w3.org/2000/svg','svg');
  const path=document.createElementNS(svg.namespaceURI,'path');
  svg.setAttribute('viewBox','0 0 24 24');
  svg.setAttribute('fill',['play','pause','prev','next'].includes(name)?'currentColor':'none');
  svg.setAttribute('aria-hidden','true');
  svg.setAttribute('stroke','currentColor');
  svg.setAttribute('stroke-width','1.7');
  svg.setAttribute('stroke-linecap','round');
  svg.setAttribute('stroke-linejoin','round');
  path.setAttribute('d',paths[name]); svg.append(path);
  return svg;
}
document.querySelectorAll('[data-icon]').forEach(el=>el.replaceWith(icon(el.dataset.icon)));
