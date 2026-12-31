import {icon} from './icons.js';
import {VolumeView} from './renderer.js';
import {identifyDataset} from './comparison.js';
import {connectDashboard} from './dashboard.js';
import {ProfilePanel} from './profiles.js';
import {JointPanel} from './joint.js';

const $=id=>document.getElementById(id);
const labels={W:'Vertical velocity',RC:'Cloud water',RT:'Total water',THL:'Liquid water θ',CHI:'Extended liquid water',
  RR:'Rain water',RI:'Cloud ice',RS:'Snow',RG:'Graupel'};
const detail={W:'Vertical velocity',RC:'Cloud water mixing ratio',RT:'Total water mixing ratio',
  THL:'Liquid water potential temperature',CHI:'Extended liquid water mixing ratio'};
const names=[...Object.keys(labels),'winterp','w','qc','qv','th','qr','uinterp','vinterp','u','v'];
const isVertical=f=>['W','w','winterp'].includes(f.id);
const isCloud=f=>['RC','qc'].includes(f.id);
const cm1Labels={w:'Vertical velocity',winterp:'Vertical velocity',qc:'Cloud water',qv:'Water vapor',
  th:'Potential temperature',qr:'Rain water',u:'Eastward wind',v:'Northward wind',
  uinterp:'Eastward wind',vinterp:'Northward wind',prs:'Pressure',dbz:'Radar reflectivity'};
const diverging=[[0,'#c1f7ff'],[.17,'#44cfff'],[.32,'#2485ff'],[.43,'#25467f'],[.5,'#273245'],
  [.57,'#80394c'],[.68,'#fa5146'],[.83,'#ff973c'],[1,'#fff1aa']];
const clouds=[[0,'#253d62'],[.1,'#779dd1'],[.38,'#bddfff'],[.72,'#e5f5ff'],[1,'#ffffff']];
const scalar=[[0,'#222553'],[.25,'#6147a6'],[.5,'#2386ad'],[.74,'#35c5ac'],[1,'#ffed9b']];
const getLabel=f=>Object.hasOwn(labels,f.id)?labels[f.id]:
  meta?.format.startsWith('CM1') && Object.hasOwn(cm1Labels,f.id)?cm1Labels[f.id]:f.label||f.id;
const number=(v,digits=3)=>Math.abs(v)<1e-10?'0':String(Number(v.toPrecision(digits))).replace('-','−');
const formattedTime=t=>{
  if(t===null) return '—';
  const s=Math.round(Math.abs(t));
  return (t<0?'−':'')+[Math.floor(s/3600),Math.floor(s/60)%60,s%60]
    .map(x=>String(x).padStart(2,'0')).join(':');
};
function error(message) {
  $('error').firstElementChild.textContent=message;
  $('error').hidden=!message;
}
$('dismiss').onclick=()=>error('');

let view, active, opening, meta, field, currentIndex=0;
const profiles=new ProfilePanel((height,k)=>{
  view?.markHeight(height);
  joint.hover(k);
});
const joint=new JointPanel((k,height)=>{
  view?.markSlice(height);
  profiles.markSlice(k);
});
profiles.refresh=()=>requestFrame(currentIndex);
profiles.selectSlice=k=>{if(!joint.options.locked) joint.setLevel(k);};
let playing=false, timer, wait, token=0, busy=false, style, stats, lastRequest=0;
const preferences=new Map(), scales=new Map();
const multiplier=f=>/^kg\s*(?:\/\s*kg|kg\^?-1)$/i.test(f.unit)?1000:1;
const displayUnit=f=>multiplier(f)===1000?'g/kg':f.unit;
const key=()=>JSON.stringify([field.id,$('anomaly').checked]);
function adjustSlider(input) {
  const pct=(input.valueAsNumber-Number(input.min))/(Number(input.max)-Number(input.min)||1);
  input.style.setProperty('--pct',pct*100+'%');
}
function controlValues() {
  const opacity=$('opacity').valueAsNumber/100, stretch=$('stretch').valueAsNumber;
  const cutoff=$('cutoff').valueAsNumber/100;
  $('opacityVal').textContent=Math.round(opacity*100)+'%';
  $('stretchVal').textContent=stretch.toFixed(1)+'×';
  $('cutVal').textContent=number(100*cutoff)+'%';
  for(const id of ['opacity','stretch','cutoff']) adjustSlider($(id));
  if(!style || !stats) return;
  Object.assign(style,{opacity,stretch,cutoff,box:$('box').checked,grid:$('grid').checked});
  const [nx,ny,nz]=meta.grid.shape;
  const auto=Math.max(1,2**Math.round(Math.log2(Math.max(nx,ny,nz)/11)));
  const spacing=$('gridStep');
  spacing.options[0].textContent='Auto · '+auto;
  for(const option of spacing.options){
    const step=+option.value;
    if(!step) continue;
    const [a,b,c]=[nx,ny,nz].map(n=>Math.ceil(n/step)+1);
    option.disabled=a*b+b*c+c*a>300000;
  }
  if(spacing.selectedOptions[0].disabled) spacing.value='0';
  $('gridSpacing').hidden=!$('volumeGrid').checked;
  style.lattice=$('volumeGrid').checked?(+spacing.value||auto):0;
  const [low,high]=style.bounds;
  const limit=style.bipolar?cutoff*high:low+cutoff*(high-low);
  $('cutVal').textContent=number(limit*multiplier(field))+' '+displayUnit(field);
  $('cutName').textContent=style.bipolar?'Magnitude threshold':'Threshold';
  $('cutoff').setAttribute('aria-valuetext',$('cutVal').textContent);
  preferences.set(key(),{opacity,cutoff});
  const zero=stats && stats.min===0 && stats.max===0;
  const blank=stats && (style.bipolar?Math.max(-stats.min,stats.max):stats.max)<=limit;
  $('notice').hidden=!zero&&!blank&&opacity!==0;
  $('notice').textContent=!stats.valid?'No finite '+field.id+' values in this frame.':
    zero?($('anomaly').checked?'No layer anomalies in this frame.':isCloud(field)?'No cloud water in this frame.':'All values are zero in this frame.'):
    opacity===0?'Opacity is zero.':'No values above this threshold.';
}

function scaleFor(s) {
  const anomaly=$('anomaly').checked;
  const bipolar=anomaly||isVertical(field)||(s.min<0&&s.max>0);
  const cloud=!anomaly && isCloud(field);
  let bounds;
  if(bipolar) {
    const q=s.p999||Math.max(-s.min,s.max)||1;
    const half=Number(q.toPrecision(1))||q;
    bounds=[-half,half];
  } else if(cloud) bounds=[0,s.p999||s.max||.001];
  else bounds=s.min===s.max?[s.min-Math.max(.01,Math.abs(s.min)*.01),s.max]:[s.min,s.max];
  return {bounds,bipolar,cloud,stops:bipolar?diverging:cloud?clouds:scalar};
}
function setLegend() {
  const [lo,hi]=style.bounds;
  $('legendTitle').textContent=$('anomaly').checked?field.id+' anomaly':getLabel(field);
  $('unit').textContent=displayUnit(field);
  const locked=scales.has(key());
  $('colorLock').setAttribute('aria-pressed',locked);
  $('colorLock').title=locked?'Use automatic color bounds for each frame':'Lock this color range across frames';
  $('colorLock').replaceChildren(icon(locked?'lock':'unlock'),locked?'Locked':'Auto');
  $('ramp').style.background='linear-gradient(to right,'+style.stops.map(([p,c])=>c+' '+100*p+'%').join(',')+')';
  $('ticks').replaceChildren();
  for(let i=0;i<=4;i++) {
    const span=document.createElement('span'), value=(lo+(hi-lo)*i/4)*multiplier(field);
    span.textContent=(style.bipolar&&i>2?'+':'')+number(value,3);
    span.style.left=i*25+'%';
    $('ticks').append(span);
  }
  $('fieldName').textContent=(field.id==='THL'?detail.THL:getLabel(field))+($('anomaly').checked?' anomaly':'');
  const missing=meta.grid.shape.reduce((a,b)=>a*b)-stats.valid;
  $('resolution').textContent=meta.grid.shape.join(' × ')+' cells'+(field.centered?' · '+field.centered+' faces averaged':'')+(missing?' · '+missing.toLocaleString()+' missing':'');
  const g=meta.grid;
  $('sourceInfo').textContent=meta.format+' · '+meta.files+' file'+(meta.files===1?'':'s')+
    ' · '+g.shape.join(' × ')+' cells. '+(g.heights?'Horizontal spacing is '+g.spacing.slice(0,2).map(d=>number(d,5)).join(' × ')+' m. The '+g.heights.length+' vertical levels follow their recorded heights. ':g.unit==='m'?'Spacing is '+g.spacing.map(d=>number(d,5)).join(' × ')+' m. ':'Physical spacing unknown. ')+
    (meta.clock==='simulation'?'Time is elapsed simulation time. ':meta.clock==='index'?'Frames are ordered by filename. ':'Time is relative to the first record. ')+
    (field.centered?'Cell centers use the average of adjacent '+field.centered+' faces. ':'')+
    (detail[field.id]||field.label||field.id)+' ('+field.id+'). Automatic bounds follow each frame. Signed fields and cloud water use the 99.9th percentile of magnitude as a guide. Values beyond the legend saturate. A locked range applies to this field and mode only.';
}
function resetStyle() {
  $('opacity').value=isCloud(field)?86:70;
  $('cutoff').value=isCloud(field)?2:isVertical(field)?19:$('anomaly').checked?9:32;
}
function changeField(f,modeChange=false) {
  clearTimeout(timer);
  field=f;
  if(!modeChange) $('anomaly').checked=['RT','THL','CHI','th','qv'].includes(f.id);
  $('notice').hidden=true;
  for(const b of $('fieldList').children) b.setAttribute('aria-pressed',b.dataset.id===field.id);
  resetStyle();
  const previous=preferences.get(key());
  if(previous) {
    $('opacity').value=previous.opacity*100;
    $('cutoff').value=previous.cutoff*100;
  }
  requestFrame(currentIndex);
}
function drawFields() {
  $('fieldList').replaceChildren();
  $('count').textContent=meta.fields.length;
  $('filterFields').hidden=meta.fields.length<=8;
  $('filterFields').value='';
  $('fieldList').classList.toggle('many',meta.fields.length>8);
  const rank=f=>names.includes(f.id)?names.indexOf(f.id):100;
  for(const f of [...meta.fields].sort((a,b)=>rank(a)-rank(b))) {
    const b=document.createElement('button'), code=document.createElement('span');
    b.dataset.id=f.id;
    code.className='code'; code.textContent=f.id;
    b.append(code,document.createTextNode(getLabel(f)),icon('eye'));
    b.title=(detail[f.id]||f.label||f.id)+(f.centered?' · Averaged from '+f.centered+' faces':'');
    b.onclick=()=>{ if(f!==field) changeField(f); panel(false); };
    $('fieldList').append(b);
  }
}
$('filterFields').oninput=()=>{
  const q=$('filterFields').value.toLowerCase().trim();
  let count=0;
  for(const b of $('fieldList').children) {
    b.hidden=!(b.textContent+' '+b.title).toLowerCase().includes(q);
    if(!b.hidden) count++;
  }
  $('count').textContent=q?count+' / '+meta.fields.length:meta.fields.length;
  $('fieldList').scrollTop=0;
};
function updateTime(i) {
  $('timeline').value=i;
  adjustSlider($('timeline'));
  $('time').textContent=formattedTime(meta.times[i]);
  $('time').title=meta.clock==='simulation'?'Simulation time (hh:mm:ss)':'Elapsed from first frame (hh:mm:ss)';
  $('frameNumber').textContent=(i+1)+' / '+meta.times.length;
  $('timeline').setAttribute('aria-valuetext',$('frameNumber').textContent+', '+$('time').textContent);
}
function showLoading(text) {
  $('loading').lastElementChild.textContent=text;
  $('loading').hidden=false;
}
function requestFrame(index) {
  if(!meta||opening) return;
  currentIndex=index;
  error('');
  clearTimeout(timer);
  // A scrubbed frame gets a full display interval even on a slow read.
  lastRequest=scrub===null?performance.now():null;
  busy=true;
  clearTimeout(wait);
  wait=setTimeout(()=>showLoading((playing?'Buffering ':'Loading ')+field.id+' · '+formattedTime(meta.times[index])),420);
  active.postMessage({type:'read',id:field.id,anomaly:$('anomaly').checked,index,
    plots:profiles.pendingPlots(index),playing:playing&&scrub===null,token:++token});
  joint.prime(index);
}
async function receive({data}) {
  if(data.type==='layer') {joint.accept(data);return;}
  if(data.token!==token) return;
  const scene={index:currentIndex,id:field.id,data:data.data,anomaly:$('anomaly').checked};
  if(data.type!=='error' && joint.visible) {
    await joint.prepare(scene);
    if(data.token!==token) return;
  }
  clearTimeout(wait); busy=false;
  $('loading').hidden=true;
  if(data.type==='error') { readFailed(data.message); return; }
  try {
    stats=data.stats;
    style=scales.get(key())||scaleFor(stats);

    controlValues();
    view.setVolume(data.data,meta.grid,style);
    updateTime(currentIndex); setLegend();
    profiles.frame(currentIndex,$('time').textContent,data.profiles);
    joint.present({...scene,time:$('time').textContent,style,unit:displayUnit(field),factor:multiplier(field)});
    document.querySelector('.caption').hidden=false;
    document.querySelector('.legend').hidden=!stats.valid || (stats.min===0 && stats.max===0);
    $('volume').style.visibility='';
    $('empty').hidden=true;
    lastRequest??=performance.now();
    if(playing) schedule();
  } catch(e) { readFailed(e.message); }
}
function readFailed(message) {
  pause(); error(message); stats=null;style=null;
  profiles.frame(null,'');joint.fail();
  $('volume').style.visibility='hidden';
  document.querySelector('.caption').hidden=true;
  document.querySelector('.legend').hidden=true;
  $('notice').hidden=true;
}
function setEnabled(value) {
  for(const el of document.querySelectorAll('aside input, #gridStep, aside #defaults, #fieldList button, #zoomIn, #zoomOut, #reset'))
    el.disabled=!value;
  for(const el of document.querySelectorAll('footer button,footer input,footer select'))
    el.disabled=!value||meta.times.length<2;
}
function open(files,example=null) {
  const run=example?.steps?{...example}:null;
  if(!(run?.steps.length||files?.length)) return;
  try { view??=new VolumeView($('scene'),error); }
  catch(e) {error(e.message);$('empty').hidden=false;return;}
  pause(); error(''); panel(false); menu(false);
  clearTimeout(wait); token++; busy=false;
  opening?.terminate();
  showLoading(run?'Opening '+run.label+'…':'Reading '+files.length+' file'+(files.length===1?'':'s')+'…');
  setEnabled(false); $('empty').hidden=true;
  const w=opening=new Worker('./worker.js',{type:'module'});
  function failed(message) {
    w.terminate(); opening=null;
    $('loading').hidden=true; $('empty').hidden=!!meta;
    if(meta) controlValues();
    error(message); setEnabled(!!meta);
  }
  w.onerror=e=>failed(e.message||'The file reader could not start.');
  w.onmessage=({data})=>{
    if(data.type==='progress') return showLoading('Reading headers · '+data.n+' / '+data.total);
    if(data.type==='error') return failed(data.message);
    const m=data.meta;
    if(m.grid.shape.some(n=>n>view.maxSize)) return failed('This grid exceeds the GPU limit of '+view.maxSize+' cells per axis.');
    active?.terminate();
    active=w; opening=null; meta=m;
    let dataset;
    try {dataset=identifyDataset(catalog,run,meta);}
    catch(e) {run.mappingError=e.message;}
    if(dataset && !run.profiles && meta.fields.some(f=>f.id==='W' && f.unit.trim()==='m/s'))
      run.profiles={derived:true};
    profiles.open(run,meta,dataset);
    announceScene();
    joint.open(run,meta,active);
    active.onmessage=receive;
    active.onerror=e=>{readFailed(e.message);$('loading').hidden=true;busy=false;};
    preferences.clear(); scales.clear(); stats=null; style=null;
    $('caseName').textContent=example?.label||meta.caseName||(files.length===1?meta.name:files.length+' local files');
    $('caseButton').title='Choose case · '+meta.name+' · '+meta.format;
    $('exampleTag').hidden=!!run||!example;
    if(run || new URL(location.href).searchParams.has('case')) {
      const url=new URL(location.href);
      if(example) url.searchParams.set('case',run?.id||example.label);
      else url.searchParams.delete('case');
      history.replaceState(null,'',url);
    }
    $('timeline').max=meta.times.length-1;
    $('stretch').value=1;
    currentIndex=example?.start||0;
    updateTime(currentIndex);
    $('volume').style.visibility='hidden';
    document.querySelector('.legend').hidden=true;
    document.querySelector('.caption').hidden=true;
    for(const b of $('examples').children) b.setAttribute('aria-pressed',b.dataset.label===example?.label);
    drawFields(); setEnabled(true);
    view.reset();
    changeField(meta.fields.find(isCloud)||meta.fields.find(f=>f.id==='winterp')||meta.fields.find(isVertical)||meta.fields[0]);
  };
  w.postMessage({type:'open',files,example:!!example,run});
}

function pause() {
  scrub=null;
  clearTimeout(timer);
  if(playing) active?.postMessage({type:'pause'});
  playing=false;
  view?.setPlaying(false);
  $('play').replaceChildren(icon('play')); $('play').title='Play (Space)';$('play').setAttribute('aria-label','Play');
}
function advance(step) {
  if(!meta || meta.times.length<2) return;
  const count=meta.times.length;
  requestFrame((currentIndex+step+count)%count);
}
function schedule() {
  clearTimeout(timer);
  if(scrub!==null) return;
  timer=setTimeout(()=>advance(1),Math.max(0,1000/Number($('fps').value)-(performance.now()-lastRequest)));
}
$('play').onclick=()=>{
  if(playing) return pause();
  playing=true;
  view.setPlaying(true);
  $('play').replaceChildren(icon('pause'));$('play').title='Pause (Space)';$('play').setAttribute('aria-label','Pause');
  if(!busy && scrub===null) advance(1);
};
$('prev').onclick=()=>{ pause();advance(-1); };
$('next').onclick=()=>{ pause();advance(1); };
// Hold automatic advancement while the user owns the timeline. Keep play
// intent separate so an explicit pause, dataset change or error always wins.
const timeline=$('timeline');
let scrub=null;
function beginScrub(source) {
  if(scrub!==null || timeline.disabled) return;
  scrub=source;
  clearTimeout(timer);
  if(!playing) return;
  // A pending playback frame must not move the thumb after it is grabbed.
  if(busy && currentIndex!==timeline.valueAsNumber) requestFrame(timeline.valueAsNumber);
  else active?.postMessage({type:'pause'});
}
function endScrub(source) {
  if(scrub===null || source!==scrub) return;
  scrub=null;
  // If the selected frame is still loading, receive() schedules the next tick.
  if(playing && !busy) {
    lastRequest=performance.now();
    schedule();
  }
}
timeline.onpointerdown=e=>{if(e.isPrimary && e.button===0) beginScrub(e.pointerId);};
for(const event of ['pointerup','pointercancel'])
  window.addEventListener(event,e=>endScrub(e.pointerId),true);
const seekKeys=['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','Home','End','PageUp','PageDown'];
timeline.onkeydown=e=>{if(seekKeys.includes(e.key)) beginScrub(e.key);};
timeline.onkeyup=e=>endScrub(e.key);
timeline.onblur=()=>{if(typeof scrub==='string') endScrub(scrub);};
window.addEventListener('blur',()=>endScrub(scrub));
timeline.oninput=()=>{
  adjustSlider(timeline);
  requestFrame(timeline.valueAsNumber);
};
$('fps').onchange=()=>{if(playing&&!busy) schedule();};
$('anomaly').onchange=()=>changeField(field,true);
for(const id of ['opacity','stretch','cutoff','grid','box','volumeGrid','gridStep']) {
  $(id).oninput=()=>{controlValues();view.request($(id).type==='range');};
}
$('colorLock').onclick=()=>{
  if(!stats||busy||opening) return;
  if(scales.has(key())) {
    scales.delete(key());
    Object.assign(style,scaleFor(stats));
  } else scales.set(key(),style);
  controlValues(); setLegend(); view.request();joint.draw();
};
$('defaults').onclick=()=>{
  if(!stats||busy||opening) return;
  resetStyle();$('stretch').value=1;scales.delete(key());
  Object.assign(style,scaleFor(stats));
  controlValues(); setLegend(); view.request();joint.draw();
};
$('landscape').onclick=()=>{
  if(!view) return;
  const enabled=!view.landscape;
  $('landscape').setAttribute('aria-pressed',enabled);
  $('scene').classList.toggle('daylight',enabled);
  view.setLandscape(enabled);
};
$('zoomIn').onclick=()=>view?.zoomBy(1.18);
$('zoomOut').onclick=()=>view?.zoomBy(1/1.18);
$('reset').onclick=()=>view?.reset();
$('expand').onclick=()=>{
  document.body.classList.toggle('expanded');
  syncControls();
};
$('restoreView').onclick=()=>$('expand').click();
let collapsed=false,drawer=false;
const compact=()=>innerWidth<=850||$('les').clientWidth<760;
function syncControls(){
  const expanded=document.body.classList.contains('expanded');
  const visible=!expanded && (compact()?drawer:!collapsed);
  $('inspector').hidden=!visible;
  $('showInspector').hidden=visible||expanded;
  $('restoreView').hidden=!expanded;
  $('showInspector').setAttribute('aria-expanded',visible);
  view?.request();
}
function panel(visible) {
  if(drawer===visible) return;
  drawer=visible;syncControls();
}
new ResizeObserver(syncControls).observe($('les'));
window.addEventListener('resize',syncControls);
function menu(visible) {
  $('cases').hidden=!visible;
  $('caseButton').setAttribute('aria-expanded',visible);
}
$('caseButton').onclick=()=>menu($('cases').hidden);
$('showInspector').onclick=()=>{
  if(compact()) drawer=true;else collapsed=false;
  syncControls();
};
$('closePanel').onclick=()=>{
  if(!compact()) collapsed=true;
  drawer=false;syncControls();$('showInspector').focus({preventScroll:true});
};
document.addEventListener('pointerdown',e=>{
  if(!e.target.closest('.dataset')) menu(false);
  if(!e.target.closest('aside,#showInspector')) panel(false);
});
$('help').onclick=()=>{pause();$('guide').showModal();};
$('closeHelp').onclick=()=>$('guide').close();
$('guide').onclick=e=>{if(e.target===$('guide')) {
  const r=$('guide').getBoundingClientRect();
  if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom) $('guide').close();
}};
document.addEventListener('keydown',e=>{
  if($('carson').open||$('guide').open||$('plotPicker').open||e.ctrlKey||e.metaKey||e.altKey) return;
  if(e.key==='Escape') {
    menu(false);panel(false);error('');
    if(document.body.classList.contains('expanded')) $('expand').click();
  }
  if(['SELECT','INPUT'].includes(e.target.tagName)) return;
  if(e.code==='Space'&&!['INPUT','BUTTON'].includes(e.target.tagName)) {e.preventDefault();$('play').click();}
  if(e.code==='KeyR') view?.reset();
  if(e.code==='KeyF') $('expand').click();
});
document.addEventListener('visibilitychange',()=>{if(document.hidden) pause();});
// Keep local files and the current camera alive behind the online viewer.
const announceScene=connectDashboard(profiles,()=>catalog,()=>{pause();menu(false);});
$('open').onclick=$('browse').onclick=()=>$('files').click();
$('files').onchange=()=>{open(Array.from($('files').files));$('files').value='';};
document.ondragover=e=>{
  if(!Array.from(e.dataTransfer.types).includes('Files')) return;
  e.preventDefault();$('drop').hidden=false;
};
document.ondragleave=e=>{if(!e.relatedTarget) $('drop').hidden=true;};
document.ondrop=e=>{e.preventDefault();$('drop').hidden=true;open(Array.from(e.dataTransfer.files));};

let catalog;
async function start() {
  const remote=document.documentElement.hasAttribute('data-hosted');
  $('caseCarson').hidden=$('useCarson').hidden=remote;
  setEnabled(false);controlValues();$('caseButton').disabled=true;
  showLoading(remote?'Opening LES library…':'Looking for local 3D data…');
  const metadata=fetch('./atmoviewer.json').then(r=>r.json()).catch(()=>null);
  let examples=[];
  try {
    const result=await fetch(remote?'/sites/atmoviewer/examples.json':'./examples.json',{cache:'no-cache'});
    if(!result.ok) throw Error();
    examples=(await result.json()).map(example=>({...example,hosted:remote}));
  } catch {
    $('emptyTitle').textContent=remote?'Could not open the LES library':'Could not check for local 3D data';
  }
  catalog=await metadata;
  $('caseHeading').hidden=!examples.length;
  $('runHelp').hidden=remote;
  $('caseButton').title='Choose a case';
  for(const example of examples) {
    const b=document.createElement('button');
    b.dataset.label=example.label;
    b.textContent=example.label;
    if(example.steps) {
      const count=document.createElement('small');
      count.textContent=example.steps.length+' frames';
      b.append(count);
    }
    b.onclick=()=>open(example.files,example);
    $('examples').append(b);
  }
  $('caseButton').disabled=false;
  if(meta||opening) return;
  $('loading').hidden=true;
  const chosen=new URLSearchParams(location.search).get('case');
  const first=examples.find(e=>e.id===chosen||e.label===chosen)||examples[0];
  if(first) {
    $('emptyTitle').textContent='Could not open this case';
    open(first.files,first);
  }
  else $('empty').hidden=false;
}
start();
