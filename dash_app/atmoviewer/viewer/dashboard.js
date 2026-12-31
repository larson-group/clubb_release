import {alignClock,alignProfiles,matchProfiles} from './comparison.js';
import {localFields} from './fields.js';

const $=id=>document.getElementById(id);
const endpoint=new URL('https://carson.math.uwm.edu/sites/atmoviewer/dashboard-v2/index.html');
const hello='atmoviewer.profiles.v2';

// The online viewer runs on Carson's origin. It can report a known public
// scene and accept a prepared line. It has no access to the local result API.
function hostedViewer(profiles) {
  let port,revision=0,selection;
  const waiting=new Map();
  function reportScene() {
    revision++;
    if(!port) return;
    const dataset=profiles.run?.profiles && profiles.dataset;
    port.postMessage({type:'scene',revision,id:dataset?.dataset_id,clock:dataset?.clock,
      times:dataset?profiles.meta.times:null});
    reportPanel();
  }
  function reportPanel() {
    if(!port) return;
    const {x,y,width,height}=profiles.pane.getBoundingClientRect();
    port.postMessage({type:'panel',revision,x,y,width,height});
  }
  window.addEventListener('message',event=>{
    if(port || event.source!==parent || event.data!==hello || event.ports.length!==1 ||
       !/^https?:\/\/(?:localhost|127\.0\.0\.1|\[::1\])(?::\d+)?$/.test(event.origin)) return;
    port=event.ports[0];
    port.onmessage=({data})=>{
      if(!data||data.revision!==revision||!profiles.dataset) return;
      if(data.type==='compare') {
        const {available,labels}=data;
        if(!Array.isArray(available)||!Array.isArray(labels)||labels.length!==profiles.meta.times.length) return;
        selection=data.selection;
        const label=(data.exploratory?'Exploratory · ':'')+'CLUBB · local output';
        profiles.compare({label,available,labels,
          load:id=>new Promise((resolve,reject)=>{
            waiting.set(id,{resolve,reject});
            port.postMessage({type:'plot',revision,selection,id});
          }),
          dispose:()=>{
            for(const task of waiting.values()) task.reject(Error('Comparison closed.'));
            waiting.clear();
          },
        });
      } else if(data.type==='series'&&data.selection===selection) {
        const task=waiting.get(data.id);
        if(!task) return;
        waiting.delete(data.id);
        if(data.profile?.frames?.length===profiles.meta.times.length) task.resolve(data.profile);
        else task.reject(Error('Could not read '+data.id+'. Check the selected output.'));
      }
    };
    profiles.onComparisonRemoved=()=>port.postMessage({type:'removed',revision,selection});
    profiles.onLayout=reportPanel;
    new ResizeObserver(reportPanel).observe(profiles.pane);
    reportScene();
  });
  return reportScene;
}

export function connectDashboard(profiles,getCatalog,beforeOpen) {
  if(location.origin===endpoint.origin && location.pathname===endpoint.pathname)
    return hostedViewer(profiles);

  const dialog=$('carson'),frame=dialog.querySelector('iframe'),hint=$('onlineHint');
  const retry=$('retryOnline');
  let port,revision,rect,timeout,active,selection=0;
  function release() {
    active?.dispose();
    active=null;
  }
  function publish(detail) {
    window.frameElement?.dispatchEvent(new CustomEvent('atmo-scene',{detail}));
  }
  function publishScene(dataset,times,profileRect) {
    const elapsed=times.map(t=>t+dataset.clock.step_zero_elapsed_s);
    const fields=!profileRect && profiles.run.profiles.derived?localFields(profiles.meta):undefined;
    publish({...dataset,profileRect,align:alignProfiles,clockFor:profile=>alignClock(elapsed,profile),
      matches:variables=>matchProfiles(variables,fields)});
  }
  function reportLocal() {
    if(dialog.open) return;
    if(profiles.run?.profiles && profiles.dataset) publishScene(profiles.dataset,profiles.meta.times);
    else publish({problem:profiles.run?.mappingError});
  }
  function status(text,active=false) {
    hint.textContent=hint.title=text;
    hint.classList.toggle('active',active);
  }
  function clearConnection() {
    clearTimeout(timeout);
    release();
    port?.close();
    port=revision=rect=null;
  }
  function profileRect() {
    if(!rect) return new DOMRect();
    const box=frame.getBoundingClientRect();
    // An older layout may still be in flight during a dashboard resize.
    if(![rect.x,rect.y,rect.width,rect.height].every(v=>Number.isFinite(v)&&v>=0)
       ||rect.x+rect.width>box.width+1||rect.y+rect.height>box.height+1) return new DOMRect();
    return new DOMRect(box.x+rect.x,box.y+rect.y,rect.width,rect.height);
  }
  const ready='Drag a local output to Profiles or expand a folder to choose a case';
  function receive({data,target}) {
    if(target!==port||!dialog.open||!data) return;
    if(data.type==='scene') {
      release();
      clearTimeout(timeout);
      retry.hidden=true;
      revision=rect=null;
      const dataset=getCatalog()?.datasets.find(d=>d.dataset_id===data.id);
      if(dataset && (data.clock?.seconds_per_step!==dataset.clock.seconds_per_step ||
         data.clock?.step_zero_elapsed_s!==dataset.clock.step_zero_elapsed_s)) {
        status('The online and local LES clocks disagree. Check the dataset catalog.');
        publish({problem:hint.textContent});
        return;
      }
      if(!dataset||!Array.isArray(data.times)||!data.times.length||
          !data.times.every((t,i)=>Number.isFinite(t)&&(!i||t>data.times[i-1]))) {
        status('Choose an online LES case to compare');
        publish({problem:hint.textContent});
        return;
      }
      revision=data.revision;
      status(ready);
      publishScene(dataset,data.times,profileRect);
    } else if(revision!=null && data.revision===revision) {
      if(data.type==='panel') rect=data;
      if(!active||data.selection!==selection) return;
      if(data.type==='removed') {release();status(ready);}
      if(data.type==='plot'&&active.available.includes(data.id)&&!active.sent.has(data.id)) {
        // One approved time series per ID. The remote frame cannot specify
        // an output, column, variable name, file location or API endpoint.
        const request=active,id=data.id;
        request.sent.add(id);
        request.load(id).then(profile=>{
          if(active===request) port.postMessage({type:'series',revision,selection,id,profile});
        }).catch(()=>{
          if(active!==request) return;
          request.sent.delete(id);
          port.postMessage({type:'series',revision,selection,id});
        });
      }
    }
  }
  function connecting() {
    clearConnection();
    retry.hidden=true;
    status('Connecting to online LES…');
    publish({problem:hint.textContent});
    timeout=setTimeout(()=>{
      status('Could not connect to the online viewer');
      retry.hidden=false;
      publish({problem:hint.textContent});
    },15000);
  }
  function open() {
    beforeOpen();
    if(!dialog.open) dialog.showModal();
    connecting();
    const url=new URL(endpoint);
    const requested=new URL(location.href).searchParams.get('case');
    if(getCatalog()?.datasets.some(d=>d.viewer_id===requested)) url.searchParams.set('case',requested);
    frame.src=url.href;
  }
  frame.onload=()=>{
    if(!dialog.open||!frame.hasAttribute('src')) return;
    if(port) connecting();
    const channel=new MessageChannel();
    port=channel.port1;
    port.onmessage=receive;
    frame.contentWindow.postMessage(hello,endpoint.origin,[channel.port2]);
  };
  $('caseCarson').onclick=$('useCarson').onclick=retry.onclick=open;
  $('backLocal').onclick=()=>dialog.close();
  dialog.onclose=()=>{
    clearConnection();
    frame.removeAttribute('src');
    reportLocal();
  };
  document.addEventListener('atmo-compare',({detail})=>{
    if(!dialog.open) {
      if(profiles.dataset) profiles.compare(detail);
      return;
    }
    if(!port||revision==null) return;
    // Keep file names, paths, job details and the output label in this frame.
    release();
    active={...detail,sent:new Set()};
    selection++;
    port.postMessage({type:'compare',revision,selection,available:detail.available,
      labels:detail.labels,exploratory:detail.exploratory});
    status(detail.label,true);
  });
  return reportLocal;
}
