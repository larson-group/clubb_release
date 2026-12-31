import {openSource, fileSource, exampleSource, carsonSources} from './readers.js';
import {indexSeries, VolumeCache, PlaybackBuffer, prepareVolume} from './volumes.js';
import {sourcesFor,resolvedProfiles} from './fields.js';

let series, playback, pending, reading=false, latest;
const cache=new VolumeCache();

async function sendVolume(request,data) {
  if(request.token!==latest) return;
  const {index,plots}=request;
  let profiles;
  if(plots?.length) {
    const inputs={};
    for(const source of sourcesFor(plots)) {
      inputs[source]=source===request.id?data:await playback.companionField(index,source).catch(()=>null);
      if(request.token!==latest) return;
    }
    profiles=resolvedProfiles(plots,inputs,series.meta.grid.shape);
  }
  const volume=prepareVolume(data,series.meta.grid,request.anomaly);
  postMessage({type:'volume',token:request.token,profiles,...volume},[volume.data.buffer]);
}
function report({token},e) {
  if(token===latest) postMessage({type:'error',token,message:e.name==='AbortError'?'Download timed out. Try again.':e.message});
}

// Keep local readers (including the WASM file system) serialized.
async function pump() {
  if(reading) return;
  reading=true;
  while(pending) {
    const request=pending;
    const {index,id}=request;
    pending=null;
    try {
      await sendVolume(request,await cache.get(JSON.stringify([index,id]),()=>series.read(index,id)));
    } catch(e) { report(request,e); }
  }
  reading=false;
}

// Read native horizontal slabs independently from the playback window. A field
// already cached or being fetched for the scene supplies its layer directly.
const slabs=new VolumeCache(12*1024*1024);
let sampling;
async function sample({index,k,serial}) {
  sampling?.abort();
  if(index==null) return;
  const task=sampling=new AbortController();
  const timeout=setTimeout(()=>task.abort(),8000);
  const [nx,ny]=series.meta.grid.shape, n=nx*ny;
  try {
    const planes=await Promise.all(['W','RT','THL','RC'].map(async id=>{
      const key=JSON.stringify([index,id]);
      const full=cache.items.get(key) || playback?.pending.get(key)?.promise;
      if(full) return (await full).slice(k*n,(k+1)*n);
      const layer=await slabs.get(key+':'+k,()=>series.readLayer(index,id,k,task.signal));
      return layer.slice();
    }));
    if(task!==sampling) return;
    const [W,RT,THL,RC]=planes;
    postMessage({type:'layer',index,k,serial,fields:{W,RT,THL,RC}},planes.map(a=>a.buffer));
  } catch(e) {
    if(task===sampling) {
      task.abort();
      postMessage({type:'layer',serial,index,k,error:'Could not read this layer.'});
    }
  } finally { clearTimeout(timeout); }
}

onmessage=async ({data})=>{
  if(data.type==='layer') return sample(data);
  if(data.type==='open') {
    try {
      const sources=data.run?carsonSources(data.run):data.files.map(data.example?exampleSource:fileSource);
      series=await indexSeries(sources,openSource,(n,total)=>postMessage({type:'progress',n,total}));
      if(data.run) playback=new PlaybackBuffer(series,cache);
      postMessage({type:'ready',meta:series.meta});
    } catch(e) { postMessage({type:'error',message:e.message}); }
    return;
  }
  if(data.type==='pause') return playback?.pause();
  latest=data.token;
  if(playback) {
    try {
      await sendVolume(data,await playback.read(data.index,data.id,data.playing));
    } catch(e) { report(data,e); }
  } else {
    pending=data;
    pump();
  }
};
