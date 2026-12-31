// The format-independent boundary. Each source describes one Cartesian grid,
// field descriptors with an async read(record), and one or more times in seconds.
function compatible(a, b) {
  const sameLevels=a.heights===b.heights || (a.heights && b.heights &&
    a.heights.length===b.heights.length && a.heights.every((v,i)=>v===b.heights[i]));
  return sameLevels && a.kind===b.kind && a.unit===b.unit && a.shape.every((n,i)=>
    n===b.shape[i] && Math.abs(a.spacing[i]-b.spacing[i]) <= 1e-6*a.spacing[i]
    && Math.abs(a.origin[i]-b.origin[i]) <= 1e-5*a.spacing[i]);
}
export async function indexSeries(sources, open, progress) {
  if(!sources.length) throw new Error('No input files.');
  const entries=[], datasets=[];
  let done=0, next=0;
  async function scan() {
    while(next<sources.length) {
      const i=next++, src=sources[i];
      try { datasets[i]=await open(src); }
      catch(e) { throw new Error(src.name+' — '+e.message); }
      if(++done%10===0) progress?.(done,sources.length);
    }
  }
  await Promise.all(Array.from({length:Math.min(5,sources.length)},scan));
  const first=datasets[0];
  for(const [i, ds] of datasets.entries()) {
    if(!compatible(first.grid,ds.grid) || ds.caseName!==first.caseName || ds.clock!==first.clock)
      throw new Error('These files use different grids, cases or time axes. Open one simulation at a time.');
    ds.times.forEach((time,record)=>entries.push({ds,record,time,name:sources[i].name}));
  }
  const fields=first.fields.filter(f=>datasets.every(ds=>ds.fields.some(x=>x.id===f.id && x.unit===f.unit)))
    .map(({id,unit,label,centered})=>({id,unit,label,centered}));
  if(!fields.length) throw new Error('The files have no common 3D fields with matching units.');
  if(entries.every(e=>Number.isFinite(e.time))) {
    entries.sort((a,b)=>a.time-b.time || a.name.localeCompare(b.name,undefined,{numeric:true}));
  } else {
    entries.sort((a,b)=>a.name.localeCompare(b.name,undefined,{numeric:true}) || a.record-b.record);
    entries.forEach(e=>e.time=null);
  }
  const times=entries.map(e=>e.time);
  if(first.clock!=='simulation' && times[0]!==null) {
    const start=times[0];
    times.forEach((s,i)=>times[i]=s-start);
  }
  return {
    meta:{fields,grid:first.grid,times,clock:first.clock,caseName:first.caseName,
      layers:datasets.every(ds=>ds.fields.every(f=>typeof f.readLayer==='function')),
      name:entries[0].name,format:first.format, files:sources.length},
    async readLayer(index,id,k,signal) {
      const {ds,record}=entries[index];
      const [nx,ny,nz]=ds.grid.shape;
      if(!Number.isInteger(k)||k<0||k>=nz) throw new Error('Invalid vertical level.');
      const field=ds.fields.find(f=>f.id===id);
      const data=await field.readLayer(record,k,signal);
      if(!(data instanceof Float32Array) || data.length!==nx*ny)
        throw new Error('Layer shape does not match its grid.');
      return data;
    },
    async read(index,id,signal) {
      const {ds,record}=entries[index];
      const field = ds.fields.find(f=>f.id===id);
      const data = await field.read(record,signal);
      if(!(data instanceof Float32Array) || data.length!==ds.grid.shape.reduce((a,b)=>a*b))
        throw new Error('Field shape does not match its grid.');
      return data;
    }
  };
}

// A bounded session cache. Dropping the worker frees both buffers and file handles.
export class VolumeCache {
  constructor(limit=96*1024*1024) {
    this.limit=limit; this.used=0; this.items=new Map();
  }
  async get(key, read) {
    const hit=this.items.get(key);
    if(hit) {
      this.items.delete(key); this.items.set(key,hit);
      return hit;
    }
    const block=await read();
    if(block.byteLength<=this.limit && !this.items.has(key)) {
      while(this.used+block.byteLength>this.limit) {
        const oldest=this.items.keys().next().value;
        this.used-=this.items.get(oldest).byteLength;
        this.items.delete(oldest);
      }
      this.items.set(key,block); this.used+=block.byteLength;
    }
    return block;
  }
}

// One cache per open run. Share a pending byte range when a prefetched frame
// becomes current. Never speculate across fields or fetch while paused.
export class PlaybackBuffer {
  constructor(series,cache=new VolumeCache()) {
    this.series=series;
    this.cache=cache;
    this.pending=new Map();
    const bytes=series.meta.grid.shape.reduce((n,v)=>n*v,4);
    this.ahead=Math.min(series.meta.times.length-1,bytes>12*1024*1024?1:2);
  }
  read(index,id,playing) {
    const count=playing?this.ahead:0;
    const indices=Array.from({length:count+1},(_,n)=>(index+n)%this.series.meta.times.length);
    const keys=indices.map(i=>JSON.stringify([i,id]));
    this.current=keys[0];
    this.cancelExcept(keys);
    const frame=this.get(keys[0],index,id);
    // A speculative failure must not stop playback. The visible request
    // can retry when the user actually reaches that frame.
    for(let n=1;n<keys.length;n++) this.get(keys[n],indices[n],id).catch(()=>{});
    return frame;
  }
  cancelExcept(keys) {
    for(const [key,job] of this.pending) if(!keys.includes(key)) {
      this.pending.delete(key);
      job.controller.abort();
    }
  }
  companionField(index,id) {
    this.companion=JSON.stringify([index,id]);
    return this.get(this.companion,index,id);
  }
  pause() { this.cancelExcept([this.current,this.companion]); }
  get(key,index,id) {
    if(this.pending.has(key)) return this.pending.get(key).promise;
    const controller=new AbortController();
    const job={controller};
    const timeout=setTimeout(()=>controller.abort(),60000);
    job.promise=this.cache.get(key,()=>this.series.read(index,id,controller.signal)).finally(()=>{
      clearTimeout(timeout);
      if(this.pending.get(key)===job) this.pending.delete(key);
    });
    this.pending.set(key,job);
    return job.promise;
  }
}

export function prepareVolume(data, grid, anomaly) {
  const out=data.slice();
  const slab=grid.shape[0]*grid.shape[1];
  let min=Infinity,max=-Infinity,valid=0;
  for(let start=0;start<out.length;start+=slab) {
    let mean=0;
    if(anomaly) {
      let count=0, sum=0;
      for(let i=start;i<start+slab;i++) if(Number.isFinite(out[i])) { sum+=out[i];count++; }
      if(count) mean=sum/count;
    }
    for(let i=start;i<start+slab;i++) {
      if(!Number.isFinite(out[i])) { out[i]=NaN; continue; }
      out[i]-=mean;
      min=Math.min(min,out[i]); max=Math.max(max,out[i]); valid++;
    }
  }
  if(!valid) return {data:out,stats:{min:0,max:0,valid:0,p999:0}};
  const limit=Math.max(Math.abs(min),Math.abs(max))||1;
  const hist=new Uint32Array(2048);
  for(let i=0;i<out.length;i++) {
    const x=out[i];
    if(Number.isFinite(x)) hist[Math.floor(2047*Math.abs(x)/limit)]++;
  }
  let remain=Math.max(1,Math.floor(valid*0.001)), q=2047;
  while(q>0 && remain>hist[q]) remain-=hist[q--];
  const p999=q*limit/2047;
  return {data:out, stats:{min,max,valid,p999}};
}
