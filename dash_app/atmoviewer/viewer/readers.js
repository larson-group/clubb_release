// The byte-source interface is deliberately tiny: {name, size, read(start, end)}.
// Nothing in the scene needs to know whether a volume came from NetCDF or SAMF.
const decoder = new TextDecoder();
const MAX_HEADER = 4 * 1024 * 1024;
const MAX_CELLS = 32 * 1024 * 1024;
const check = (ok, message) => { if (!ok) throw new Error(message); };
const product = ns => ns.reduce((a,b) => a*b, 1);

export function fileSource(file) {
  return {name: file.name, size: file.size, blob: file, read: (a,b) => file.slice(a,b).arrayBuffer()};
}

export function exampleSource({name, size, url}) {
  check(/^\/example\/[a-z0-9_]+\/\d+$/.test(url), 'Invalid example path.');
  return {name, size, url, async read(a,b) {
    const result = await fetch(url, { headers:{Range:'bytes='+a+'-'+(b-1)} });
    check(result.status === 206, 'This example is unavailable. Try opening a local file.');
    return result.arrayBuffer();
  }};
}

// Carson's publisher verifies the common CDF schema and coordinates of every
// snapshot. The pressure profile and timestamp following that prefix can vary.
// Opening a run requires no per-file probes, even for hundreds of frames.
export function carsonSources(run) {
  const {id,steps,size,stem,dx,dt,prefix}=run;
  check(/^[a-z0-9-]+$/.test(id) && steps.length && steps.every(n=>Number.isSafeInteger(n)&&n>=0)
    && Number.isSafeInteger(size) && dx>0 && dt>0, 'Invalid run catalogue.');
  const bytes=Uint8Array.from(atob(prefix),c=>c.charCodeAt(0)).buffer;
  const header=ncHeader(bytes,1);
  check(header.records===1 && header.vars.find(v=>v.id==='p')?.offset===bytes.byteLength &&
    header.vars.find(v=>v.id==='W')?.offset+header.stride-4===size, 'Unexpected SAM snapshot layout.');
  return steps.map(step=>{
    const url=(run.hosted?'/sites/atmoviewer/':'./')+'runs/'+id+'/'+step+'.nc';
    return {size,name:stem+'_'+String(step).padStart(10,'0')+'_micro.nc',
      sam:{header,dx,time:step*dt,caseName:run.label},
      async read(a,b,signal) {
        if(b<=bytes.byteLength) return bytes.slice(a,b);
        const requested=a+'-'+(b-1);
        const response=await fetch(url,{headers:{Range:'bytes='+requested},signal});
        if(response.status!==206 || response.headers.get('Content-Range')!=='bytes '+requested+'/'+size) {
          await response.body?.cancel();
          throw new Error('Could not load '+run.label+' step '+step+' (HTTP '+response.status+'). Try again.');
        }
        return response.arrayBuffer();
      }};
  });
}

export function grid(shape, spacing, origin, unit = 'm') {
  check(shape.length === 3 && shape.every(n => Number.isInteger(n) && n>0 && n<=16384)
    && product(shape) <= MAX_CELLS, 'Unsupported grid. Use at most 32 million cells per volume.');
  check(spacing.every(d => d>0 && Number.isFinite(d)) && origin.every(Number.isFinite), 'Invalid grid spacing.');
  return {kind:'cartesian', shape, spacing, origin, unit};
}

class Cursor {
  constructor(bytes, little = false) {
    this.data = new DataView(bytes);
    this.offset = 0;
    this.le = little;
  }
  take(n) {
    const start = this.offset;
    if (start + n > this.data.byteLength) throw new RangeError('Truncated header.');
    this.offset += n;
    return start;
  }
  u16() { return this.data.getUint16(this.take(2),this.le); }
  u32() { return this.data.getUint32(this.take(4),this.le); }
  u64() {
    const n = Number(this.data.getBigUint64(this.take(8),this.le));
    check(Number.isSafeInteger(n), 'File offset exceeds browser precision.');
    return n;
  }
  double() { return this.data.getFloat64(this.take(8),this.le); }
  text(n) { return decoder.decode(new Uint8Array(this.data.buffer,this.take(n),n)).replace(/\0+$/,'').trim(); }
  name() { const n = this.u32(), s = this.text(n); this.pad(); return s; }
  pad() { this.take((4 - (this.offset % 4)) % 4); }
}

async function readBlock(src, start, n, signal) {
  check(Number.isSafeInteger(start) && start>=0 && n>0 && start+n<=src.size, 'Truncated or invalid field data.');
  const bytes = await src.read(start,start+n,signal);
  check(bytes.byteLength === n, 'Incomplete file read.');
  return bytes;
}

function samFrame(src, bytes) {
  const r = new Cursor(bytes,true);
  r.take(4);
  check(r.u16() === 1,'Unsupported SAM frame version.');
  const count = r.u16();
  r.take(8);
  const time = r.double();
  const triple = fn => [fn(), fn(), fn()];
  const geometry = grid(triple(()=>r.u32()), triple(()=>r.double()), triple(()=>r.double()));
  const fields = [];
  for(let i=0;i<count;i++) {
    const id=r.text(r.u16()), unit=r.text(r.u16());
    r.take(8); // The archive's display bounds are hints, not part of the field values.
    const offset=r.u64(), length=r.u64();
    check(length===4*product(geometry.shape) && offset+length+r.offset<=src.size, 'Incorrect SAM frame size.');
    fields.push({id,unit,async read() {
      const data = await readBlock(src,r.offset+offset,length);
      return new Float32Array(data);
    }});
  }
  check(fields.length && Number.isFinite(time), 'Invalid SAM frame metadata.');
  return {grid:geometry, fields, times:[time], clock:'simulation', format:'SAM frame'};
}

const widths = [0,1,1,2,4,4,8];
const access = ['', 'getInt8','getUint8','getInt16','getInt32','getFloat32','getFloat64'];
const fill = [0,-127,0,-32767,-2147483647,9.969209968386869e36,9.969209968386869e36];
function ncHeader(bytes, version) {
  const r = new Cursor(bytes);
  r.take(4);
  const records = r.u32();
  check(records!==0xffffffff && records<=100000, 'Unfinished or very long NetCDF record stream.');
  function list(tag, next) {
    const type = r.u32(), count = r.u32();
    check((type===tag || (!type && !count)) && count<=65536, 'Invalid NetCDF header list.');
    return Array.from({length:count},next);
  }
  function attributes() {
    return Object.fromEntries(list(12,()=>{
      const key=r.name(), type=r.u32(), n=r.u32();
      check(widths[type] && n<=MAX_HEADER,'Invalid NetCDF attribute.');
      let v;
      if (type===2) v=r.text(n);
      else {
        const at=r.take(n*widths[type]);
        v=n ? r.data[access[type]](at) : null;
      }
      r.pad();
      return [key,v];
    }));
  }
  const dims=list(10,()=>({name:r.name().toLowerCase(), size:r.u32()}));
  const globals=attributes();
  const vars=list(11,()=>{
    const id=r.name(), nd=r.u32();
    check(nd<=dims.length+16,'Invalid variable rank.');
    const axes=Array.from({length:nd},()=>dims[r.u32()]);
    check(axes.every(Boolean),'Invalid variable axes.');
    const attrs=attributes(), type=r.u32(), size=r.u32(), offset=version===1?r.u32():r.u64();
    check(widths[type] && size!==0xffffffff,'Unsupported NetCDF variable type or size.');
    return {id,axes,attrs,type,size,offset,record:axes[0]?.size===0};
  });
  const recVars=vars.filter(v=>v.record);
  // The sole record variable has no inter-record padding, even for shorts/bytes.
  const stride=recVars.length===1 ? product(recVars[0].axes.slice(1).map(d=>d.size))*widths[recVars[0].type]
    : recVars.reduce((s,v)=>s+v.size,0);
  return {records,vars,stride,globals};
}

function decode(bytes, v, double=false) {
  const d = new DataView(bytes), width=widths[v.type], get=access[v.type];
  const result = double ? new Float64Array(bytes.byteLength/width) : new Float32Array(bytes.byteLength/width);
  const a=v.attrs, missing=a._FillValue??fill[v.type], scale=a.scale_factor??1, offset=a.add_offset??0;
  if(!double && v.type===5 && scale===1 && offset===0) {
    // Preserve IEEE-754 bits (including signed zero and the source NaN payload)
    // while swapping from NetCDF network order to native Float32 storage.
    const bits=new Uint32Array(result.buffer);
    for(let i=0;i<result.length;i++) {
      bits[i]=d.getUint32(i*4);
      if(result[i]===missing || result[i]===a.missing_value) result[i]=NaN;
    }
    return result;
  }
  for(let i=0;i<result.length;i++) {
    const value=d[get](i*width);
    result[i]=value===missing || value===a.missing_value || !Number.isFinite(value) ? NaN : value*scale+offset;
  }
  return result;
}

// These particular recreations label model X and Y as degrees. Use the physical
// spacings of the experiments only for recognized filename and grid pairs.
const samCases = [
  [/^GCSSARM_100x96x110_/i,'ARM',[100,96,110],66.7],
  [/^BOMEX_64x64x75_/i,'BOMEX',[64,64,75],100],
  [/^DYCOMS_RF01_96x96x320_/i,'DYCOMS RF01',[96,96,320],35],
  [/^WANGARA_64x64x80_/i,'Wangara',[64,64,80],100]
];
const lengthScale = /^(m|met(?:er|re)s?|km|kilomet(?:er|re)s?)$/i;
const timeScales={s:1,sec:1,second:1,seconds:1,min:60,minute:60,minutes:60,h:3600,hour:3600,hours:3600,day:86400,days:86400};

async function netCDF(src, header) {
  const {records,vars,stride}=header;
  const byName=id=>vars.find(v=>v.id.toLowerCase()===id);
  const volumes=vars.filter(v=>v.type!==2 && /^(time,)?z,y,x$/.test(v.axes.map(a=>a.name).join(',')));
  check(volumes.length,'No scalar fields with dimensions [time,] z, y, x were found.');
  const primary=volumes.find(v=>v.axes.length===4) || volumes[0];
  const shape=primary.axes.slice(-3).map(a=>a.size).reverse();
  const nt=primary.axes.length===4 ? primary.axes[0].size || records : 1;
  check(nt>0 && nt<=100000, 'This file has no readable time records.');
  grid(shape,[1,1,1],[0,0,0]);
  const n=product(shape);
  const known=samCases.find(([pattern,,s])=>pattern.test(src.name) && s.join()===shape.join());
  const spacing=[], origin=[];
  let heights;
  for(const [i, name] of ['x','y','z'].entries()) {
    const axis=byName(name);
    if((src.sam||known) && i<2) {
      spacing.push(src.sam?.dx??known[3]); origin.push(0); continue;
    }
    if(!axis || axis.axes.length!==1 || axis.axes[0].name!==name || shape[i]<2) break;
    const units=axis.attrs.units||'';
    if(!lengthScale.test(units)) break;
    const coords=decode(await readBlock(src,axis.offset,widths[axis.type]*shape[i]),axis,true);
    const step=(coords.at(-1)-coords[0])/(coords.length-1);
    const factor=/^k/i.test(units)?1000:1;
    const uniform=step>0 && coords.every((x,j)=>Math.abs(x-coords[0]-step*j)<step*0.002);
    if(i===2 && !uniform && coords.every((v,j)=>Number.isFinite(v) && (!j || v>coords[j-1]))) {
      // Heights are cell centers. Bound the SAM domain below at ground level.
      heights=Array.from(coords,z=>z*factor);
      const bottom=src.sam?0:heights[0]-(heights[1]-heights[0])/2;
      const top=heights.at(-1)+(heights.at(-1)-heights.at(-2))/2;
      origin.push(bottom); spacing.push((top-bottom)/heights.length);
      continue;
    }
    check(uniform,'This viewer needs increasing, uniformly spaced '+name+' coordinates.');
    spacing.push(step*factor); origin.push((coords[0]-step/2)*factor);
  }
  const geometry=spacing.length===3 ? grid(shape,spacing,origin) : grid(shape,[1,1,1],[0,0,0],'cells');
  if(heights) geometry.heights=heights;
  const fields=volumes.map(v=>{
    const span=n*widths[v.type], unit=String(v.attrs.units||'');
    check(v.axes.slice(-3).map(a=>a.size).reverse().join()===shape.join(), 'Multiple spatial grids in one file.');
    const jump=v.axes.length===3?0:v.record?stride:span;
    check(v.offset+(nt-1)*jump+span<=src.size, 'Incomplete '+v.id+' field.');
    const plane=span/shape[2];
    return {id:v.id,unit,label:v.attrs.long_name,async readLayer(index,k,signal){
      return decode(await readBlock(src,v.offset+jump*index+k*plane,plane,signal),v);
    },async read(index,signal){
      return decode(await readBlock(src,v.offset+jump*index,span,signal),v);
    }};
  });
  const t=byName('time'), step=src.name.match(/_(\d{10})_micro\.nc$/i);
  let times=Array(nt).fill(null), clock='index';
  if(src.sam) {
    times=[src.sam.time]; clock='simulation';
  } else if(known && step && nt===1) {
    // Filename suffix is the model step. RF01 uses a 0.5 s step.
    times=[Number(step[1])*(known[1]==='DYCOMS RF01'?.5:1)]; clock='simulation';
  } else if(t && t.axes.length===1 && t.axes[0].name==='time') {
    const units=String(t.attrs.units||'').toLowerCase(), factor=timeScales[units.split(/\s+/)[0]];
    if(factor) {
      clock=units;
      const width=widths[t.type];
      if(t.record && stride!==width) {
        check(nt<=4096,'Too many interleaved timestamps for this reader.');
        for(let i=0;i<nt;i++) times[i]=decode(await readBlock(src,t.offset+i*stride,width),t,true)[0]*factor;
      } else times=Array.from(decode(await readBlock(src,t.offset,nt*width),t,true),v=>v*factor);
    }
  }
  return {grid:geometry,fields,times,clock,caseName:src.sam?.caseName??known?.[1],format:'NetCDF classic'};
}

// The time-height files use fixed CDF-1 dimensions. Load the small header and
// coordinates once, then one contiguous time series per visible diagnostic.
export async function openProfiles(run,meta,signal) {
  const {url:relative,size}=run.profiles;
  check(/^[a-z0-9-]+$/.test(run.id) && relative.startsWith('./profiles/'+run.id+'-')
    && /^\.\/profiles\/[a-z0-9-]+-[0-9a-f]{16}\.nc$/.test(relative)
    && Number.isSafeInteger(size) && size>0,'Invalid profile catalogue.');
  const url=run.hosted?'/sites/atmoviewer/'+relative.slice(2):relative;
  async function range(start,end) {
    check(start>=0 && end<=size && end>start,'Invalid profile range.');
    const interval=start+'-'+(end-1);
    const res=await fetch(url,{signal,headers:{Range:'bytes='+interval}});
    check(res.status===206 && res.headers.get('Content-Range')==='bytes '+interval+'/'+size,
      'Could not read profiles (HTTP '+res.status+').');
    const data=await res.arrayBuffer();
    check(data.byteLength===end-start,'Incomplete profile download.');
    return data;
  }
  const head=await range(0,Math.min(32768,size));
  check(new DataView(head).getUint32(0)===0x43444601,'Unexpected profile format.');
  const {vars,globals}=ncHeader(head,1);
  const nt=meta.times.length,nz=meta.grid.shape[2];
  check(globals.case_id===run.id && nt===run.steps.length,'Profile case mismatch.');
  const axis=(name,n)=>{
    const v=vars.find(v=>v.id===name);
    check(v?.axes.length===1 && v.axes[0].size===n && v.offset+v.size<=head.byteLength,
      'Missing profile coordinates.');
    return decode(head.slice(v.offset,v.offset+v.size),v,true);
  };
  const z=axis('z',nz),time=axis('time',nt),steps=axis('model_step',nt);
  check(time.every((t,i)=>t===meta.times[i] && steps[i]===run.steps[i]),'Profile time mismatch.');
  const g=meta.grid;
  check(g.unit==='m' && z.every((h,k)=>Math.abs(h-(g.heights?.[k]??(g.origin[2]+(k+.5)*g.spacing[2])))<.02),
    'Profile height mismatch.');
  const fields=vars.filter(v=>v.axes.map(a=>a.name).join(',')==='time,z').map(v=>{
    check(v.type===6 && v.size===nt*nz*8 && v.axes[0].size===nt && v.axes[1].size===nz &&
      /^[a-z][a-z0-9_]*$/.test(v.id),'Unexpected profile layout.');
    let request;
    return {id:v.id,name:v.attrs.long_name,unit:v.attrs.units,formula:v.attrs.formula,
      group:v.attrs.group,sources:v.attrs.source_variables,
      load(){
        request??=range(v.offset,v.offset+v.size).then(bytes=>decode(bytes,v,true))
          .catch(error=>{request=null;throw error;});
        return request;
      }};
  });
  check(fields.some(v=>v.id==='wp2'),'Vertical velocity variance is missing.');
  return {fields,z,time,url};
}

export async function openSource(src) {
  if(src.sam) return netCDF(src,src.sam.header);
  let size=Math.min(16384,src.size);
  for(;;) {
    const bytes=await readBlock(src,0,size);
    const magic=decoder.decode(new Uint8Array(bytes,0,Math.min(size,4)));
    try {
      if(magic==='SAMF') return samFrame(src,bytes);
      if(magic.endsWith('HDF')) {
        check(bytes.byteLength>=8 && new DataView(bytes).getUint32(4)===0x0d0a1a0a,'Invalid HDF5 header.');
        const {openNetCDF4}=await import('./netcdf4.js');
        return openNetCDF4(src);
      }
      if(magic==='CDF\x01' || magic==='CDF\x02') {
        const buffered={...src, read:(a,b)=>b<=size ? bytes.slice(a,b) : src.read(a,b)};
        return netCDF(buffered,ncHeader(bytes,magic.charCodeAt(3)));
      }
      throw new Error('Choose a NetCDF (.nc) or SAM frame (.samframe) file.');
    } catch(error) {
      if(!(error instanceof RangeError)) throw error;
      const next=Math.min(src.size,MAX_HEADER,size*2);
      check(next>size,'Incomplete or oversized file header.');
      size=next;
    }
  }
}
