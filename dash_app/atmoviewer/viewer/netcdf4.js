// This module is loaded only for HDF5-backed files. The HDF5 library is
// local, and its synchronous calls are confined to the dedicated data worker.
import * as h5 from './vendor/h5wasm/hdf5_hl.js';
import {grid} from './readers.js';

const mounted='/atmo';
const path=mounted+'/volume.nc';
const init=h5.ready.then(({FS})=>{ FS.mkdir(mounted);return FS; });
const assert=(condition,message)=>{ if(!condition) throw new Error(message); };

// The loopback server can expose a few allowlisted examples. Give WORKERFS
// the same slice interface as a File, backed by a small cache of byte ranges.
// Picked and dropped files never execute this path.
function exampleBlob({url,size}) {
  assert(/^\/example\/[a-z0-9_]+\/\d+$/.test(url),'Invalid local example.');
  const pages=new Map(), pageSize=1024*1024;
  function get(offset) {
    if(pages.has(offset)) return pages.get(offset);
    const request=new XMLHttpRequest();
    request.open('GET',url,false);
    request.responseType='arraybuffer';
    const end=Math.min(size,offset+pageSize);
    request.setRequestHeader('Range','bytes='+offset+'-'+(end-1));
    request.send(null);
    assert(request.status===206 && request.response?.byteLength===end-offset,'Cannot read the local example.');
    if(pages.size>=6) pages.delete(pages.keys().next().value);
    const bytes=new Uint8Array(request.response);
    pages.set(offset,bytes);
    return bytes;
  }
  return {size,slice(start,end){
    const parts=[];
    end=Math.min(size,end);
    for(let p=start;p<end;) {
      const offset=Math.floor(p/pageSize)*pageSize;
      const count=Math.min(offset+pageSize,end)-p;
      parts.push(get(offset).subarray(p-offset,p-offset+count));
      p+=count;
    }
    return new Blob(parts);
  }};
}

// Keep only the file reference and descriptors between requests. All HDF5
// handles and the mount are released, including when a malformed file fails.
function withFile(FS,src,fn) {
  const data=src.blob||exampleBlob(src);
  FS.mount(FS.filesystems.WORKERFS,{blobs:[{name:'volume.nc',data}]},mounted);
  let file;
  try {
    file=new h5.File(path,'r');
    assert(file.file_id>=0n,'Cannot open this NetCDF-4 file.');
    return fn(file);
  } finally {
    try { file?.close(); } finally { FS.unmount(mounted); }
  }
}

function attr(attrs,name,fallback) {
  const raw=Object.hasOwn(attrs,name)?attrs[name].value:null;
  if(raw==null) return fallback;
  const x=Array.isArray(raw)||ArrayBuffer.isView(raw)?raw[0]:raw;
  return typeof x==='string' ? x.replace(/\0/g,'').trim() : x;
}
function values(ds,record) {
  const attrs=ds.attrs;
  const scale=Number(attr(attrs,'scale_factor',1)), bias=Number(attr(attrs,'add_offset',0));
  const fill=Number(attr(attrs,'_FillValue',9.969209968386869e36));
  const missing=Number(attr(attrs,'missing_value',NaN));
  const raw=record==null?ds.value:ds.slice([[record,record+1],[],[],[]]);
  assert(ArrayBuffer.isView(raw) && raw.length,'Expected a numeric NetCDF dataset.');
  const data=raw instanceof Float32Array?raw:new Float32Array(raw.length);
  for(let i=0;i<raw.length;i++) {
    const v=Number(raw[i]);
    if(v===fill||v===missing||!Number.isFinite(v)) data[i]=NaN;
    else if(scale!==1 || bias!==0 || raw!==data) data[i]=v*scale+bias;
  }
  return data;
}

function lengthAxis(ds) {
  const unit=String(attr(ds.attrs,'units','')).toLowerCase();
  const factor=/^(km|kilomet(er|re)s?)$/.test(unit)?1000:/^(m|met(er|re)s?)$/.test(unit)?1:null;
  assert(factor,'Unsupported length unit for '+ds.path+'. Expected metres or kilometres.');
  const v=ds.value;
  assert(v.length>1 && v.length<=16384,'Invalid coordinate length for '+ds.path);
  const step=(v.at(-1)-v[0])/(v.length-1);
  assert(step>0 && v.every((x,j)=>Math.abs(x-v[0]-step*j)<step*.002),
    ds.path+' must be increasing and evenly spaced for this viewer.');
  return {spacing:step*factor,origin:(v[0]-step*.5)*factor};
}

function coordinates(ds) {
  return ds.shape.map((_,i)=>{
    const names=ds.get_attached_scales(i);
    return names.length===1 ? names[0].replace(/^\//,'') : '';
  });
}

// Average the two normal faces of each cell. This is linear interpolation
// only on a uniform staggered axis. Preserve missing pairs as NaN.
function centered(raw,shape,axis) {
  if(axis<0) return raw;
  const stride=shape.slice(0,axis).reduce((a,b)=>a*b,1);
  const row=stride*shape[axis], result=new Float32Array(shape.reduce((a,b)=>a*b));
  for(let i=0,j=0;i<result.length;i+=row,j+=row+stride) {
    for(let k=0;k<row;k++) result[i+k]=.5*(raw[j+k]+raw[j+k+stride]);
  }
  return result;
}

export async function openNetCDF4(src) {
  const FS=await init;
  return withFile(FS,src,file=>{
    const keys=file.keys();
    const cm1=['xh','yh','zh'].every(k=>keys.includes(k));
    const axes=cm1?['xh','yh','zh']:['x','y','z'];
    assert(axes.every(k=>keys.includes(k)), 'Expected Cartesian NetCDF-4 axes x/y/z or CM1 xh/yh/zh.');
    const shape=axes.map(k=>file.get(k).shape[0]);
    grid(shape,[1,1,1],[0,0,0]);
    const coord=axes.map(k=>lengthAxis(file.get(k)));
    const geometry=grid(shape,coord.map(c=>c.spacing),coord.map(c=>c.origin));
    const td=keys.includes('time')?file.get('time'):null;
    let clock='index',times=[null];
    if(td) {
      assert(td.shape.length===1 && td.shape[0]>0 && td.shape[0]<=100000,'Invalid time dimension.');
      const units=String(attr(td.attrs,'units','')).toLowerCase();
      const factor={s:1,sec:1,seconds:1,second:1,min:60,minutes:60,h:3600,hours:3600,days:86400}[units.split(/\s+/)[0]];
      if(factor) {
        times=Array.from(td.value,x=>Number(x)*factor);
        clock=cm1?'simulation':units;
      } else times=Array(td.shape[0]).fill(null);
    }
    const fields=[];
    for(const id of keys) {
      const ds=file.get(id);
      if(!(ds instanceof h5.Dataset) || ![3,4].includes(ds.shape?.length) || ![0,1].includes(ds.metadata.type)) continue;
      const dims=coordinates(ds);
      const timed=dims.length===4;
      if(timed && (dims[0]!=='time'||ds.shape[0]!==times.length)) continue;
      const xyz=dims.slice(-3).reverse();
      const sizes=ds.shape.slice(-3).reverse();
      const face=xyz.findIndex((d,i)=>d!==axes[i]);
      if(!xyz.every((d,i)=>i===face?cm1 && d===['xf','yf','zf'][i] && sizes[i]===shape[i]+1:
        d===axes[i] && sizes[i]===shape[i])) continue;
      if(face>=0) {
        const f=lengthAxis(file.get(xyz[face])), c=coord[face];
        if(Math.abs(f.spacing-c.spacing)>c.spacing*.002 ||
          Math.abs(f.origin+.5*f.spacing-c.origin)>c.spacing*.002) continue;
      }
      const attrs=ds.attrs;
      const unit=String(attr(attrs,'units',''));
      const label=String(attr(attrs,'long_name',id));
      fields.push({id,unit,label,centered:face<0?null:'XYZ'[face],async read(record){
        return withFile(FS,src,f=>centered(values(f.get(id),timed?record:null),shape,face));
      }});
    }
    assert(fields.length,'No supported 3D fields on the selected NetCDF grid.');
    return {grid:geometry,fields,clock,times,format:cm1?'CM1 · NetCDF-4':'NetCDF-4',caseName:cm1?'CM1':undefined};
  });
}
