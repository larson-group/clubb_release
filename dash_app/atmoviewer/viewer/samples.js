const clamp=(x,min,max)=>Math.max(min,Math.min(max,x));
export const units={W:'m/s',RT:'kg/kg',THL:'K',RC:'kg/kg'};
const scales={W:1,RT:1000,THL:1,RC:1000};
const palettes={
  RC:[[0,'#ffd45c'],[.001,'#65e8fa'],[.4,'#399bff'],[1,'#3455ff']],
  W:[[0,'#489eff'],[.5,'#e2ebf5'],[1,'#ff694f']],
  RT:[[0,'#8c7bff'],[.5,'#42d6ca'],[1,'#f6ee72']],
  THL:[[0,'#59bbff'],[.5,'#ffd986'],[1,'#ff657b']]
};

export function compatible(meta){
  return meta.layers && meta.grid.shape[2]>1 && Object.entries(units).every(([id,unit])=>
    meta.fields.some(f=>f.id===id && f.unit===unit));
}
export const height=(g,k)=>g.heights?.[k]??(g.origin[2]+(k+.5)*g.spacing[2]);
export function cloudLevel(grid,values){
  const [nx,ny,nz]=grid.shape;
  let best=0,level=0;
  for(let k=0;k<nz;k++){
    let sum=0;
    if(values) for(let i=k*nx*ny;i<(k+1)*nx*ny;i++)
      if(Number.isFinite(values[i]) && values[i]>0) sum+=values[i];
    if(sum>best) {best=sum;level=k;}
  }
  if(best>0) return level;
  const z=grid.unit==='m'?Math.min(1000,height(grid,nz-1)*.45):nz*.3;
  for(let k=1;k<nz;k++) if(Math.abs(height(grid,k)-z)<Math.abs(height(grid,level)-z)) level=k;
  return level;
}
function lut(stops) {
  const table=new Float32Array(256*3);
  const rgb=stops.map(([p,c])=>[p,...[1,3,5].map(i=>parseInt(c.slice(i,i+2),16)/255)]);
  for(let n=0,i=1;n<256;n++){
    const t=n/255;
    while(i+1<rgb.length&&t>rgb[i][0]) i++;
    const a=rgb[i-1],b=rgb[i],f=(t-a[0])/(b[0]-a[0]);
    for(let j=0;j<3;j++) table[3*n+j]=a[j+1]+(b[j+1]-a[j+1])*f;
  }
  return table;
}
function extent(id,values,limits) {
  let [lo,hi]=limits?.[id]??[Infinity,-Infinity];
  if(!limits?.[id]) for(const x of values) if(Number.isFinite(x)){
    lo=Math.min(lo,x);hi=Math.max(hi,x);
  }
  if(!(lo<=hi)) throw new Error('No valid '+id+' values at this level.');
  if(hi===lo) {
    const pad=id==='RT'?.00001:.01;
    return [lo-pad,hi+pad];
  }
  const margin=(hi-lo)*.035;
  return [lo-margin,hi+margin];
}

// Coordinates always come from the four native, collocated arrays. Display
// anomalies and the scene color lock apply only to the optional follow mode.
export function samples(fields,limits,mode,scene){
  const axes=['RT','THL','W'];
  const ranges=axes.map(id=>extent(id,fields[id],limits));
  let bounds,stops,unit,values;
  const cloud=mode==='RC';
  if(mode==='follow'){
    ({bounds,stops,unit,values}=scene);
  } else {
    values=fields[mode];stops=palettes[mode];unit=scales[mode]===1000?'g/kg':units[mode];
    if(cloud) {
      let high=limits?.RC?.[1]??0;
      if(!high) for(const x of values) if(Number.isFinite(x)) high=Math.max(high,x);
      bounds=[0,high];
    } else if(mode==='W') {
      const a=Math.max(...ranges[2].map(Math.abs));
      bounds=[-a,a];
    } else bounds=ranges[axes.indexOf(mode)];
  }
  const table=lut(stops),points=new Float32Array(fields.W.length*7);
  let n=0,wet=0;
  const {W,THL,RT,RC}=fields;
  for(let i=0;i<W.length;i++){
    if(!Number.isFinite(W[i])||!Number.isFinite(RT[i])||!Number.isFinite(THL[i])||
       !Number.isFinite(RC[i])||!Number.isFinite(values[i])) continue;
    const x=clamp((values[i]-bounds[0])/(bounds[1]-bounds[0]||1),0,1);
    const c=3*(cloud && values[i]>0?Math.max(1,Math.round(255*x)):Math.round(255*x));
    const j=7*n++;
    points[j]=(RT[i]-ranges[0][0])/(ranges[0][1]-ranges[0][0])-.5;
    points[j+1]=(THL[i]-ranges[1][0])/(ranges[1][1]-ranges[1][0])-.5;
    points[j+2]=(W[i]-ranges[2][0])/(ranges[2][1]-ranges[2][0])-.5;
    points[j+3]=table[c];points[j+4]=table[c+1];points[j+5]=table[c+2];
    points[j+6]=cloud?(RC[i]>0?.92:.54):.74;
    if(RC[i]>0) wet++;
  }
  if(!n) throw new Error('No complete samples at this level.');
  const factor=mode==='follow'?scene.factor:scales[mode];
  return {points:points.subarray(0,n*7),n,wet,stops,unit,
    ranges:ranges.map((pair,j)=>pair.map(v=>v*scales[axes[j]])),
    bounds:bounds.map(x=>x*factor)};
}
