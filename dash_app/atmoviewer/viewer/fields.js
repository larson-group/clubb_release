// Same instantaneous, scalar-level statistics as the SAM profile files.
// Repeated factors denote powers of deviations from each plane's own mean.
export const statistics=[
  ["wp2", "Vertical velocity variance", "m2 s-2", "Velocity", "W W", "mean(w'^2)"],
  ["wp3", "Third moment of w", "m3 s-3", "Velocity", "W W W", "mean(w'^3)"],
  ["wp4", "Fourth moment of w", "m4 s-4", "Velocity", "W W W W", "mean(w'^4)"],
  ["skw", "Regularized skewness", "1", "Velocity", "W", "wp3 / (wp2 + 0.0016 m2 s-2)^1.5"],
  ["skw_raw", "Skewness of w", "1", "Velocity", "W", "wp3 / wp2^1.5 (undefined for zero variance)"],
  ["wm", "Mean vertical velocity", "m s-1", "Means", "W", "mean(w)"],
  ["rtm", "Mean total water", "kg kg-1", "Means", "RT", "mean(rt)"],
  ["thlm", "Mean liquid water potential temperature", "K", "Means", "THL", "mean(thl)"],
  ["rcm", "Mean cloud water", "kg kg-1", "Means", "RC", "mean(rc)"],
  ["liq_frac", "Liquid cloud fraction", "1", "Means", "RC", "fraction of cells with RC > 0 (liquid only)"],
  ["rtp2", "Total water variance", "kg2 kg-2", "Scalar moments", "RT RT", "mean(rt'^2)"],
  ["thlp2", "Temperature variance", "K2", "Scalar moments", "THL THL", "mean(thl'^2)"],
  ["rcp2", "Cloud water variance", "kg2 kg-2", "Scalar moments", "RC RC", "mean(rc'^2)"],
  ["rtp3", "Third moment of total water", "kg3 kg-3", "Scalar moments", "RT RT RT", "mean(rt'^3)"],
  ["thlp3", "Third moment of temperature", "K3", "Scalar moments", "THL THL THL", "mean(thl'^3)"],
  ["rtp4", "Fourth moment of total water", "kg4 kg-4", "Scalar moments", "RT RT RT RT", "mean(rt'^4)"],
  ["thlp4", "Fourth moment of temperature", "K4", "Scalar moments", "THL THL THL THL", "mean(thl'^4)"],
  ["wprtp", "Total water flux", "m s-1 kg kg-1", "Fluxes and covariances", "W RT", "mean(w' rt')"],
  ["wpthlp", "Liquid water potential temperature flux", "K m s-1", "Fluxes and covariances", "W THL", "mean(w' thl')"],
  ["wprcp", "Cloud water flux", "m s-1 kg kg-1", "Fluxes and covariances", "W RC", "mean(w' rc')"],
  ["rtpthlp", "Total water and temperature", "K kg kg-1", "Fluxes and covariances", "RT THL", "mean(rt' thl')"],
  ["rtprcp", "Total and cloud water", "kg2 kg-2", "Fluxes and covariances", "RT RC", "mean(rt' rc')"],
  ["thlprcp", "Temperature and cloud water", "K kg kg-1", "Fluxes and covariances", "THL RC", "mean(thl' rc')"],
  ["wp2rtp", "Squared w and total water", "m2 s-2 kg kg-1", "Mixed moments", "W W RT", "mean(w'^2 rt')"],
  ["wp2thlp", "Squared w and temperature", "K m2 s-2", "Mixed moments", "W W THL", "mean(w'^2 thl')"],
  ["wp2rcp", "Squared w and cloud water", "m2 s-2 kg kg-1", "Mixed moments", "W W RC", "mean(w'^2 rc')"],
  ["wprtp2", "w and squared total water", "m s-1 kg2 kg-2", "Mixed moments", "W RT RT", "mean(w' rt'^2)"],
  ["wpthlp2", "w and squared temperature", "K2 m s-1", "Mixed moments", "W THL THL", "mean(w' thl'^2)"],
  ["wprtpthlp", "w, total water and temperature", "K m s-1 kg kg-1", "Mixed moments", "W RT THL", "mean(w' rt' thl')"],
].map(([id,name,unit,group,product,formula])=>{
  const factors=product.split(' ');
  return {id,name,unit,group,factors,formula,sources:[...new Set(factors)].join(' ')};
});

const rawUnits={W:'m/s',RT:'kg/kg',THL:'K',RC:'kg/kg'};
export function localFields(meta) {
  const sources=new Set(meta.fields.filter(f=>rawUnits[f.id]===f.unit?.trim()).map(f=>f.id));
  return statistics.filter(field=>field.factors.every(s=>sources.has(s)));
}

export function sourcesFor(ids) {
  return [...new Set(statistics.filter(f=>ids.includes(f.id)).flatMap(f=>f.factors))];
}

// Read each input once per frame, and form moments only for the selected
// profiles. A missing sample invalidates that slab for dependent plots only.
export function resolvedProfiles(ids,inputs,[nx,ny,nz]) {
  const n=nx*ny, output={}, averages={};
  for(const id of ids) output[id]=new Float64Array(nz).fill(NaN);
  const fields=statistics.filter(f=>ids.includes(f.id)&&f.factors.every(s=>inputs[s]));
  for(let k=0;k<nz;k++) {
    const start=k*n,end=start+n;
    for(const [source,values] of Object.entries(inputs)) {
      if(!values) continue;
      let sum=0;
      for(let i=start;i<end;i++) sum+=values[i];
      averages[source]=sum/n;
    }
    for(const {id,factors} of fields) {
      if(!factors.every(s=>Number.isFinite(averages[s]))) continue;
      const [a,b,c,d]=factors;
      const x=inputs[a],y=inputs[b],u=inputs[c],v=inputs[d];
      const ax=averages[a],ay=averages[b],au=averages[c],av=averages[d];
      let sum=0;
      if(id==='liq_frac') {
        for(let i=start;i<end;i++) if(x[i]>0) sum++;
      } else if(id==='skw'||id==='skw_raw') {
        let variance=0;
        for(let i=start;i<end;i++) {
          const w=x[i]-ax;
          variance+=w*w;sum+=w*w*w;
        }
        const base=variance/n+(id==='skw'?0.0016:0);
        output[id][k]=base>0?(sum/n)/base**1.5:NaN;
        continue;
      } else if(d) {
        for(let i=start;i<end;i++) sum+=(x[i]-ax)*(y[i]-ay)*(u[i]-au)*(v[i]-av);
      } else if(c) {
        for(let i=start;i<end;i++) sum+=(x[i]-ax)*(y[i]-ay)*(u[i]-au);
      } else if(b) {
        for(let i=start;i<end;i++) sum+=(x[i]-ax)*(y[i]-ay);
      } else {
        output[id][k]=ax;
        continue;
      }
      output[id][k]=sum/n;
    }
  }
  return output;
}
