import {statistics} from './fields.js';

// A dataset key identifies a specific SAM realization. Matching the CLUBB
// preset is still a suggestion, never evidence about a run's forcing.
export function identifyDataset(catalog,run,meta) {
  if(!run) return;
  const candidates=catalog?.schema_version===1?catalog.datasets:[];
  const matches=candidates.filter(d=>d.viewer_id===run.id && d.sam_stem===run.stem);
  const valid=d=>d && d.viewer_id===run.id && d.sam_stem===run.stem
    && typeof d.dataset_id==='string' && typeof d.label==='string'
    && typeof d.clubb?.suggested_preset==='string' && typeof d.clubb.runtype==='string'
    && typeof d.clubb.reason==='string' && Number.isFinite(d.clubb.reference_time_initial_s)
    && Array.isArray(d.grid_xyz) && d.clock
    && d.grid_xyz.join(',')===meta.grid.shape.join(',') && meta.grid.unit==='m'
    && d.clock.basis==='sam_model_step' && d.clock.seconds_per_step===run.dt
    && Number.isFinite(d.clock.step_zero_elapsed_s)
    && run.steps.length===meta.times.length && run.steps.every((s,i)=>s*run.dt===meta.times[i]);
  const identity=d=>JSON.stringify([d.dataset_id,d.clock.step_zero_elapsed_s,d.clubb.runtype,
    d.clubb.suggested_preset,d.clubb.reference_time_initial_s]);
  const [bundled]=matches;
  const conflict=matches.length>1 || ('sidecar' in run && (
    !valid(run.sidecar) || (bundled && (!valid(bundled)||identity(run.sidecar)!==identity(bundled)))));
  if(conflict) throw Error('Check conflicting LES metadata in atmoviewer.json');
  const dataset=run.sidecar??bundled;
  if(valid(dataset)) return dataset;
}

// The native stats writer uses several spellings for the same SI units.
// Keep these field-specific. In particular, kg/kg is never silently read as g/kg.
const units={
  wp2:['m^2/s^2','m2/s2','m²/s²','m^2s^-2'], wp3:['m^3/s^3'], wp4:['(m^4)/(s^4)','m^4/s^4'],
  skw:['-','1'], wm:['m/s'], rtm:['kg/kg'], thlm:['K'], rcm:['kg/kg'], liq_frac:['-','1'],
  rtp2:['(kg/kg)^2','(kg^2)/(kg^2)'], thlp2:['K^2'], rcp2:['(kg^2)/(kg^2)','(kg/kg)^2'],
  rtp3:['(kg/kg)^3'], thlp3:['K^3'],
  wprtp:['(m kg)/(s kg)','(m/s) (kg/kg)'], wpthlp:['(m K)/s'], wprcp:['(m/s) (kg/kg)','(m kg)/(s kg)'],
  rtpthlp:['(kg K)/kg','K (kg/kg)'], rtprcp:['(kg^2)/(kg^2)','(kg/kg)^2'], thlprcp:['K (kg/kg)','(kg K)/kg'],
  wp2rtp:['(m^2 kg)/(s^2 kg)'], wp2thlp:['(m^2 K)/s^2'], wp2rcp:['(m^2 kg)/(s^2 kg)'],
  // pdf_closure_module writes <w' rt'^2> under wprtp2. The stats table
  // abbreviates its SI mixing-ratio factor to kg/kg, even for the square.
  wprtp2:['(m kg)/(s kg)','(m kg^2)/(s kg^2)','(m/s) (kg/kg)^2'],
  wpthlp2:['(m K^2)/s'], wprtpthlp:['(m kg K)/(s kg)'],
};
const aliases={skw:['Skw_zt'],wm:['wm_zt','wm'],liq_frac:['cloud_frac']};
export const notes={
  skw:'CLUBB Skw_zt uses the run’s regularization and limits. LES uses a fixed 0.0016 m²/s² offset.',
  wm:'CLUBB mean velocity can include prescribed motion. LES shows the mean of saved W.',
  liq_frac:'CLUBB estimates cloud probability from the PDF. LES counts cells with RC > 0.',
};
const compact=s=>typeof s==='string'?s.replace(/\s/g,''):'';
function compatible(id,unit) {
  const spec=statistics.find(f=>f.id===id);
  return spec && Object.hasOwn(units,id) && [spec.unit,...units[id]].some(u=>compact(u)===compact(unit));
}

export function supportsProfile({id,unit}) {
  return Object.hasOwn(units,id) && unit===statistics.find(f=>f.id===id)?.unit;
}

export function matchProfiles(variables,fields=statistics) {
  const matches={};
  for(const field of fields) {
    if(!supportsProfile(field)) continue;
    const {id}=field;
    const name=(aliases[id]??[id]).find(key=>compatible(id,variables?.[key]?.units));
    if(name) matches[id]=name;
  }
  return matches;
}

function increasing(a) {
  return Array.isArray(a)&&a.length>0&&a.every((v,i)=>Number.isFinite(v)&&(!i||a[i-1]<v));
}

// All times in seconds. A missing first hour, missing records and a restart
// must not shift later samples or extend a record beyond its averaging window.
export function alignClock(sceneTimes,{times,bounds,initial}) {
  if(!increasing(times)||!increasing(sceneTimes)||!Number.isFinite(initial))
    throw Error('Check the experiment start and output timestamps.');
  if(bounds!=null && (!Array.isArray(bounds)||bounds.length!==times.length||bounds.some((b,i)=>
      !Array.isArray(b)||b.length!==2||!Number.isFinite(b[0])||b[1]!==times[i]||
      b[0]>=b[1]||(i>0&&b[0]<times[i-1]))))
    throw Error('The output windows overlap or disagree with the timestamps.');
  const frames=[];
  let index=0;
  for(const elapsed of sceneTimes) {
    const t=elapsed+initial;
    while(index<times.length&&times[index]<t) index++;
    if(index===times.length || (bounds?t<=bounds[index][0]:t!==times[index])) {
      frames.push(null);
      continue;
    }
    const end=times[index]-initial;
    frames.push({index,label:bounds?'('+ (bounds[index][0]-initial)+', '+end+'] s mean':end+' s · exact time'});
  }
  if(!frames.some(Boolean)) throw Error('No overlapping '+(bounds?'averaging windows':'timestamps')+' for this LES case.');
  return frames;
}

export function alignProfiles(clock,id,{z,units,v},timeCount) {
  if(!compatible(id,units)) throw Error('Unexpected units for '+id+'.');
  if(!increasing(z)||z[0]<0||!Array.isArray(v)||v.length!==timeCount||
      v.some(row=>!Array.isArray(row)||row.length!==z.length))
    throw Error('Expected one '+id+' profile per time on increasing heights in meters.');
  let lo=Infinity,hi=-Infinity,last=-1;
  const frames=clock.map(sample=>{
    if(!sample) return null;
    const row=v[sample.index];
    if(last!==sample.index) {
      last=sample.index;
      for(const x of row) if(Number.isFinite(x)) {lo=Math.min(x,lo);hi=Math.max(x,hi);}
    }
    return row;
  });
  if(!Number.isFinite(lo)) throw Error('No valid '+id+' during LES coverage.');
  return {z,frames,extent:[lo,hi]};
}
