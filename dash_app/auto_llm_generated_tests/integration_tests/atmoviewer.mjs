// Run with node --test dash_app/auto_llm_generated_tests/integration_tests/atmoviewer.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {alignProfiles,alignClock,matchProfiles,identifyDataset} from '../../atmoviewer/viewer/comparison.js';
import {resolvedProfiles,statistics,localFields,sourcesFor} from '../../atmoviewer/viewer/fields.js';

const catalog=JSON.parse(readFileSync(new URL('../../atmoviewer/viewer/atmoviewer.json',import.meta.url)));
const sample={times:[3660,3720,3840],bounds:[[3600,3660],[3660,3720],[3780,3840]],
  initial:3600,z:[0,40,135],units:'m^2/s^2',v:[[0,null,1],[2,3,4],[5,6,7]]};

test('identify distinct SAM realizations and reject conflicting clocks',()=>{
  assert.equal(new Set(catalog.datasets.map(d=>d.dataset_id)).size,catalog.datasets.length);
  for(const row of catalog.datasets) {
    const run={id:row.viewer_id,dt:row.clock.seconds_per_step,stem:row.sam_stem,steps:[60,120]};
    const meta={grid:{shape:row.grid_xyz,unit:'m'},times:run.steps.map(s=>s*run.dt)};
    assert.equal(identifyDataset(catalog,run,meta),row);
    assert.equal(identifyDataset(catalog,{...run,dt:10},meta),undefined);
    assert.equal(identifyDataset(catalog,{...run,stem:'different'},meta),undefined);
    const sidecar={...row,clock:{...row.clock,step_zero_elapsed_s:60}};
    assert.throws(()=>identifyDataset(catalog,{...run,sidecar},meta),/conflicting/);
  }
});

test('variance uses every cell in each plane and preserves a missing layer',()=>{
  const w=new Float32Array([1,2,3,4, 4,4,4,4, 1,NaN,2,3]);
  const plots=resolvedProfiles(['wp2','skw','skw_raw'],{W:w},[2,2,3]);
  assert.deepEqual([...plots.wp2],[1.25,0,NaN]);
  assert.deepEqual([...plots.skw],[0,0,NaN]);
  assert.deepEqual([...plots.skw_raw],[0,NaN,NaN]);
});

test('use (start,end] even with multiple frames, delayed clips and missing windows',()=>{
  const clock=alignClock([0,30,60,90,120,150,180,240,300],sample);
  const {frames,z,extent}=alignProfiles(clock,'wp2',sample,sample.times.length);
  assert.deepEqual(frames.map(f=>f?.[0]??null),[null,0,0,2,2,null,null,5,null]);
  assert.equal(clock[2].label,'(0, 60] s mean');
  assert.equal(frames[2][1],null);
  assert.deepEqual(z,[0,40,135]);
  assert.deepEqual(extent,[0,7]);
  const other={z:[20,90],v:[[0,-1],[1,null],[-2,3]],units:'m^3/s^3'};
  const third=alignProfiles(clock,'wp3',other,sample.times.length);
  assert.deepEqual(third.z,other.z);
  assert.deepEqual(third.frames[4],[1,null]);
  assert.equal(third.frames[5],null);
  assert.deepEqual(third.extent,[-2,3]);
});

test('timestamps alone never imply coverage between samples',()=>{
  const clock=alignClock([30,60,90,180,240],{...sample,bounds:null});
  const {frames}=alignProfiles(clock,'wp2',sample,sample.times.length);
  assert.deepEqual(frames.map(f=>f?.[0]??null),[null,0,null,null,5]);
});

test('refuse invalid coordinates, bounds, units and disjoint times',()=>{
  for(const override of [{times:[1,1,2]}, {z:[1,0,2]}, {units:'cm/s'}, {initial:null},
    {bounds:[[3600,3660],[3650,3720],[3780,3840]]}, {bounds:[[3600,3659]]}, {v:[]}])
    assert.throws(()=>{
      const bad={...sample,...override};
      alignProfiles(alignClock([60],bad),'wp2',bad,bad.times.length);
    });
  assert.throws(()=>alignClock([600,900],sample),/No overlapping/);
});

test('select only matching native fields and units, including a run without wp2',()=>{
  const variables=Object.fromEntries(statistics.map(f=>[f.id,{units:f.unit}]));
  delete variables.wm;
  Object.assign(variables,{Skw_zt:{units:'-'},wm_zt:{units:'m/s'},cloud_frac:{units:'-'},
    wprtp2:{units:'(m kg)/(s kg)'},rtp2:{units:'(kg/kg)^2'},wp4:{units:'(m^4)/(s^4)'}});
  const matches=matchProfiles(variables);
  assert.equal(Object.keys(matches).length,26);
  assert.equal(matches.skw,'Skw_zt');
  assert.equal(matches.wm,'wm_zt');
  assert.equal(matches.liq_frac,'cloud_frac');
  for(const id of ['skw_raw','rtp4','thlp4']) assert.equal(matches[id],undefined);
  assert.deepEqual(matchProfiles({rtm:{units:'g/kg'},rcm:{units:'kg/kg'},wpthlp:{units:'W/m2'},
    Skw_zm:{units:'-'},thlm:{units:'K'}}),{thlm:'thlm',rcm:'rcm'});
  const fields=localFields({fields:[{id:'W',unit:'m/s'},{id:'RT',unit:'g/kg'}]});
  assert.deepEqual(Object.keys(matchProfiles(variables,fields)),['wp2','wp3','wp4','skw','wm']);
});

test('center mixed moments before multiplication and isolate unavailable slabs',()=>{
  const ids=['wprtp','wp2rtp','wprtp2','wprtpthlp','liq_frac','rcp2','thlp4','rtm'];
  assert.deepEqual(sourcesFor(['wprtp','wp2rtp','wprtpthlp']),['W','RT','THL']);
  const inputs={W:[2,2,2,6],RT:[2,1,1,4],THL:[10,8,8,6],RC:[0,0,1,1]};
  const p=resolvedProfiles(ids,inputs,[2,2,1]);
  assert.deepEqual(ids.map(id=>p[id][0]),[2,4,2.5,-3,0.5,0.25,8,2]);
  const missing=resolvedProfiles(ids,{...inputs,THL:null,RC:[1,1,1,NaN]},[2,2,1]);
  assert.deepEqual(ids.map(id=>missing[id][0]),[2,4,2.5,NaN,NaN,NaN,NaN,2]);
});
