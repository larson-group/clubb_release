import {DockPane} from './panes.js';
import {openProfiles} from './readers.js';
import {icon} from './icons.js';
import {localFields} from './fields.js';
import {notes,supportsProfile} from './comparison.js';

const $=id=>document.getElementById(id);
const node=(tag,cls,text)=>{
  const el=document.createElement(tag);
  el.className=cls;
  if(text!=null) el.textContent=text;
  return el;
};
const clamp=(x,min,max)=>Math.max(min,Math.min(max,x));
const colors=['#60e5cd','#ffb576','#86bfff','#cda9ff','#f18f99'];
const storageKey='atmoviewer.profiles.v1';
const sides=['right','left','top','bottom'];
const prettyUnit=unit=>unit==='1'?'unitless':unit.replaceAll('-1','⁻¹').replaceAll('-2','⁻²')
  .replaceAll('-3','⁻³').replaceAll('-4','⁻⁴').replaceAll('2','²').replaceAll('3','³').replaceAll('4','⁴');
const fmt=(x,d=3)=>!Number.isFinite(x)?'—':x===0?'0':
  (Math.abs(x)<.001||Math.abs(x)>=1e4?x.toExponential(d-1):String(Number(x.toPrecision(d)))).replaceAll('-','−');
function settings(){
  let s;
  try {s=JSON.parse(localStorage.getItem(storageKey));} catch {}
  return {visible:s?.visible!==false,side:sides.includes(s?.side)?s.side:'right',
    width:Number.isFinite(s?.width)?s.width:null,height:Number.isFinite(s?.height)?s.height:null,
    plots:Array.isArray(s?.plots)?[...new Set(s.plots.filter(x=>typeof x==='string'))]:['wp2'],
    frameScale:Array.isArray(s?.frameScale)?s.frameScale:[]};
}

export function plotBounds(...series) {
  let lo=Infinity,hi=-Infinity;
  for(const samples of series) for(let i=0;i<samples.length;i++) {
    const v=samples[i];
    if(Number.isFinite(v)){lo=Math.min(v,lo);hi=Math.max(v,hi);}
  }
  if(!Number.isFinite(lo)||(!lo&&!hi)) return [0,1];
  if(hi===lo) return [Math.min(0,lo),Math.max(0,hi)];
  // Positive moments include zero. Means such as THL can have a large offset.
  if(lo>0 && lo<2*(hi-lo)) lo=0;
  if(hi<0 && -hi<2*(hi-lo)) hi=0;
  const raw=(hi-lo)/4,mag=10**Math.floor(Math.log10(raw));
  const tick=([1,1.25,1.5,2,2.5,3,4,5,6,8,10].find(n=>n*mag>=raw)??10)*mag;
  return [Math.floor(lo/tick)*tick,Math.ceil(hi/tick)*tick];
}

function localProfiles(meta) {
  const g=meta.grid,nz=g.shape[2];
  const z=g.heights??Array.from({length:nz},(_,k)=>g.origin[2]+(k+.5)*g.spacing[2]);
  const fields=localFields(meta).map(field=>({
    ...field,loaded:new Set(),extent:[Infinity,-Infinity],
    load(){return this.values??=new Float64Array(nz*meta.times.length).fill(NaN);},
  }));
  return {fields,z,derived:true};
}

function drawClubb(ctx,row,z,x,y) {
  ctx.save();
  ctx.strokeStyle=ctx.fillStyle='#ffb576';ctx.lineWidth=2.2;ctx.setLineDash([6,4]);
  let first=-1;
  for(let i=0;i<=row.length;i++) {
    if(Number.isFinite(row[i])) {
      if(first<0) {first=i;ctx.beginPath();ctx.moveTo(x(row[i]),y(z[i]));}
      else ctx.lineTo(x(row[i]),y(z[i]));
    } else if(first!==-1) {
      if(i===first+1) {
        ctx.beginPath();ctx.arc(x(row[first]),y(z[first]),2.5,0,2*Math.PI);ctx.fill();
      } else ctx.stroke();
      first=-1;
    }
  }
  ctx.restore();
}

function paint(card,z,index,cursor,levelIndex,comparison) {
  const {canvas,values,extent}=card;
  const color=comparison?colors[0]:card.color;
  if(card.el.style.getPropertyValue('--lineColor')!==color) card.el.style.setProperty('--lineColor',color);
  const w=canvas.clientWidth,h=canvas.clientHeight;
  if(!values||index===null||!w||!h) return;
  const row=values.subarray(index*z.length,(index+1)*z.length);
  const other=comparison?.frames[index];
  const [lo,hi]=card.auto?plotBounds(row,other??[]):comparison?plotBounds(extent,comparison.extent):
    extent[0]===extent[1]?[0,1]:extent;
  const ratio=Math.min(2,window.devicePixelRatio||1);
  if(canvas.width!==Math.round(w*ratio)) canvas.width=Math.round(w*ratio);
  if(canvas.height!==Math.round(h*ratio)) canvas.height=Math.round(h*ratio);
  const ctx=canvas.getContext('2d');
  ctx.setTransform(ratio,0,0,ratio,0,0); ctx.clearRect(0,0,w,h);
  const left=43,right=w-25,top=15,bottom=h-27;
  const zTop=Math.max(z.at(-1)+(z.at(-1)-z.at(-2))/2,comparison?.z.at(-1)??0);
  const x=v=>left+(v-lo)*(right-left)/(hi-lo);
  const y=v=>bottom-v*(bottom-top)/zTop;
  card.levelAt=py=>{
    const height=(bottom-py)/(bottom-top)*zTop;
    let k=0;
    while(k+1<z.length && height>(z[k]+z[k+1])/2) k++;
    return k;
  };
  function line(x0,y0,x1,y1,stroke) {
    ctx.strokeStyle=stroke;ctx.lineWidth=1;
    ctx.beginPath();ctx.moveTo(x0,y0);ctx.lineTo(x1,y1);ctx.stroke();
  }
  ctx.font='11px ui-monospace,Menlo,monospace';
  ctx.fillStyle='#9caec3';ctx.textBaseline='middle';ctx.textAlign='right';
  const tick=zTop/clamp(Math.floor((bottom-top)/48),2,10);
  const step=[50,100,200,250,500,1000,2000,2500,5000,10000,20000].find(n=>n>=tick)||tick;
  for(let v=0;v<zTop;v+=step) {
    line(left,y(v),right,y(v),'#293849');
    ctx.fillText(fmt(v/1000),left-9,y(v));
  }
  const divisions=w>=365?4:2;
  for(let i=0;i<=divisions;i++) {
    const v=lo+(hi-lo)*i/divisions,px=x(v);
    line(px,top,px,bottom,'#253546');
    const label=fmt(v,3);
    ctx.textAlign='center';
    const half=ctx.measureText(label).width/2;
    ctx.fillText(label,clamp(px,half+1,w-half-1),bottom+15);
  }
  if(lo<=0&&hi>=0) line(x(0),top,x(0),bottom,'#607286');
  const base=x(clamp(0,lo,hi));
  let peak=-1,first=-1;
  for(let i=0;i<=row.length;i++) {
    if(i<row.length&&Number.isFinite(row[i])) {
      if(peak<0||Math.abs(row[i])>Math.abs(row[peak])) peak=i;
      if(first===-1) {first=i;ctx.beginPath();ctx.moveTo(x(row[i]),y(z[i]));}
      else ctx.lineTo(x(row[i]),y(z[i]));
    } else if(first!==-1) {
      ctx.lineWidth=2;ctx.strokeStyle=color;ctx.lineJoin='round';ctx.stroke();
      ctx.lineTo(base,y(z[i-1]));ctx.lineTo(base,y(z[first]));ctx.closePath();
      ctx.fillStyle=color+'22';ctx.fill();first=-1;
    }
  }
  if(other) drawClubb(ctx,other,comparison.z,x,y);
  card.clubb.hidden=!comparison&&!card.message;
  if(!comparison && card.message) card.clubb.replaceChildren(card.message);
  if(comparison) {
    const target=cursor==null?null:z[cursor];
    const heights=comparison.z;
    let j=-1;
    if(other) for(let i=0;i<other.length;i++) {
      if(target==null) {
        if(Number.isFinite(other[i]) && (j<0||Math.abs(other[i])>Math.abs(other[j]))) j=i;
      } else if(target>=heights[0]&&target<=heights.at(-1)&&
          (j<0||Math.abs(heights[i]-target)<Math.abs(heights[j]-target))) j=i;
    }
    card.clubb.replaceChildren(node('span','',target==null?'CLUBB peak':'CLUBB nearest'),
      node('span','level',j<0?'—':fmt(heights[j],5)+' m'),node('strong','',fmt(other?.[j],4)));
  }
  if(levelIndex!=null) {
    ctx.lineWidth=1.6;
    line(left,y(z[levelIndex]),right,y(z[levelIndex]),'#ff656c');
  }
  const k=cursor??peak;
  card.readout.replaceChildren();
  if(k<0) {
    card.readout.textContent='Undefined for this frame';
    canvas.setAttribute('aria-label',card.field.name+' undefined');return;
  }
  const px=x(row[k]),py=y(z[k]);
  ctx.setLineDash([3,4]);line(left,py,right,py,color+'84');ctx.setLineDash([]);
  if(Number.isFinite(row[k])) {
    ctx.fillStyle=color;ctx.strokeStyle='#0a1522';ctx.lineWidth=1.5;
    ctx.beginPath();ctx.arc(px,py,4.3,0,2*Math.PI);ctx.fill();ctx.stroke();
  }
  const level=fmt(z[k],5)+' m',value=fmt(row[k],4);
  card.readout.title=cursor===null?'Signed value at the largest absolute magnitude':'Value at the selected model level';
  card.readout.append(node('span','',comparison?(cursor===null?'LES peak':'LES'):(cursor===null?'Peak':'At height')),node('span','level',level),
    node('strong','',value));
  canvas.setAttribute('aria-label',card.field.name+', '+value+' '+prettyUnit(card.field.unit)+' at '+level+'. Use up or down to select a level.');
}

export class ProfilePanel extends DockPane {
  constructor(markHeight) {
    super();
    this.markHeight=markHeight;
    this.options=settings();
    this.cards=new Map();
    this.index=null;
    this.cursor=null;
    this.observer=new ResizeObserver(()=>this.paint());
    this.observer.observe($('plotGrid'));
    this.installLayout();
    $('clearComparison').onclick=()=>this.compare(null);
    $('profileToggle').onclick=()=>{
      if(innerWidth<755 && !$('joint').hidden) {
        $('closeJoint').click();this.options.visible=true;
      } else if(document.body.classList.contains('expanded')) {
        $('expand').click();this.options.visible=true;
      } else this.options.visible=!this.options.visible;
      this.layout();this.save();
      if(this.visible&&!this.model) this.load();
      else if(this.pendingPlots(this.index).length) this.refresh();
    };
    $('closeProfiles').onclick=()=>$('profileToggle').click();
    $('addPlot').onclick=()=>{
      $('plotSearch').value='';this.choices();
      $('plotPicker').showModal();$('plotSearch').focus();
    };
    $('closePicker').onclick=$('plotDone').onclick=()=>$('plotPicker').close();
    $('plotSearch').oninput=()=>this.choices();
    $('matchesOnly').onclick=()=>{
      this.onlyMatches=!this.onlyMatches;
      this.choices();
    };
  }
  save() {try {localStorage.setItem(storageKey,JSON.stringify(this.options));} catch {}}
  get visible() {return !!this.run?.profiles&&this.options.visible;}
  pendingPlots(index) {
    if(index==null||!this.visible||!this.model?.derived) return [];
    return this.model.fields.filter(f=>this.cards.has(f.id)&&!f.loaded.has(index)).map(f=>f.id);
  }
  compare(selection) {
    this.comparison?.dispose();
    this.comparison=selection?{...selection,series:new Map()}:null;
    this.onlyMatches=false;
    $('comparison').hidden=!selection;
    $('compareTime').textContent='';
    if(selection) {
      $('compareName').textContent=selection.label;
      $('compareName').title=selection.label;
      if(!$('profiles').offsetWidth) $('profileToggle').click();
      if(this.model) this.showMatch();
    } else this.onComparisonRemoved?.();
    this.syncPlots();
    if($('plotPicker').open) this.choices();
  }
  matched(field) {
    return this.comparison?.available.includes(field.id)&&supportsProfile(field);
  }
  showMatch() {
    const visible=[...this.cards.values()].find(card=>this.matched(card.field));
    const id=visible?.field.id??this.model.fields.find(f=>this.matched(f))?.id;
    if(!id) return;
    if(!visible) this.toggle(id);
    this.cards.get(id)?.el.scrollIntoView({block:'nearest'});
  }
  syncPlots() {
    const current=this.comparison;
    for(const [id,card] of this.cards) {
      card.message=null;
      card.caution.hidden=true;
      card.clubb.hidden=true;
      if(!current) continue;
      if(!this.matched(card.field)) {
        card.message=node('span','lesOnly','LES only · '+(['skw_raw','rtp4','thlp4'].includes(id)
          ?'No matching CLUBB statistic':'Unavailable in this run'));
        continue;
      }
      card.caution.hidden=!notes[id];
      if(!current.series.has(id)) {
        current.series.set(id,{pending:true});
        current.load(id).then(profile=>{
          if(this.comparison!==current) return;
          current.series.set(id,{profile});
          this.syncPlots();
        },error=>{
          if(this.comparison!==current) return;
          current.series.set(id,{error});
          this.syncPlots();
        });
      }
      const entry=current.series.get(id);
      if(entry.pending) card.message=node('span','','Loading CLUBB…');
      if(entry.error) {
        const retry=card.message=node('button','retry','CLUBB unavailable · Retry');
        retry.title=entry.error.message;
        retry.onclick=()=>{current.series.delete(id);this.syncPlots();};
      }
    }
    this.paint();
  }
  open(run,meta,dataset) {
    this.dataset=dataset;
    this.onlyMatches=false;
    this.comparison?.dispose();
    this.comparison=null;
    $('comparison').hidden=true;
    this.abort?.abort();
    this.run=run;this.meta=meta;this.model=null;this.index=null;
    for(const card of this.cards.values()) this.observer.unobserve(card.canvas);
    this.inspect(null);this.cards.clear();$('plotGrid').replaceChildren();
    $('profileTime').textContent='';$('profileStatus').replaceChildren();
    $('profileToggle').hidden=!run?.profiles;
    $('downloadProfiles').hidden=true;$('addPlot').disabled=true;
    if($('plotPicker').open) $('plotPicker').close();
    this.layout();
    if(this.visible) this.load();
  }
  async load() {
    this.abort?.abort();
    const {signal}=this.abort=new AbortController();
    $('profileStatus').textContent='Loading profiles…';
    try {
      const model=this.run.profiles.derived?localProfiles(this.meta):await openProfiles(this.run,this.meta,signal);
      if(signal.aborted) return;
      this.model=model;
      $('addPlot').disabled=false;
      if(model.url) {$('downloadProfiles').href=model.url;$('downloadProfiles').hidden=false;}
      $('downloadProfiles').title='Download all resolved profiles in this run';
      this.fill();
      if(this.comparison) this.showMatch();
      if(this.pendingPlots(this.index).length) this.refresh();
    } catch(e) {
      if(signal.aborted) return;
      const retry=node('button','retry','Retry');
      retry.onclick=()=>this.load();
      $('profileStatus').replaceChildren(e.message+' ',retry);
    }
  }
  frame(i,time,plots) {
    if(plots && this.model?.derived) for(const field of this.model.fields) {
      const row=plots[field.id];
      if(!row) continue;
      field.loaded.add(i);
      field.load().set(row,i*row.length);
      for(const v of row) if(Number.isFinite(v)) {
        field.extent[0]=Math.min(field.extent[0],v);
        field.extent[1]=Math.max(field.extent[1],v);
      }
    }
    this.index=i;
    if(!this.run?.profiles) return;
    $('profileTime').textContent=time;
    $('profiles').dataset.frame=i??'';
    this.paint();
  }
  markSlice(k) {
    this.sliceIndex=k;
    this.paint();
  }
  inspect(k) {
    this.cursor=k;
    this.markHeight(k==null?null:this.model.z[k],k);
    this.paint();
  }
  paint() {
    if(!this.model||!this.visible) return;
    if(this.comparison) {
      $('compareTime').textContent=this.comparison.labels[this.index]??'No CLUBB sample at this time';
    }
    for(const card of this.cards.values()) {
      if(this.model.derived) card.extent=plotBounds(card.field.extent);
      card.canvas.hidden=this.index===null;
      card.readout.hidden=this.index===null;
      if(this.index===null) card.clubb.hidden=true;
      else paint(card,this.model.z,this.index,this.cursor,this.sliceIndex,this.comparison?.series.get(card.field.id)?.profile);
    }
  }
  choices() {
    const q=$('plotSearch').value.trim().toLowerCase();
    const list=$('plotChoices');
    list.replaceChildren();
    $('matchesOnly').hidden=!this.comparison;
    $('matchesOnly').setAttribute('aria-pressed',String(!!this.onlyMatches));
    let group;
    for(const f of this.model.fields) {
      const match=this.matched(f);
      if(this.comparison&&this.onlyMatches&&!match) continue;
      if(![f.id,f.name,f.group,f.sources].join(' ').toLowerCase().includes(q)) continue;
      if(group!==f.group) {group=f.group;list.append(node('h3','',group));}
      const b=node('button','choice');
      b.dataset.plot=f.id;b.title=f.formula+' · '+prettyUnit(f.unit);
      b.setAttribute('aria-pressed',this.options.plots.includes(f.id));
      b.append(node('code','',f.id),node('span','',f.name));
      if(match) b.append(node('small','matched','CLUBB'));
      b.append(icon('check'));
      b.onclick=()=>{
        this.toggle(f.id);b.setAttribute('aria-pressed',this.options.plots.includes(f.id));
      };
      list.append(b);
    }
    if(!list.childElementCount) list.append(node('p','','No matching statistics.'));
    this.count();
  }
  count() {
    const matched=this.model.fields.filter(f=>this.matched(f)).length;
    $('plotCount').textContent=this.cards.size+' of '+this.model.fields.length+' selected'+
      (this.comparison?' · '+matched+' with CLUBB':'');
  }
  toggle(id) {
    const selected=this.options.plots;
    if(selected.includes(id)) this.options.plots=selected.filter(k=>k!==id);
    else selected.push(id);
    this.save();this.inspect(null);
    if(this.model) {this.fill();this.count();}
    if(this.pendingPlots(this.index).length) this.refresh();
  }
  fill() {
    const grid=$('plotGrid');
    for(const [id,card] of this.cards) if(!this.options.plots.includes(id)) {
      card.el.remove();this.observer.unobserve(card.canvas);this.cards.delete(id);
    }
    for(const id of this.options.plots) {
      const f=this.model.fields.find(f=>f.id===id);
      if(f&&!this.cards.has(id)) this.addCard(f);
    }
    $('profileStatus').textContent=this.cards.size?'':'Choose Add plot to show a vertical profile.';
    grid.hidden=!this.cards.size;
    this.syncPlots();
  }
  addCard(field) {
    const id=field.id,el=node('article','plot'),head=node('div','plotHead');
    el.dataset.plot=id;
    const color=id==='wp2'?colors[0]:colors[this.model.fields.indexOf(field)%colors.length];
    el.style.setProperty('--lineColor',color);
    const label=field.name.replace(/^Temperature /,'Liquid water θ ').replace(/(and|of) temperature$/,'$1 liquid water θ');
    const title=node('h3','',label);
    const zoom=node('button','plotScale'),remove=node('button','removePlot');
    remove.title='Remove '+id;remove.setAttribute('aria-label',remove.title);remove.append(icon('x'));
    remove.onclick=()=>this.toggle(id);
    head.append(node('code','',id),node('span','plotUnit',prettyUnit(field.unit)),zoom,remove);
    const canvas=node('canvas','profileChart'),readout=node('div','profileReadout');
    canvas.tabIndex=0;canvas.setAttribute('role','img');
    const note=node('div','plotNote','Loading…');
    const meta=node('div','plotMeta');
    const formula=field.formula.replaceAll("'",'′').replaceAll('^2','²').replaceAll('^3','³').replaceAll('^4','⁴');
    const info=node('span','plotFormula',formula);
    info.title=field.name+' · '+field.formula+' · from '+field.sources;
    meta.append(node('span','','Height (km)'),info);
    const clubb=node('div','profileReadout clubb');
    clubb.hidden=true;
    const caution=node('div','plotCaution',notes[id]);
    caution.hidden=true;
    el.append(head,title,meta,note,canvas,readout,clubb,caution);
    if(this.run.id.startsWith('lba')&&field.sources.includes('THL'))
      el.append(node('div','plotCaution','Saved THL · no ice correction'));
    const card={el,canvas,field,color,readout,clubb,caution,auto:this.options.frameScale.includes(id)};
    this.cards.set(id,card);$('plotGrid').append(el);this.observer.observe(canvas);
    const syncScale=()=>{
      zoom.textContent=card.auto?'Frame':this.model.derived?'Loaded':'Run';
      zoom.title=card.auto?(this.model.derived?'Scale over loaded frames':'Scale over the entire run'):'Fit this frame';
      zoom.setAttribute('aria-label',id+' horizontal scale · '+zoom.title);
    };
    syncScale();
    zoom.onclick=()=>{
      card.auto=!card.auto;
      const a=this.options.frameScale.filter(k=>k!==id);
      this.options.frameScale=card.auto?[...a,id]:a;
      this.save();syncScale();this.paint();
    };
    canvas.onpointermove=e=>{
      if(!card.levelAt||e.pointerType==='touch') return;
      const k=card.levelAt(e.clientY-canvas.getBoundingClientRect().top);
      if(k!==this.cursor) this.inspect(k);
    };
    canvas.onpointerleave=canvas.onblur=()=>this.inspect(null);
    canvas.onclick=e=>{
      if(!card.levelAt) return;
      this.inspect(card.levelAt(e.clientY-canvas.getBoundingClientRect().top));
      if(this.sliceIndex!=null) this.selectSlice?.(this.cursor);
    };
    canvas.onkeydown=e=>{
      if(e.key==='Escape') this.inspect(null);
      if(!['ArrowUp','ArrowDown'].includes(e.key)) return;
      e.preventDefault();
      this.inspect(clamp((this.cursor??0)+(e.key==='ArrowUp'?1:-1),0,this.model.z.length-1));
    };
    const load=async()=>{
      note.textContent='Loading…';
      try {
        const values=await field.load();
        if(this.cards.get(id)!==card) return;
        card.values=values;card.extent=plotBounds(values);
        note.hidden=true;el.dataset.loaded='true';this.paint();
      } catch(e) {
        if(this.cards.get(id)!==card) return;
        const b=node('button','retry','Retry');b.onclick=load;
        note.replaceChildren('Profile unavailable ',b);
      }
    };
    load();
  }
  onHide() {this.inspect(null);}
}
