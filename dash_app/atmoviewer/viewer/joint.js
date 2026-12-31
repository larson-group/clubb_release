import {DockPane} from './panes.js';
import {units,compatible,height,cloudLevel,samples} from './samples.js';
import {icon} from './icons.js';
import {ScatterView} from './scatter.js';

const $=id=>document.getElementById(id);
const key='atmoviewer.joint.v1';
const clamp=(x,min,max)=>Math.max(min,Math.min(max,x));
const fmt=(n,d=4)=>String(Number(n.toPrecision(d))).replace('-','−');

function settings(){
  let s;
  try{s=JSON.parse(localStorage.getItem(key));}catch{}
  return {visible:s?.visible===true,locked:s?.locked===true,
    side:['right','left','top','bottom'].includes(s?.side)?s.side:'right',
    width:Number.isFinite(s?.width)?s.width:null,height:Number.isFinite(s?.height)?s.height:null,
    // Older settings saved RC even when the user never chose a color.
    mode:[...Object.keys(units),'follow'].includes(s?.mode) && (s.mode!=='RC'||s.colorChosen)?s.mode:'follow',
    colorChosen:!!s?.colorChosen,
    axes:s?.axes==='frame'?'frame':'run'};
}

export class JointPanel extends DockPane {
  constructor(mark){
    super(true);
    this.mark=mark;
    this.options=settings();
    this.serial=0;
    this.installLayout();
    this.levels=new Map();
    this.slider=$('jointLevel');
    $('jointColor').value=this.options.mode;
    $('jointColor').onchange=e=>{this.options.mode=e.target.value;this.options.colorChosen=true;this.save();this.draw();};
    $('jointAxes').onchange=e=>{this.options.axes=e.target.value;this.save();this.draw();};
    this.toggleButton.onclick=()=>{
      if(document.body.classList.contains('expanded')) {
        $('expand').click();this.options.visible=true;
      } else this.options.visible=!this.options.visible;
      this.save();this.layout();
      if(this.visible) this.start();
      else this.hide();
    };
    $('closeJoint').onclick=()=>this.toggleButton.click();
    this.slider.oninput=()=>this.setLevel(this.slider.valueAsNumber);
    $('levelUp').onclick=()=>this.setLevel(this.base+1);
    $('levelDown').onclick=()=>this.setLevel(this.base-1);
    $('jointLock').onclick=()=>{
      this.options.locked=!this.options.locked;
      this.preview=null;this.save();
      if(this.base!=null) {this.showLevel();this.refresh();}
    };
  }
  save(){try{localStorage.setItem(key,JSON.stringify(this.options));}catch{}}
  get visible(){return !!this.supported&&this.options.visible;}
  get k(){return this.preview??this.base;}
  open(run,meta,worker){
    this.hide();
    this.meta=meta;this.worker=worker;this.run=run;this.current=null;this.target=null;
    this.supported=compatible(meta);
    this.toggleButton.hidden=!this.supported;
    this.layout();
    if(!this.supported) return;
    this.slider.max=meta.grid.shape[2]-1;
    this.base=run?this.levels.get(run.id):null;
    $('jointAxes').value=run?.layerBounds?this.options.axes:'frame';
    $('jointAxes').disabled=!run?.layerBounds;
    if(this.visible) this.start();
  }
  start(){
    if(this.base==null && this.current) this.initial(this.current);
    if(this.base!=null) {this.showLevel();this.refresh();}
  }
  initial(scene){
    this.base=cloudLevel(this.meta.grid,scene.id==='RC'&&!scene.anomaly?scene.data:null);
    this.showLevel();
  }
  setLevel(k){
    if(!this.visible) return;
    this.base=clamp(k,0,Number(this.slider.max));
    if(this.run) this.levels.set(this.run.id,this.base);
    this.preview=null;this.showLevel();this.refresh(45);
  }
  hover(k){
    if(!this.visible||this.base==null||this.options.locked||this.preview===k) return;
    this.preview=k;
    this.showLevel();this.refresh(k==null?0:65);
  }
  showLevel(){
    const {k,slider}=this,g=this.meta.grid,locked=this.options.locked;
    const label=g.unit==='m'?fmt(height(g,k),5)+' m':'Level '+(k+1);
    slider.value=k;
    slider.style.setProperty('--pct',100*k/Number(slider.max)+'%');
    slider.setAttribute('aria-valuetext',label);
    $('jointHeight').textContent=label;
    this.showIndex();
    $('levelUp').disabled=k>=Number(slider.max);$('levelDown').disabled=k<=0;
    const lock=$('jointLock');
    lock.title=locked?'Unlock height to follow the profile cursor':'Lock height while inspecting profiles';
    lock.setAttribute('aria-label',lock.title);lock.setAttribute('aria-pressed',locked);
    lock.replaceChildren(icon(locked?'lock':'unlock'));
    this.mark(k,height(g,k));
  }
  showIndex(){
    const g=this.meta.grid,k=this.display?.k;
    // The slider and red plane track the requested height. The footer always
    // identifies the layer whose points and statistics are still on screen.
    $('jointIndex').textContent=k!=null && k!==this.k
      ? 'Showing '+(g.unit==='m'?fmt(height(g,k),5)+' m':'level '+(k+1))
      : (this.preview!=null?'Preview ':'Level ')+(this.k+1)+' / '+g.shape[2];
  }
  updating(){
    if(this.updateTimer!=null) return;
    $('jointView').setAttribute('aria-busy','true');
    $('jointStatus').replaceChildren();
    // One timer per continuous drag, even as individual reads are superseded.
    this.updateTimer=setTimeout(()=>{
      const spinner=document.createElement('span');
      spinner.className='spinner';
      spinner.setAttribute('aria-hidden','true');
      $('jointStatus').replaceChildren(spinner,'Updating…');
    },180);
  }
  status(message=''){
    clearTimeout(this.updateTimer);this.updateTimer=null;
    $('jointView').removeAttribute('aria-busy');
    $('jointStatus').textContent=message;
  }
  cancel(){
    if(!this.pending) return;
    clearTimeout(this.pending.timer);
    this.pending.resolve();this.pending=null;
    this.worker.postMessage({type:'layer',index:null});
  }
  clear(message=''){
    this.display=null;this.plot?.set(null);
    this.pane.removeAttribute('data-frame');this.pane.removeAttribute('data-level');
    this.status(message);
    $('jointCount').textContent=$('jointTime').textContent='';
    $('jointLegend').style.visibility='hidden';
  }
  hide(){
    this.preview=null;this.cancel();this.result=null;
    this.clear();this.mark(null,null);
  }
  // Start the layer reads alongside the scene request. Only the corresponding
  // accepted frame may present these samples, even after a rapid seek.
  prime(index,delay=0){
    this.target=index;
    if(!this.visible || this.k==null) return;
    const k=this.k;
    if(this.pending?.index===index && this.pending.k===k) return;
    this.cancel();
    if(this.result?.index===index && this.result.k===k && !this.result.error) return;
    const serial=++this.serial;
    const job={index,k,serial};
    job.done=new Promise(resolve=>{job.resolve=resolve;});
    this.pending=job;
    const send=()=>this.worker.postMessage({type:'layer',index,k,serial});
    if(delay) job.timer=setTimeout(send,delay); else send();
  }
  accept(data){
    const job=this.pending;
    if(!job||data.serial!==job.serial) return;
    this.result=data;this.pending=null;job.resolve();
  }
  async waitFor(index){
    while(this.visible&&this.target===index&&this.pending) await this.pending.done;
  }
  async refresh(delay=0){
    if(this.target==null) return;
    const i=this.target;
    if(!this.display) this.status('Reading layer…');
    else if(this.display.k!==this.k) this.updating();
    else this.status();
    this.prime(i,delay);
    const job=this.pending;
    if(job) {
      await job.done;
      if(this.result?.serial!==job.serial) return;
    }
    if(this.target===i && this.current?.index===i) this.present(this.current);
  }
  async prepare(scene){
    if(!this.visible) return;
    if(this.base==null) {this.initial(scene);this.prime(scene.index);}
    await this.waitFor(scene.index);
  }
  present(scene){
    this.current=scene;
    if(!this.visible) return;
    if(this.result?.index!==scene.index || this.result.k!==this.k) return;
    this.draw(this.result);
  }
  fail(){
    this.cancel();this.result=null;this.current=null;this.target=null;
    this.clear();
  }
  layerError(message){
    // Retain the last good layer only within the same simulation frame.
    if(this.display?.index===this.current.index) this.status(message);
    else this.clear(message);
    const b=document.createElement('button');b.className='retry';b.textContent='Retry';
    b.onclick=()=>this.refresh();
    $('jointStatus').append(b);
  }
  draw(data=this.display){
    const scene=this.current;
    if(!this.visible||!data||!scene||data.k!==this.k||data.index!==scene.index) return;
    if(data.error) return this.layerError(data.error);
    try {
      const {index,k,fields}=data;
      const n=fields.W.length;
      const limits=$('jointAxes').value==='run'?
        Object.fromEntries(Object.entries(this.run.layerBounds).map(([id,b])=>[id,b[k]])):null;
      const mode=this.options.mode;
      const plot=samples(fields,limits,mode,{...scene,...scene.style,values:scene.data.subarray(k*n,(k+1)*n)});
      this.plot??=new ScatterView();
      this.plot.set(plot);
      this.display=data;this.status();this.showIndex();
      this.pane.dataset.frame=index;this.pane.dataset.level=k;
      $('jointTime').textContent=scene.time;
      $('jointCount').textContent=plot.n.toLocaleString('en-US')+' cells · '+fmt(plot.wet/plot.n*100,3)+'% cloudy';
      $('jointCount').title=plot.wet+' cells with RC > 0 of '+plot.n+' complete samples';
      $('jointLegend').style.visibility='';
      $('jointKind').textContent=mode==='follow'?scene.id+(scene.anomaly?' anomaly':''):'LES samples';
      $('jointLo').textContent=mode==='RC'?'Dry · 0':fmt(plot.bounds[0],3);
      $('jointHi').textContent=fmt(plot.bounds[1],3)+' '+plot.unit;
      $('jointLegend').classList.toggle('liquid',mode==='RC');
      const stops=mode==='RC'?plot.stops.slice(1):plot.stops;
      $('jointRamp').style.background=mode==='RC'&&!plot.bounds[1]?'#ffd45c':
        'linear-gradient(to right,'+stops.map(([p,c])=>c+' '+p*100+'%').join(',')+')';
      $('jointView').setAttribute('aria-label',plot.n+' cells at '+$('jointHeight').textContent+
        ', total water in g/kg, liquid water potential temperature in K, vertical velocity in m/s');
    } catch(e) {this.layerError(e.message);}
  }
}
