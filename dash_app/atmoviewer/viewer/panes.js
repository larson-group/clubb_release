// A split view has one flexible child and one dockable, resizable pane.
const clamp=(x,min,max)=>Math.max(min,Math.min(max,x));
const root=document.getElementById('workspace');
const panes=[];
const key='atmoviewer.stack.v1';
let saved;
try {saved=JSON.parse(localStorage.getItem(key));} catch {}
const stack={
  first:['joint','profiles'].includes(saved?.first)?saved.first:null,
  edge:saved?.edge==='left'?'left':'right',
  width:Number.isFinite(saved?.width)?saved.width:null,
  height:Number.isFinite(saved?.height)?saved.height:null
};
function rememberStack(){
  try {localStorage.setItem(key,JSON.stringify(stack));} catch {}
}
function layout(){
  if(panes.length!==2) return;
  const canStack=panes.every(p=>p.visible) && root.clientWidth>=755 && root.clientHeight>=485;
  const stacking=canStack && !!stack.first;
  if(stacking) root.dataset.stack=stack.first;
  else delete root.dataset.stack;
  const button=document.getElementById('stackPlots');
  button.hidden=!canStack;
  button.setAttribute('aria-pressed',stacking);
  button.title=stacking?'Separate the plots':'Stack PDF and profiles vertically';
  button.textContent=stacking?'Unstack':'Stack';
  for(const pane of panes) pane.arrange(canStack,stacking);
  for(const pane of panes) pane.onLayout?.();
}
export class DockPane {
  constructor(joint=false) {
    this.joint=joint;
    const ids=joint?['viewGroup','joint','jointToggle','jointDock','jointGrip','jointDivider','jointTarget']:
      ['workspace','profiles','profileToggle','dock','grip','divider','dockTarget'];
    [this.workspace,this.pane,this.toggleButton,this.dock,this.grip,this.divider,this.targetEl]=
      ids.map(id=>document.getElementById(id));
  }
  layout(){layout();}
  arrange(canStack,stacking) {
    const box=stacking?root:this.workspace;
    const w=box.clientWidth,h=box.clientHeight;
    const narrow=w<755 && (h>=385 || w<560);
    const rowOnly=this.joint && h<455 && w>=590;
    const disabled=edge=>edge.startsWith('stack-')?!canStack:
      ['left','right'].includes(edge)?narrow&&!rowOnly:rowOnly;
    const preferred=this.options.side;
    let side=disabled(preferred)?(rowOnly?'right':'bottom'):preferred;
    const order=stack.first===this.pane.id?'top':'bottom';
    if(stacking) side=this.joint?order:stack.edge;
    this.side=side;
    const column=side==='bottom'||side==='top';
    const span=column?h:w;
    const min=Math.max(0,Math.min(stacking?(column?255:350):
      column?(this.joint?285:230):(this.joint?338:288),Math.floor(span*.53)-4));
    const max=Math.max(min,span-(column?(stacking?224:235):358));
    const pref=(stacking?stack:this.options)[column?'height':'width'];
    const initial=stacking?(column?h*.53:Math.max(405,w*.33)):
      this.joint?(column?h*.52:Math.max(385,w*.46)):(column?h*.43:Math.max(330,w*.255));
    const size=clamp(Math.round(pref??initial),min,max);
    this.bounds={size,min,max};
    this.workspace.dataset.dock=side;
    this.workspace.style.setProperty('--paneSize',size+'px');
    if(stacking && this.joint) root.style.setProperty('--jointHeight',size+'px');
    this.dock.value=stacking?'stack-'+order:side;
    for(const option of this.dock.options) option.disabled=disabled(option.value);
    this.pane.hidden=this.divider.hidden=!this.visible;
    this.toggleButton.setAttribute('aria-pressed',this.visible);
    this.divider.setAttribute('aria-orientation',column?'horizontal':'vertical');
    this.divider.setAttribute('aria-label',this.joint?'Resize joint PDF':stacking?'Resize plot column':'Resize LES statistics');
    for(const [key,value] of Object.entries({valuemin:min,valuemax:max,valuenow:size}))
      this.divider.setAttribute('aria-'+key,value);
    if(!this.visible) this.onHide?.();
  }
  installLayout() {
    const divider=this.divider,grip=this.grip,target=this.targetEl;
    panes.push(this);
    const other=()=>panes.find(p=>p!==this);
    const move=side=>{
      if(side?.startsWith('stack-')){
        if(!stack.first) stack.edge=root.dataset.dock==='left'?'left':'right';
        stack.first=side==='stack-top'?this.pane.id:other().pane.id;
      } else {
        stack.first=null;
        if(side) this.options.side=side;
      }
      this.layout();this.save();rememberStack();
    };
    if(this.joint) document.getElementById('stackPlots').onclick=()=>move(root.dataset.stack?null:'stack-top');
    const sizes=()=>root.dataset.stack?stack:this.options;
    const saveSize=()=>root.dataset.stack?rememberStack():this.save();
    this.dock.onchange=()=>move(this.dock.value);
    this.layoutObserver=new ResizeObserver(()=>this.layout());
    this.layoutObserver.observe(this.workspace);
    const vertical=()=>['left','right'].includes(this.side);
    const direction=()=>['left','top'].includes(this.side)?1:-1;
    const resize=n=>{
      sizes()[vertical()?'width':'height']=clamp(n,this.bounds.min,this.bounds.max);
      this.layout();
    };
    divider.onkeydown=e=>{
      const keys=vertical()?['ArrowLeft','ArrowRight']:['ArrowUp','ArrowDown'];
      if(!keys.includes(e.key))return;
      e.preventDefault();resize(this.bounds.size+direction()*(e.key===keys[0]?-16:16));saveSize();
    };
    divider.ondblclick=()=>{sizes().width=sizes().height=null;this.layout();saveSize();};
    divider.onpointerdown=e=>{
      if(e.button!==0)return;
      const coord=p=>vertical()?p.clientX:p.clientY;
      const x=coord(e),size=this.bounds.size;
      divider.setPointerCapture(e.pointerId);
      divider.onpointermove=p=>resize(size+(coord(p)-x)*direction());
      divider.onlostpointercapture=()=>{divider.onpointermove=null;saveSize();};
    };
    grip.onpointerdown=e=>{
      if(e.button!==0)return;
      grip.setPointerCapture(e.pointerId);
      const rect=(root.dataset.stack?root:this.workspace).getBoundingClientRect();
      const peer=other().pane,drop=peer.getBoundingClientRect();
      let next;
      grip.onpointermove=p=>{
        if(Math.hypot(p.clientX-e.clientX,p.clientY-e.clientY)<8&&!next)return;
        const x=(p.clientX-rect.left)/rect.width,y=(p.clientY-rect.top)/rect.height;
        if(!document.getElementById('stackPlots').hidden && p.clientX>=drop.left && p.clientX<=drop.right &&
          p.clientY>=drop.top && p.clientY<=drop.bottom) {
          const half=p.clientY<drop.top+drop.height/2?'top':'bottom';
          next='stack-'+half;target.hidden=true;peer.dataset.drop=half;return;
        }
        delete peer.dataset.drop;
        const distance={left:x,top:y,right:1-x,bottom:1-y};
        next=[...this.dock.options].filter(o=>!o.disabled && !o.value.startsWith('stack-')).map(o=>o.value)
          .sort((a,b)=>distance[a]-distance[b])[0];
        target.dataset.side=next;
        target.textContent='Dock '+next;
        target.hidden=false;
      };
      grip.onpointerup=()=>{if(next)move(next);};
      grip.onlostpointercapture=()=>{
        grip.onpointermove=grip.onpointerup=null;
        target.hidden=true;delete peer.dataset.drop;
      };
    };
  }
}
