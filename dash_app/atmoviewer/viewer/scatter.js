// The same orthographic basis projects both the WebGL points and the axis ticks.
const clamp=(x,a,b)=>Math.max(a,Math.min(x,b));
const dot=(u,v)=>u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
const norm=x=>Math.hypot(x[0],x[1]);
const mid=(a,b)=>[(a[0]+b[0])/2,(a[1]+b[1])/2];

function program(gl) {
  const p=gl.createProgram();
  function attach(type,source){
    const s=gl.createShader(type);
    gl.shaderSource(s,source);gl.compileShader(s);
    if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    gl.attachShader(p,s);gl.deleteShader(s);
  }
  attach(gl.VERTEX_SHADER,`#version 300 es
    layout(location=0) in vec3 position;
    layout(location=1) in vec4 tint;
    uniform vec3 horizontal, vertical;
    uniform vec2 origin, scale;
    uniform float diameter;
    out vec4 color;
    void main(){
      gl_Position=vec4(origin+scale*vec2(dot(horizontal,position),dot(vertical,position)),0,1);
      gl_PointSize=diameter;
      color=tint;
    }`);
  attach(gl.FRAGMENT_SHADER,`#version 300 es
    precision highp float;
    in vec4 color;
    out vec4 pixel;
    void main(){
      float r=length(gl_PointCoord-.5)*2.;
      float a=color.a*(1.-smoothstep(.50,1.,r));
      pixel=vec4(color.rgb*a,a);
    }`);
  gl.linkProgram(p);
  if(!gl.getProgramParameter(p,gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  gl.useProgram(p);
  return Object.fromEntries(['horizontal','vertical','origin','scale','diameter']
    .map(name=>[name,gl.getUniformLocation(p,name)]));
}

export function projection(yaw,pitch,w,h,zoom) {
  const s=Math.sin(yaw),c=Math.cos(yaw),a=Math.sin(pitch),b=Math.cos(pitch);
  const horizontal=[c,s,0],vertical=[s*a,-c*a,-b],depth=[s*b,-c*b,a];
  const unit=Math.min((w-73)/1.42,(h-(h<240?47:81))/1.74)*zoom;
  const x=w/2+9,y=h/2-(h<240?12:10);
  const point=p=>[x+unit*dot(horizontal,p),y+unit*dot(vertical,p)];
  return {horizontal,vertical,depth,unit,x,y,point};
}

function axes(ctx,cam,ranges,w,h) {
  const {depth,point}=cam;
  const near=depth.map(d=>d>=0?.5:-.5);
  const left=cam.horizontal.map(d=>d>=0?-.5:.5);
  function line(a,b,color,width=1) {
    ctx.strokeStyle=color;ctx.lineWidth=width;
    ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.stroke();
  }
  // Draw the floor and the two back walls. Swap sides as the camera orbits.
  for(let j=0;j<3;j++) {
    const p=[0,0,0],i=(j+1)%3,k=(j+2)%3;p[j]=-near[j];
    const wall=(u,v)=>{p[i]=u;p[k]=v;return point(p);};
    ctx.beginPath();
    for(const q of [[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]]) ctx.lineTo(...wall(...q));
    ctx.closePath();ctx.fillStyle=j===2?'#22354c99':'#23375055';ctx.fill();
    for(let t=0;t<=4;t++) {
      const v=t/4-.5,color=t===0||t===4?'#47607a':'#30465d';
      line(wall(v,-.5),wall(v,.5),color);line(wall(-.5,v),wall(.5,v),color);
    }
  }
  const compact=h<238||w<312;
  const text=(value,x,y,color,title=false,angle=0)=>{
    ctx.font=(title?'600 ':'')+(compact?10:title?13:11)+'px '+(title?'system-ui':'ui-monospace,Menlo,monospace');
    const half=ctx.measureText(value).width/2;
    const dx=half*Math.abs(Math.cos(angle))+7*Math.abs(Math.sin(angle));
    const dy=half*Math.abs(Math.sin(angle))+7*Math.abs(Math.cos(angle));
    ctx.save();ctx.translate(clamp(x,dx+1,w-dx-1),clamp(y,dy+1,h-dy-1));ctx.rotate(angle);
    ctx.textAlign='center';ctx.textBaseline='middle';
    ctx.strokeStyle='#122033';ctx.lineJoin='round';ctx.lineWidth=3;
    ctx.strokeText(value,0,0);ctx.fillStyle=color;ctx.fillText(value,0,0);ctx.restore();
  };
  const names=['rₜ (g/kg)','θₗ (K)','w (m/s)'];
  const colors=['#67e3d2','#ffbc86','#abbfff'];
  for(const j of [0,1,2]) {
    const p=j===2?[left[0],left[1],0]:[near[0],near[1],-.5];
    const at=t=>{p[j]=t-.5;return point(p);};
    const first=at(0),last=at(1),m=mid(first,last);
    const d=[last[0]-first[0],last[1]-first[1]],length=norm(d);
    const angle=Math.atan2(d[1]*Math.sign(d[0]),Math.abs(d[0]));
    const normal=j===2?[-1,0]:[-Math.sin(angle),Math.cos(angle)];
    line(first,last,colors[j]+'bd',1.3);
    const [lo,hi]=ranges[j];
    // Keep the two base-axis scales readable when stacked above/below the scene.
    if(compact && j<2) {
      const rtRight=cam.horizontal[0]*cam.horizontal[1]<=0;
      const center=w*((j===0)===rtRight?.75:.25);
      const endpoints=[lo,hi].map(v=>String(Number(v.toPrecision(5))));
      if(d[0]<0) endpoints.reverse();
      text(names[j],center,h-22,colors[j],true);
      text(endpoints.join(' → '),center,h-8,'#c5d6e8');
      continue;
    }
    if(length<45) continue;
    const decimals=clamp(2-Math.floor(Math.log10(hi-lo)),0,5);
    const steps=length>255?4:length>115?2:1;
    for(let i=0;i<=steps;i++){
      const q=at(i/steps),v=lo+(hi-lo)*i/steps;
      const label=String(+v.toFixed(decimals));
      const offset=j===2?9+label.length*3:(compact?10:14);
      const shift=j===2?0:(i===0?1:i===steps?-1:0)*(label.length>3?2.1:1.45);
      line(q,[q[0]+normal[0]*4,q[1]+normal[1]*4],colors[j]);
      text(label,q[0]+normal[0]*offset+d[0]/length*shift*9,
        q[1]+normal[1]*offset+d[1]/length*shift*9,'#c5d6e8');
    }
    if(j===2) text(names[j],last[0],last[1]-(compact?13:22),colors[j],true);
    else {
      const offset=compact?24:34;
      text(names[j],m[0]+normal[0]*offset,m[1]+normal[1]*offset,colors[j],true,angle);
    }
  }
}

// Bucket-sort the translucent samples from back to front when the view changes.
function depthOrder(points,depth) {
  const count=points.length/7,order=new Uint32Array(count);
  const bins=new Uint32Array(256),keys=new Uint8Array(count);
  for(let i=0,j=0;i<count;i++,j+=7) {
    const z=points[j]*depth[0]+points[j+1]*depth[1]+points[j+2]*depth[2];
    keys[i]=Math.floor(128+144*z);bins[keys[i]]++;
  }
  for(let i=1;i<bins.length;i++) bins[i]+=bins[i-1];
  for(let i=count-1;i>=0;i--) order[--bins[keys[i]]]=i;
  return order;
}

export class ScatterView {
  constructor(){
    const el=this.el=document.getElementById('jointView');
    this.grid=document.getElementById('jointGrid');
    this.canvas=document.getElementById('jointDots');
    this.init();
    this.reset();
    this.observer=new ResizeObserver(()=>this.redraw());
    this.observer.observe(el);
    this.canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();});
    this.canvas.addEventListener('webglcontextrestored',()=>{this.init();this.redraw();});
    const pointers=new Map();
    const span=()=>{const [p,q]=[...pointers.values()];return Math.hypot(p.clientX-q.clientX,p.clientY-q.clientY);};
    el.onpointerdown=e=>{
      if(e.button!==0||e.target.closest('button')) return;
      el.setPointerCapture(e.pointerId);pointers.set(e.pointerId,e);
    };
    el.onpointermove=e=>{
      const p=pointers.get(e.pointerId);
      if(!p) return;
      const size=pointers.size===2?span():0;
      pointers.set(e.pointerId,e);
      if(size) this.zoomBy(span()/size);
      else this.rotate((p.clientX-e.clientX)*.009,(e.clientY-p.clientY)*.009);
    };
    el.onlostpointercapture=el.onpointercancel=e=>pointers.delete(e.pointerId);
    el.onwheel=e=>{e.preventDefault();this.zoomBy(Math.exp(-e.deltaY*.0016));};
    el.ondblclick=()=>this.reset();
    el.onkeydown=e=>{
      const dir={ArrowLeft:[.1,0],ArrowRight:[-.1,0],ArrowDown:[0,-.1],ArrowUp:[0,.1]}[e.key];
      if(dir) this.rotate(...dir);
      else if(e.key==='Home') this.reset();
      else if(['+','=','-'].includes(e.key)) this.zoomBy(e.key==='-'?.8:1.25);
      else return;
      e.preventDefault();
    };
    document.getElementById('jointReset').onclick=()=>this.reset();
    document.getElementById('jointIn').onclick=()=>this.zoomBy(1.25);
    document.getElementById('jointOut').onclick=()=>this.zoomBy(.8);
  }
  init() {
    const gl=this.gl=this.canvas.getContext('webgl2',{alpha:true,depth:false,antialias:false});
    if(!gl) throw new Error('WebGL unavailable for this panel.');
    this.u=program(gl);
    gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,gl.createBuffer());
    for(const i of [0,1]) {
      gl.enableVertexAttribArray(i);
      gl.vertexAttribPointer(i,i?4:3,gl.FLOAT,false,28,i?12:0);
    }
    this.changed=true;
  }
  reset() {this.yaw=-.66;this.pitch=.39;this.zoom=1;this.redraw();}
  zoomBy(scale) {this.zoom=clamp(this.zoom*scale,.65,5);this.redraw();}
  rotate(x,y) {this.yaw+=x;this.pitch=clamp(this.pitch+y,.035,1.55);this.redraw();}
  set(plot) {this.plot=plot;this.changed=true;this.redraw();}
  redraw(){
    if(this.queued) return;
    this.queued=requestAnimationFrame(()=>{this.queued=0;this.draw();});
  }
  draw(){
    const {el,gl,u,grid,canvas,plot}=this,w=el.clientWidth,h=el.clientHeight;
    if(w<70||h<50||gl.isContextLost()) return;
    const ratio=Math.min(2,window.devicePixelRatio||1);
    for(const c of [grid,canvas]) {
      if(c.width!==Math.round(w*ratio)) c.width=Math.round(w*ratio);
      if(c.height!==Math.round(h*ratio)) c.height=Math.round(h*ratio);
    }
    const ctx=grid.getContext('2d');
    ctx.setTransform(ratio,0,0,ratio,0,0);ctx.clearRect(0,0,w,h);
    gl.viewport(0,0,canvas.width,canvas.height);gl.clear(gl.COLOR_BUFFER_BIT);
    if(!plot) return;
    const cam=projection(this.yaw,this.pitch,w,h,this.zoom);
    axes(ctx,cam,plot.ranges,w,h);
    const {points}=plot;
    if(this.changed) gl.bufferData(gl.ARRAY_BUFFER,points,gl.DYNAMIC_DRAW);
    this.changed=false;
    const order=depthOrder(points,cam.depth);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,order,gl.DYNAMIC_DRAW);
    gl.uniform3fv(u.horizontal,cam.horizontal);gl.uniform3fv(u.vertical,cam.vertical);
    gl.uniform2f(u.origin,2*cam.x/w-1,1-2*cam.y/h);
    gl.uniform2f(u.scale,2*cam.unit/w,-2*cam.unit/h);
    const base=clamp(3.2*Math.sqrt(cam.unit/235)*Math.pow(9200/order.length,.18),1.7,7);
    gl.uniform1f(u.diameter,base*ratio);
    gl.drawElements(gl.POINTS,order.length,gl.UNSIGNED_INT,0);
  }
}
