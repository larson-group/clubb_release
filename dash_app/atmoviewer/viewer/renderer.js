import {Landscape} from './landscape.js';

// Cartesian direct volume rendering. Coordinates on the GPU are in units of
// the longest side. The camera and the scale annotations share one projection.
const vert = '#version 300 es\n'+
'void main(){ vec2 v=vec2((gl_VertexID<<1)&2,gl_VertexID&2); gl_Position=vec4(v*2.-1.,0.,1.); }';
const frag = `#version 300 es
precision highp float;
precision highp sampler3D;
uniform sampler3D field;
uniform sampler2D ramp;
uniform highp sampler2D heightMap;
uniform sampler2D shadowMap;
uniform bool stretched;
uniform vec3 eye, forward, right, up, extent, dims;
uniform vec2 resolution, offset, bounds;
uniform float lens, density, cutoff, quality;
uniform bool bipolar, sunlit;
out vec4 color;

float sampleAt(vec3 p) {
  p=clamp(p,vec3(0.),vec3(1.));
  if(stretched) p.z=textureLod(heightMap,vec2(p.z,.5),0.).r;
  return textureLod(field,p,0.).r;
}
float normalizeValue(float v) {
  return clamp((v-bounds.x)/(bounds.y-bounds.x),0.,1.);
}
float powerAt(float v) {
  float n=normalizeValue(v);
  return bipolar? abs(n*2.-1.):n;
}
void main() {
  vec2 uv=(gl_FragCoord.xy-resolution*.5-offset)/resolution.y;
  vec3 dir=normalize(forward*lens+right*uv.x+up*uv.y);
  vec3 inv=sign(dir+vec3(1e-9))/max(abs(dir),vec3(1e-7));
  vec3 nearPlane=(-.5*extent-eye)*inv, farPlane=(.5*extent-eye)*inv;
  vec3 entry=min(nearPlane,farPlane), leave=max(nearPlane,farPlane);
  float from=max(max(entry.x,entry.y),max(entry.z,0.));
  float to=min(min(leave.x,leave.y),leave.z);
  if(from>=to) discard;
  // Sample at sub-cell intervals along the ray. Account for sample distance
  // in the optical depth so a lower interaction resolution keeps similar opacity.
  vec3 rate=dir / extent * dims;
  if(stretched) rate.z*=2.5;
  float distanceInCells=length(rate)*(to-from);
  int steps=int(clamp(ceil(distanceInCells*quality),1.,640.));
  float dt=(to-from)/float(steps);
  float opticalStep=density*dt*100.;
  float jitter=.5;
  vec3 p=(eye+dir*(from+dt*jitter))/extent+.5;
  vec3 inc=dir*dt/extent;
  vec3 light=(sunlit?vec3(-.24,.96,.54):vec3(-.52,-.24,1.))/dims;
  vec4 sum=vec4(0.);
  for(int i=0;i<640;i++) {
    if(i>=steps || sum.a>.993) break;
    float v=sampleAt(p);
    float s=powerAt(v);
    if(s>cutoff && !isnan(v)) {
      float amount=smoothstep(cutoff,min(cutoff+.22,1.),s);
      float a=1.-exp(-opticalStep*amount*(.32+1.38*s));
      float shade=powerAt(sampleAt(p+light*1.6));
      float above=powerAt(sampleAt(p+light*4.));
      if(isnan(shade)) shade=0.;
      if(isnan(above)) above=0.;
      float lighting=clamp(1.07+.91*(s-shade)-.35*above,.43,1.34);
      vec3 c=textureLod(ramp,vec2((normalizeValue(v)*255.+.5)/256.,.5),0.).rgb;
      if(sunlit) {
        // Warm highlights on exposed cloud edges, diffuse skylight in shadow.
        float obstruction=powerAt(sampleAt(p+light*8.));
        if(isnan(obstruction)) obstruction=0.;
        float exposure=clamp(1.05+.68*(s-shade)-.47*above-.5*obstruction,.05,1.);
        c=mix(vec3(.37,.486,.628),vec3(1.09,1.064,.998),exposure)*(.88+.15*s);
      } else c*=lighting*(.91+.15*p.z);
      sum+=vec4(c,1.)*(1.-sum.a)*a;
    }
    p+=inc;
  }
  if(sunlit && dir.z<0. && to==leave.z) {
    vec2 floorUV=(eye.xy+dir.xy*to)/extent.xy+.5;
    float shadow=textureLod(shadowMap,floorUV,.7).r;
    sum+=vec4(.035,.072,.123,1.)*(1.-sum.a)*shadow*min(.64,1.65*density);
  }
  color=sum;
}`;

const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const mul=(a,k)=>a.map(x=>x*k);
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const zero=[0,0,0];

// Invert physical height to the source texture's fractional layer index.
// Keep the original scalar samples and the true domain aspect ratio.
export function heightLookup(grid,length=2048) {
  const z=grid.heights;
  if(!z) return new Float32Array(1);
  const map=new Float32Array(length);
  let j=0;
  for(let i=0;i<length;i++) {
    const h=grid.origin[2]+grid.spacing[2]*z.length*(i+.5)/length;
    while(j<z.length-2 && z[j+1]<h) j++;
    const t=clamp((h-z[j])/(z[j+1]-z[j]),0,1);
    map[i]=(j+t+.5)/z.length;
  }
  return map;
}

// Project cloud water onto the domain floor. This is a visual cue for height,
// not a radiative-transfer calculation. The original volume stays untouched.
export function cloudFootprint(data,grid,ceiling) {
  const [nx,ny,nz]=grid.shape;
  const [dx,dy,dz]=grid.spacing;
  const map=new Uint8Array(nx*ny);
  for(let k=0;k<nz;k++) {
    const height=grid.heights?grid.heights[k]-grid.origin[2]:(k+.5)*dz;
    const ox=Math.round(.18*height/dx),oy=Math.round(.58*height/dy);
    for(let y=oy;y<ny;y++) {
      let src=(k*ny+y)*nx,dst=(y-oy)*nx+ox;
      for(let x=0;x<nx-ox;x++,src++,dst++) {
        if(data[src]>0) map[dst]=Math.min(255,map[dst]+176*data[src]/ceiling);
      }
    }
  }
  return map;
}

export function makeRamp(stops) {
  const bytes=new Uint8Array(256*4);
  for(let i=0;i<256;i++) {
    const t=i/255;
    let j=1;
    while(j<stops.length-1 && stops[j][0]<t) j++;
    const [u,a]=stops[j-1], [v,b]=stops[j];
    for(let k=0;k<3;k++) {
      const channel=hex=>parseInt(hex.slice(1+2*k,3+2*k),16);
      bytes[4*i+k]=Math.round(channel(a)+(channel(b)-channel(a))*(t-u)/(v-u));
    }
    bytes[4*i+3]=255;
  }
  return bytes;
}

function program(gl,fragment=frag) {
  const p=gl.createProgram();
  for(const [type,code] of [[gl.VERTEX_SHADER,vert],[gl.FRAGMENT_SHADER,fragment]]) {
    const s=gl.createShader(type);
    gl.shaderSource(s,code); gl.compileShader(s);
    if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    gl.attachShader(p,s); gl.deleteShader(s);
  }
  gl.linkProgram(p);
  if(!gl.getProgramParameter(p,gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  gl.useProgram(p);
  return p;
}

// Normalized cell faces, including both boundaries when the stride does not
// divide the grid. Infer interior z faces midway between saved scalar levels.
export function latticeFaces(grid,step){
  return grid.shape.map((n,axis)=>{
    const edges=[0];
    for(let i=step;i<n;i+=step){
      if(axis===2 && grid.heights){
        const z=(grid.heights[i-1]+grid.heights[i])/2;
        edges.push((z-grid.origin[2])/(n*grid.spacing[2]));
      } else edges.push(i/n);
    }
    edges.push(1);
    return edges;
  });
}

export class VolumeView {
  constructor(frame,onError) {
    this.frame=frame;
    this.land=frame.querySelector('#land');
    this.landscape=true;
    this.canvas=frame.querySelector('#volume');
    this.back=frame.querySelector('#back');
    this.front=frame.querySelector('#front');
    this.lattice=frame.querySelector('#lattice');
    this.slice=document.createElement('canvas');
    this.slice.id='levelOverlay';
    this.slice.setAttribute('aria-hidden','true');
    this.front.after(this.slice);
    this.onError=onError;
    this.reset();
    this.initialize();
    this.canvas.addEventListener('webglcontextlost',e=>{
      e.preventDefault(); this.lost=true; onError('Graphics context lost. Waiting for the GPU to recover.');
    });
    this.canvas.addEventListener('webglcontextrestored',()=>{
      this.lost=false; this.initialize();
      if(this.data) this.setVolume(this.data,this.grid,this.style);
      onError('');
    });
    this.controls();
    this.observer=new ResizeObserver(()=>this.request());
    this.observer.observe(frame);
  }
  initialize() {
    const gl=this.gl=this.canvas.getContext('webgl2',{alpha:true,antialias:false,depth:false,premultipliedAlpha:true});
    if(!gl) throw new Error('WebGL 2 is unavailable. Open this page in a browser with hardware acceleration enabled.');
    this.linear=!!gl.getExtension('OES_texture_float_linear');
    this.maxSize=gl.getParameter(gl.MAX_3D_TEXTURE_SIZE);
    const p=program(gl);
    this.u={};
    for(let i=0;i<gl.getProgramParameter(p,gl.ACTIVE_UNIFORMS);i++) {
      const key=gl.getActiveUniform(p,i).name;
      this.u[key]=gl.getUniformLocation(p,key);
    }
    this.textureShape=null;
    this.tex=gl.createTexture(); this.lut=gl.createTexture(); this.levels=gl.createTexture(); this.shadows=gl.createTexture();
    for(const [unit,tex,target] of [[0,this.tex,gl.TEXTURE_3D],[1,this.lut,gl.TEXTURE_2D],[2,this.levels,gl.TEXTURE_2D],[3,this.shadows,gl.TEXTURE_2D]]) {
      gl.activeTexture(gl.TEXTURE0+unit); gl.bindTexture(target,tex);
      const filter=(unit===0||unit===2)&&!this.linear?gl.NEAREST:gl.LINEAR;
      for(const k of [gl.TEXTURE_MIN_FILTER,gl.TEXTURE_MAG_FILTER]) gl.texParameteri(target,k,filter);
      for(const k of [gl.TEXTURE_WRAP_S,gl.TEXTURE_WRAP_T,gl.TEXTURE_WRAP_R]) gl.texParameteri(target,k,gl.CLAMP_TO_EDGE);
    }
    gl.uniform1i(this.u.field,0); gl.uniform1i(this.u.ramp,1); gl.uniform1i(this.u.heightMap,2); gl.uniform1i(this.u.shadowMap,3);
  }
  setVolume(data,grid,style) {
    if(grid.kind!=='cartesian') throw new Error('This scene expects a Cartesian grid.');
    if(grid.shape.some(n=>n>this.maxSize)) throw new Error('This GPU supports a maximum of '+this.maxSize+' cells along each axis.');
    this.data=data; this.grid=grid; this.style=style;
    const gl=this.gl;
    gl.activeTexture(gl.TEXTURE0);
    if(this.textureShape===grid.shape) {
      gl.texSubImage3D(gl.TEXTURE_3D,0,0,0,0,...grid.shape,gl.RED,gl.FLOAT,data);
    } else {
      gl.texImage3D(gl.TEXTURE_3D,0,gl.R32F,...grid.shape,0,gl.RED,gl.FLOAT,data);
      this.textureShape=grid.shape;
    }
    gl.activeTexture(gl.TEXTURE1);
    gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,256,1,0,gl.RGBA,gl.UNSIGNED_BYTE,makeRamp(style.stops));
    const map=heightLookup(grid);
    gl.activeTexture(gl.TEXTURE2);
    gl.texImage2D(gl.TEXTURE_2D,0,gl.R32F,map.length,1,0,gl.RED,gl.FLOAT,map);
    gl.uniform1i(this.u.stretched,grid.heights?1:0);
    gl.activeTexture(gl.TEXTURE3);
    const [nx,ny]=grid.shape;
    gl.pixelStorei(gl.UNPACK_ALIGNMENT,1);
    gl.texImage2D(gl.TEXTURE_2D,0,gl.R8,style.cloud?nx:1,style.cloud?ny:1,0,gl.RED,
      gl.UNSIGNED_BYTE,style.cloud?cloudFootprint(data,grid,style.bounds[1]):new Uint8Array(1));
    gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR_MIPMAP_LINEAR);
    gl.generateMipmap(gl.TEXTURE_2D);
    if(gl.getError()!==gl.NO_ERROR) throw new Error('The GPU could not load this volume. Try a smaller grid.');
    this.request();
  }
  setPlaying(value) {
    if(this.playing===value) return;
    this.playing=value;
    this.request();
  }
  setLandscape(enabled) {
    this.landscape=enabled;
    this.land.hidden=!enabled;
    this.frame.classList.toggle('daylight',enabled);
    this.request();
  }
  gutter() {
    return parseFloat(getComputedStyle(this.frame).getPropertyValue('--gutter'))||0;
  }
  reset() {
    const aspect=(this.frame.clientWidth-this.gutter())/Math.max(1,this.frame.clientHeight);
    this.yaw=this.landscape ? .323+Math.min(.267,.178*aspect) : .59;
    this.pitch=this.landscape ? .092 : .435; this.zoom=1; this.pan=[0,0];
    this.request();
  }
  zoomBy(factor) { this.zoom=clamp(this.zoom*factor,.45,7); this.request(true); }
  request(moving=false) {
    if(moving) {
      this.coarse=true;
      clearTimeout(this.restore);
      this.restore=setTimeout(()=>{ this.coarse=false;this.request(); },145);
    }
    if(!this.queued) this.queued=requestAnimationFrame(()=>{
      this.queued=null;
      if(this.data && !this.lost) this.draw();
    });
  }
  controls() {
    const canvas=this.canvas, fingers=new Map();
    const pos=e=>[e.clientX,e.clientY];
    const pinch=()=>{
      const [a,b]=fingers.values();
      return Math.hypot(a[0]-b[0],a[1]-b[1]);
    };
    canvas.oncontextmenu=e=>e.preventDefault();
    canvas.onpointerdown=e=>{
      canvas.setPointerCapture(e.pointerId);
      fingers.set(e.pointerId,pos(e)); canvas.classList.add('grabbing');
    };
    canvas.onlostpointercapture=e=>{
      fingers.delete(e.pointerId);
      if(!fingers.size) canvas.classList.remove('grabbing');
    };
    canvas.onpointermove=e=>{
      const previous=fingers.get(e.pointerId);
      if(!previous) return;
      const dx=e.clientX-previous[0],dy=e.clientY-previous[1];
      const old=fingers.size===2?pinch():0;
      fingers.set(e.pointerId,pos(e));
      if(old) this.zoomBy(pinch()/old);
      else if(e.shiftKey || (e.buttons&6)) { this.pan[0]+=dx; this.pan[1]+=dy; }
      else { this.yaw-=dx*.007; this.pitch=clamp(this.pitch+dy*.007,-1.565,1.565); }
      this.request(true);
    };
    canvas.addEventListener('wheel',e=>{
      e.preventDefault();
      this.zoomBy(Math.exp(-clamp(e.deltaY*(e.deltaMode?16:1),-120,120)*.0025));
    },{passive:false});
    canvas.ondblclick=()=>this.reset();
    canvas.onkeydown=e=>{
      const k=e.key;
      if(k==='ArrowLeft'||k==='ArrowRight') this.yaw+=(k==='ArrowLeft'?1:-1)*.12;
      else if(k==='ArrowUp'||k==='ArrowDown') this.pitch=clamp(this.pitch+(k==='ArrowUp'?1:-1)*.1,-1.565,1.565);
      else if(k==='+'||k==='=') this.zoomBy(1.15);
      else if(k==='-') this.zoomBy(1/1.15);
      else if(k==='Home') this.reset();
      else return;
      e.preventDefault(); this.request(true);
    };
  }
  camera(w,h) {
    const c=Math.cos(this.yaw),s=Math.sin(this.yaw),a=Math.cos(this.pitch),b=Math.sin(this.pitch);
    const right=[c,s,0], up=[-s*b,c*b,a], back=[s*a,-c*a,b];
    const sizes=this.grid.shape.map((n,i)=>n*this.grid.spacing[i]);
    const aspect=sizes.map((x,i)=>i===2?x*this.style.stretch:x);
    const extent=mul(aspect,1/Math.max(...aspect));
    const corner=i=>extent.map((x,j)=>x*((i>>j&1)-.5));
    const vertices=Array.from({length:8},(_,i)=>corner(i));
    const gutter=this.gutter(),freeWidth=w-gutter;
    const lens=this.landscape?1.36:1.92, marginX=Math.min(85,freeWidth*.125), marginY=Math.min(65,h*.125);
    let distance=0;
    for(const v of vertices) {
      distance=Math.max(distance,dot(back,v)+lens*h*Math.max(
        Math.abs(dot(right,v))/(freeWidth/2-marginX), Math.abs(dot(up,v))/(h/2-marginY)));
    }
    const f=lens*this.zoom;
    const projectedY=vertices.map(v=>dot(up,v)*lens*h/(distance-dot(v,back)));
    const offset=[this.pan[0]-gutter/2,-this.pan[1]-(Math.min(...projectedY)+Math.max(...projectedY))/2];
    const project=p=>{
      const scale=f*h/(distance-dot(p,back));
      return [w/2+offset[0]+dot(p,right)*scale,h/2-offset[1]-dot(p,up)*scale];
    };
    return {eye:mul(back,distance),forward:mul(back,-1),right,up,extent,lens:f,
      offset,project,vertices,sizes,back};
  }
  draw() {
    const w=this.frame.clientWidth,h=this.frame.clientHeight;
    if(!w || !h) return;
    const dpr=Math.min(2,devicePixelRatio), gl=this.gl,u=this.u,style=this.style;
    // Keep the UI and annotations at full resolution even during gestures.
    const ratio=Math.min(dpr,Math.sqrt((this.coarse?235000:this.playing?740000:1900000)/(w*h)));
    function resize(c,r) {
      const x=Math.max(1,Math.round(w*r)),y=Math.max(1,Math.round(h*r));
      if(c.width!==x || c.height!==y) {c.width=x;c.height=y;}
    }
    resize(this.canvas,ratio);
    const layers=[this.back,this.front].map(c=>{
      resize(c,dpr);
      const ctx=c.getContext('2d');
      ctx.setTransform(dpr,0,0,dpr,0,0); ctx.clearRect(0,0,w,h);
      return ctx;
    });
    const camera=this.camera(w,h);
    this.drawLattice(camera,w,h,dpr);
    if(this.landscape) {
      try {
        this.environment??=new Landscape(this.land,program);
        this.environment.draw(camera,w,h,Math.min(dpr,Math.sqrt((this.coarse?320000:1750000)/(w*h))),this.grid);
        this.frame.classList.add('daylight');
      } catch(e) {
        console.warn('Landscape disabled',e);
        this.setLandscape(false);
        document.getElementById('landscape').setAttribute('aria-pressed',false);
      }
    }
    const rw=gl.drawingBufferWidth,rh=gl.drawingBufferHeight;
    gl.viewport(0,0,rw,rh); gl.clear(gl.COLOR_BUFFER_BIT);
    for(const key of ['eye','forward','right','up','extent']) gl.uniform3fv(u[key],camera[key]);
    gl.uniform3fv(u.dims,this.grid.shape);
    gl.uniform2f(u.resolution,rw,rh);
    gl.uniform2f(u.offset,camera.offset[0]*rw/w,camera.offset[1]*rh/h);
    gl.uniform2fv(u.bounds,style.bounds);
    gl.uniform1i(u.bipolar,+style.bipolar);
    gl.uniform1i(u.sunlit,+(this.landscape&&style.cloud));
    gl.uniform1f(u.lens,camera.lens);
    gl.uniform1f(u.cutoff,style.cutoff);
    gl.uniform1f(u.density,style.opacity*style.opacity*.59);
    gl.uniform1f(u.quality,this.coarse ? .80 : this.playing?1.22:1.8);
    gl.drawArrays(gl.TRIANGLES,0,3);
    this.guides(...layers,camera,w,h);
    this.lastCamera=camera;
    this.drawLevel(camera);
  }
  markSlice(height) {
    this.sliceHeight=height;
    if(this.lastCamera) this.drawLevel(this.lastCamera);
  }
  markHeight(height) {
    this.highlight=height;
    if(this.lastCamera) this.drawLevel(this.lastCamera);
  }
  drawLattice(cam,w,h,dpr){
    const c=this.lattice,step=this.style.lattice;
    c.hidden=!step;
    if(!step) return;
    // The projected mesh is static across frames and field changes.
    const key=[step,w,h,dpr,cam.lens,...cam.eye,...cam.right,...cam.offset,...cam.extent,this.landscape].join();
    if(key===this.meshKey && this.meshGrid===this.grid) return;
    this.meshKey=key;this.meshGrid=this.grid;
    const faces=latticeFaces(this.grid,step);
    c.classList.toggle('dense',faces.some(a=>a.length>32));
    c.width=Math.round(w*dpr);c.height=Math.round(h*dpr);
    const ctx=c.getContext('2d');
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.strokeStyle=this.landscape?'#e9fbff':'#79ccff';
    ctx.lineWidth=.75;
    // One continuous line spans the entire volume for each pair of faces.
    for(let axis=0;axis<3;axis++){
      const j=(axis+1)%3,k=(axis+2)%3,p=[0,0,0];
      for(const a of faces[j]){
        ctx.beginPath();
        p[j]=(a-.5)*cam.extent[j];
        for(const b of faces[k]){
          p[k]=(b-.5)*cam.extent[k];
          p[axis]=-.5*cam.extent[axis];ctx.moveTo(...cam.project(p));
          p[axis]=.5*cam.extent[axis];ctx.lineTo(...cam.project(p));
        }
        ctx.stroke();
      }
    }
  }
  drawLevel(cam) {
    const c=this.slice,ctx=c.getContext('2d');
    const w=this.frame.clientWidth,h=this.frame.clientHeight;
    if(!w||!h) return;
    if(c.width!==this.front.width) c.width=this.front.width;
    if(c.height!==this.front.height) c.height=this.front.height;
    ctx.setTransform(c.width/w,0,0,c.height/h,0,0);ctx.clearRect(0,0,w,h);
    if(this.sliceHeight!=null) this.drawPlane(ctx,cam,this.sliceHeight,'#ff38383b','#ff535b');
    if(this.highlight!=null && (this.sliceHeight==null || Math.abs(this.highlight-this.sliceHeight)>.001)) {
      const pinned=this.sliceHeight!=null;
      this.drawPlane(ctx,cam,this.highlight,pinned?'#3794ff40':'#2be6d329',pinned?'#63baff':'#58ffe4');
    }
  }
  drawPlane(ctx,cam,height,fill,stroke) {
    const fraction=(height-this.grid.origin[2])/cam.sizes[2];
    const level=(fraction-.5)*cam.extent[2];
    ctx.beginPath();
    for(const i of [0,1,3,2]) {
      const [x,y]=cam.vertices[i];
      ctx.lineTo(...cam.project([x,y,level]));
    }
    ctx.closePath();ctx.fillStyle=fill;ctx.fill();
    ctx.lineWidth=1.5;ctx.strokeStyle=stroke;ctx.stroke();
  }
  guides(bg,fg,cam,w,h) {
    const {project,vertices,sizes,back}=cam;
    const day=this.landscape;
    const pts=vertices.map(project);
    function line(ctx,a,b,color,width=1) {
      ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b);
      ctx.strokeStyle=color; ctx.lineWidth=width; ctx.stroke();
    }
    function label(ctx,str,p,color,align='center') {
      ctx.font='12px ui-monospace, Menlo, monospace';ctx.textAlign=align;ctx.textBaseline='middle';
      ctx.lineJoin='round';ctx.lineWidth=3;ctx.strokeStyle='rgba(10,16,26,.85)';
      ctx.strokeText(str,...p);ctx.fillStyle=day&&color==='#a0b3c8'?'#f8fcff':color;ctx.fillText(str,...p);
    }
    const v=(i,j,t)=>vertices[i].map((x,k)=>x+(vertices[j][k]-x)*t);
    if(this.style.grid) {
      const floor=back[2]>=0?bg:fg;
      for(let axis=0;axis<2;axis++) {
        const bit=1<<axis, other=bit^3;
        for(let i=1;i<10;i++) {
          line(floor,project(v(0,bit,i/10)),project(v(other,3,i/10)),
            day?(i===5?'#fcffe055':'#f3ffed33'):(i===5?'#7f9fbd55':'#6b93b533'),.8);
        }
      }
    }
    if(this.style.box) {
      for(let i=0;i<8;i++) for(let j=0;j<3;j++) {
        if(i&(1<<j)) continue;
        const visible=back.every((x,k)=>k===j || (x>0)===Boolean(i&(1<<k)));
        line(visible?fg:bg,pts[i],pts[i|(1<<j)],day?(visible?'#effbffff':'#e0f0ff8c'):(visible?'#a3bed26e':'#89a6c459'),.95);
      }
      const left=pts.slice(0,4).reduce((a,p,i)=>p[0]<pts[a][0]?i:a,0);
      const front=(back[0]>0?1:0)+(back[1]>0?2:0);
      const mid=project(zero);
      for(let j=0;j<3;j++) {
        const bit=1<<j, start=j===2?left:(front&~bit), end=start|bit;
        const a=pts[start],b=pts[end],dx=b[0]-a[0],dy=b[1]-a[1],len=Math.hypot(dx,dy);
        if(len<60) continue;
        let normal=[-dy/len,dx/len];
        if(j===2 ? normal[0]>0 : (a[0]-mid[0])*normal[0]+(a[1]-mid[1])*normal[1]<0) normal=mul(normal,-1);
        for(let i=0;i<=10;i++) {
          const p=project(v(start,end,i/10));
          line(fg,p,p.map((x,k)=>x+normal[k]*(i%5?4:7)),day?'#e9f0f6aa':'#95b1cc99',.95);
        }
        const p=project(v(start,end,.5));
        const unit=this.grid.unit==='m'?'km':'cells';
        const value=unit==='km'?parseFloat((sizes[j]/1000).toPrecision(3)):sizes[j];
        const anchor=p.map((x,k)=>x+normal[k]*(j===2?14:22));
        const text='XYZ'[j]+'  '+value+' '+unit;
        if(j===2 && anchor[0]<text.length*7.5+10) {
          fg.save(); fg.translate(...anchor); fg.rotate(-Math.PI/2);
          label(fg,text,[0,-3],'#a0b3c8'); fg.restore();
        } else label(fg,text,anchor,'#a0b3c8',j===2?'right':'center');
      }
    }
    if(w<480 || h<395) return;
    const center=[w-this.gutter()-61,h-61];
    for(const j of [0,1,2].sort((a,b)=>back[a]-back[b])) {
      const col=['#f18d7d','#64d6bc','#81aeff'][j];
      const ray=[cam.right[j],-cam.up[j]];
      const at=n=>center.map((x,k)=>x+ray[k]*n);
      line(fg,center,at(26),col,1.8);
      label(fg,'XYZ'[j],at(37),col);
    }
    fg.fillStyle='#c5d3e6'; fg.beginPath(); fg.arc(...center,3.5,0,Math.PI*2);fg.fill();
  }
}
