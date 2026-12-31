// Illustrative setting only. Neither the terrain nor the sun is model data.
// One repeating, mipmapped pasture texture keeps terrain stable during orbit.
function pasture() {
  const tile=document.createElement('canvas');
  const size=tile.width=tile.height=1536, ctx=tile.getContext('2d');
  let seed=913;
  const rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
  const pick=a=>a[Math.floor(rand()*a.length)];
  const colors=['#788845','#778943','#79934e','#97a053','#829443','#8a9b4f',
    '#708746','#78914a','#a3a75a','#b4a35d','#70844b','#929452','#749049'];
  const stroke=(a,b,color,width)=>{
    ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);
    ctx.strokeStyle=color;ctx.lineWidth=width;ctx.stroke();
  };
  function grove(x,y,n) {
    for(let i=0;i<n;i++){
      const r=1+rand()*3,px=x+(rand()-.5)*12,py=y+(rand()-.5)*9;
      for(const [dx,dy,radius,c] of [[.55,1,1.35,'#2338216a'],[0,0,1,'#314c29'],[-.18,-.35,.76,pick(['#637738','#586f38','#7b893b'])]]) {
        ctx.beginPath();ctx.arc(px+dx*r,py+dy*r,radius,0,2*Math.PI);
        ctx.fillStyle=c;ctx.fill();
      }
    }
  }
  ctx.fillStyle='#627643';ctx.fillRect(0,0,size,size);
  const edges=[];
  for(let y=0;y<size;) {
    const h=Math.min(size-y,55+Math.floor(rand()*125));
    for(let x=0;x<size;) {
      const w=Math.min(size-x,55+Math.floor(rand()*185));
      ctx.fillStyle=pick(colors);ctx.fillRect(x,y,w-1,h-1);
      const rows=rand()<.5;
      const spacing=3+rand()*5;
      ctx.fillStyle=rand()<.5?'#415d241e':'#f6edab16';
      for(let i=0;i<(rows?h:w);i+=spacing) {
        if(rows) ctx.fillRect(x,y+i,w,spacing*.38);
        else ctx.fillRect(x+i,y,spacing*.38,h);
      }
      if(rand()<.52) edges.push([x,y,w,h,rand()<.6]);
      x+=w;
    }
    y+=h;
  }
  for(const [x,y,w,h,long] of edges) {
    const road=rand()<.18;
    stroke([x,y],long?[x+w,y]:[x,y+h],road?'#d0c38b':'#3c592baa',road?2:1.6);
    for(let i=0;i<(long?w:h);i+=4+rand()*9) {
      if(rand()<.7) grove(x+(long?i:2),y+(long?2:i),1+rand()*4);
    }
    if(road && rand()<.65) {
      const a=x+9,b=y+6;
      grove(a+12,b+5,9);
      ctx.fillStyle='#4c5139';ctx.fillRect(a+1,b+2,10,6);
      ctx.fillStyle=pick(['#b0754c','#8b7766','#bdb697']);ctx.fillRect(a,b,10,5);
      ctx.fillStyle='#e9debd';ctx.fillRect(a,b,10,2);
    }
  }
  const pixels=ctx.getImageData(0,0,size,size), d=pixels.data;
  for(let i=0;i<d.length;i+=4) {
    const noise=(rand()-.5)*23;
    d[i]+=noise;d[i+1]+=noise;d[i+2]+=noise*.7;
  }
  ctx.putImageData(pixels,0,0);
  return tile;
}

// The rays match the volume camera exactly. Atmospheric perspective separates
// the distant ridges from the foreground without drawing any artificial clouds.
const scenery=`#version 300 es
precision highp float;
uniform vec3 eye,forward,right,up;
uniform vec2 resolution,offset;
uniform float lens,floorZ,worldKm;
uniform sampler2D pasture;
out vec4 color;
float hash(vec2 p) {
  vec3 q=fract(p.xyx*.1031);
  q+=dot(q,q.yzx+33.33);
  return fract((q.x+q.y)*q.z);
}
float noise(vec2 p) {
  vec2 i=floor(p),f=fract(p);
  f=f*f*(3.-2.*f);
  return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),
             mix(hash(i+vec2(0,1)),hash(i+1.),f.x),f.y);
}
float ridge(vec2 azimuth,float k) {
  vec2 p=azimuth*k;
  return .52*noise(p)+.26*noise(p*2.15)+.13*noise(p*4.5)+.06*noise(p*10.)+.03*noise(p*27.);
}
void main() {
  vec2 uv=(gl_FragCoord.xy-resolution*.5-offset)/resolution.y;
  vec3 dir=normalize(forward*lens+right*uv.x+up*uv.y);
  vec3 sun=normalize(vec3(-.318,.95,.106));
  float d=distance(dir,sun);
  float glow=exp(-d*4.75);
  float h=dir.z;
  vec3 haze=mix(vec3(.75,.864,.925),vec3(.985,.826,.61),clamp(1.4*glow,0.,1.));
  vec3 zenith=vec3(.069,.308,.596);
  vec3 sky=mix(haze,zenith,1.-exp(-max(h,0.)*8.));
  sky+=vec3(.485,.272,.089)*glow+vec3(.88,.64,.23)*exp(-d*29.);
  sky=min(sky,vec3(1.,.945,.766)+vec3(0.,.055,.234)*smoothstep(.084,.23,d));
  sky=mix(sky,vec3(1.,1.,.953),1.-smoothstep(.017,.019,d));
  if(h<.095) {
    vec2 az=normalize(dir.xy+vec2(1.e-7));
    float far=.088*ridge(az,9.)-.015;
    float mid=.057*ridge(az,17.)-.022;
    float near=.039*ridge(az,26.)-.034;
    vec3 light=vec3(.26,.145,.051)*glow + .038*(1.-smoothstep(-.018,.055,h));
    sky=mix(sky,mix(vec3(.30,.45,.60),haze,.67)+light,1.-smoothstep(far-.001,far,h));
    sky=mix(sky,mix(vec3(.23,.394,.494),haze,.49)+light,1.-smoothstep(mid-.001,mid,h));
    sky=mix(sky,mix(vec3(.21,.364,.32),haze,.40)+light,1.-smoothstep(near-.001,near,h));
  }
  if(h<0. && eye.z>floorZ) {
    float t=(floorZ-eye.z)/min(h,-.0001);
    vec2 p=eye.xy+dir.xy*t;
    vec2 st=mat2(.957,.29,-.29,.957)*p*worldKm/4.8;
    vec2 uvLand=st+.034*vec2(noise(st*3.),noise(st*3.+7.));
    vec3 ground=textureLod(pasture,uvLand,clamp(log2(max(.01,t*worldKm*320./(resolution.y*lens*sqrt(-h)))),0.,10.)).rgb;
    // Suppress aliases when the box covers an entire region. Individual
    // plots stay at the same world scale while broad areas blend together.
    vec2 q=st*min(1.,10./worldKm);
    float variation=noise(q*3.7)+.6*noise(q*8.2)+.22*noise(q*34.);
    float woods=smoothstep(.52,.78,noise(q*3.1+2.)*.69+noise(q*9.)*.19+noise(q*46.)*.12);
    ground=mix(ground,vec3(.183,.30,.216)*(.84+.32*noise(q*87.)),woods);
    ground=mix(ground,vec3(.296,.428,.268),.42*smoothstep(12.,100.,worldKm));
    ground*=vec3(.76,.862,.877)*(.61+.32*variation);
    ground+=vec3(.185,.128,.047)*glow;
    float aerial=1.-exp(-max(t-1.3,0.)*.103-.19*smoothstep(16.,110.,worldKm));
    vec3 air=mix(vec3(.44,.623,.769),haze,aerial);
    ground=mix(ground,air,aerial*.86);
    sky=mix(sky,ground,smoothstep(0.,.058,-h));
  }
  float grain=(hash(gl_FragCoord.xy)-.5)/255.;
  color=vec4(sky+grain,1.);
}`;

export class Landscape {
  constructor(canvas,program) {
    this.canvas=canvas;
    this.program=program;
    this.initialize();
    canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();this.key=null;});
    canvas.addEventListener('webglcontextrestored',()=>{
      this.initialize();
      if(this.last) this.draw(...this.last);
    });
  }
  initialize() {
    const gl=this.gl=this.canvas.getContext('webgl2',{antialias:false,alpha:false,depth:false});
    if(!gl) throw new Error('Landscape requires WebGL 2.');
    const p=this.program(gl,scenery);
    this.u={};
    for(const k of ['eye','forward','right','up','resolution','offset','lens','floorZ','worldKm'])
      this.u[k]=gl.getUniformLocation(p,k);
    const tex=gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D,tex);
    gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,gl.RGBA,gl.UNSIGNED_BYTE,pasture());
    gl.generateMipmap(gl.TEXTURE_2D);
    this.key=null;
  }
  draw(cam,w,h,ratio,grid) {
    const gl=this.gl, u=this.u;
    const width=Math.round(w*ratio),height=Math.round(h*ratio);
    const worldKm=grid.unit==='m'?cam.sizes[0]/cam.extent[0]/1000:6.4;
    const key=[width,height,...cam.eye,...cam.right,...cam.offset,cam.lens,...cam.extent,worldKm].join();
    if(key===this.key||gl.isContextLost()) return;
    this.last=[cam,w,h,ratio,grid];this.key=key;
    if(this.canvas.width!==width) this.canvas.width=width;
    if(this.canvas.height!==height) this.canvas.height=height;
    gl.viewport(0,0,width,height);
    gl.uniform2f(u.resolution,width,height);
    gl.uniform2f(u.offset,cam.offset[0]*width/w,cam.offset[1]*height/h);
    for(const k of ['eye','forward','right','up']) gl.uniform3fv(u[k],cam[k]);
    gl.uniform1f(u.lens,cam.lens);
    gl.uniform1f(u.floorZ,-cam.extent[2]/2);
    gl.uniform1f(u.worldKm,worldKm);
    gl.drawArrays(gl.TRIANGLES,0,3);
  }
}
