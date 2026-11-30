// Two-body, topology-only neutral control on the existing phi cut/project lift.
// Run: node phi-transport-joint-constraints.mjs
//
// No U(1) field, pair potential, charge sign, or learned fitting parameter.
// A joint Hilbert space |protonLift,electronLift> uses exactly reversible
// palindromic two-state quantum gates.  Conditional gates delete only hopping
// transitions leading to an inadmissible occupancy configuration.  The free
// reference starts in the *same* normalized conditioned joint wavefunction.
import assert from 'node:assert/strict';
import {buildLattice, PHI, WINDOW, D_PHI} from './phi-transport-engine.js';

const SIGMA=.6, TAU=.42;
const round=x=>Number(x.toPrecision(11));

function lift(radius, extra=true, vertical=true, shift=.5, physicalRadius=3.2) {
  const base=buildLattice(radius), N=base.vertices.length, scale=physicalRadius/radius;
  const second=new Int32Array(N).fill(-1);
  const vertices=base.vertices.map((v,i)=>({...v,baseIndex:i,layer:0,degree:0}));
  const bnorm=Math.sqrt(2*(1+PHI*PHI));
  if(extra)for(let i=0;i<N;i++){
    const v=base.vertices[i],n=v.n;
    const perp2=n.reduce((s,x)=>s+x*x,0)-v.x*v.x-v.y*v.y-v.z*v.z;
    const along=Math.SQRT2*(n[0]-(v.y+PHI*v.z)/bnorm);
    if(perp2+shift*shift-2*shift*along>WINDOW*WINDOW+1e-10)continue;
    second[i]=vertices.length;
    vertices.push({...v,baseIndex:i,layer:1,degree:0});
  }
  const edges=[],matchings=Array.from({length:13},()=>[]);
  function add(u,v,g){let id=edges.length;edges.push({u,v});matchings[g].push(id);vertices[u].degree++;vertices[v].degree++;}
  for(let m=0;m<12;m++)for(const id of base.matchings[m]){
    const {u,v}=base.edges[id];add(u,v,m);
    if(second[u]>=0&&second[v]>=0)add(second[u],second[v],m);
  }
  if(vertical)for(let i=0;i<N;i++)if(second[i]>=0)add(i,second[i],12);
  for(const group of matchings){
    const used=new Set();
    for(const id of group){const {u,v}=edges[id];assert.ok(!used.has(u)&&!used.has(v));used.add(u);used.add(v);}
  }
  const copies=new Uint8Array(N).fill(1);
  for(let i=0;i<N;i++)if(second[i]>=0)copies[i]=2;
  return {radius,scale,vertices,edges,matchings,copies,baseSites:N};
}

function packet(g,separation) {
  const N=g.vertices.length,p=new Float64Array(N),e=new Float64Array(N);
  let pn=0,en=0;
  for(let i=0;i<N;i++){
    const v=g.vertices[i],x=v.x*g.scale,y=v.y*g.scale,z=v.z*g.scale;
    const fiber=1/Math.sqrt(g.copies[v.baseIndex]);
    p[i]=fiber*Math.exp(-(x*x+(y-separation/2)**2+z*z)/(4*SIGMA**2));
    e[i]=fiber*Math.exp(-(x*x+(y+separation/2)**2+z*z)/(4*SIGMA**2));
    pn+=p[i]*p[i];en+=e[i]*e[i];
  }
  for(let i=0;i<N;i++){p[i]/=Math.sqrt(pn);e[i]/=Math.sqrt(en);}
  return {p,e};
}

class JointWalk {
  constructor(g,d,rule) {
    this.g=g;this.N=g.vertices.length;this.rule=rule;this.separation=d;
    this.tp=1/(2*D_PHI*g.scale*g.scale*25);
    this.te=1/(2*D_PHI*g.scale*g.scale);
    this.dt=.03*Math.min(1,g.scale*g.scale);
    const N=this.N, {p,e}=packet(g,d);
    this.allowed=new Uint8Array(N*N);
    this.re=new Float64Array(N*N);this.im=new Float64Array(N*N);
    let norm2=0,forbiddenWeight=0;
    for(let u=0;u<N;u++)for(let v=0;v<N;v++){
      const i=u*N+v,weight=p[u]*e[v],blocked=rule==='lift-site'
        ? u===v : (rule==='projected-site' ? g.vertices[u].baseIndex===g.vertices[v].baseIndex : false);
      this.allowed[i]=blocked?0:1;
      if(blocked)forbiddenWeight+=weight*weight;
      else {this.re[i]=weight;norm2+=weight*weight;}
    }
    for(let i=0;i<this.re.length;i++)this.re[i]/=Math.sqrt(norm2);
    this.initRe=this.re.slice();this.initIm=this.im.slice();
    this.freeRe=this.re.slice();this.freeIm=this.im.slice();
    this.forbiddenWeight=forbiddenWeight;
  }
  onsite(re,im,h) {
    const N=this.N,verts=this.g.vertices,tp=this.tp*h,te=this.te*h;
    for(let u=0;u<N;u++)for(let v=0;v<N;v++){
      const i=u*N+v,angle=tp*verts[u].degree+te*verts[v].degree;
      const c=Math.cos(angle),s=Math.sin(angle),a=re[i],b=im[i];
      re[i]=c*a+s*b;im[i]=c*b-s*a;
    }
  }
  gate(re,im,m,which,h,constrained) {
    const N=this.N,theta=h*(which===0?this.tp:this.te);
    const c=Math.cos(theta),s=Math.sin(theta),allowed=this.allowed,edges=this.g.edges;
    for(const id of this.g.matchings[m]){
      const {u,v}=edges[id];
      if(which===0)for(let other=0;other<N;other++){
        const a=u*N+other,b=v*N+other;
        if(constrained&&(!allowed[a]||!allowed[b]))continue;
        const ar=re[a],ai=im[a],br=re[b],bi=im[b];
        re[a]=c*ar-s*bi;im[a]=c*ai+s*br;
        re[b]=c*br-s*ai;im[b]=c*bi+s*ar;
      }
      else for(let other=0;other<N;other++){
        const a=other*N+u,b=other*N+v;
        if(constrained&&(!allowed[a]||!allowed[b]))continue;
        const ar=re[a],ai=im[a],br=re[b],bi=im[b];
        re[a]=c*ar-s*bi;im[a]=c*ai+s*br;
        re[b]=c*br-s*ai;im[b]=c*bi+s*ar;
      }
    }
  }
  step(re,im,dt,constrained) {
    const h=dt/2;
    this.onsite(re,im,h);
    for(let m=0;m<this.g.matchings.length;m++){
      this.gate(re,im,m,0,h,constrained);
      this.gate(re,im,m,1,h,constrained);
    }
    for(let m=this.g.matchings.length-1;m>=0;m--){
      this.gate(re,im,m,1,h,constrained);
      this.gate(re,im,m,0,h,constrained);
    }
    this.onsite(re,im,h);
  }
  moments(re,im){
    const N=this.N,verts=this.g.vertices,scale=this.g.scale;
    let signed=0,radial=0,norm=0,coincidence=0;
    for(let u=0;u<N;u++)for(let v=0;v<N;v++){
      const i=u*N+v,w=re[i]*re[i]+im[i]*im[i];
      const a=verts[u],b=verts[v],dx=(a.x-b.x)*scale,dy=(a.y-b.y)*scale,dz=(a.z-b.z)*scale;
      signed+=dy*w;radial+=Math.hypot(dx,dy,dz)*w;norm+=w;
      if(a.baseIndex===b.baseIndex)coincidence+=w;
    }
    return {signed,radial,norm,coincidence};
  }
  run(tau=TAU){
    const before=this.moments(this.initRe,this.initIm),steps=[];
    let t=0;
    while(t<tau-1e-12){let h=Math.min(this.dt,tau-t);steps.push(h);
      this.step(this.re,this.im,h,true);this.step(this.freeRe,this.freeIm,h,false);t+=h;}
    const constrained=this.moments(this.re,this.im),free=this.moments(this.freeRe,this.freeIm);
    const endpointRe=this.re.slice(),endpointIm=this.im.slice();
    for(let i=steps.length-1;i>=0;i--)this.step(this.re,this.im,-steps[i],true);
    let rev=0,leak=0;
    for(let i=0;i<this.re.length;i++){
      rev=Math.max(rev,Math.abs(this.re[i]-this.initRe[i]),Math.abs(this.im[i]-this.initIm[i]));
      if(!this.allowed[i])leak=Math.max(leak,Math.abs(endpointRe[i]),Math.abs(endpointIm[i]));
    }
    assert.ok(rev<2e-12&&leak<1e-12&&Math.abs(constrained.norm-1)<2e-12&&Math.abs(free.norm-1)<2e-12,
      `Unitary/reversal failure ${rev} ${leak} ${constrained.norm} ${free.norm}`);
    return {rule:this.rule,d:this.separation,tau,initialExcludedWeight:this.forbiddenWeight,
      deltaSigned:constrained.signed-free.signed,
      deltaRadial:constrained.radial-free.radial,
      projectedCoincidenceFree:free.coincidence,
      constrainedSignedDrift:constrained.signed-before.signed,
      freeSignedDrift:free.signed-before.signed,
      reverseMax:rev,forbiddenAmplitudeMax:leak,
      normMaxError:Math.max(Math.abs(constrained.norm-1),Math.abs(free.norm-1))};
  }
}

// Machine-readable graph export for the independent sparse-spectrum probe.
// Each lifted vertex carries its physical projection and visible-site index.
if(process.argv[2]==='--graph'){
  const radius=Number(process.argv[3]??2),lifted=process.argv[4]!=='false';
  const g=lift(radius,lifted,lifted);
  console.log(JSON.stringify({radius,lifted,scale:g.scale,baseSites:g.baseSites,
    vertices:g.vertices.map(v=>({x:v.x,y:v.y,z:v.z,baseIndex:v.baseIndex,layer:v.layer})),
    edges:g.edges}));
}else{

const experiments=[
  {radius:1.6,lifted:false,d:1.2,rules:['projected-site','lift-site']},
  {radius:1.6,lifted:true,d:1.2,rules:['projected-site','lift-site']},
  {radius:1.6,lifted:true,d:2,rules:['projected-site','lift-site']},
  {radius:2,lifted:true,d:1.2,rules:['projected-site','lift-site']},
  {radius:2,lifted:true,d:2,rules:['projected-site','lift-site']}
];
for(const {radius,lifted,d,rules} of experiments){
  const g=lift(radius,lifted,lifted),stats={radius,lifted,d,states:g.vertices.length,edges:g.edges.length};
  for(const rule of rules){
    const walk=new JointWalk(g,d,rule);
    const result=walk.run();
    console.log(JSON.stringify({...stats,...Object.fromEntries(Object.entries(result).map(([k,v])=>[k,typeof v==='number'?round(v):v]))}));
  }
}
}
