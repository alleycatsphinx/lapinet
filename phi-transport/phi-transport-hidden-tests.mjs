// Independent lifted-state controls for the φ transport hypothesis.
// Run: node phi-transport-hidden-tests.mjs
//
// This is NOT an E8 model. It uses an explicitly defined two-sheet phason
// fiber above the existing Z6→R3 quasicrystal graph. Both sheets project to
// identical XYZ coordinates where they overlap; the extra sheet is accepted
// by a second internally shifted window. No pair potential is ever inserted.
//
// A: neutral, independent reversible hopping. This can produce apparent
// projection drift but CANNOT create pairwise coupling without a joint rule.
// B: use the same lifted graph and a signed U(1) link flux obeying Gauss's
// law; like-charge comparison needs an explicit static neutralizing background
// because a closed finite graph cannot support net electric charge.
import assert from 'node:assert/strict';
import {buildLattice, PHI, PHYSICAL_RADIUS, D_PHI, GREEN_AMPLITUDE,
        WINDOW, solveMinimumFlux} from './phi-transport-engine.js';

const sigma=.6;
const T=.3;

function makeLift(radius, shiftedSheet=true, vertical=true, phasonShift=.5, physicalRadius=PHYSICAL_RADIUS) {
  const base=buildLattice(radius), scale=physicalRadius/radius;
  const N=base.vertices.length, second=new Int32Array(N).fill(-1);
  const vertices=base.vertices.map((v,i)=>({...v,baseIndex:i,layer:0,degree:0}));
  const norm=Math.sqrt(2*(1+PHI*PHI));
  let duplicates=0;
  if(shiftedSheet){
    for(let i=0;i<N;i++){
      const v=base.vertices[i], n=v.n;
      const perp2=n.reduce((acc,x)=>acc+x*x,0)-v.x*v.x-v.y*v.y-v.z*v.z;
      // Qe0/|Qe0| is a unit vector in the three-dimensional internal space.
      const projectionOnShift=Math.SQRT2*(n[0]-(v.y+PHI*v.z)/norm);
      const shiftedNorm2=perp2+phasonShift**2-2*phasonShift*projectionOnShift;
      if(shiftedNorm2>WINDOW**2+1e-10)continue;
      second[i]=vertices.length;
      vertices.push({...v,baseIndex:i,layer:1,degree:0});
      duplicates++;
    }
  }
  const edges=[],matchings=Array.from({length:13},()=>[]);
  function pushEdge(u,v,group){
    const index=edges.length;
    edges.push({u,v,group});matchings[group].push(index);
    vertices[u].degree++;vertices[v].degree++;
  }
  for(let group=0;group<12;group++)for(const e of base.matchings[group]){
    const {u,v}=base.edges[e];
    pushEdge(u,v,group);
    if(second[u]>=0&&second[v]>=0)pushEdge(second[u],second[v],group);
  }
  if(vertical)for(let i=0;i<N;i++)if(second[i]>=0)pushEdge(i,second[i],12);
  for(const matching of matchings){
    const seen=new Set();
    for(const k of matching){
      const {u,v}=edges[k];
      assert.ok(!seen.has(u)&&!seen.has(v),'Every batch must have disjoint writes');
      seen.add(u);seen.add(v);
    }
  }
  return {radius,scale,vertices,edges,matchings,origin:base.origin,
    baseSites:N,duplicates,second,copies:base.vertices.map((_,i)=>1+(second[i]>=0?1:0))};
}

const fresh=(N,M)=>({pr:new Float64Array(N),pi:new Float64Array(N),
  er:new Float64Array(N),ei:new Float64Array(N),A:new Float64Array(M),E:new Float64Array(M)});
const clone=s=>Object.fromEntries(Object.entries(s).map(([key,array])=>[key,array.slice()]));

function packetState(g,d){
  const N=g.vertices.length,M=g.edges.length,s=fresh(N,M);
  let p2=0,e2=0;
  for(let i=0;i<N;i++){
    const v=g.vertices[i],x=v.x*g.scale,y=v.y*g.scale,z=v.z*g.scale;
    const fiberFactor=1/Math.sqrt(g.copies[v.baseIndex]);
    s.pr[i]=Math.exp(-(x*x+(y-d/2)**2+z*z)/(4*sigma*sigma))*fiberFactor;
    s.er[i]=Math.exp(-(x*x+(y+d/2)**2+z*z)/(4*sigma*sigma))*fiberFactor;
    p2+=s.pr[i]**2;e2+=s.er[i]**2;
  }
  for(let i=0;i<N;i++){s.pr[i]/=Math.sqrt(p2);s.er[i]/=Math.sqrt(e2);}
  return s;
}

class PairTransport {
  constructor(g,d,qP=0,qE=0,backgroundMode='per-lift'){
    this.g=g;this.qP=qP;this.qE=qE;
    this.tp=1/(2*D_PHI*g.scale*g.scale*25);
    this.te=1/(2*D_PHI*g.scale*g.scale);
    this.alpha=1/(GREEN_AMPLITUDE*g.scale);
    this.dt=.02*Math.min(1,g.scale*g.scale);
    this.initial=packetState(g,d);
    this.free=clone(this.initial);
    this.coupled=clone(this.initial);
    this.background=new Float64Array(g.vertices.length);
    for(let i=0;i<this.background.length;i++){
      const v=g.vertices[i];
      this.background[i]=backgroundMode==='per-projection'
        ? (qP+qE)/(g.baseSites*g.copies[v.baseIndex])
        : (qP+qE)/g.vertices.length;
    }
    if(qP||qE){
      const charge=new Float64Array(g.vertices.length);
      for(let i=0;i<charge.length;i++)charge[i]=qP*this.coupled.pr[i]**2+qE*this.coupled.er[i]**2-this.background[i];
      this.coupled.E.set(solveMinimumFlux(g,charge).E);
    }
    this.H0=this.energy(this.coupled,qP,qE);
  }
  electricGate(s,h){for(let k=0;k<s.A.length;k++)s.A[k]+=h*this.alpha*s.E[k];}
  onsiteGate(s,h){
    for(const [re,im,t] of [[s.pr,s.pi,this.tp],[s.er,s.ei,this.te]]){
      for(let i=0;i<re.length;i++){
        const d=this.g.vertices[i].degree,c=Math.cos(t*d*h),sn=Math.sin(t*d*h);
        const a=re[i],b=im[i];re[i]=c*a+sn*b;im[i]=c*b-sn*a;
      }
    }
  }
  matchingGate(s,group,type,h,q){
    const [re,im,t]=type===0?[s.pr,s.pi,this.tp]:[s.er,s.ei,this.te];
    const c=Math.cos(t*h),sn=Math.sin(t*h);
    for(const k of this.g.matchings[group]){
      const {u,v}=this.g.edges[k],ar=re[u],ai=im[u],br=re[v],bi=im[v];
      const ca=q?Math.cos(q*s.A[k]):1,sa=q?Math.sin(q*s.A[k]):0;
      const ubr=ca*br-sa*bi,ubi=ca*bi+sa*br;
      const uar=ca*ar+sa*ai,uai=ca*ai-sa*ar;
      const naR=c*ar-sn*ubi,naI=c*ai+sn*ubr;
      const nbR=c*br-sn*uai,nbI=c*bi+sn*uar;
      re[u]=naR;im[u]=naI;re[v]=nbR;im[v]=nbI;
      if(q)s.E[k]+=q*(naR*naR+naI*naI-ar*ar-ai*ai);
    }
  }
  stepState(s,dt,qP,qE){
    const h=dt/2,charged=qP!==0||qE!==0;
    if(charged)this.electricGate(s,h);
    this.onsiteGate(s,h);
    for(let m=0;m<this.g.matchings.length;m++){
      this.matchingGate(s,m,0,h,qP);
      this.matchingGate(s,m,1,h,qE);
    }
    for(let m=this.g.matchings.length-1;m>=0;m--){
      this.matchingGate(s,m,1,h,qE);
      this.matchingGate(s,m,0,h,qP);
    }
    this.onsiteGate(s,h);
    if(charged)this.electricGate(s,h);
  }
  advance(until=T){
    let time=0;const stepSizes=[];
    while(time<until-1e-12){
      const h=Math.min(this.dt,until-time);
      this.stepState(this.coupled,h,this.qP,this.qE);
      this.stepState(this.free,h,0,0);
      stepSizes.push(h);time+=h;
    }
    return stepSizes;
  }
  moment(s){
    let p=0,e=0,pn=0,en=0;
    for(let i=0;i<s.pr.length;i++){
      const y=this.g.vertices[i].y*this.g.scale;
      const a=s.pr[i]**2+s.pi[i]**2,b=s.er[i]**2+s.ei[i]**2;
      p+=a*y;e+=b*y;pn+=a;en+=b;
    }
    return {p,e,separation:p-e,normError:Math.max(Math.abs(pn-1),Math.abs(en-1))};
  }
  gauss(){
    const div=new Float64Array(this.g.vertices.length);
    for(let k=0;k<this.g.edges.length;k++){
      const {u,v}=this.g.edges[k];div[u]+=this.coupled.E[k];div[v]-=this.coupled.E[k];
    }
    let error=0;
    for(let i=0;i<div.length;i++){
      const s=this.coupled;
      const rho=this.qP*(s.pr[i]**2+s.pi[i]**2)+this.qE*(s.er[i]**2+s.ei[i]**2)-this.background[i];
      error=Math.max(error,Math.abs(div[i]-rho));
    }
    return error;
  }
  energy(s,qP,qE){
    let H=0,E2=0;
    for(let k=0;k<this.g.edges.length;k++){
      const {u,v}=this.g.edges[k];
      for(const [re,im,t,q] of [[s.pr,s.pi,this.tp,qP],[s.er,s.ei,this.te,qE]]){
        const a=q*s.A[k],c=Math.cos(a),sn=Math.sin(a);
        const dr=re[u]-(c*re[v]-sn*im[v]),di=im[u]-(c*im[v]+sn*re[v]);
        H+=t*(dr*dr+di*di);
      }
      E2+=s.E[k]*s.E[k];
    }
    return H+this.alpha*E2/2;
  }
  shift(){return this.moment(this.coupled).separation-this.moment(this.free).separation;}
  roundTrip(stepSizes){
    const before=clone(this.coupled);
    for(let i=stepSizes.length-1;i>=0;i--)this.stepState(this.coupled,-stepSizes[i],this.qP,this.qE);
    for(const h of stepSizes)this.stepState(this.coupled,h,this.qP,this.qE);
    let error=0;
    for(const key of Object.keys(before))for(let i=0;i<before[key].length;i++){
      error=Math.max(error,Math.abs(before[key][i]-this.coupled[key][i]));
    }
    return error;
  }
}

const R=4,d=2;
const baseGraph=makeLift(R,false),liftedOff=makeLift(R,true,false),liftedOn=makeLift(R,true,true);
console.log(`Physical sites ${baseGraph.baseSites}; two-sheet lifted states ${liftedOn.vertices.length}, duplicates ${liftedOn.duplicates}, links ${liftedOn.edges.length}, vertical channels ${liftedOn.duplicates}.`);

// A1: the lifted topology can change one-body projected motion.
const freeRuns=[];
for(const [label,g] of [['collapsed',baseGraph],['multiplicity, frozen fiber',liftedOff],['multiplicity, active fiber',liftedOn]]){
  const lab=new PairTransport(g,d,0,0);
  const first=lab.moment(lab.coupled).separation;
  const steps=lab.advance();
  const projectedShift=lab.moment(lab.coupled).separation-first;
  const audit=lab.roundTrip(steps);
  assert.ok(audit<1e-10);
  freeRuns.push({label,projectedShift,audit});
  console.log(`A1 ${label}: independent free clouds, Δprojected-separation=${projectedShift.toFixed(8)}, reverse=${audit.toExponential(2)}`);
}
console.log(`A1 active-lift minus collapsed projected drift = ${(freeRuns[2].projectedShift-freeRuns[0].projectedShift).toFixed(8)} Bohr.`);

// A2: exact no-interaction control. Transport of each species is unchanged by
// whether the other independent species is present in the same calculation.
{
  const lab=new PairTransport(liftedOn,d,0,0),sBoth=clone(lab.initial);
  const sP=clone(lab.initial),sE=clone(lab.initial);
  sP.er.fill(0);sE.pr.fill(0);
  for(let i=0;i<16;i++){
    lab.stepState(sBoth,.0128,0,0);
    lab.stepState(sP,.0128,0,0);
    lab.stepState(sE,.0128,0,0);
  }
  let err=0;
  for(let i=0;i<sBoth.pr.length;i++)err=Math.max(err,
    Math.abs(sBoth.pr[i]-sP.pr[i]),Math.abs(sBoth.pi[i]-sP.pi[i]),
    Math.abs(sBoth.er[i]-sE.er[i]),Math.abs(sBoth.ei[i]-sE.ei[i]));
  assert.equal(err,0,'Independent linear transport must not produce mutual force');
  console.log(`A2 exactly independent proton/electron dynamics, maximum pair-coupling error=${err}.`);
}

// B: the same lifted structure, with classical signed U(1) link flux.
for(const separation of [1.2,2,2.8]){
  for(const [label,qP,qE] of [['opposite',1,-1],['like',1,1],['reverse opposite',-1,1],['reverse like',-1,-1]]){
    const lab=new PairTransport(liftedOn,separation,qP,qE);
    const G0=lab.gauss();
    const steps=lab.advance();
    const dy=lab.shift(),G1=lab.gauss();
    const drift=(lab.energy(lab.coupled,qP,qE)-lab.H0)/Math.max(1,Math.abs(lab.H0));
    const norms=lab.moment(lab.coupled).normError;
    const roundtrip=lab.roundTrip(steps);
    assert.ok(Math.max(G0,G1)<1e-9&&norms<1e-9&&Math.abs(drift)<.002&&roundtrip<1e-10,
      'B gauge, energy or reverse audit failed');
    console.log(`B d=${separation.toFixed(1)} ${label.padEnd(16)} q=(${qP},${qE}) Δcentroid=${dy.toFixed(8)} Gauss=${G1.toExponential(2)} Hdrift=${drift.toExponential(2)} reverse=${roundtrip.toExponential(2)}`);
  }
}

// Boundary control: expand the physical domain while keeping the physical
// link scale identical. These runs probe the small-domain like-charge failure.
const big=makeLift(6,true,true,.5,4.8);
console.log(`Larger lifted boundary: radius=4.8 Bohr, sites=${big.vertices.length}, visible=${big.baseSites}, links=${big.edges.length}.`);
for(const separation of [2,2.8]){
  const response={};
  for(const [label,qP,qE] of [['opposite',1,-1],['like',1,1]]){
    const lab=new PairTransport(big,separation,qP,qE);
    const steps=lab.advance(),shift=lab.shift(),gauss=lab.gauss(),audit=lab.roundTrip(steps);
    assert.ok(gauss<1e-9&&audit<1e-10);
    response[label]=shift;
    console.log(`B enlarged d=${separation.toFixed(1)} ${label.padEnd(8)} Δcentroid=${shift.toFixed(8)} Gauss=${gauss.toExponential(2)} reverse=${audit.toExponential(2)}`);
  }
  assert.ok(response.opposite<0&&response.like>0,'Signed response must persist in enlarged domain');
}

const largest=makeLift(8,true,true,.5,6.4);
console.log(`Largest lifted boundary: radius=6.4 Bohr, sites=${largest.vertices.length}, visible=${largest.baseSites}, links=${largest.edges.length}.`);
for(const separation of [1.2,2,2.8]){
  const response={};
  for(const [label,qP,qE] of [['opposite',1,-1],['like',1,1]]){
    const lab=new PairTransport(largest,separation,qP,qE);
    const steps=lab.advance(),shift=lab.shift(),gauss=lab.gauss(),audit=lab.roundTrip(steps);
    assert.ok(gauss<1e-9&&audit<1e-10);
    response[label]=shift;
    console.log(`B largest d=${separation.toFixed(1)} ${label.padEnd(8)} Δcentroid=${shift.toFixed(8)} Gauss=${gauss.toExponential(2)} reverse=${audit.toExponential(2)}`);
  }
  assert.ok(response.opposite<0&&response.like>0,'Signed response must persist in largest domain');
}

// Like-charge neutrality is not unique in a finite domain. Instead of a
// uniform background per *lifted* vertex, assign equal total background per
// visible XYZ site and divide it among that site's hidden multiplicities.
for(const separation of [2,2.8]){
  const lab=new PairTransport(largest,separation,1,1,'per-projection');
  const steps=lab.advance(),shift=lab.shift(),gauss=lab.gauss(),audit=lab.roundTrip(steps);
  assert.ok(gauss<1e-9&&audit<1e-10&&shift>0,'Like-charge response should survive background redistribution');
  console.log(`B projected-background d=${separation.toFixed(1)} like Δcentroid=${shift.toFixed(8)} Gauss=${gauss.toExponential(2)} reverse=${audit.toExponential(2)}`);
}

// No multiplicity control at the *same* physical extent and link spacing.
// This checks whether a signed force law was present already on the base graph.
const control=makeLift(8,false,true,.5,6.4);
console.log(`Single-sheet control: radius=6.4 Bohr, sites=${control.vertices.length}, links=${control.edges.length}.`);
for(const separation of [2,2.8]){
  for(const [label,qP,qE] of [['opposite',1,-1],['like',1,1]]){
    const lab=new PairTransport(control,separation,qP,qE);
    const steps=lab.advance(),shift=lab.shift(),gauss=lab.gauss(),audit=lab.roundTrip(steps);
    assert.ok(gauss<1e-9&&audit<1e-10);
    console.log(`B single-sheet d=${separation.toFixed(1)} ${label.padEnd(8)} Δcentroid=${shift.toFixed(8)} Gauss=${gauss.toExponential(2)} reverse=${audit.toExponential(2)}`);
  }
}
