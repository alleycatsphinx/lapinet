// A closed reversible source/hidden-field experiment on the Z6->R3 phi graph.
// Run: node phi-transport-gravity-rotor.mjs
//
// Hamiltonian: H = ||p||^2/2 + h^T L_D h/2 + Q^2 exp(-lambda*h_source)/(2I)
// theta is a cyclic internal-source phase, Q its exactly conserved momentum.
// The source couples LOCALLY, while the hidden field propagates by local edges.
// A static 1/r-like profile is NOT inserted into the evolution; we solve the
// Dirichlet Green function separately, solely as an external validation target.
// The exponential rotor inertia is a constitutive hypothesis, not a gravity
// derivation. lambda -> -lambda reverses the field without changing energy.

import assert from 'node:assert/strict';
import {buildLattice} from './phi-transport-engine.js';

const RADIUS=8, WINDOW=1.5, I=1, MOMENTUM=2, LAMBDA=.5;
const graph=buildLattice(RADIUS,WINDOW);
const vertices=graph.vertices;
const originalToInterior=new Int32Array(vertices.length).fill(-1),active=[];
for(let u=0;u<vertices.length;u++){
  const v=vertices[u];
  if(Math.hypot(v.x,v.y,v.z)<RADIUS-1){
    originalToInterior[u]=active.length;
    active.push(u);
  }
}
const N=active.length,origin=originalToInterior[graph.origin];
assert.ok(origin>=0&&N>10000);
const degree=new Float64Array(N),starts=new Int32Array(N+1);
for(let i=0;i<N;i++)degree[i]=vertices[active[i]].degree;
for(const {u,v} of graph.edges){
  const a=originalToInterior[u],b=originalToInterior[v];
  if(a>=0&&b>=0){starts[a+1]++;starts[b+1]++;}
}
for(let i=1;i<=N;i++)starts[i]+=starts[i-1];
const near=new Int32Array(starts[N]),cursor=starts.slice();
for(const {u,v} of graph.edges){
  const a=originalToInterior[u],b=originalToInterior[v];
  if(a>=0&&b>=0){near[cursor[a]++]=b;near[cursor[b]++]=a;}
}
const radius=new Float64Array(N);
for(let i=0;i<N;i++){
  const v=vertices[active[i]];
  radius[i]=Math.hypot(v.x,v.y,v.z);
}

function laplace(input,output){
  for(let i=0;i<N;i++){
    let v=degree[i]*input[i];
    for(let k=starts[i];k<starts[i+1];k++)v-=input[near[k]];
    output[i]=v;
  }
}
const dot=(a,b)=>{
  let sum=0;
  for(let i=0;i<a.length;i++)sum+=a[i]*b[i];
  return sum;
};

// Independent static L_D G = delta_origin reference, NOT a source driving
// the real-time evolution below.
function greenReference(){
  const x=new Float64Array(N),r=new Float64Array(N),z=new Float64Array(N);
  const p=new Float64Array(N),Ap=new Float64Array(N);
  r[origin]=1;
  for(let i=0;i<N;i++)z[i]=p[i]=r[i]/degree[i];
  let rz=dot(r,z),residual=Infinity,iteration=0;
  for(;iteration<10000;iteration++){
    laplace(p,Ap);
    const alpha=rz/dot(p,Ap);
    let rzNew=0,rsq=0;
    for(let i=0;i<N;i++){
      x[i]+=alpha*p[i];r[i]-=alpha*Ap[i];
      z[i]=r[i]/degree[i];rzNew+=r[i]*z[i];rsq+=r[i]*r[i];
    }
    residual=Math.sqrt(rsq);
    if(residual<1e-11)break;
    const beta=rzNew/rz;
    for(let i=0;i<N;i++)p[i]=z[i]+beta*p[i];
    rz=rzNew;
  }
  assert.ok(residual<1e-10);
  return {values:x,iterations:iteration+1,residual,originGreen:x[origin]};
}
const green=greenReference();

function radialProfile(field,refAmplitude){
  const groups=[];
  for(let lo=2.5;lo<=5.5;lo+=.5){
    let n=0,r=0,actual=0,reference=0;
    for(let i=0;i<N;i++)if(radius[i]>=lo&&radius[i]<lo+.5){
      n++;r+=radius[i];actual+=field[i];reference+=green.values[i]*refAmplitude;
    }
    if(n>100)groups.push({r:r/n,count:n,actualMean:actual/n,
      staticGreenMean:reference/n});
  }
  const numerator=groups.reduce((sum,g)=>sum+g.count*(g.actualMean-g.staticGreenMean)**2,0);
  const denominator=groups.reduce((sum,g)=>sum+g.count*g.staticGreenMean**2,0);
  const slopes=[];
  for(let i=0;i+1<groups.length;i++){
    const a=groups[i],b=groups[i+1],r=(a.r+b.r)/2;
    if(r>5.3)continue;
    const actual=-r*r*(b.actualMean-a.actualMean)/(b.r-a.r);
    const reference=-r*r*(b.staticGreenMean-a.staticGreenMean)/(b.r-a.r);
    slopes.push({r,actual,reference});
  }
  const meanSlope=slopes.length?slopes.reduce((s,v)=>s+v.actual,0)/slopes.length:null;
  const meanReference=slopes.length?slopes.reduce((s,v)=>s+v.reference,0)/slopes.length:null;
  const scatter=slopes.length&&meanSlope
    ?Math.sqrt(slopes.reduce((s,v)=>s+(v.actual-meanSlope)**2,0)/slopes.length)/Math.abs(meanSlope):null;
  return {bins:groups,relativeRmsToStatic:denominator>0?Math.sqrt(numerator/denominator):null,
    radialDerivative:{meanR2MinusGradient:meanSlope,reference:meanReference,
      relativeScatter:scatter,samples:slopes}};
}

function equilibriumSourceStrength(lambda,Q){
  const base=lambda*Q*Q/(2*I);
  let strength=base;
  for(let k=0;k<100;k++)strength=base*Math.exp(-lambda*strength*green.originGreen);
  assert.ok(Math.abs(strength-base*Math.exp(-lambda*strength*green.originGreen))<1e-12);
  return strength;
}

// Velocity Verlet plus symmetric trapezoid for the cyclic source phase.
// The update is exactly invertible (up to roundoff) by using -dt.
function run({lambda,Q,dt,steps,sourceLaw='exponential',seed=0}){
  const h=new Float64Array(N),p=new Float64Array(N),f=new Float64Array(N);
  const work=new Float64Array(N);
  const timeAverageField=new Float64Array(N);
  let averageCount=0;
  let theta=0,maxDrift=0,maximumRadiusOfExcitation=0;
  assert.ok(sourceLaw==='exponential'||sourceLaw==='even');
  h[origin]=seed;
  const sourceFactor=()=>sourceLaw==='exponential'
    ?Math.exp(-lambda*h[origin])
    :1/(1+lambda*lambda*h[origin]*h[origin]);
  const sourceEnergy=()=>Q*Q/(2*I)*sourceFactor();
  const sourceFieldForce=()=>sourceLaw==='exponential'
    ?lambda*sourceEnergy()
    :2*lambda*lambda*h[origin]*sourceEnergy()/(1+lambda*lambda*h[origin]**2);
  function energy(){
    laplace(h,work);
    return .5*dot(p,p)+.5*dot(h,work)+sourceEnergy();
  }
  function force(){
    laplace(h,f);
    for(let i=0;i<N;i++)f[i]=-f[i];
    f[origin]+=sourceFieldForce();
  }
  const initialEnergy=energy(),snapshots=[];
  function advance(timestep){
    const phaseRate0=Q/I*sourceFactor();
    force();
    for(let i=0;i<N;i++){
      p[i]+=.5*timestep*f[i];
      h[i]+=timestep*p[i];
    }
    const phaseRate1=Q/I*sourceFactor();
    theta+=.5*timestep*(phaseRate0+phaseRate1);
    force();
    for(let i=0;i<N;i++)p[i]+=.5*timestep*f[i];
  }
  for(let tick=1;tick<=steps;tick++){
    advance(dt);
    if(tick>steps/2){
      for(let i=0;i<N;i++)timeAverageField[i]+=h[i];
      averageCount++;
    }
    if(tick%Math.max(1,Math.floor(steps/8))===0||tick===steps){
      const fieldEnergy=energy()-sourceEnergy();
      const total=fieldEnergy+sourceEnergy();
      maxDrift=Math.max(maxDrift,Math.abs(total-initialEnergy));
      snapshots.push({time:tick*dt,originField:h[origin],
        internalSourceEnergy:sourceEnergy(),fieldEnergy,
        energyError:total-initialEnergy});
    }
  }
  const finalField=h.slice(),finalMomentum=p.slice(),finalTheta=theta;
  const strength=sourceLaw==='exponential'?equilibriumSourceStrength(lambda,Q):0;
  const profile=radialProfile(finalField,strength);
  for(let i=0;i<N;i++)timeAverageField[i]/=averageCount;
  const averagedProfile=radialProfile(timeAverageField,strength);
  let L2=0,L2ref=0;
  for(let i=0;i<N;i++){
    L2+=(finalField[i]-strength*green.values[i])**2;
    L2ref+=(strength*green.values[i])**2;
    if(Math.abs(finalField[i])>1e-7)maximumRadiusOfExcitation=Math.max(maximumRadiusOfExcitation,radius[i]);
  }
  for(let tick=0;tick<steps;tick++)advance(-dt);
  let inverseError=Math.abs(theta);
  for(let i=0;i<N;i++)inverseError=Math.max(inverseError,
    Math.abs(h[i]-(i===origin?seed:0)),Math.abs(p[i]));
  assert.ok(inverseError<1e-9);
  return {lambda,Q,dt,steps,duration:dt*steps,sourceLaw,seed,initialEnergy,
    maxEnergyDrift:maxDrift,fullInverseError:inverseError,
    finalOriginField:finalField[origin],finalTheta,
    finalSourceEnergy:snapshots.at(-1).internalSourceEnergy,
    finalFieldEnergy:snapshots.at(-1).fieldEnergy,
    equilibriumSourceStrength:strength,
    staticReferenceOriginField:strength*green.originGreen,
    fullFieldRelativeRmsToStatic:L2ref?Math.sqrt(L2/L2ref):null,
    radialProfile:profile,timeAveragedRadialProfile:averagedProfile,
    maximumRadiusWithAbsFieldOver1eMinus7:maximumRadiusOfExcitation,
    snapshots};
}

const reports=[
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:250}),
  run({lambda:LAMBDA,Q:-MOMENTUM,dt:.04,steps:250}),
  run({lambda:-LAMBDA,Q:MOMENTUM,dt:.04,steps:250}),
  run({lambda:0,Q:MOMENTUM,dt:.04,steps:250}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.02,steps:500}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:1000}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:2000}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:4000}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.02,steps:4000}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:250,sourceLaw:'even'}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:250,sourceLaw:'even',seed:1e-6}),
  run({lambda:LAMBDA,Q:MOMENTUM,dt:.04,steps:250,sourceLaw:'even',seed:-1e-6}),
];
function maxDiff(a,b,sign=1){
  let err=0;
  for(let i=0;i<a.length;i++)err=Math.max(err,Math.abs(a[i]-sign*b[i]));
  return err;
}
const qConjugationFieldError=maxDiff(reports[0].radialProfile.bins.map(x=>x.actualMean),
  reports[1].radialProfile.bins.map(x=>x.actualMean));
const lambdaReversalFieldError=maxDiff(reports[0].radialProfile.bins.map(x=>x.actualMean),
  reports[2].radialProfile.bins.map(x=>x.actualMean),-1);
const maxNoSourceField=Math.abs(reports[3].finalOriginField);
const evenSymmetricVacuum=reports.at(-3),evenSeedPlus=reports.at(-2),evenSeedMinus=reports.at(-1);
const evenSeedSignError=Math.abs(evenSeedPlus.finalOriginField+evenSeedMinus.finalOriginField);
assert.ok(qConjugationFieldError<1e-12&&lambdaReversalFieldError<1e-12&&maxNoSourceField===0);
assert.ok(evenSymmetricVacuum.finalOriginField===0&&evenSymmetricVacuum.finalFieldEnergy===0);
assert.ok(evenSeedSignError<1e-12);
console.log('GRAVITY_ROTOR '+JSON.stringify({
  construction:'Z6->R3 phi graph, positive local rotor-source energy and explicitly reversible hidden scalar wave field',
  radius:RADIUS,window:WINDOW,sites:graph.vertices.length,interior:N,
  edges:graph.edges.length,originGreen:green.originGreen,
  staticReferenceIterations:green.iterations,staticReferenceResidual:green.residual,
  hamiltonian:'H=||p||^2/2+h^T L_D h/2+Q^2 exp(-lambda*h_origin)/(2I)',
  conserved:'Q is the internal phase momentum; total H is conserved in continuous dynamics; velocity Verlet has O(dt^2) drift',
  sourceEnergyIsEvenInQ:true,
  qConjugationFieldError,lambdaReversalFieldError,
  maxNoSourceField,evenSymmetricVacuumField:evenSymmetricVacuum.finalOriginField,
  evenSeedSignError,reports,
  limitation:'The rotor inertia I(h)=I0 exp(lambda*h) and coupling sign lambda are chosen constitutive laws. An even sign-symmetric inertia I(h)=I0*(1+lambda^2*h^2) cannot source any field from h=0, even with positive Q^2. The emergent field is a generic locally sourced massless scalar, not a derived causal metric, universal attraction, or Newton constant.'
}));
