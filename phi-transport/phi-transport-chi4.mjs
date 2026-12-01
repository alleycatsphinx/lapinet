// Test a real fourth internal transport coordinate on the accepted Z6 -> R3
// golden projection.  A 4-site cyclic coordinate chi (Z4) provides exactly
// four Fourier characters from ONE local rule, not four fitted force laws.
// Run: node phi-transport-chi4.mjs
// All steps are finite, local, norm-preserving, and explicitly invertible.
// A pinned source holonomy is imposed as a kinematic defect; no derived gravity.

import assert from 'node:assert/strict';
import {buildLattice} from './phi-transport-engine.js';

const CHI = 4;
const THETA = .055;
const C = Math.cos(2 * THETA), S = Math.sin(2 * THETA);
const SWEEPS = 40;

function findStart(graph, targetRadius) {
  let best = -1, error = Infinity;
  for (let i = 0; i < graph.vertices.length; i++) {
    if (i === graph.origin) continue;
    const v = graph.vertices[i],r = Math.hypot(v.x,v.y,v.z);
    if (Math.abs(r-targetRadius) < error) {
      best=i;error=Math.abs(r-targetRadius);
    }
  }
  return best;
}

function checkProjectionNorm() {
  const phi=(1+Math.sqrt(5))/2,div=Math.sqrt(2*(1+phi*phi));
  const cols=[[0,1,phi],[0,1,-phi],[1,phi,0],[1,-phi,0],[phi,0,1],[phi,0,-1]];
  for(const col of cols){
    const physical2=col.reduce((sum,x)=>sum+x*x,0)/(div*div);
    const hidden2=1-physical2;
    assert.ok(Math.abs(physical2-.5)<1e-14);
    assert.ok(Math.abs(hidden2-.5)<1e-14);
    assert.ok(Math.abs(physical2+hidden2-1)<1e-14);
  }
  // A chi shift goes to the adjacent site on a unit-circumference-4 cycle;
  // it is one local unit edge in the extra internal dimension.
  return {phi,physicalEdgeLength:1/Math.sqrt(2),hiddenEdgeLength:1/Math.sqrt(2),
    sixDimensionalEdgeNorm:1,chiEdgeNorm:1,
    dimensions:'3 physical + 3 perpendicular + 1 chi + 1 causal clock = 8',
    qualifier:'A speed per elementary gate is bounded by its one-edge locality; seconds per gate are not derived.'};
}

function run(graph,start,mode,defect,sweeps=SWEEPS){
  const sites=graph.vertices.length,total=CHI*sites;
  const re=new Float64Array(total),im=new Float64Array(total);
  const phase=2*Math.PI*mode/CHI;
  for(let k=0;k<CHI;k++){
    re[CHI*start+k]=Math.cos(phase*k)/2;
    im[CHI*start+k]=Math.sin(phase*k)/2;
  }
  const initialRe=re.slice(),initialIm=im.slice();
  function pair(u,v,sgn){
    const a=CHI*u,b=CHI*v;
    for(let k=0;k<CHI;k++){
      const i=a+k,j=b+k;
      const ar=(re[i]+re[j])*.5,ai=(im[i]+im[j])*.5;
      const dr=(re[i]-re[j])*.5,di=(im[i]-im[j])*.5;
      const nr=C*dr+sgn*S*di,ni=C*di-sgn*S*dr;
      re[i]=ar+nr;im[i]=ai+ni;
      re[j]=ar-nr;im[j]=ai-ni;
    }
  }
  function physical(sign){
    if(sign>0){
      for(const matching of graph.matchings)
        for(const edgeIndex of matching){
          const {u,v}=graph.edges[edgeIndex];pair(u,v,1);
        }
    }else{
      for(let j=graph.matchings.length-1;j>=0;j--){
        const matching=graph.matchings[j];
        for(let h=matching.length-1;h>=0;h--){
          const {u,v}=graph.edges[matching[h]];pair(u,v,-1);
        }
      }
    }
  }
  function shift(u,direction){
    const a=CHI*u;
    const r0=re[a],r1=re[a+1],r2=re[a+2],r3=re[a+3];
    const i0=im[a],i1=im[a+1],i2=im[a+2],i3=im[a+3];
    if(direction>0){
      re[a]=r3;re[a+1]=r0;re[a+2]=r1;re[a+3]=r2;
      im[a]=i3;im[a+1]=i0;im[a+2]=i1;im[a+3]=i2;
    }else{
      re[a]=r1;re[a+1]=r2;re[a+2]=r3;re[a+3]=r0;
      im[a]=i1;im[a+1]=i2;im[a+2]=i3;im[a+3]=i0;
    }
  }
  function globalShift(sign){for(let u=0;u<sites;u++)shift(u,sign);}
  function localDefect(sign){
    if(defect==='none')return;
    if(defect==='holonomy')shift(graph.origin,sign);
    else if(defect==='transposition'){
      const a=CHI*graph.origin;
      [re[a],re[a+1]]=[re[a+1],re[a]];
      [im[a],im[a+1]]=[im[a+1],im[a]];
    }else throw Error('Unknown source defect');
  }
  function sweep(sign){
    if(sign>0){physical(1);globalShift(1);localDefect(1);}
    else{localDefect(-1);globalShift(-1);physical(-1);}
  }
  for(let j=0;j<sweeps;j++)sweep(1);

  const modeWeight=new Float64Array(CHI);
  let sourceMass=0,norm=0,meanRadius=0,radius2=0;
  for(let u=0;u<sites;u++){
    const v=graph.vertices[u],r=Math.hypot(v.x,v.y,v.z),a=CHI*u;
    let p=0;
    for(let k=0;k<CHI;k++)p+=re[a+k]**2+im[a+k]**2;
    norm+=p;meanRadius+=p*r;radius2+=p*r*r;
    if(u===graph.origin)sourceMass=p;
    for(let q=0;q<CHI;q++){
      let real=0,imag=0;
      for(let k=0;k<CHI;k++){
        const angle=2*Math.PI*q*k/CHI,cc=Math.cos(angle),ss=Math.sin(angle);
        real+=re[a+k]*cc+im[a+k]*ss;
        imag+=im[a+k]*cc-re[a+k]*ss;
      }
      modeWeight[q]+=(real*real+imag*imag)/CHI;
    }
  }
  assert.ok(Math.abs(norm-1)<2e-11,`Norm ${norm}`);
  assert.ok(Math.abs(modeWeight.reduce((a,b)=>a+b)-1)<2e-11);
  for(let j=0;j<sweeps;j++)sweep(-1);
  let inverseError=0;
  for(let i=0;i<total;i++)inverseError=Math.max(inverseError,
    Math.abs(re[i]-initialRe[i]),Math.abs(im[i]-initialIm[i]));
  assert.ok(inverseError<2e-11,`Inverse ${inverseError}`);
  const v=graph.vertices[start];
  return {startRadius:Math.hypot(v.x,v.y,v.z),mode,defect,sweeps,
    meanRadius,meanRadiusSquared:radius2,sourceMass,
    fourierWeights:Array.from(modeWeight),normError:Math.abs(norm-1),inverseError};
}

const norm=checkProjectionNorm();
const reports=[];
for(const [radius,window,starts] of [[4,1.5,[1.05,1.85]],[6,1.5,[1.05]],[8,1.5,[1.05]]]){
  const graph=buildLattice(radius,window);
  const cases=[];
  for(const target of starts){
    const start=findStart(graph,target);
    const baseline=run(graph,start,0,'none');
    cases.push({...baseline,physicalShiftVsFree:0,sourceMassShiftVsFree:0});
    for(const defect of ['holonomy','transposition']){
      // R=8 is a deliberately narrow finite-volume sign-control, since the
      // complete smaller-domain scan already tests all four Fourier modes.
      for(const q of (radius===8 ? (defect==='transposition'?[3]:[]) : [0,1,2,3])){
        const result=run(graph,start,q,defect);
        result.physicalShiftVsFree=result.meanRadius-baseline.meanRadius;
        result.sourceMassShiftVsFree=result.sourceMass-baseline.sourceMass;
        cases.push(result);
      }
    }
  }
  reports.push({radius,window,sites:graph.vertices.length,edges:graph.edges.length,
    sourceDegree:graph.vertices[graph.origin].degree,
    cases});
}

// A one-time inward centroid shift can be a coherent finite-duration fringe.
// Do not infer a force from one handpicked readout time. Repeat unmodified
// dynamics for several independently declared durations on the same graph.
const durationGraph=buildLattice(6,1.5);
const durationStart=findStart(durationGraph,1.05);
const durationScan=[10,20,30,40,60,80].map(sweeps=>{
  const base=run(durationGraph,durationStart,0,'none',sweeps);
  const probe=run(durationGraph,durationStart,3,'transposition',sweeps);
  return {sweeps,centroidDifference:probe.meanRadius-base.meanRadius,
    sourceProbabilityDifference:probe.sourceMass-base.sourceMass,
    sourceFourierWeights:probe.fourierWeights,inverseError:probe.inverseError};
});

// Recheck the late-time sign with the boundary moved farther away. The source
// defect and edge update angle are unchanged; this is a volume-control only.
const longGraph=buildLattice(8,1.5),longStart=findStart(longGraph,1.05);
const longBase=run(longGraph,longStart,0,'none',80);
const refinementLong=[1,3].map(q=>{
  const value=run(longGraph,longStart,q,'transposition',80);
  return {radius:8,sweeps:80,mode:q,
    centroidDifference:value.meanRadius-longBase.meanRadius,
    sourceProbabilityDifference:value.sourceMass-longBase.sourceMass,
    leakage:1-value.fourierWeights[q],inverseError:value.inverseError};
});

console.log('CHI4 '+JSON.stringify({
  norm,chiGroup:'Z4',chiCharacters:[0,1,2,3],
  internalCycleLaplacianEigenvalues:[0,2,4,2],
  distinctRealInternalLaplacianBands:3,
  representationWarning:'Z4 has four one-dimensional complex characters but is abelian: this does not supply SU(2), SU(3), or gravity.',
  microstep:'12 spatial local matching layers + one global chi edge shift + optional one source chi edge permutation',
  noFitParameters:'All four modes use the same physical theta and same cyclic internal shift',
  limitations:'Pinned source defect imposed; no dynamical source excitation, no Standard Model nonabelian representations, no physical c or Newton constant derived',
  reports,durationScan,refinementLong
}));
