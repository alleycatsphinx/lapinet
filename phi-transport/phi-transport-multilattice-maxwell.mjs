// Gauge-invariant conservative field norm on the full two-level Q8 x Q8 cell.
// Run: node phi-transport-multilattice-maxwell.mjs
// This is a binary Hamming multilattice CONTROL, not the E8 root lattice.
// Linear real U(1)-like connection A on edges, electric E on edges, curvature
// F=dA on square faces. Exactly reversible kick-drift conserves Gauss and a
// POSITIVE gauge-invariant modified energy for sufficiently small dt.

import assert from 'node:assert/strict';

const BITS=16,LEVEL_BITS=8,V=1<<BITS,E=BITS*V/2;
const FACES=(BITS*(BITS-1)/2)*(V/4);
const DT=.125; // conservative local stability: DT^2 * ||d^T d|| <= .9375 < 4

function popcount(n){
  n=n-((n>>>1)&0x5555);
  n=(n&0x3333)+((n>>>2)&0x3333);
  return (((n+(n>>>4))&0x0f0f)*0x0101>>>8)&31;
}
const distance=(a,b)=>[popcount((a^b)&255),popcount((a^b)>>>8)];
const edgeId=(v,i)=>i*(V/2)+(v&((1<<i)-1))+((v>>>(i+1))<<i);

// Store all 1,966,080 oriented square boundaries once, including type.
// Each face has the oriented chain (+e0,+e1,-e2,-e3).
const f0=new Int32Array(FACES),f1=new Int32Array(FACES);
const f2=new Int32Array(FACES),f3=new Int32Array(FACES);
const category=new Uint8Array(FACES); // 0: AA, 1: BB, 2: mixed AB
const tail=new Int32Array(E),head=new Int32Array(E);
for(let i=0;i<BITS;i++){
  const bit=1<<i;
  for(let v=0;v<V;v++)if(!(v&bit)){
    const e=edgeId(v,i);tail[e]=v;head[e]=v^bit;
  }
}
let faceCount=0;
for(let i=0;i<BITS;i++)for(let j=i+1;j<BITS;j++){
  const bit=(1<<i)|(1<<j);
  const type=(i<LEVEL_BITS)===(j<LEVEL_BITS)?(i<LEVEL_BITS?0:1):2;
  for(let v=0;v<V;v++)if(!(v&bit)){
    f0[faceCount]=edgeId(v,i);
    f1[faceCount]=edgeId(v^(1<<i),j);
    f2[faceCount]=edgeId(v^(1<<j),i);
    f3[faceCount]=edgeId(v,j);
    category[faceCount]=type;
    faceCount++;
  }
}
assert.equal(faceCount,FACES);

function newField(axes){
  const A=new Float64Array(E),electric=new Float64Array(E);
  let current=0;
  for(const axis of axes){
    assert.equal(current&(1<<axis),0);
    electric[edgeId(current,axis)]+=1;
    current^=1<<axis;
  }
  return {A,electric,source:0,sink:current};
}

function kick(field,sign,mixed){
  const {A,electric}=field,h=sign*DT;
  for(let k=0;k<FACES;k++){
    if(!mixed&&category[k]===2)continue;
    const a=f0[k],b=f1[k],c=f2[k],d=f3[k];
    const F=A[a]+A[b]-A[c]-A[d];
    const delta=h*F;
    electric[a]-=delta;electric[b]-=delta;
    electric[c]+=delta;electric[d]+=delta;
  }
}
function drift(field,sign){
  const {A,electric}=field,h=sign*DT;
  for(let e=0;e<E;e++)A[e]+=h*electric[e];
}
function forward(field,mixed){kick(field,1,mixed);drift(field,1);}
function backward(field,mixed){drift(field,-1);kick(field,-1,mixed);}

// For the *kick-then-drift* symplectic Euler update p'=p-h Kq,
// q'=q+h p', with K=d^T d, the following quantity is exactly invariant:
// I=||p||^2 + ||d q||^2 - h <d p, d q>.
// It is gauge invariant (d gradient=0), and positive on fields modulo pure
// gauge whenever h^2 ||K|| < 4. A conservative bound ||K|| <= 4*(16-1)=60
// follows from the maximum absolute row sum of the face-edge incidence Gram.
function norm(field,mixed){
  const {A,electric}=field;
  let squaredE=0,squaredF=0,cross=0;
  for(let e=0;e<E;e++)squaredE+=electric[e]*electric[e];
  for(let k=0;k<FACES;k++){
    if(!mixed&&category[k]===2)continue;
    const a=f0[k],b=f1[k],c=f2[k],d=f3[k];
    const Fa=A[a]+A[b]-A[c]-A[d];
    const Fe=electric[a]+electric[b]-electric[c]-electric[d];
    squaredF+=Fa*Fa;
    cross+=Fa*Fe;
  }
  return {electricSquared:squaredE,curvatureSquared:squaredF,
    crossTerm:-DT*cross,conservedNorm:squaredE+squaredF-DT*cross};
}

function gaussResidual(field){
  const div=new Float64Array(V);
  for(let e=0;e<E;e++){
    const flux=field.electric[e];div[tail[e]]+=flux;div[head[e]]-=flux;
  }
  let maxError=0;
  for(let v=0;v<V;v++){
    const target=(v===field.source?1:0)-(v===field.sink?1:0);
    maxError=Math.max(maxError,Math.abs(div[v]-target));
  }
  return maxError;
}

function activeStats(field,mixed){
  const byLevel=[0,0],byFace=[0,0,0];
  for(let e=0;e<E;e++)if(Math.abs(field.electric[e])>1e-9)
    byLevel[Math.floor(e/(V/2))<LEVEL_BITS?0:1]++;
  for(let k=0;k<FACES;k++){
    if(!mixed&&category[k]===2)continue;
    const a=f0[k],b=f1[k],c=f2[k],d=f3[k];
    const F=field.A[a]+field.A[b]-field.A[c]-field.A[d];
    if(Math.abs(F)>1e-9)byFace[category[k]]++;
  }
  return {electricByLevel:byLevel,curvatureByType:byFace};
}

// Real-valued gauge covariance, not merely Z4 modular covariance.
function gaugeTransform(field){
  const theta=new Float64Array(V);
  for(let v=0;v<V;v++)theta[v]=((v*23+11)%17)/16;
  const transformed={...field,A:field.A.slice(),electric:field.electric.slice()};
  for(let e=0;e<E;e++)transformed.A[e]+=theta[head[e]]-theta[tail[e]];
  return {transformed,theta};
}
function gaugeError(a,b,theta){
  let max=0;
  for(let e=0;e<E;e++){
    max=Math.max(max,Math.abs(a.electric[e]-b.electric[e]));
    max=Math.max(max,Math.abs(a.A[e]+theta[head[e]]-theta[tail[e]]-b.A[e]));
  }
  return max;
}

const cases=[
  {name:'A8_B0',axes:[0,1,2,3,4,5,6,7]},
  {name:'A4_B4',axes:[0,8,1,9,2,10,3,11]}
];
const reports=[];
for(const item of cases){
  for(const mixed of [false,true]){
    const field=newField(item.axes);
    const originalA=field.A.slice(),originalE=field.electric.slice();
    const first=norm(field,mixed).conservedNorm;
    const records=[];
    for(let t=1;t<=12;t++){
      forward(field,mixed);
      const n=norm(field,mixed),g=gaussResidual(field);
      assert.ok(Math.abs(n.conservedNorm-first)<1e-8,
        `Norm not conserved: ${item.name},mixed=${mixed},t=${t},err=${n.conservedNorm-first}`);
      assert.ok(g<1e-9,`Gauss mismatch ${g}`);
      if([1,3,6,12].includes(t))records.push({step:t,...n,gaussResidual:g,...activeStats(field,mixed)});
    }
    for(let t=0;t<12;t++)backward(field,mixed);
    let reverseError=0;
    for(let e=0;e<E;e++)reverseError=Math.max(reverseError,
      Math.abs(field.A[e]-originalA[e]),
      Math.abs(field.electric[e]-originalE[e]));
    assert.ok(reverseError<1e-9);
    reports.push({name:item.name,mixedFacesEnabled:mixed,
      hammingByLevel:distance(0,field.sink),
      initialNorm:first,records,reverseError});
  }
}

const gaugeField=newField(cases[1].axes);
const {transformed,theta}=gaugeTransform(gaugeField);
let maxGaugeResidual=gaugeError(gaugeField,transformed,theta);
for(let t=0;t<3;t++){
  forward(gaugeField,true);forward(transformed,true);
  maxGaugeResidual=Math.max(maxGaugeResidual,gaugeError(gaugeField,transformed,theta));
}
assert.ok(maxGaugeResidual<1e-9);

console.log('MULTILATTICE_MAXWELL '+JSON.stringify({
  graph:'Q8 x Q8 binary hierarchy',vertices:V,edges:E,faces:FACES,
  dt:DT,gramRowSumBound:60,positivityBound:DT*DT*60,
  gaugeInvariantConservedNorm:'I=||E||^2+||dA||^2-dt <dE,dA>',
  conservation:'Exact algebraic invariant for the kick-drift map (floating checks)',
  gauss:'div(E)=source charge - sink charge, invariant because div(d^T)=0',
  localClock:'Each update depends only on fields in a single adjacent square face',
  gaugeCovarianceMaximumError:maxGaugeResidual,
  reports,
  limitations:'Fixed charges, arbitrary global step dt, linear Abelian field, no probe motion or derived force. Positive norm is a discrete shadow Hamiltonian, not a physical unification of four interactions.'
}));
