// Two-level 16-bit multilattice: exact reversible Z4 link connection, with
// separate and mixed Hamming locality, gauge invariance, and Gauss conservation.
// Run: node phi-transport-multilattice-gauge.mjs
// Q8 x Q8 is a *binary address* control, NOT the E8 root lattice.
// Charge endpoints are initially prepared and remain pinned, not yet mobile.

import assert from 'node:assert/strict';

const LEVEL_BITS=8,BITS=16,VERTICES=1<<BITS;
const EDGES_PER_AXIS=VERTICES/2,EDGES=BITS*EDGES_PER_AXIS;
const FACES_PER_PAIR=VERTICES/4;

function popcount16(n){
  n=n-((n>>>1)&0x5555);
  n=(n&0x3333)+((n>>>2)&0x3333);
  return (((n+(n>>>4))&0x0f0f)*0x0101>>>8)&31;
}
function hamming(address1,address2){
  const x=address1^address2;
  return [popcount16(x&255),popcount16(x>>>8)];
}
function factorial(n){let x=1;for(let k=2;k<=n;k++)x*=k;return x;}
function choose(n,k){return factorial(n)/(factorial(k)*factorial(n-k));}

// Each level may idle or flip at most one *new* bit per synchronous tick.
// This is a choice of hierarchical clock, not the ordinary Q16 edge metric.
function shortestClockHistories(dA,dB){
  const ticks=Math.max(dA,dB);
  return {ticks, count:choose(ticks,dA)*factorial(dA)
    *choose(ticks,dB)*factorial(dB)};
}

// For orientation, an edge is indexed by its zero-bit endpoint v and bit axis.
// Compress all other 15 bits to make a dense 16*32768-element link array.
function edgeIndex(v,axis){
  const mask=1<<axis;
  return axis*EDGES_PER_AXIS +
    (v&(mask-1)) + ((v>>>(axis+1))<<axis);
}

// Validate dense edge indexing for every bit direction, with no collisions.
const edgeSeen=new Uint8Array(EDGES);
for(let i=0;i<BITS;i++){
  for(let v=0;v<VERTICES;v++)if(!(v&(1<<i))){
    assert.equal(v&(1<<i),0);
    const e=edgeIndex(v,i);
    assert.ok(e>=0&&e<EDGES&&!edgeSeen[e]);edgeSeen[e]=1;
  }
}
assert.ok(edgeSeen.every(x=>x===1));

function createField(axes){
  const A=new Uint8Array(EDGES),E=new Uint8Array(EDGES);
  let vertex=0;
  const path=[vertex];
  for(const axis of axes){
    assert.equal(vertex&(1<<axis),0,'String traverses each bit exactly once');
    E[edgeIndex(vertex,axis)]=(E[edgeIndex(vertex,axis)]+1)&3;
    vertex^=1<<axis;
    path.push(vertex);
  }
  return {A,E,source:0,sink:vertex,path};
}

function forEachFace(callback, includeMixed=true){
  for(let i=0;i<BITS;i++){
    const bitI=1<<i;
    for(let j=i+1;j<BITS;j++){
      const bitJ=1<<j;
      const mixed=(i<LEVEL_BITS)!==(j<LEVEL_BITS);
      if(mixed&&!includeMixed)continue;
      for(let v=0;v<VERTICES;v++){
        if(v&(bitI|bitJ))continue;
        const e0=edgeIndex(v,i),e1=edgeIndex(v^bitI,j);
        const e2=edgeIndex(v^bitJ,i),e3=edgeIndex(v,j);
        callback(e0,e1,e2,e3,mixed,i,j);
      }
    }
  }
}

// A plaquette flux is the oriented sum of four Z4 links. Use an odd integer
// kick f(F)=sin(pi F/2) in {-1,0,1}; each plaquette updates its oriented
// boundary. The boundary-of-boundary cancellation preserves Gauss exactly.
// Kick/drift forms a finite bijection on (A,E); inverse is reverse order.
function kick(field,sign,includeMixed){
  const {A,E}=field;
  forEachFace((e0,e1,e2,e3)=>{
    const F=(A[e0]+A[e1]-A[e2]-A[e3])&3;
    const f=F===1?1:F===3?-1:0;
    if(!f)return;
    const delta=sign*f;
    E[e0]=(E[e0]+delta)&3;
    E[e1]=(E[e1]+delta)&3;
    E[e2]=(E[e2]-delta)&3;
    E[e3]=(E[e3]-delta)&3;
  },includeMixed);
}
function drift(field,sign){
  const {A,E}=field;
  for(let k=0;k<EDGES;k++)A[k]=(A[k]+sign*E[k])&3;
}
function step(field,includeMixed){kick(field,1,includeMixed);drift(field,1);}
function inverse(field,includeMixed){drift(field,-1);kick(field,-1,includeMixed);}

function gauss(field){
  const charges=new Uint8Array(VERTICES);
  const E=field.E;
  for(let i=0;i<BITS;i++){
    const bit=1<<i;
    for(let v=0;v<VERTICES;v++)if(!(v&bit)){
      const flux=E[edgeIndex(v,i)];
      charges[v]=(charges[v]+flux)&3;
      charges[v^bit]=(charges[v^bit]-flux)&3;
    }
  }
  return charges;
}
function verifyGauss(field){
  const c=gauss(field);
  let chargedVertices=0;
  for(let v=0;v<VERTICES;v++){
    const expected=v===field.source?1:v===field.sink?3:0;
    assert.equal(c[v],expected,`Gauss mismatch at ${v.toString(16)}`);
    if(c[v])chargedVertices++;
  }
  assert.equal(chargedVertices,2);
}

// Conservative transport of either charged endpoint. The oriented electric
// flux is updated on exactly the traversed link so Gauss law follows the
// charge. Applying the same bit flip again is the exact inverse operation.
// Chosen axes are stored as reversible path/coin inputs: there is not yet a
// field-derived force that selects a direction of motion.
function moveCharge(field,which,axis){
  assert.ok(which==='source'||which==='sink');
  const old=field[which],bit=1<<axis,low=old&~bit;
  const direction=(old&bit)?-1:1,charge=which==='source'?1:-1;
  const e=edgeIndex(low,axis);
  field.E[e]=(field.E[e]-charge*direction)&3;
  field[which]=old^bit;
}

function statistics(field){
  let eActive=0,aActive=0,electricAction=0;
  const byLevel=[0,0];
  for(let i=0;i<BITS;i++){
    for(let e=i*EDGES_PER_AXIS;e<(i+1)*EDGES_PER_AXIS;e++){
      if(field.E[e]){eActive++;byLevel[i<LEVEL_BITS?0:1]++;}
      electricAction+=field.E[e]===2?4:field.E[e]?1:0;
      if(field.A[e])aActive++;
    }
  }
  const flux={AA:{nonzero:0,energy:0},BB:{nonzero:0,energy:0},AB:{nonzero:0,energy:0}};
  forEachFace((e0,e1,e2,e3,mixed,i)=>{
    const F=(field.A[e0]+field.A[e1]-field.A[e2]-field.A[e3])&3;
    const category=mixed?'AB':i<LEVEL_BITS?'AA':'BB';
    if(F){flux[category].nonzero++;flux[category].energy+=F===2?2:1;}
  });
  const magneticAction=flux.AA.energy+flux.BB.energy+flux.AB.energy;
  return {electricActiveEdges:eActive,byLevelElectricActive:byLevel,
    connectionActiveEdges:aActive,electricAction,magneticAction,
    naivePositiveAction:electricAction+magneticAction,plaquetteFlux:flux};
}

// Local gauge transformation A_e -> A_e + theta(head)-theta(tail).
// Plaquette flux and all E updates must remain identical: explicit gauge test.
function gaugeTransform(field){
  const theta=new Uint8Array(VERTICES);
  for(let v=0;v<VERTICES;v++)theta[v]=((v*0x9e3779b1)^(v>>>5)^(v>>>11))&3;
  const next={...field,A:field.A.slice(),E:field.E.slice()};
  for(let i=0;i<BITS;i++){
    const bit=1<<i;
    for(let v=0;v<VERTICES;v++)if(!(v&bit)){
      const e=edgeIndex(v,i);
      next.A[e]=(next.A[e]+theta[v^bit]-theta[v])&3;
    }
  }
  return {next,theta};
}
function assertGaugeRelated(original,transformed,theta){
  for(let i=0;i<BITS;i++){
    const bit=1<<i;
    for(let v=0;v<VERTICES;v++)if(!(v&bit)){
      const e=edgeIndex(v,i);
      assert.equal(original.E[e],transformed.E[e]);
      assert.equal((original.A[e]+theta[v^bit]-theta[v])&3,transformed.A[e]);
    }
  }
}

const faceFamilies={
  AA:choose(LEVEL_BITS,2)*FACES_PER_PAIR,
  BB:choose(LEVEL_BITS,2)*FACES_PER_PAIR,
  AB:LEVEL_BITS*LEVEL_BITS*FACES_PER_PAIR
};
assert.deepEqual(faceFamilies,{AA:458752,BB:458752,AB:1048576});

const scenarios=[
  {id:'A8_B0',axes:[0,1,2,3,4,5,6,7]},
  {id:'A4_B4',axes:[0,8,1,9,2,10,3,11]}
];

const runs=[];
for(const scenario of scenarios){
  for(const includeMixed of [false,true]){
    const field=createField(scenario.axes);
    const distances=hamming(field.source,field.sink);
    assert.equal(distances[0]+distances[1],8);
    verifyGauss(field);
    const initialA=field.A.slice(),initialE=field.E.slice();
    const before=statistics(field);
    const samples=[];
    const STEPS=5;
    for(let t=1;t<=STEPS;t++){
      step(field,includeMixed);
      verifyGauss(field);
      if([1,3,5].includes(t))samples.push({t,...statistics(field)});
    }
    for(let t=STEPS;t>0;t--)inverse(field,includeMixed);
    assert.deepEqual(field.A,initialA);
    assert.deepEqual(field.E,initialE);

    runs.push({scenario:scenario.id,source:field.source,sink:field.sink,
      hammingByLevel:distances,ordinaryHamming:distances[0]+distances[1],
      synchronousShortest:shortestClockHistories(...distances),
      sequentialShortestHistories:factorial(8),
      mixedPlaquettesEnabled:includeMixed,
      before,samples,gaussInvariant:true,exactInverse:true});
  }
}

// Gauge covariance on an independently transformed connection with charges.
const reference=createField(scenarios[1].axes);
step(reference,true);
const {next:equivalent,theta}=gaugeTransform(reference);
assertGaugeRelated(reference,equivalent,theta);
for(let t=0;t<3;t++){
  step(reference,true);step(equivalent,true);
  assertGaugeRelated(reference,equivalent,theta);
  verifyGauss(equivalent);
}

const vacuum={A:new Uint8Array(EDGES),E:new Uint8Array(EDGES)};
step(vacuum,true);
assert.equal(vacuum.A.reduce((s,x)=>s+x,0),0);
assert.equal(vacuum.E.reduce((s,x)=>s+x,0),0);

// Move BOTH source and probe/sink charges through two independent 8-bit
// levels, interleaving with dynamic connection updates. All state, charges
// and path addresses are reversed exactly, not only wavefunction norm.
const moving=createField(scenarios[1].axes);
const movingInitial={A:moving.A.slice(),E:moving.E.slice(),
  source:moving.source,sink:moving.sink};
const trajectory=[{stage:'initial',source:moving.source,sink:moving.sink,
  hammingByLevel:hamming(moving.source,moving.sink)}];
step(moving,true);verifyGauss(moving);
moveCharge(moving,'sink',4);verifyGauss(moving);
moveCharge(moving,'sink',12);verifyGauss(moving);
trajectory.push({stage:'sink moved once on each level',
  source:moving.source,sink:moving.sink,
  hammingByLevel:hamming(moving.source,moving.sink)});
step(moving,true);verifyGauss(moving);
moveCharge(moving,'source',5);verifyGauss(moving);
moveCharge(moving,'source',13);verifyGauss(moving);
trajectory.push({stage:'source also moved once on each level',
  source:moving.source,sink:moving.sink,
  hammingByLevel:hamming(moving.source,moving.sink)});
step(moving,true);verifyGauss(moving);

inverse(moving,true);
moveCharge(moving,'source',13);moveCharge(moving,'source',5);
verifyGauss(moving);
inverse(moving,true);
moveCharge(moving,'sink',12);moveCharge(moving,'sink',4);
verifyGauss(moving);
inverse(moving,true);
assert.equal(moving.source,movingInitial.source);
assert.equal(moving.sink,movingInitial.sink);
assert.deepEqual(moving.A,movingInitial.A);
assert.deepEqual(moving.E,movingInitial.E);

console.log('MULTILATTICE_GAUGE '+JSON.stringify({
  lattice:'Q8 x Q8 binary two-level address control, not the E8 root lattice',
  words:2,bitsPerWord:8,vertices:VERTICES,edges:EDGES,
  plaquetteFamilies:faceFamilies,
  totalPlaquettes:Object.values(faceFamilies).reduce((a,b)=>a+b),
  dynamicalRule:'Z4 gauge link pair A,E with plaquette curl kick + local drift, inverse exact; pinned ±1 endpoints in Gauss law',
  sharedLocality:'A synchronous two-level tick permits one A and one B flip, whereas an individual 16-bit edge flip changes only one word',
  gaugeCovarianceExact:true,zeroFieldStationary:true,
  movingChargeCheck:{trajectory,gaussPreserved:true,exactRoundtrip:true,
    qualifier:'Charge positions are dynamical and link flux follows, but motion is coin-directed, not yet driven by a derived force.'},
  runs,
  limitations:'Gauge field and magnetic update are constructed choices, and charge moves are chosen route coins; no conserved physical Hamiltonian or derived acceleration, no force universality, not physical E8 or gravity.'
}));
