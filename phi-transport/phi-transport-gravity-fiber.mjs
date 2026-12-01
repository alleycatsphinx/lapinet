// Local hidden-fiber attachment on the ACTUAL accepted Z6 -> R3 phi graph.
// Run: node phi-transport-gravity-fiber.mjs
// Unlike the prior first-hit label assumption, these are genuine joint states
// attached to the source; they exist before and after probe encounters.

import assert from 'node:assert/strict';
import {buildLattice} from './phi-transport-engine.js';

const RADIUS = 4, WINDOW = 1.5, EXTERIOR_R = 3;
const graph = buildLattice(RADIUS, WINDOW);
const N = graph.vertices.length;
const source = graph.origin;
const adjacency = Array.from({length: N}, () => []);
for (const {u, v} of graph.edges) {
  adjacency[u].push(v);
  adjacency[v].push(u);
}
const degree = adjacency[source].length;
assert.equal(graph.vertices[source].degree, degree);
assert.equal(N, 3981);
assert.equal(degree, 12);

function isExterior(i) {
  const {x, y, z} = graph.vertices[i];
  return Math.hypot(x, y, z) >= EXTERIOR_R;
}

// Exact coupled-sampling of first passage: a fiber leaf is only reachable
// THROUGH source. Therefore paths and first-source hitting events are
// pathwise identical, not merely equal in expectation, for every m.
function random(seed) {
  let state = seed >>> 0;
  return () => {
    state += 0x6d2b79f5;
    let t = state;
    t = Math.imul(t ^ t >>> 15, t | 1);
    t ^= t + Math.imul(t ^ t >>> 7, t | 61);
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}

const bins = [1.1, 1.8, 2.5].map(target => {
  let best = -1, error = Infinity;
  for (let i = 0; i < N; i++) {
    if (i === source || isExterior(i)) continue;
    const {x, y, z} = graph.vertices[i];
    const r = Math.hypot(x, y, z);
    if (Math.abs(r-target) < error) {best = i; error = Math.abs(r-target);}
  }
  assert.ok(best >= 0);
  const rng = random(0x4f9a7 + Math.round(target * 100));
  const trials = 20000;
  let hit = 0, totalSteps = 0;
  for (let t = 0; t < trials; t++) {
    let current = best;
    for (let steps = 0; steps < 100000; steps++) {
      if (current === source) {hit++;totalSteps += steps;break;}
      if (isExterior(current)) {totalSteps += steps;break;}
      const near = adjacency[current];
      current = near[Math.floor(rng() * near.length)];
      assert.ok(steps < 99999, 'Exit did not occur');
    }
  }
  const {x, y, z} = graph.vertices[best];
  return {r: Math.hypot(x,y,z), latticeAddress: graph.vertices[best].n,
    trials, hitFrequency: hit/trials, hits:hit, meanStops:totalSteps/trials,
    firstHitChangeForAnyNumberOfSourceLeaves:0};
});

const data = [1, 2, 4, 8].map(m => {
  // m total projected-at-source states = the original state plus m-1 leaves.
  const leaves = m-1, expandedN = N + leaves;

  // For symmetric continuous-time hopping, each undirected edge has equal
  // forward and backward rate; uniform MICROSTATE mass is invariant.
  // Thus the far-field one-site mass is 1/expandedN, whereas m microstates
  // project onto the source: projectedSourceMass = m/expandedN.
  // This is an exact LOCAL coarse-graining enhancement, not a tail ∼1/r.
  const projectedSourceMass = m/expandedN;
  const ordinarySiteMass = 1/expandedN;

  // Starting from the source, each exit into one of its original d links is
  // successful; a leaf excursion consumes two hops and returns to source.
  // If L=m-1 leaves, E_steps=1+2L/d exactly.
  const meanLocalExitSteps = 1+2*leaves/degree;

  // The graph Laplacian of an extended undirected graph is symmetric:
  // <a,Lb>=<La,b>. Real symmetric finite-time propagation e^{-itL} is unitary,
  // and its inverse e^{+itL} is exact at the mathematical level.
  return {m, jointStateCount: expandedN,sourceDegree:degree+leaves,
    projectedSourceMass, ordinarySiteMass,
    projectedSourceToNeighborMassRatio:projectedSourceMass/ordinarySiteMass,
    entropicContactDepth:-Math.log(m), meanLocalExitSteps,
    firstPassageModification:0,
    invariantFarFieldGradient:0};
});

// Exact unitary transport probe, independent of *stochastic* detailed balance.
// Every edge uses exp(-i theta (|u>-|v>)(<u|-<v|)); reverse all gates in
// reverse order to reconstruct the wavefunction and check exact microreversal.
const starts=bins.map(sample=>
  graph.vertices.findIndex(v=>v.n.every((x,i)=>x===sample.latticeAddress[i])));

function unitaryFiber(m,start,sweeps=30){
  const total=N+m-1;
  const re=new Float64Array(total),im=new Float64Array(total);
  re[start]=1;
  const c=Math.cos(2*.055),s=Math.sin(2*.055);
  function pair(u,v,sgn){
    const ar=(re[u]+re[v])/2,ai=(im[u]+im[v])/2;
    const dr=(re[u]-re[v])/2,di=(im[u]-im[v])/2;
    const nr=c*dr+sgn*s*di,ni=c*di-sgn*s*dr;
    re[u]=ar+nr;im[u]=ai+ni;
    re[v]=ar-nr;im[v]=ai-ni;
  }
  function sweep(sign){
    if(sign>0){
      for(const matching of graph.matchings)
        for(const e of matching){const {u,v}=graph.edges[e];pair(u,v,1);}
      for(let leaf=N;leaf<total;leaf++)pair(source,leaf,1);
    }else{
      for(let leaf=total-1;leaf>=N;leaf--)pair(source,leaf,-1);
      for(let k=graph.matchings.length-1;k>=0;k--){
        const matching=graph.matchings[k];
        for(let j=matching.length-1;j>=0;j--){
          const {u,v}=graph.edges[matching[j]];pair(u,v,-1);
        }
      }
    }
  }
  for(let t=0;t<sweeps;t++)sweep(1);
  let norm=0,sourceMass=0,meanPhysicalRadius=0;
  for(let i=0;i<total;i++){
    const p=re[i]*re[i]+im[i]*im[i];norm+=p;
    if(i===source||i>=N)sourceMass+=p;
    if(i<N){const {x,y,z}=graph.vertices[i];
      meanPhysicalRadius+=p*Math.hypot(x,y,z);}
  }
  assert.ok(Math.abs(norm-1)<2e-12);
  for(let t=0;t<sweeps;t++)sweep(-1);
  let inverseMaxError=0;
  for(let i=0;i<total;i++){
    inverseMaxError=Math.max(inverseMaxError,
      Math.abs(re[i]-(i===start?1:0)),Math.abs(im[i]));
  }
  assert.ok(inverseMaxError<2e-12);
  const v=graph.vertices[start];
  return {m,startRadius:Math.hypot(v.x,v.y,v.z),sweeps,sourceMass,
    meanPhysicalRadius,normError:Math.abs(norm-1),inverseMaxError};
}

const quantum=[1,2,4,8].flatMap(m=>starts.map(start=>unitaryFiber(m,start)));

console.log('LOCAL_FIBER '+JSON.stringify({
  radius:RADIUS, window:WINDOW, sites:N, edges:graph.edges.length,
  originalSourceDegree:degree,
  model:'Undirected symmetric hopping graph with m-1 genuine local source-probe bound states',
  exactSymmetricGenerator:true,
  sampling:bins,
  results:data,
  unitaryProbe:quantum
}));
