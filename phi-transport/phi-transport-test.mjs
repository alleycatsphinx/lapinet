// Run: node phi-transport-test.mjs
// Independent regression checks for graph construction, field constraints,
// gauge covariance, reversible transport and short-time paired controls.
import assert from 'node:assert/strict';
import {buildLattice, PhiTransportLab} from './phi-transport-engine.js';

const expected = [
  [1.6, 265, 744, 780],
  [2.0, 435, 1284, 1440],
  [2.4, 887, 2664, 3120],
  [3.2, 1919, 6456, 8310],
  [4.0, 3981, 13548, 17820]
];

for (const [radius, sites, links, faces] of expected) {
  const graph = buildLattice(radius);
  assert.equal(graph.vertices.length, sites);
  assert.equal(graph.edges.length, links);
  assert.equal(graph.faces.length, faces);
  assert.equal(graph.matchings.flat().length, links);
  const lab = new PhiTransportLab(radius);
  assert.ok(lab.gaussError(lab.coupled) < 1e-9);
  for (let k=0;k<30;k++) lab.step(1);
  const d = lab.diagnostics();
  assert.ok(d.gauss < 1e-9 && d.norms < 1e-9);
  assert.ok(Math.abs(d.energyDrift) < .002);
  assert.ok(d.pairShift < 0, 'Reference short-time response should reduce free spreading');
  const audit = lab.audit(12);
  assert.ok(audit.maximum < 1e-10);
  console.log(`R=${radius} · ${sites} sites · Δr_rms=${d.pairShift.toFixed(7)} · G=${d.gauss.toExponential(2)} · reverse=${audit.maximum.toExponential(2)}`);
}

const labA = new PhiTransportLab(2.4);
const labB = new PhiTransportLab(2.4);
const chi = labA.graph.vertices.map((_,i) => .8*Math.sin(i*.37));
for(let i=0;i<chi.length;i++){
  const c=Math.cos(chi[i]),s=Math.sin(chi[i]);
  for(const [re,im,q] of [[labB.coupled.pr,labB.coupled.pi,1],[labB.coupled.er,labB.coupled.ei,-1]]){
    const a=re[i],b=im[i];
    re[i]=c*a-q*s*b;im[i]=q*s*a+c*b;
  }
}
for(let k=0;k<labB.graph.edges.length;k++){
  const {u,v}=labB.graph.edges[k];
  labB.coupled.A[k]+=chi[u]-chi[v];
}
const E0=labA.energy(labA.coupled,true).total;
assert.ok(Math.abs(E0-labB.energy(labB.coupled,true).total)<1e-11);
for(let k=0;k<14;k++){
  labA.stepOne(labA.coupled,labA.dt,true);
  labB.stepOne(labB.coupled,labB.dt,true);
}
let phaseError=0,fluxError=0;
for(let i=0;i<chi.length;i++){
  const c=Math.cos(chi[i]),s=Math.sin(chi[i]);
  for(const [ar,ai,br,bi,q] of [
    [labA.coupled.pr,labA.coupled.pi,labB.coupled.pr,labB.coupled.pi,1],
    [labA.coupled.er,labA.coupled.ei,labB.coupled.er,labB.coupled.ei,-1]]){
    const xr=c*ar[i]-q*s*ai[i],xi=q*s*ar[i]+c*ai[i];
    phaseError=Math.max(phaseError,Math.abs(xr-br[i]),Math.abs(xi-bi[i]));
  }
}
for(let k=0;k<labB.graph.edges.length;k++){
  const {u,v}=labB.graph.edges[k];
  phaseError=Math.max(phaseError,Math.abs(labB.coupled.A[k]-labA.coupled.A[k]-(chi[u]-chi[v])));
  fluxError=Math.max(fluxError,Math.abs(labB.coupled.E[k]-labA.coupled.E[k]));
}
assert.ok(phaseError<1e-10&&fluxError<1e-10);
console.log(`Gauge-covariance test · wave/link error=${phaseError.toExponential(2)} · electric error=${fluxError.toExponential(2)}`);
console.log('All reversible φ-transport tests passed.');
