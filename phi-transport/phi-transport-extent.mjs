// Finite-volume electrostatic control. Run: node --expose-gc phi-transport-extent.mjs
// Holding physical link scale a=.8 fixed, expand the physical ball and
// compare energy-vs-separation to the 3D 1/r Coulomb expectation.
import {PhiTransportLab, solveMinimumFlux} from './phi-transport-engine.js';
import assert from 'node:assert/strict';

function parts(lab){
  const N=lab.graph.vertices.length,M=lab.graph.edges.length;
  const p=new Float64Array(N),e=new Float64Array(N);
  for(let i=0;i<N;i++){
    p[i]=lab.coupled.pr[i]**2-1/N;
    e[i]=lab.coupled.er[i]**2-1/N;
  }
  const ep=solveMinimumFlux(lab.graph,p).E,ee=solveMinimumFlux(lab.graph,e).E;
  let self=0,cross=0;
  for(let k=0;k<M;k++){
    self+=ep[k]**2+ee[k]**2;
    cross+=ep[k]*ee[k];
  }
  return {self:lab.alpha*self/2,cross:-lab.alpha*cross,
    total:lab.energy(lab.coupled,true).electric};
}

// The initial amplitudes are Gaussians with density standard deviation σ=.6.
// Their continuum Coulomb cross-energy has shape −erf(d/(2σ))/d.
function erfIntegral(x) {
  const subdivisions=512,h=x/subdivisions;
  let sum=1+Math.exp(-x*x);
  for(let i=1;i<subdivisions;i++)sum+=(i%2?4:2)*Math.exp(-((i*h)**2));
  return 2/Math.sqrt(Math.PI)*h*sum/3;
}
const gaussianCoulomb=d=>-erfIntegral(d/(2*.6))/d;

const ds=[.8,1.2,1.6,2,2.4,2.8];
for(const R of [4,6,8]){
  const measurements=[];
  for(const d of ds){
    const lab=new PhiTransportLab(R,{physicalRadius:.8*R,
      protonCenter:[0,d/2,0],electronCenter:[0,-d/2,0]});
    const energy=parts(lab);
    assert.ok(Math.abs(energy.self+energy.cross-energy.total)<1e-9,
      'Individually sourced fields must reconstruct the neutral total');
    measurements.push({d,...energy});
    console.log(`R=${R}, L=${lab.physicalRadius.toFixed(1)}, N=${lab.graph.vertices.length}, d=${d.toFixed(1)}, Uself=${energy.self.toFixed(6)}, Ucross=${energy.cross.toFixed(6)}, Utotal=${energy.total.toFixed(6)}`);
    globalThis.gc?.();
  }
  console.log(`R=${R} finite-difference energy slopes, compare d² dU/dd constant for Coulomb:`);
  const measuredSlopes=[],targetSlopes=[];
  for(let j=1;j<measurements.length;j++){
    const a=measurements[j-1],b=measurements[j],dMid=(a.d+b.d)/2, dd=b.d-a.d;
    console.log(`d≈${dMid.toFixed(1)}: whole=${((b.total-a.total)/dd).toFixed(5)} ×d²=${(dMid*dMid*(b.total-a.total)/dd).toFixed(5)}, cross=${((b.cross-a.cross)/dd).toFixed(5)} ×d²=${(dMid*dMid*(b.cross-a.cross)/dd).toFixed(5)}`);
    measuredSlopes.push((b.cross-a.cross)/dd);
    targetSlopes.push((gaussianCoulomb(b.d)-gaussianCoulomb(a.d))/dd);
  }
  const strength=measuredSlopes.reduce((sum,y,i)=>sum+y*targetSlopes[i],0)/targetSlopes.reduce((sum,t)=>sum+t*t,0);
  const rms=Math.sqrt(measuredSlopes.reduce((sum,y,i)=>sum+(y-strength*targetSlopes[i])**2,0)/measuredSlopes.length);
  const rel=rms/(measuredSlopes.reduce((a,b)=>a+b,0)/measuredSlopes.length);
  console.log(`R=${R}: Gaussian-softened Coulomb fit strength=${strength.toFixed(5)}, relative slope RMS=${(100*rel).toFixed(2)}%`);
  assert.ok(rel<({4:.05,6:.03,8:.02})[R], 'Static cross-energy shape lost its reference fit');
}

console.log('\nDynamic displacement at τ=.3, with the same a=.8 Bohr and σ=.6 Bohr:');
for(const R of [4,6,8]){
  for(const d of [1.2,2,2.8]){
    const lab=new PhiTransportLab(R,{physicalRadius:.8*R,
      protonCenter:[0,d/2,0],electronCenter:[0,-d/2,0]});
    let t=0;
    while(t<.3-1e-12){
      const step=Math.min(lab.dt,.3-t);
      lab.stepOne(lab.coupled,step,true);
      lab.stepOne(lab.free,step,false);
      t+=step;
    }
    const c=lab.observables(lab.coupled),f=lab.observables(lab.free);
    const cy=(c.centerP[1]-c.centerE[1])-(f.centerP[1]-f.centerE[1]);
    const p=lab.diagnostics();
    assert.ok(p.gauss<1e-9&&Math.abs(p.energyDrift)<.001,'Dynamic constraint or energy test failed');
    console.log(`R=${R}, d=${d.toFixed(1)}, Δcenter=${cy.toFixed(6)}, d²|Δcenter|=${(d*d*Math.abs(cy)).toFixed(6)}, ΔRMS=${p.pairShift.toFixed(6)}, maxGauss=${p.gauss.toExponential(1)}, ΔH=${p.energyDrift.toExponential(1)}`);
    globalThis.gc?.();
  }
}
