// Fixed-physical-duration refinement experiment for the φ transport reference.
// Run: node phi-transport-convergence.mjs
// Physical radius, initial packet centers, sigma, and mass ratio stay fixed.
// The numerical integration count varies with lattice spacing; reported
// samples always land at exactly the same model duration.
import {PhiTransportLab, solveMinimumFlux} from './phi-transport-engine.js';

const radii = [1.6, 2, 2.4, 3.2, 4];
const targets = [0.2, 0.4, 0.6, 0.8];
const format = (x, n=6) => x.toFixed(n);

function exactPairMean(graph, scale, state) {
  const N=graph.vertices.length;
  const xyz=new Float64Array(3*N), p=new Float64Array(N), e=new Float64Array(N);
  for(let i=0;i<N;i++) {
    const v=graph.vertices[i], j=3*i;
    xyz[j]=v.x*scale; xyz[j+1]=v.y*scale; xyz[j+2]=v.z*scale;
    p[i]=state.pr[i]*state.pr[i]+state.pi[i]*state.pi[i];
    e[i]=state.er[i]*state.er[i]+state.ei[i]*state.ei[i];
  }
  let expectation=0;
  for(let i=0;i<N;i++){
    if(p[i]<1e-15)continue;
    const j=3*i, x=xyz[j],y=xyz[j+1],z=xyz[j+2];
    let conditional=0;
    for(let k=0;k<N;k++){
      if(e[k]<1e-15)continue;
      const l=3*k, dx=x-xyz[l],dy=y-xyz[l+1],dz=z-xyz[l+2];
      conditional+=e[k]*Math.sqrt(dx*dx+dy*dy+dz*dz);
    }
    expectation+=p[i]*conditional;
  }
  return expectation;
}

function measure(lab, withPairMean=false) {
  const d=lab.diagnostics();
  const c=d.coupledObservables, f=d.freeObservables;
  const yc=c.centerP[1]-c.centerE[1];
  const yf=f.centerP[1]-f.centerE[1];
  const widthC=Math.sqrt(Math.max(0,c.rms**2 - c.centerP.reduce((sum,x,i)=>sum+(x-c.centerE[i])**2,0)));
  const widthF=Math.sqrt(Math.max(0,f.rms**2 - f.centerP.reduce((sum,x,i)=>sum+(x-f.centerE[i])**2,0)));
  const out={shiftRms:d.pairShift, centerShiftY:yc-yf,
    widthShift:widthC-widthF, gauss:d.gauss, norms:d.norms,
    energyDrift:d.energyDrift};
  if(withPairMean){
    out.meanCoupled=exactPairMean(lab.graph,lab.scale,lab.coupled);
    out.meanFree=exactPairMean(lab.graph,lab.scale,lab.free);
    out.meanShift=out.meanCoupled-out.meanFree;
  }
  return out;
}

function advanceTo(lab, time, currentTime, dtCap=lab.dt) {
  while (currentTime < time - 1e-12) {
    const step=Math.min(dtCap,time-currentTime);
    lab.stepOne(lab.coupled,step,true);
    lab.stepOne(lab.free,step,false);
    currentTime+=step;
  }
  return currentTime;
}

function trial(radius, {stepFactor=1, massRatio=25, lightSpeed=1, sigma=0.6}={}) {
  const lab=new PhiTransportLab(radius,{massRatio,lightSpeed,sigma});
  const samples=[];
  let time=0;
  for(const target of targets){
    time=advanceTo(lab,target,time,lab.dt*stepFactor);
    samples.push({time:target,...measure(lab,target===0.6)});
  }
  return {radius, sites:lab.graph.vertices.length, scale:lab.scale,
    dtCap:lab.dt*stepFactor, massRatio, lightSpeed, sigma, samples};
}

const results=radii.map(radius=>trial(radius));
console.log('Fixed τ, fixed physical radius 3.2 Bohr, σ=.6 Bohr, mass ratio 25:1');
console.log('R    sites  a     τ    ΔRMS       Δ⟨r⟩      ΔcentY     Δwidth     |ΔH/H₀|    max|G|');
for(const row of results){
  for(const point of row.samples){
    console.log(`${row.radius.toFixed(1).padStart(3)} ${String(row.sites).padStart(6)} ${format(row.scale,3)} ${format(point.time,1)} ${format(point.shiftRms,6).padStart(10)} ${point.meanShift===undefined?'         —':format(point.meanShift,6).padStart(10)} ${format(point.centerShiftY,6).padStart(10)} ${format(point.widthShift,6).padStart(10)} ${point.energyDrift.toExponential(2).padStart(10)} ${point.gauss.toExponential(2).padStart(9)}`);
  }
}

console.log('\nTimestep-halving controls at τ=.6:');
for(const radius of [2.4,3.2,4]){
  const base=results.find(r=>r.radius===radius).samples[2];
  const half=trial(radius,{stepFactor:.5}).samples[2];
  console.log(`R=${radius}: RMS difference ${Math.abs(base.shiftRms-half.shiftRms).toExponential(3)}, mean-distance difference ${Math.abs(base.meanShift-half.meanShift).toExponential(3)}, drift ${base.energyDrift.toExponential(3)}→${half.energyDrift.toExponential(3)}`);
}

console.log('\nMass ratio / magnetic-speed controls at τ=.6:');
for(const options of [{massRatio:1836},{lightSpeed:0},{lightSpeed:3}]){
  for(const radius of [2.4,4]) {
    const row=trial(radius,options).samples[2];
    console.log(`R=${radius} ${JSON.stringify(options)}: ΔRMS=${format(row.shiftRms)}, Δ⟨r⟩=${format(row.meanShift)}, drift=${row.energyDrift.toExponential(2)}`);
  }
}

function pairTrial(radius, separation, direction=[0,1,0], symmetric=true, sigma=.6, until=.6) {
  const centerP=direction.map(x=>x*(symmetric?separation/2:0));
  const centerE=direction.map(x=>x*(symmetric?-separation/2:-separation));
  const lab=new PhiTransportLab(radius,{sigma,protonCenter:centerP,electronCenter:centerE});
  advanceTo(lab,until,0);
  const measured=measure(lab,true);
  const c=lab.observables(lab.coupled),f=lab.observables(lab.free);
  const delta=direction.reduce((sum,v,k)=>sum+v*(c.centerP[k]-c.centerE[k]-f.centerP[k]+f.centerE[k]),0);
  const deltaP=direction.reduce((sum,v,k)=>sum+v*(c.centerP[k]-f.centerP[k]),0);
  const deltaE=direction.reduce((sum,v,k)=>sum+v*(c.centerE[k]-f.centerE[k]),0);
  return {...measured,shiftCenter:delta,deltaP,deltaE};
}

console.log('\nBoundary placement control (separation=2.016 Bohr, τ=.6):');
for(const radius of [2.4,3.2,4]){
  for(const symmetric of [false,true]){
    const p=pairTrial(radius,2.016,[0,1,0],symmetric);
    console.log(`R=${radius} ${symmetric?'centered':'one at origin'}: Δ⟨r⟩=${format(p.meanShift)}, Δcenter=${format(p.shiftCenter)}, ΔP=${format(p.deltaP)}, ΔE=${format(p.deltaE)}, Δwidth=${format(p.widthShift)}`);
  }
}

console.log('\nInitial separation response (symmetrically centered, τ=.6):');
console.log('R   d0    Δ⟨r⟩     Δcenter     d₀² |Δcenter|');
for(const radius of [2.4,3.2,4]){
  for(const d of [1.2,1.6,2,2.4]){
    const p=pairTrial(radius,d);
    console.log(`${radius.toFixed(1)} ${d.toFixed(1)} ${format(p.meanShift).padStart(10)} ${format(p.shiftCenter).padStart(10)} ${format(d*d*Math.abs(p.shiftCenter)).padStart(11)}`);
  }
}

console.log('\nOrientation response (d0=2 Bohr, centered, τ=.6):');
const sqrt2=Math.sqrt(2),sqrt3=Math.sqrt(3);
const dirs=[['x',[1,0,0]],['y',[0,1,0]],['z',[0,0,1]],['xy',[1/sqrt2,1/sqrt2,0]],['xyz',[1/sqrt3,1/sqrt3,1/sqrt3]]];
for(const radius of [2.4,3.2,4]){
  for(const [name,dir] of dirs){
    const p=pairTrial(radius,2,dir);
    console.log(`R=${radius} direction=${name.padEnd(3)} Δ⟨r⟩=${format(p.meanShift)} Δcenter=${format(p.shiftCenter)}`);
  }
}

// Because each species has total charge 1, its individually sourced field
// requires a compensating uniform background on the closed finite graph.
// The two backgrounds cancel when the + and - fields are combined.
function fieldEnergySplit(lab){
  const N=lab.graph.vertices.length,M=lab.graph.edges.length;
  const p=new Float64Array(N),e=new Float64Array(N);
  for(let i=0;i<N;i++){
    p[i]=lab.coupled.pr[i]**2+lab.coupled.pi[i]**2-1/N;
    e[i]=lab.coupled.er[i]**2+lab.coupled.ei[i]**2-1/N;
  }
  const ep=solveMinimumFlux(lab.graph,p).E,ee=solveMinimumFlux(lab.graph,e).E;
  let pp=0,ee2=0,pe=0;
  for(let k=0;k<M;k++){
    pp+=ep[k]**2;ee2+=ee[k]**2;pe+=ep[k]*ee[k];
  }
  return {selfP:lab.alpha*pp/2,selfE:lab.alpha*ee2/2,cross:-lab.alpha*pe,
    whole:lab.energy(lab.coupled,true).electric};
}
console.log('\nElectrostatic energy decomposition (symmetric pair):');
console.log('R   d0     UselfP     UselfE     Ucross      Utotal    check');
for(const radius of [2.4,4]){
  for(const d of [.8,1.2,1.6,2,2.4,2.8]){
    const lab=new PhiTransportLab(radius,{protonCenter:[0,d/2,0],electronCenter:[0,-d/2,0]});
    const en=fieldEnergySplit(lab);
    console.log(`${radius.toFixed(1)} ${d.toFixed(1)} ${format(en.selfP).padStart(10)} ${format(en.selfE).padStart(10)} ${format(en.cross).padStart(10)} ${format(en.whole).padStart(10)} ${(en.selfP+en.selfE+en.cross-en.whole).toExponential(1).padStart(9)}`);
  }
}
