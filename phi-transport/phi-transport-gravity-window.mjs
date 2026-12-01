// Independent reference: effective-dimensional Green function and a reversible
// local-defect null test for the Z6 -> R3 golden-ratio cut/project lattice.
//
// Run: node phi-transport-gravity-window.mjs
//
// This is an exploration of kinematics, NOT a derivation of gravitational
// coupling: the Poisson source delta_origin is inserted explicitly.
import assert from 'node:assert/strict';
import {buildLattice} from './phi-transport-engine.js';

function topology(graph){
  const n=graph.vertices.length, starts=new Int32Array(n+1);
  for(const {u,v} of graph.edges){starts[u+1]++;starts[v+1]++;}
  for(let u=1;u<=n;u++)starts[u]+=starts[u-1];
  const near=new Int32Array(2*graph.edges.length), next=starts.slice();
  for(const {u,v} of graph.edges){near[next[u]++]=v;near[next[v]++]=u;}
  const seen=new Uint8Array(n);
  let connected=0,largest=0;
  for(let u=0;u<n;u++)if(!seen[u]){
    connected++;const queue=[u];seen[u]=1;
    for(let head=0;head<queue.length;head++){
      const a=queue[head];
      for(let k=starts[a];k<starts[a+1];k++){
        const b=near[k];if(!seen[b]){seen[b]=1;queue.push(b);}
      }
    }
    largest=Math.max(largest,queue.length);
  }
  return {starts,near,connected,largest};
}
const dot=(a,b)=>{let sum=0;for(let i=0;i<a.length;i++)sum+=a[i]*b[i];return sum;};

function dirichletSource(graph,topo,boundaryWidth=1.0){
  const n=graph.vertices.length;
  const radius=graph.radius-boundaryWidth;
  const loc=new Int32Array(n).fill(-1), indices=[];
  const rs=new Float64Array(n);
  for(let u=0;u<n;u++){
    const v=graph.vertices[u];rs[u]=Math.hypot(v.x,v.y,v.z);
    if(rs[u]<radius){loc[u]=indices.length;indices.push(u);}
  }
  assert.ok(loc[graph.origin]>=0);
  const N=indices.length,diag=new Float64Array(N);
  for(let i=0;i<N;i++)diag[i]=graph.vertices[indices[i]].degree;
  const x=new Float64Array(N),b=new Float64Array(N);b[loc[graph.origin]]=1;
  const r=b.slice(),z=new Float64Array(N),p=new Float64Array(N),Ap=new Float64Array(N);
  const {starts,near}=topo;
  function mul(v,out){
    for(let i=0;i<N;i++){
      const u=indices[i];let y=diag[i]*v[i];
      for(let k=starts[u];k<starts[u+1];k++){
        const j=loc[near[k]];if(j>=0)y-=v[j];
      }
      out[i]=y;
    }
  }
  for(let i=0;i<N;i++){z[i]=r[i]/diag[i];p[i]=z[i];}
  let rz=dot(r,z),iter=0,error=1;
  for(;iter<10000;iter++){
    mul(p,Ap);const divisor=dot(p,Ap);
    if(!(divisor>0))throw Error('Positive definiteness lost');
    const alpha=rz/divisor;
    let r2=0,rzNext=0;
    for(let i=0;i<N;i++){
      x[i]+=alpha*p[i];r[i]-=alpha*Ap[i];
      z[i]=r[i]/diag[i];r2+=r[i]*r[i];rzNext+=r[i]*z[i];
    }
    error=Math.sqrt(r2);if(error<3e-11)break;
    const beta=rzNext/rz;
    for(let i=0;i<N;i++)p[i]=z[i]+beta*p[i];
    rz=rzNext;
  }
  assert.ok(error<2e-10, `CG failed: ${error}`);
  const values=new Float64Array(n);
  for(let i=0;i<N;i++)values[indices[i]]=x[i];
  const bins=[];
  for(let lo=1.5;lo<radius-.35;lo+=.5){
    let count=0,sumr=0,sum=0,sum2=0;
    for(let i=0;i<N;i++){
      const u=indices[i],rr=rs[u];if(rr<lo||rr>=lo+.5)continue;
      const val=x[i];count++;sumr+=rr;sum+=val;sum2+=val*val;
    }
    if(count>10){
      const mean=sum/count;
      bins.push({r:sumr/count,n:count,mean,std:Math.sqrt(Math.max(0,sum2/count-mean*mean))});
    }
  }
  function fitExponent(power){
    const sample=bins.filter(b=>b.r>=1.7&&b.r<=radius-.65);
    let s=0,sx=0,sy=0,sxx=0,sxy=0;
    for(const b of sample){
      const w=b.n,X=b.r**(-power);
      s+=w;sx+=w*X;sy+=w*b.mean;sxx+=w*X*X;sxy+=w*X*b.mean;
    }
    const a=(s*sxy-sx*sy)/(s*sxx-sx*sx),c=(sy-a*sx)/s;
    let rss=0;
    for(const b of sample)rss+=b.n*(b.mean-a/b.r**power-c)**2;
    return {power,amplitude:a,offset:c,rms:Math.sqrt(rss/s),bins:sample.length};
  }
  return {radius:graph.radius,window:graph.window,sites:n,edges:graph.edges.length,
    interior:N,iterations:iter+1,residual:error,originG:values[graph.origin],
    bins,fit1:fitExponent(1),fit4:fitExponent(4)};
}

// First-arrival compatibility control, NOT a dynamical force:
// h(u)=P_u(hit the source before the outer boundary)=G(u)/G(source).
// Award m terminal hidden labels when hit, versus one if no hit.
// The normalized history partition is Z_m=1+(m-1)h and U_m=-log Z_m.
// For m>1, the conditional -dU/dr points inward.  This follows from
// first-passage statistics of ANY suitable 3D random walk, not just phi.
function firstEncounterControl(result,multiplicity=2){
  assert.ok(Number.isInteger(multiplicity)&&multiplicity>=1);
  const bins=result.bins.map(b=>{
    const h=b.mean/result.originG;
    assert.ok(h>=0&&h<=1+1e-10);
    return {r:b.r,probability:h,
      effectiveU:-Math.log1p((multiplicity-1)*h)};
  });
  const local=[];
  for(let i=0;i<bins.length-1;i++){
    const a=bins[i],b=bins[i+1];
    const r=(a.r+b.r)/2;
    const inwardGradient=(b.effectiveU-a.effectiveU)/(b.r-a.r);
    local.push({r,inwardGradient,scaledR2:inwardGradient*r*r});
  }
  const sample=local.filter(x=>x.r>=2.5&&x.r<=5.3);
  const meanScale=sample.reduce((s,x)=>s+x.scaledR2,0)/sample.length;
  const spread=Math.sqrt(sample.reduce((s,x)=>s+(x.scaledR2-meanScale)**2,0)/sample.length);
  return {multiplicity,sourceHitCoefficient:result.fit1.amplitude/result.originG,
    meanScaledGradient:meanScale,relativeScatter:meanScale?spread/meanScale:0,
    bins,local};
}

// Energy-velocity/force-constant audit on the SAME projected 3D graph.
// For a unit-inertia-per-vertex scalar-wave control H=(||p||²+u.T L u)/2,
// long-wave homogenization gives inertia density n=N/V, stiffness
// kappa≈E_edges/(6V) (edge length²=1/2), and speed²≈kappa/n.
// The static unit-source Green kernel then has A≈1/(4 pi kappa).
// Hence 4 pi n c_wave² A≈1 is a predicted, TESTABLE normalization;
// it is a generic common-operator identity, not Newton's G or a speed c.
function energyVelocityAudit(result,graph){
  const R=result.radius,volume=4*Math.PI*R**3/3;
  const n=result.sites/volume,A=result.fit1.amplitude;
  // Independent directional stiffness tensor from ACTUAL projected edge
  // displacements, rather than assuming isotropy in the c² estimate.
  const tensor=Array.from({length:3},()=>[0,0,0]);
  for(const {u,v} of graph.edges){
    const a=graph.vertices[u],b=graph.vertices[v];
    const delta=[a.x-b.x,a.y-b.y,a.z-b.z];
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)tensor[i][j]+=delta[i]*delta[j]/graph.vertices.length;
  }
  const tensorMean=(tensor[0][0]+tensor[1][1]+tensor[2][2])/3;
  const c2=tensorMean,kappa=n*c2;
  const axisAnisotropy=Math.max(...[0,1,2].map(i=>Math.abs(tensor[i][i]/tensorMean-1)));
  const offDiagonalRatio=Math.max(Math.abs(tensor[0][1]),Math.abs(tensor[0][2]),
    Math.abs(tensor[1][2]))/tensorMean;
  if(result.window!=='cubic-null')
    assert.ok(Math.abs(kappa-result.edges/(6*volume))<1e-10);
  const samples=[];
  for(let i=0;i+1<result.bins.length;i++){
    const a=result.bins[i],b=result.bins[i+1];
    const r=(a.r+b.r)/2;
    if(r<2.5||r>5.3)continue;
    const dG=(b.mean-a.mean)/(b.r-a.r);
    samples.push({r,minusR2DG:-r*r*dG});
  }
  const mean=samples.reduce((s,v)=>s+v.minusR2DG,0)/samples.length;
  const std=Math.sqrt(samples.reduce((s,v)=>s+(v.minusR2DG-mean)**2,0)/samples.length);
  const waveGreenNorm=4*Math.PI*n*c2*A;
  assert.ok(samples.length>=3&&A>0&&mean>0);
  assert.ok(Math.abs(waveGreenNorm-1)<.1,
    'Homogenization normalization exceeds 10% tolerance');
  return {window:result.window,spatialRadius:R,sites:result.sites,edges:result.edges,
    volume,vertexInertiaDensity:n,gradientStiffnessDensity:kappa,
    inferredWaveSpeedSquared:c2,inferredWaveSpeed:Math.sqrt(c2),
    unitSourceGreenFitAmplitude:A,
    normalizedWaveGreenProduct:waveGreenNorm,
    directionalWaveSpeedSquaredTensor:tensor,
    maxDirectionalSpeedSquaredAnisotropy:axisAnisotropy,
    maxOffDiagonalSpeedSquaredRatio:offDiagonalRatio,
    radialSourceForceCoefficientMean:mean,
    radialSourceForceCoefficientScatter:std/mean,
    radialSamples:samples,
    // q=+alpha*m is a chosen energy-to-charge map, alpha=1 here.
    // U_cross=+q_s q_p G implies same-sign force is outward, so the
    // Newtonian inward-sign convention G_eff=-r² a_r/m_source is negative.
    samePositiveEnergyChargeNewtonSign:-mean,
    oppositeChargeNewtonSign:mean,
    assumption:'Unit vertex inertia, unit wave operator clock and q=+m. Results are dimensionless; no SI length, clock, rest-energy or universal matter coupling has been derived.',
  };
}

// Conditional causal-clock candidate, *not* a derived Einstein equation:
// suppose a positive persistent source occupies fraction eta*h(r) of a shared
// visible/hidden squared-speed budget, with h(r)=G(r)/G(origin).
// c_visible²=c0²(1-eta*h), c_hidden²=c0² eta*h.  If this same budget
// actually sets the weak-field g00 clock, Phi=-c0² eta*h/2 and test-body
// a_r=-(dPhi/dr)=+c0² eta*h'(r)/2, inward since G decreases with r.
// The crucial unproved step is source energy -> nonlocal metric h, NOT the
// positive sum-of-squares norm, which is imposed as a hypothesis here.
function conditionalClockGravity(result,velocityAudit,eta=.2){
  assert.ok(eta>=0&&eta<1&&result.originG>0);
  const c02=velocityAudit.inferredWaveSpeedSquared,G0=result.originG;
  const radial=[];
  for(let i=0;i+1<result.bins.length;i++){
    const a=result.bins[i],b=result.bins[i+1],r=(a.r+b.r)/2;
    if(r<2.5||r>5.3)continue;
    const hA=a.mean/G0,hB=b.mean/G0;
    const hMid=(hA+hB)/2,dHdr=(hB-hA)/(b.r-a.r);
    const cVisible2=c02*(1-eta*hMid),cHidden2=c02*eta*hMid;
    const aRadial=c02*eta*dHdr/2;
    assert.ok(cVisible2>0&&cHidden2>=0&&aRadial<0);
    assert.ok(Math.abs(cVisible2+cHidden2-c02)<1e-12);
    radial.push({r,visibleSpeed:Math.sqrt(cVisible2),
      hiddenSpeedSquared:cHidden2,radialAcceleration:aRadial,
      newtonLikeGamma:-r*r*aRadial});
  }
  const gamma=radial.reduce((sum,v)=>sum+v.newtonLikeGamma,0)/radial.length;
  const scatter=Math.sqrt(radial.reduce((sum,v)=>sum+(v.newtonLikeGamma-gamma)**2,0)/radial.length)/gamma;
  return {window:result.window,etaChosen:eta,sourceMassChosen:1,
    sourceGreenAtOrigin:G0,clockSpeedSquaredWithoutSource:c02,
    radial,meanInwardGamma:gamma,perUnitEtaGamma:gamma/eta,
    relativeScatter:scatter,
    noHiddenEnergyEtaZeroGamma:0,
    localizedOnlyEnergyGammaBeyondItsSupport:0,
    weakMetricRule:'g00=-c0²(1-eta*G/G0) and a_r=+c0² eta (d/dr)(G/G0)/2; CONDITIONAL metric ansatz',
    limitation:'The source->nonlocal hidden-speed fraction, its eta/mass normalization, and the joint reversible source dynamics are not derived. A compact local deposit gives zero long-range response; a Poisson G profile is an inserted mediator constraint. This does not derive G or an equivalence principle.'};
}

// A separate, reversible-as-a-boundary-value-problem optical-ray control:
// Fermat metric n(r)=1/sqrt(1-eta*h(r)), h≈A/(G0 r) in the fitted radial
// region. Parametrize the path by increasing x, solve its ray Euler-Lagrange
// equation for y(x), and integrate the same equation back from the endpoint.
// This only tests optical bending under the ASSUMED clock profile. It is not
// autonomous rest-mass acceleration or an invertible source+probe field model.
function opticalRayControl(result,eta=.2,impact=3,xBound=5,steps=1000){
  const coeff=result.fit1.amplitude/result.originG;
  const acceleration=(x,y,slope)=>{
    const r=Math.hypot(x,y),h=coeff/r,dhdr=-coeff/(r*r);
    const dLogIndex=eta*dhdr/(2*(1-eta*h));
    return (1+slope*slope)*dLogIndex*(y-slope*x)/r;
  };
  const deriv=(x,state)=>[state[1],acceleration(x,state[0],state[1])];
  function rk4(x,state,h){
    const k1=deriv(x,state);
    const k2=deriv(x+h/2,state.map((v,i)=>v+h*k1[i]/2));
    const k3=deriv(x+h/2,state.map((v,i)=>v+h*k2[i]/2));
    const k4=deriv(x+h,state.map((v,i)=>v+h*k3[i]));
    return state.map((v,i)=>v+h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6);
  }
  const dx=2*xBound/steps;
  let state=[impact,0];
  for(let k=0;k<steps;k++)state=rk4(-xBound+k*dx,state,dx);
  const endpoint=state.slice();
  for(let k=steps-1;k>=0;k--)state=rk4(-xBound+(k+1)*dx,state,-dx);
  const rewind=Math.max(Math.abs(state[0]-impact),Math.abs(state[1]));
  assert.ok(rewind<1e-9);
  return {window:result.window,etaChosen:eta,impactParameter:impact,
    xStart:-xBound,xEnd:xBound,endpointY:endpoint[0],
    outgoingSlope:endpoint[1],outgoingAngleDegrees:Math.atan(endpoint[1])*180/Math.PI,
    backwardsIntegrationError:rewind,
    zeroEtaAndCompactLocalSourceAtThisImpactAngleDegrees:0,
    assumption:'Ray Fermat profile h=A/(G0 r) is an imposed weak-field fit from a stationary Poisson source; the time-reversed ray alone is not a reversible joint source/probe evolution.'};
}

// A local transport perturbation, with no source/sink/field, cannot bias the
// uniform distribution: each edge gate preserves the symmetric pair state.
// The gate is an exact unitary e^{-i theta [[1,-1],[-1,1]]}, hence reversible.
function unitaryNullTest(graph){
  const N=graph.vertices.length;
  const re=new Float64Array(N).fill(1/Math.sqrt(N));
  const im=new Float64Array(N),r0=re.slice(),i0=im.slice();
  const weights=new Float64Array(graph.edges.length);
  for(let k=0;k<graph.edges.length;k++){
    const {u,v}=graph.edges[k],a=graph.vertices[u],b=graph.vertices[v];
    const x=(a.x+b.x)/2,y=(a.y+b.y)/2,z=(a.z+b.z)/2;
    weights[k]=Math.hypot(x,y,z)<1.2?0.25:1; // imposed local defect
  }
  function gate(group,sign){
    for(const k of graph.matchings[group]){
      const {u,v}=graph.edges[k],theta=.04*weights[k]*sign;
      const c=Math.cos(2*theta),s=Math.sin(2*theta);
      const ar=(re[u]+re[v])/2,ai=(im[u]+im[v])/2;
      const dr=(re[u]-re[v])/2,di=(im[u]-im[v])/2;
      const nr=c*dr+s*di,ni=c*di-s*dr;
      re[u]=ar+nr;im[u]=ai+ni;
      re[v]=ar-nr;im[v]=ai-ni;
    }
  }
  function sweep(sign){
    if(sign>0){for(let m=0;m<12;m++)gate(m,sign);}
    else{for(let m=11;m>=0;m--)gate(m,sign);}
  }
  for(let j=0;j<20;j++)sweep(1);
  let stationarity=0;
  for(let i=0;i<N;i++)stationarity=Math.max(stationarity,Math.abs(re[i]-r0[i]),Math.abs(im[i]-i0[i]));
  for(let j=0;j<20;j++)sweep(-1);
  let reversibility=0;
  for(let i=0;i<N;i++)reversibility=Math.max(reversibility,Math.abs(re[i]-r0[i]),Math.abs(im[i]-i0[i]));
  assert.ok(stationarity<2e-12&&reversibility<2e-12);
  return {modifiedEdges:weights.reduce((s,w)=>s+(w!==1),0),stationarity,reversibility};
}

// Negative geometry control: the SAME energy/velocity audit on an ordinary
// isotropic cubic lattice. If its normalization also approaches unity, the
// result is generic graph homogenization, not an E8/phi gravity constant.
function cubicNullGraph(radius=8){
  const vertices=[],lookup=new Map();
  const key=(x,y,z)=>`${x},${y},${z}`;
  for(let x=-radius;x<=radius;x++)for(let y=-radius;y<=radius;y++)
    for(let z=-radius;z<=radius;z++)if(x*x+y*y+z*z<=radius*radius){
      lookup.set(key(x,y,z),vertices.length);
      vertices.push({x,y,z,degree:0});
    }
  const edges=[];
  for(let u=0;u<vertices.length;u++){
    const v=vertices[u];
    for(const [dx,dy,dz] of [[1,0,0],[0,1,0],[0,0,1]]){
      const target=lookup.get(key(v.x+dx,v.y+dy,v.z+dz));
      if(target===undefined)continue;
      edges.push({u,v:target});v.degree++;vertices[target].degree++;
    }
  }
  return {vertices,edges,origin:lookup.get(key(0,0,0)),radius,window:'cubic-null'};
}

const runs=[];
for(const window of [1.25,1.5,1.75]){
  for(const radius of [4,6,8]){
    const graph=buildLattice(radius,window),topo=topology(graph);
    assert.equal(topo.connected,1);
    const result=dirichletSource(graph,topo);
    runs.push(result);
    console.log(JSON.stringify({...result,bins:undefined,
      density:graph.vertices.length/radius**3,components:topo.connected}));
    if(radius===8&&window===1.5)console.log('RADIAL_BINS '+JSON.stringify(result.bins));
    if(radius===8){
      const velocityAudit=energyVelocityAudit(result,graph);
      console.log('ENERGY_VELOCITY '+JSON.stringify(velocityAudit));
      console.log('CONDITIONAL_CLOCK '+JSON.stringify(conditionalClockGravity(result,velocityAudit)));
      console.log('CLOCK_RAY '+JSON.stringify(opticalRayControl(result)));
      const arrival=firstEncounterControl(result,2);
      console.log('FIRST_ENCOUNTER '+JSON.stringify({
        window,ratioPrediction:arrival.sourceHitCoefficient,
        meanScaledGradient:arrival.meanScaledGradient,
        relativeScatter:arrival.relativeScatter,
        samples:window===1.5?arrival.local:undefined}));
      if(window===1.5)for(const m of [1,2,3,4]){
        const p=firstEncounterControl(result,m);
        console.log('MULTIPLICITY_SCALING '+JSON.stringify({
          m,meanScaledGradient:p.meanScaledGradient,
          relativeScatter:p.relativeScatter}));
      }
    }
    if(radius===6&&window===1.5)console.log('UNITARY_NULL '+JSON.stringify(unitaryNullTest(graph)));
  }
}
for(const w of [1.25,1.5,1.75]){
  const rows=runs.filter(r=>r.window===w);
  const exponent=Math.log(rows[2].sites/rows[0].sites)/Math.log(rows[2].radius/rows[0].radius);
  console.log('VOLUME_SCALING '+JSON.stringify({window:w,exponent4to8:exponent}));
}
for(const R of [8,12]){
  const cubic=cubicNullGraph(R),cubicTopology=topology(cubic);
  assert.equal(cubicTopology.connected,1);
  const cubicResult=dirichletSource(cubic,cubicTopology);
  const velocityAudit=energyVelocityAudit(cubicResult,cubic);
  console.log('ENERGY_VELOCITY_CUBIC_NULL '+JSON.stringify(velocityAudit));
  console.log('CONDITIONAL_CLOCK_CUBIC_NULL '+JSON.stringify(conditionalClockGravity(cubicResult,velocityAudit)));
  console.log('CLOCK_RAY_CUBIC_NULL '+JSON.stringify(opticalRayControl(cubicResult)));
}
