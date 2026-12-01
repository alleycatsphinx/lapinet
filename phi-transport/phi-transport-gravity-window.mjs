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
