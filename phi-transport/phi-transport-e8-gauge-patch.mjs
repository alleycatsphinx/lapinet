// Apply the gauge-invariant conserved transport norm to a genuine E8-derived
// two-level root-neighbor product graph (small 4+4 simple-root coefficient
// patch).  Curvature uses real E8 triangles plus mixed-factor squares.
// Run: node phi-transport-e8-gauge-patch.mjs
// Root lattice embedding and its exact 240-root audit are imported, not refit.

import assert from 'node:assert/strict';
import {rootNeighbors} from './phi-transport-e8-hamming.mjs';

const WORD_STATES=16,N=WORD_STATES*WORD_STATES;
const point=(a,b)=>a*WORD_STATES+b;
const subgraphEdges=[];
for(let a=0;a<WORD_STATES;a++)
  for(const b of rootNeighbors[a])if(b<WORD_STATES&&b>a)
    subgraphEdges.push([a,b]);
const factorNear=Array.from({length:WORD_STATES},()=>new Set());
for(const [a,b] of subgraphEdges){factorNear[a].add(b);factorNear[b].add(a);}
const triangles=[];
for(let a=0;a<WORD_STATES;a++)
  for(const b of factorNear[a])if(b>a)
    for(const c of factorNear[b])if(c>b&&factorNear[a].has(c))
      triangles.push([a,b,c]);

const edges=[],lookup=new Map();
function addEdge(u,v,level){
  assert.ok(u<v);
  const id=edges.length;
  assert.ok(!lookup.has(`${u},${v}`));
  edges.push({u,v,level});lookup.set(`${u},${v}`,id);
}
for(const [a,b] of subgraphEdges)
  for(let k=0;k<WORD_STATES;k++)addEdge(point(a,k),point(b,k),0);
for(const [a,b] of subgraphEdges)
  for(let k=0;k<WORD_STATES;k++)addEdge(point(k,a),point(k,b),1);

function orientedEdge(u,v){
  const id=lookup.get(`${Math.min(u,v)},${Math.max(u,v)}`);
  assert.ok(id!==undefined,`Not an embedded E8 root edge: ${u}->${v}`);
  return {id,sign:u<v?1:-1};
}
const faces=[];
function addFace(path,type){
  assert.equal(path[0],path[path.length-1]);
  const entries=[];
  for(let i=0;i<path.length-1;i++)entries.push(orientedEdge(path[i],path[i+1]));
  const boundary=new Int8Array(N);
  for(const {id,sign} of entries){
    const {u,v}=edges[id];boundary[u]+=sign;boundary[v]-=sign;
  }
  assert.ok(boundary.every(x=>x===0),'Face boundary must close exactly');
  faces.push({entries,type});
}

for(const [a,b,c] of triangles){
  for(let k=0;k<WORD_STATES;k++){
    addFace([point(a,k),point(b,k),point(c,k),point(a,k)],'A3');
    addFace([point(k,a),point(k,b),point(k,c),point(k,a)],'B3');
  }
}
for(const [a,b] of subgraphEdges)for(const [c,d] of subgraphEdges){
  addFace([point(a,c),point(b,c),point(b,d),point(a,d),point(a,c)],'AB4');
}
assert.equal(edges.length,2*subgraphEdges.length*WORD_STATES);
assert.equal(faces.filter(f=>f.type==='AB4').length,subgraphEdges.length**2);

const rowBound=new Float64Array(edges.length);
for(const f of faces)for(const {id} of f.entries)rowBound[id]+=f.entries.length;
const gramBound=Math.max(...rowBound),H=.1;
assert.ok(H*H*gramBound<4,'Shadow norm cannot be guaranteed positive');

function init(route){
  const electric=new Float64Array(edges.length),A=new Float64Array(edges.length);
  for(let i=0;i<route.length-1;i++){
    const {id,sign}=orientedEdge(point(...route[i]),point(...route[i+1]));
    electric[id]+=sign;
  }
  return {A,electric,source:point(...route[0]),sink:point(...route[route.length-1])};
}

function kick(field,sign,mixed){
  const {A,electric}=field,h=sign*H;
  for(const face of faces){
    if(!mixed&&face.type==='AB4')continue;
    let curl=0;
    for(const {id,sign:s} of face.entries)curl+=s*A[id];
    for(const {id,sign:s} of face.entries)electric[id]-=h*s*curl;
  }
}
function drift(field,sign){
  const h=sign*H;
  for(let i=0;i<edges.length;i++)field.A[i]+=h*field.electric[i];
}
function forward(field,mixed){kick(field,1,mixed);drift(field,1);}
function backward(field,mixed){drift(field,-1);kick(field,-1,mixed);}

function norm(field,mixed){
  let electric2=0,curvature2=0,cross=0;
  for(const e of field.electric)electric2+=e*e;
  for(const f of faces){
    if(!mixed&&f.type==='AB4')continue;
    let curlA=0,curlE=0;
    for(const {id,sign} of f.entries){
      curlA+=sign*field.A[id];curlE+=sign*field.electric[id];
    }
    curvature2+=curlA*curlA;cross+=curlA*curlE;
  }
  return electric2+curvature2-H*cross;
}

function gaussError(field){
  const div=new Float64Array(N);
  for(let i=0;i<edges.length;i++){
    const {u,v}=edges[i],flux=field.electric[i];
    div[u]+=flux;div[v]-=flux;
  }
  let err=0;
  for(let i=0;i<N;i++)err=Math.max(err,
    Math.abs(div[i]-(i===field.source?1:0)+(i===field.sink?1:0)));
  return err;
}
function active(field){
  const byLevel=[0,0];
  for(let i=0;i<edges.length;i++)if(Math.abs(field.electric[i])>1e-9)
    byLevel[edges[i].level]++;
  return byLevel;
}

const scenarios=[
  {name:'one E8 root in A: 4-bit Hamming move',route:[[0,0],[15,0]]},
  {name:'two E8 roots: 4+4-bit Hamming move',route:[[0,0],[15,0],[15,15]]},
  {name:'four root steps: 2+2-bit Hamming move',
    route:[[0,0],[1,0],[3,0],[3,1],[3,3]]}
];
const reports=[];
for(const s of scenarios)for(const mixed of [false,true]){
  const state=init(s.route),A0=state.A.slice(),E0=state.electric.slice();
  const initial=norm(state,mixed),checks=[];
  assert.ok(gaussError(state)<1e-12);
  for(let t=1;t<=20;t++){
    forward(state,mixed);
    const energy=norm(state,mixed),gauss=gaussError(state);
    assert.ok(Math.abs(energy-initial)<1e-9);
    assert.ok(gauss<1e-9);
    if([1,5,10,20].includes(t))checks.push({t,norm:energy,gauss,activeByLevel:active(state)});
  }
  for(let t=0;t<20;t++)backward(state,mixed);
  let error=0;
  for(let i=0;i<edges.length;i++)error=Math.max(error,
    Math.abs(state.A[i]-A0[i]),Math.abs(state.electric[i]-E0[i]));
  assert.ok(error<1e-9);
  reports.push({name:s.name,mixedFacesEnabled:mixed,initialNorm:initial,
    hammingByLevel:[s.route.at(-1)[0].toString(2).replace(/0/g,'').length,
      s.route.at(-1)[1].toString(2).replace(/0/g,'').length],
    source:state.source,sink:state.sink,checks,inverseError:error});
}

const summary={
  rootEmbedding:'Two four-bit coefficient patches are exact induced subgraphs of the E8 simple-root lattice',
  factorVertices:WORD_STATES,productVertices:N,
  factorRootEdges:subgraphEdges.length,
  factorTriangles:triangles.length,
  productRootEdges:edges.length,
  productIntraTriangles:2*WORD_STATES*triangles.length,
  productMixedSquares:subgraphEdges.length**2,
  chosenFaces:faces.length,
  rowSumBound:gramBound,h:H,positivityBound:H*H*gramBound,
  invariant:'I=||E||^2+||C A||^2-h <C E,C A> exactly, with C including E8 triangular and cross-level square face boundaries',
  reports,
  limitation:'Small, non-Weyl-invariant E8 coefficient patches; canonical triangles and mixed squares selected but not a full E8 cell decomposition; charges fixed; physical forces not derived.'
};
console.log('E8_GAUGE_PATCH '+JSON.stringify(summary));
