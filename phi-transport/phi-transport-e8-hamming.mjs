// Exact embedding of each eight-bit word into the E8 root lattice using
// an 8-simple-root basis; compare bit Hamming edges to genuine E8 root edges.
// Run: node phi-transport-e8-hamming.mjs
// A {0,1}^8 coefficient cell is an *induced finite subset*, NOT all of E8.

import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';

const DIM=8,SITES=1<<DIM;
const SIMPLE_DOUBLED=[
  [ 1,-1,-1,-1,-1,-1,-1, 1],
  [ 2, 2, 0, 0, 0, 0, 0, 0],
  [-2, 2, 0, 0, 0, 0, 0, 0],
  [ 0,-2, 2, 0, 0, 0, 0, 0],
  [ 0, 0,-2, 2, 0, 0, 0, 0],
  [ 0, 0, 0,-2, 2, 0, 0, 0],
  [ 0, 0, 0, 0,-2, 2, 0, 0],
  [ 0, 0, 0, 0, 0,-2, 2, 0]
];
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const key=a=>a.join(',');
function popcount(n){let c=0;for(;n;n&=n-1)c++;return c;}

function det(matrix){
  const n=matrix.length,a=matrix.map(row=>row.slice());
  let determinant=1;
  for(let i=0;i<n;i++){
    let j=i;
    while(j<n&&Math.abs(a[j][i])<1e-13)j++;
    if(j===n)return 0;
    if(j!==i){[a[i],a[j]]=[a[j],a[i]];determinant=-determinant;}
    const pivot=a[i][i];determinant*=pivot;
    for(let k=i+1;k<n;k++){
      const scale=a[k][i]/pivot;
      for(let m=i;m<n;m++)a[k][m]-=scale*a[i][m];
    }
  }
  return determinant;
}

// Independently list all 240 length-sqrt(2) E8 roots in doubled integer
// coordinates: 112 with two nonzero ±2 entries and 128 half-integer roots.
const allRoots=new Set();
for(let i=0;i<DIM;i++)for(let j=i+1;j<DIM;j++)
  for(const s of [-2,2])for(const t of [-2,2]){
    const v=Array(DIM).fill(0);v[i]=s;v[j]=t;
    allRoots.add(key(v));
  }
for(let signs=0;signs<SITES;signs++)if(popcount(signs)%2===0){
  const v=Array.from({length:DIM},(_,i)=>signs&(1<<i)?-1:1);
  allRoots.add(key(v));
}
assert.equal(allRoots.size,240);
for(const root of SIMPLE_DOUBLED)assert.ok(allRoots.has(key(root)));

const gram=SIMPLE_DOUBLED.map(a=>SIMPLE_DOUBLED.map(b=>dot(a,b)/4));
assert.ok(Math.abs(det(gram)-1)<1e-12);
const dynkin=Array.from({length:DIM},()=>[]);
for(let i=0;i<DIM;i++)for(let j=0;j<DIM;j++){
  assert.ok(gram[i][j]=== (i===j?2:0)||gram[i][j]===-1);
  if(i!==j&&gram[i][j]===-1)dynkin[i].push(j);
}
assert.equal(dynkin.reduce((s,x)=>s+x.length,0)/2,7);

function coordinate(mask){
  const v=Array(DIM).fill(0);
  for(let i=0;i<DIM;i++)if(mask&(1<<i))
    for(let j=0;j<DIM;j++)v[j]+=SIMPLE_DOUBLED[i][j];
  return v;
}
const coords=Array.from({length:SITES},(_,i)=>coordinate(i));
assert.equal(new Set(coords.map(key)).size,SITES);

function connectedSubset(subset){
  if(!subset)return false;
  const first=Array.from({length:DIM},(_,i)=>i).find(i=>subset&(1<<i));
  let seen=1<<first,queue=[first];
  for(let head=0;head<queue.length;head++){
    for(const j of dynkin[queue[head]])if((subset&(1<<j))&&!(seen&(1<<j))){
      seen|=1<<j;queue.push(j);
    }
  }
  return seen===subset;
}

const connectedBySize=Array(DIM+1).fill(0);
for(let s=1;s<SITES;s++)if(connectedSubset(s))connectedBySize[popcount(s)]++;
const rootEdgesByHamming=Array(DIM+1).fill(0);
const rootNeighbors=Array.from({length:SITES},()=>[]);
let rootEdges=0,bitEdges=0;
for(let a=0;a<SITES;a++)for(let b=a+1;b<SITES;b++){
  const difference=coords[a].map((c,i)=>c-coords[b][i]);
  const r2=dot(difference,difference);
  const h=popcount(a^b);
  if(h===1)bitEdges++;
  if(r2!==8)continue;
  assert.ok(allRoots.has(key(difference)),'Norm-two E8 difference not in 240-root list');
  const changed=a^b;
  const up=changed&(~a),down=changed&a;
  // The E8 Dynkin *tree* implies a root difference iff a connected set of
  // simple-root coefficients changes with the SAME orientation.
  assert.ok(connectedSubset(changed)&&(up===0||down===0));
  rootEdges++;rootEdgesByHamming[h]++;
  rootNeighbors[a].push(b);rootNeighbors[b].push(a);
}
assert.equal(bitEdges,DIM*SITES/2);
for(let h=1;h<=DIM;h++){
  assert.equal(rootEdgesByHamming[h],connectedBySize[h]*2**(DIM-h));
}

const neighborSets=rootNeighbors.map(x=>new Set(x));
let triangles=0;
for(let a=0;a<SITES;a++)for(const b of rootNeighbors[a])if(b>a)
  for(const c of rootNeighbors[b])if(c>b&&neighborSets[a].has(c))triangles++;

function bfs(start){
  const distances=new Int16Array(SITES).fill(-1),ways=new Float64Array(SITES);
  const queue=[start];distances[start]=0;ways[start]=1;
  for(let head=0;head<queue.length;head++){
    const u=queue[head];
    for(const v of rootNeighbors[u]){
      if(distances[v]===-1){distances[v]=distances[u]+1;queue.push(v);}
      if(distances[v]===distances[u]+1)ways[v]+=ways[u];
    }
  }
  assert.equal(queue.length,SITES);
  return {distances,ways};
}
const fromOrigin=bfs(0);
const pairs={total:0,shorter:0,same:0,totalHamming:0,totalRootDistance:0};
let maxDistance=0,shortestRootEdgesForHamming8=0;
const distanceHistogram=Array(DIM+1).fill(0);
for(let a=0;a<SITES;a++){
  const {distances}=bfs(a);
  for(let b=a+1;b<SITES;b++){
    const h=popcount(a^b),d=distances[b];
    assert.ok(d<=h);
    pairs.total++;pairs.totalHamming+=h;pairs.totalRootDistance+=d;
    if(d<h)pairs.shorter++;else pairs.same++;
    if(h===8&&d===1)shortestRootEdgesForHamming8++;
    maxDistance=Math.max(maxDistance,d);distanceHistogram[d]++;
  }
}

const degrees=rootNeighbors.map(x=>x.length);
const factorEdges=rootEdges;
const twoLevel={
  vertices:SITES*SITES,
  originalHammingEdges:2*bitEdges*SITES,
  e8RootEdges:2*factorEdges*SITES,
  mixedSquareFaces:factorEdges**2,
  originalMixedSquareFaces:bitEdges**2,
  withinFactorTriangles:2*triangles*SITES,
  crossedFactorStepsHaveSquaredLength4:true,
  actualE8DirectSumRootStepsHaveSquaredLength2:true,
  sampleCases:[
    {name:'same Hamming 8, first word only',words:[0xff,0x00]},
    {name:'same Hamming 8, balanced',words:[0x0f,0x0f]}
  ].map(s=>{
    const [a,b]=s.words;
    const h=[popcount(a),popcount(b)];
    const d=[fromOrigin.distances[a],fromOrigin.distances[b]];
    const p2=(dot(coords[a],coords[a])+dot(coords[b],coords[b]))/4;
    return {...s,hammingByLevel:h,rootDistanceByLevel:d,
      hammingSequentialSteps:h[0]+h[1],
      hammingSynchronousTicks:Math.max(...h),
      rootSequentialSteps:d[0]+d[1],
      rootSynchronousTicks:Math.max(...d),
      embeddedSquaredDistance:p2,
      rootShortestPathCount:fromOrigin.ways[a]*fromOrigin.ways[b]};
  })
};

const output={
  representation:'Each 8-bit mask is the 0/1 subset sum of eight genuine E8 simple roots, not an E8 root itself',
  allE8RootsVerified:allRoots.size,
  simpleRootGramDeterminant:det(gram),dynkinEdges:7,
  simpleRootDoubledCoordinates:SIMPLE_DOUBLED,
  simpleRootGram:gram,
  wordVertices:SITES,bitFlipEdges:bitEdges,
  inducedE8RootNeighborEdges:rootEdges,
  e8ExtraRootShortcuts:rootEdges-bitEdges,
  inducedEdgesByHamming:rootEdgesByHamming,
  connectedDynkinSubsetsBySize:connectedBySize,
  triangles,degreeMin:Math.min(...degrees),degreeMax:Math.max(...degrees),
  degreeMean:degrees.reduce((s,d)=>s+d,0)/SITES,
  diameter:maxDistance,
  allPairs: {...pairs,
    fractionRootShorter:pairs.shorter/pairs.total,
    averageHamming:pairs.totalHamming/pairs.total,
    averageRootDistance:pairs.totalRootDistance/pairs.total},
  rootDistanceHistogram:distanceHistogram,
  fromZeroToFF:{hamming:8,rootDistance:fromOrigin.distances[0xff],
    numberOfShortestRootPaths:fromOrigin.ways[0xff]},
  twoLevel,
  limitation:'This is the 256-vertex coefficient cube induced inside E8, not the full unbounded 240-neighbor E8 lattice and not an H4 or H3 golden projection.'
};
if(process.argv[1]&&import.meta.url===pathToFileURL(process.argv[1]).href)
  console.log('E8_HAMMING '+JSON.stringify(output));

export {SIMPLE_DOUBLED,rootNeighbors,coords,connectedSubset,output};
