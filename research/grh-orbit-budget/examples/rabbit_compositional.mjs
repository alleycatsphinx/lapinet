// E8 rabbit: finite compositional certificate for a restricted staged circuit.
// Geometry from Tessera's native Toffoli template; independent verifier by Asterion.
// Node.js >=18; no dependencies. Coordinates are doubled E8 coordinates.
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const key=x=>x.join(","), canon=s=>s.map(key).sort().join(";");
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]);
const shift=(s,d,k=1)=>s.map(v=>add(v,d,k));
const frames=[];
for(let k=0;k<7;k++){
  const f=[];
  for(const [i,j] of [[7,k],...[1,2,3].map(j=>[(k+j)%7,(k-j+7)%7])])
    for(const sign of [1,-1]){const a=Array(8).fill(0);a[i]=2;a[j]=2*sign;f.push(a)}
  frames.push(f);
}
const code=[];
for(let a=0;a<8;a++)for(let b=0;b<2;b++){
  let m=0;for(let i=0;i<8;i++)m|=((pop(a&i)+b)&1)<<i;code.push(m);
}
const seen=new Set();
for(let m=0;m<256;m++){
  if(pop(m)%2||seen.has(m))continue;
  const c=code.map(x=>x^m);c.forEach(x=>seen.add(x));
  frames.push(c.filter(x=>!(x&1)).map(x=>Array.from({length:8},(_,i)=>x>>i&1?-1:1)));
}
const gates=frames.flatMap(f=>[0,2,4,6].map(i=>[f[i],f[i+1]]));
const lut=Array.from({length:16},(_,m)=>pop(m)===2?15^m:pop(m)===3?
  ((m&1)<<3)|((m&2)<<1)|((m&4)>>1)|((m&8)>>3):m);
function require(ok,message){if(!ok)throw Error(message)}
require(gates.length===60&&gates.every(([r,u])=>dot(r,u)===0),"invalid schedule");
require(lut.every((n,m)=>lut[n]===m&&pop(n)===pop(m)),"invalid local rule");
function evolve(s,t,observe){
  const h=t%240,[r,u]=gates[h%60],p=h/60|0,b=new Map();
  for(const a of s){
    const x=(Math.floor(dot(a,r)/8)&1)^(p&1),y=(Math.floor(dot(a,u)/8)&1)^(p>>1);
    const v=add(add(a,r,-x),u,-y),k=key(v),o=b.get(k)||{v,m:0};
    require(!(o.m&(1<<(x+2*y))),"duplicate occupied site");
    o.m|=1<<(x+2*y);b.set(k,o);
  }
  const out=[];
  for(const [k,{v,m}] of b){
    if(observe)observe(k);
    const n=lut[m];for(let j=0;j<4;j++)if(n>>j&1)out.push(add(add(v,r,j&1),u,j>>1));
  }
  require(out.length===s.length,"population mismatch");
  return out;
}
const P=[[-1,15,-1,1,-1,1,-1,-17],[-1,17,-1,1,-1,1,-1,-15]];
const Q=[[-1,15,-1,-1,-1,-1,-1,-17],[-1,17,-1,-1,-1,-1,-1,-15]];
const D=[0,-4,0,0,0,0,0,4];
const A=[[-16,0,0,0,14,0,-2,0],[-18,0,0,0,12,0,-2,0]];
const B=[[-2,0,2,-16,0,0,0,-16],[-2,0,2,-14,0,0,0,-18]];
const da=[4,0,0,0,-4,0,0,0],db=[0,0,0,4,0,0,0,4];
const v=[8,0,0,-8,-8,0,0,-8],far=Array(8).fill(400);
const offsets=[-1,0,1,2,3,4,"far"].map(k=>({k,d:k==="far"?far:v.map(x=>x*k),flip:k===0?0:1}));
const N=Number(process.argv[2]??8),stage=2880,periods=12;
require(Number.isSafeInteger(N)&&N>=1&&N<=16,"choose 1..16 stages");
let controls=[];
for(let j=0;j<N;j++){
  let a=shift(shift(A,D,periods*j),da,-periods*j);
  let bs=offsets.map(o=>shift(shift(shift(B,o.d),D,periods*j),db,-periods*j));
  controls.push({a,bs,a0:a,b0:bs});
}
const result={stages:N,localCases:0,freeBoundaryChecks:0,blockVisits:0,collisionCount:0};
for(let j=0;j<N;j++){
  const locals=[];
  for(let bit=0;bit<2;bit++)for(let o=0;o<7;o++)
    locals.push({bit,o,s:[...shift(bit?Q:P,D,periods*j),...controls[j].a,...controls[j].bs[o]]});
  for(let t=j*stage;t<(j+1)*stage;t++){
    const occupied=new Map();
    // Alternatives of the same component may overlap; distinct component
    // envelopes must not. This universal pairwise condition covers all choices.
    const observer=id=>k=>{
      result.blockVisits++;
      const prev=occupied.get(k);
      if(prev!==undefined&&prev!==id){result.collisionCount++;throw Error("cross-component block at "+t+" "+id+" "+prev)}
      occupied.set(k,id);
    };
    for(const c of locals)c.s=evolve(c.s,t,observer("active"));
    for(let k=0;k<N;k++){
      const c=controls[k];
      c.a=evolve(c.a,t,k===j?null:observer("A"+k));
      c.bs=c.bs.map(s=>evolve(s,t,k===j?null:observer("B"+k)));
    }
  }
  for(const c of locals){
    const bit=c.bit^offsets[c.o].flip;
    const expected=[...shift(bit?Q:P,D,(j+1)*periods),...controls[j].a,...controls[j].bs[c.o]];
    require(canon(c.s)===canon(expected),"local endpoint mismatch");
    result.localCases++;
  }
  for(const c of controls){
    require(canon(c.a)===canon(shift(c.a0,da,(j+1)*periods)),"A boundary mismatch");
    result.freeBoundaryChecks++;
    for(let k=0;k<7;k++){
      require(canon(c.bs[k])===canon(shift(c.b0[k],db,(j+1)*periods)),"B boundary mismatch");
      result.freeBoundaryChecks++;
    }
  }
}
result.coveredConfigurations=(2n*7n**BigInt(N)).toString();
result.ticks=N*stage;
result.status="certificate passed";
console.log(JSON.stringify(result,null,2));
