// Tessera: exact spatial compiler for a single moving target rail.
// Node.js >=18, no dependencies. All coordinates doubled E8 coordinates.
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),kv=a=>a.join(','),key=s=>s.map(kv).sort().join(';'),pc=x=>x.toString(2).replace(/0/g,'').length,frames=[];
for(let k=0;k<7;k++){let f=[];for(let [i,j] of [[7,k],...[1,2,3].map(j=>[(k+j)%7,(k-j+7)%7])])for(let s of [1,-1]){let a=Array(8).fill(0);a[i]=2;a[j]=2*s;f.push(a)}frames.push(f)}
let code=[];for(let a=0;a<8;a++)for(let b=0;b<2;b++){let m=0;for(let i=0;i<8;i++)m|=((pc(a&i)+b)&1)<<i;code.push(m)}
let seen=new Set();for(let m=0;m<256;m++){if(pc(m)%2||seen.has(m))continue;let c=code.map(x=>x^m);c.forEach(x=>seen.add(x));frames.push(c.filter(x=>!(x&1)).map(x=>Array.from({length:8},(_,i)=>x>>i&1?-1:1)))}
const gates=frames.flatMap(f=>[0,2,4,6].map(i=>[f[i],f[i+1]])),rot=m=>((m&1)<<3)|((m&2)<<1)|((m&4)>>1)|((m&8)>>3),lut=Array.from({length:16},(_,m)=>pc(m)===2?15^m:pc(m)===3?rot(m):m),add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]),shift=(s,d,k=1)=>s.map(v=>add(v,d,k));
export function step(s,t){let h=((t%240)+240)%240,[r,u]=gates[h%60],sweep=Math.floor(h/60),px=sweep&1,py=sweep>>1,b=new Map();for(let a of s){let x=(Math.floor(dot(a,r)/8)&1)^px,y=(Math.floor(dot(a,u)/8)&1)^py,v=a.map((z,i)=>z-x*r[i]-y*u[i]),k=kv(v);let o=b.get(k);if(o)o.m|=1<<(x+2*y);else b.set(k,{v,m:1<<(x+2*y)})}let out=[];for(let {v,m} of b.values()){let n=lut[m];for(let j=0;j<4;j++)if(n>>j&1)out.push(add(add(v,r,j&1),u,j>>1))}return out}
const P=[[-1,15,-1,1,-1,1,-1,-17],[-1,17,-1,1,-1,1,-1,-15]],Q=[[-1,15,-1,-1,-1,-1,-1,-17],[-1,17,-1,-1,-1,-1,-1,-15]],D=[0,-4,0,0,0,0,0,4],far=Array(8).fill(400);
const C={s:[[16,0,-2,0,-2,0,0,-16],[18,0,-2,0,-2,0,0,-14]],d:[-4,0,0,0,0,0,0,4],near:1};
const A={s:[[-16,0,0,0,14,0,-2,0],[-18,0,0,0,12,0,-2,0]],d:[4,0,0,0,-4,0,0,0],near:1};
const B={s:[[-2,0,2,-16,0,0,0,-16],[-2,0,2,-14,0,0,0,-18]],d:[0,0,0,4,0,0,0,4],near:0};
const PERIOD=240,STAGE=12;
export function compile(source){let p=0,controls=[],ops=[],used=new Set();
 for(let line of source.split(/[\n;]/)){line=line.replace(/#.*/,'').trim();if(!line)continue;let [op,...args]=line.split(/\s+/);if(op==='H'){if(args.length)throw Error('H takes no arguments');ops.push({op,t:p*PERIOD});continue}
 let templates={X:[C],CNOT:[C],TOFFOLI:[A,B],CCZ:[A,B]}[op];if(!templates||args.length!==(op==='X'?0:templates.length))throw Error('unsupported instruction: '+line);
 for(let id of args){if(!/^[a-zA-Z][a-zA-Z0-9_]*$/.test(id)||used.has(id))throw Error('controls must be fresh input wires: '+id);used.add(id)}
 if(op==='CCZ')ops.push({op:'H',t:p*PERIOD});
 let ids=templates.map((tpl,i)=>{let name=op==='X'?null:args[i],s=shift(shift(tpl.s,D,p),tpl.d,-p),idx=controls.length;controls.push({...tpl,s,name,idx});return idx});
 ops.push({op:'NATIVE',kind:op,ids,t:p*PERIOD,end:(p+STAGE)*PERIOD});p+=STAGE;
 if(op==='CCZ')ops.push({op:'H',t:p*PERIOD});
 }if(controls.length>24||ops.length>64)throw Error('prototype capacity exceeded');
 return {ops,controls,ticks:p*PERIOD,inputs:[...used],source};
}
function put(m,s,w){let k=key(s);m.set(k,{s,w:(m.get(k)?.w||0n)+w})}
function clean(m){for(let [k,v] of m)if(!v.w)m.delete(k);return m}
function eq(m,n){return m.size===n.size&&[...m].every(([k,v])=>n.get(k)?.w===v.w)}
function hgate(m,p,q){let next=new Map(),square=new Set([...p,...q].map(kv)),pk=key(p),qk=key(q);for(let {s,w} of m.values()){let local=s.filter(x=>square.has(kv(x))),rest=s.filter(x=>!square.has(kv(x))),k=key(local);if(k!==pk&&k!==qk)throw Error('H rail mismatch');put(next,[...rest,...p],w);put(next,[...rest,...q],k===pk?w:-w)}return clean(next)}
function propagate(m,start,end,dir){let out=new Map();for(let {s,w} of m.values()){let n=s.length;for(let t=dir===1?start:end-1;dir===1?t<end:t>=start;t+=dir){s=step(s,t);if(s.length!==n)throw Error('population changed')}put(out,s,w)}return clean(out)}
export function execute(plan,input,target=0){if(![0,1].includes(target))throw Error('invalid target');let cs=plan.controls.map(c=>{let bit=c.name===null?1:input[c.name];if(![0,1].includes(bit))throw Error('missing binary input '+c.name);return {...c,bit,init:bit===c.near?c.s:shift(c.s,far,(c.idx+1)*(c.near?1:-1))}});
 let geom=(v,t)=>[...shift(v?Q:P,D,t/PERIOD),...cs.flatMap(c=>shift(c.init,c.d,t/PERIOD))],encode=(v,t)=>{let m=new Map();for(let i=0;i<2;i++)if(v[i]){let s=geom(i,t);if(new Set(s.map(kv)).size!==s.length)throw Error('overlapping wires');put(m,s,v[i])}return m};
 let v=target?[0n,1n]:[1n,0n],m=encode(v,0),original=m,h=0,checks=0;
 for(let op of plan.ops){if(op.op==='H'){m=hgate(m,shift(P,D,op.t/PERIOD),shift(Q,D,op.t/PERIOD));v=[v[0]+v[1],v[0]-v[1]];h++}else{m=propagate(m,op.t,op.end,1);if(op.ids.every(i=>cs[i].bit))v=[v[1],v[0]]}
 let t=op.end??op.t;if(!eq(m,encode(v,t)))throw Error('uncertified routing at tick '+t);if(v.reduce((s,w)=>s+w*w,0n)!==1n<<BigInt(h))throw Error('norm');checks++}
 let out=v.map(String);for(let op of plan.ops.slice().reverse()){if(op.op==='H')m=hgate(m,shift(P,D,op.t/PERIOD),shift(Q,D,op.t/PERIOD));else m=propagate(m,op.t,op.end,-1)}
 let scaled=new Map([...original].map(([k,v])=>[k,{s:v.s,w:v.w*(1n<<BigInt(h))}]));if(!eq(m,scaled))throw Error('reversal failed');
 return {numerators:out,hadamards:h,checks,reversed:true};
}
export function certify(plan){let n=plan.inputs.length,count=0;for(let i=0;i<2**n;i++){let a=Object.fromEntries(plan.inputs.map((s,k)=>[s,(i>>k)&1]));for(let t of [0,1]){execute(plan,a,t);count++}}return {cases:count,ticks:plan.ticks,inputs:plan.inputs,certified:true}}

// Actual sampled coherent trajectory; not a schematic. Each frame carries full
// 8D configurations and signed BigInt numerators (serialized as strings).
export function replay(plan,input,target=0,stride=48){
 if(!Number.isInteger(stride)||stride<1||stride>240)throw Error('invalid sample stride');
 if(![0,1].includes(target))throw Error('invalid target');
 const cs=plan.controls.map(c=>{let bit=c.name===null?1:input[c.name];if(![0,1].includes(bit))throw Error('missing binary input '+c.name);return {...c,bit,init:bit===c.near?c.s:shift(c.s,far,(c.idx+1)*(c.near?1:-1))}});
 let initial=[...shift(target?Q:P,D,0),...cs.flatMap(c=>c.init)];
 if(new Set(initial.map(kv)).size!==initial.length)throw Error('overlapping initial sites');
 let m=new Map(),h=0,v=target?[0n,1n]:[1n,0n],frames=[];put(m,initial,1n);
 const snapshot=(tick,op,label)=>frames.push({tick,op,label,h,branches:[...m.values()].map(({s,w})=>({sites:s,numerator:String(w)}))});
 const expected=(tick)=>{let z=new Map();for(let i=0;i<2;i++)if(v[i])put(z,[...shift(i?Q:P,D,tick/PERIOD),...cs.flatMap(c=>shift(c.init,c.d,tick/PERIOD))],v[i]);return z};
 snapshot(0,-1,'INPUT');
 for(let [j,op] of plan.ops.entries()){
  if(op.op==='H'){m=hgate(m,shift(P,D,op.t/PERIOD),shift(Q,D,op.t/PERIOD));v=[v[0]+v[1],v[0]-v[1]];h++;snapshot(op.t,j,'H')}
  else{
   for(let t=op.t;t<op.end;t++){
    let z=new Map();for(let {s,w} of m.values()){let next=step(s,t);if(next.length!==s.length)throw Error('population changed');put(z,next,w)}m=clean(z);
    if((t+1-op.t)%stride===0||t+1===op.end)snapshot(t+1,j,op.kind)
   }
   if(op.ids.every(i=>cs[i].bit))v=[v[1],v[0]];
  }
  let t=op.end??op.t;if(!eq(m,expected(t)))throw Error('uncertified routing at tick '+t);
  if(v.reduce((s,w)=>s+w*w,0n)!==1n<<BigInt(h))throw Error('norm');
 }
 const out=v.map(String);
 // Invert exactly; no logical-state substitution.
 for(let op of plan.ops.slice().reverse()){if(op.op==='H')m=hgate(m,shift(P,D,op.t/PERIOD),shift(Q,D,op.t/PERIOD));else m=propagate(m,op.t,op.end,-1)}
 let orig=new Map();put(orig,initial,1n<<BigInt(h));if(!eq(m,orig))throw Error('reversal failed');
 return {frames,numerators:out,hadamards:h,reversed:true,checks:plan.ops.length};
}

// CLI: node rabbit_spatial_compiler.mjs 'H; CNOT a; H' [start] [end]
if(typeof process!=='undefined'&&process.argv[1]&&import.meta.url===new URL('file://'+process.argv[1]).href){
 const source=process.argv[2]||'H; CNOT a; H';
 const plan=compile(source), total=2**(plan.inputs.length+1);
 if(process.argv[3]==='--plan'){
  console.log(JSON.stringify({...plan,targetRails:[P,Q],targetDrift:D,period:PERIOD,controlRails:plan.controls.map(c=>[0,1].map(bit=>bit===c.near?c.s:shift(c.s,far,(c.idx+1)*(c.near?1:-1))))},null,2));
 }else{
  const start=Number(process.argv[3]??0),end=Number(process.argv[4]??total);
  if(!Number.isInteger(start)||!Number.isInteger(end)||start<0||end>total||start>=end)throw Error('invalid case interval');
  let cases=0;
  for(let k=start;k<end;k++){let input=Object.fromEntries(plan.inputs.map((name,i)=>[name,k>>(i+1)&1]));execute(plan,input,k&1);cases++}
  console.log(JSON.stringify({source,cases,start,end,total,ticks:plan.ticks,inputs:plan.inputs,certified:start===0&&end===total,rangePassed:true}));
 }
}
