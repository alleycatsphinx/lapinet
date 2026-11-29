/** Construct true repeated E8 root collisions, using no drawn/injected trajectories.
 * New companions are positioned by reversing the existing exact transport
 * from the future rendezvous site. All events use Helios's automaton.
 */
import {packE8,unpackE8,stepE8,scatterPairE8,E8_ROOT_STEPS,physical4E8} from './icosian-e8.mjs';
import {autonomousFrameE8,interactionControlE8,scheduleExactSiteInteractionsE8} from '../helios-determinism/helios-e8-autonomous.mjs';
import {DEMO_SITE,DEMO_COLLISION_FRAME,chooseCollisionChannels,unpackRecords,eq} from './reversible-lattice-core.mjs';

const N0=DEMO_COLLISION_FRAME;
const ID_POOL=Uint32Array.of(17,43,71,101,131,163,197,229);
const evolve=(words,ids,a,b,opts)=>{
 let state=words;
 for(let n=a;n<b;n++)state=autonomousFrameE8(state,ids,n,opts).words;
 return state;
};
function reversedSolo(site,ch,n0,n1,opts){
 let p={coords:[...site],ch};
 for(let n=n1-1;n>=n0;n--)
   p=stepE8(p,n,{...opts,reverse:true});
 return p;
}
function appendRecord(words,particle){
 const result=new Uint32Array(words.length+4);
 result.set(words);result.set(packE8(particle.coords,particle.ch),words.length);
 return result;
}
function visibleTurn(before,after){
 const vector=ch=>{
  const v=physical4E8(E8_ROOT_STEPS[ch]);
  return [v[1],v[2],v[3]];
 };
 const a=vector(before),b=vector(after);
 const la=Math.hypot(...a),lb=Math.hypot(...b);
 return la>.3&&lb>.3?
    1-a.reduce((s,x,i)=>s+x*b[i],0)/(la*lb):-1;
}
/** Find a next-frame exact collision with a new partner. Before that event,
 * all previously accepted particle records must remain bit-identical.
 */
function findCompanion(initial,ids,frame,opts){
 const base=advanceUntil(initial,ids,N0,frame,opts);
 const lead=unpackE8(base,0),newId=ID_POOL[ids.length];
 let best=null;
 for(let ch=0;ch<240;ch++){
  const control=interactionControlE8(lead.coords,ids[0],newId,frame);
  const scatter=scatterPairE8(lead.ch,ch,control);
  if(!scatter.changed||scatter.a===lead.ch)continue;
  const score=visibleTurn(lead.ch,scatter.a);
  if(score<.1)continue;
  const incoming=reversedSolo(lead.coords,ch,N0,frame,opts);
  const nextIDs=Uint32Array.from([...ids,newId]);
  const proposed=appendRecord(initial,incoming);
  let state=proposed,valid=true;
  for(let n=N0;n<frame;n++){
   state=autonomousFrameE8(state,nextIDs,n,opts).words;
   const baseline=advanceUntil(initial,ids,N0,n+1,opts);
   if(!eq(state.subarray(0,initial.length),baseline)){
     valid=false;break;
   }
  }
  if(!valid)continue;
  const event=scheduleExactSiteInteractionsE8(state,nextIDs,frame)
   .find(e=>e.stableA===ids[0]&&e.stableB===newId);
  if(!event)continue;
  const actual=scatterPairE8(
    unpackE8(state,event.recordA).ch,
    unpackE8(state,event.recordB).ch,event.control
  );
  const actualScore=visibleTurn(lead.ch,actual.a);
  if(!actual.changed||actual.a===lead.ch||actualScore<.1)continue;
  if(actualScore>(best?.score??-1)){
    best={initial:proposed,ids:nextIDs,frame,
      stableA:ids[0],stableB:newId,site:[...lead.coords],
      before:lead.ch,after:actual.a,score:actualScore};
  }
 }
 return best;
}
function advanceUntil(initial,ids,n0,n1,opts){
 return evolve(initial,ids,n0,n1,opts);
}
function collide(words,ids,n){
 const out=words.slice(),changes=[];
 for(const e of scheduleExactSiteInteractionsE8(words,ids,n)){
  const i=e.recordA*4+3,j=e.recordB*4+3;
  const before=[out[i],out[j]];
  const result=scatterPairE8(before[0],before[1],e.control);
  out[i]=result.a;out[j]=result.b;
  if(result.changed)changes.push({
   frame:n,site:[...e.coords],stableA:e.stableA,stableB:e.stableB,
   recordA:e.recordA,recordB:e.recordB,control:e.control,
   changed:true,eligible:result.eligible,before,
   after:[result.a,result.b]
  });
 }
 return {words:out,changes};
}
export function verifyMultiTimeline(t){
 let state=t.final;
 for(let i=t.frames.length-1;i>=0;i--){
  const f=t.frames[i];
  state=autonomousFrameE8(state,t.ids,f.frame,
   {seed:t.seed,threshold:t.threshold,reverse:true}).words;
  if(!eq(state,f.before))return {ok:false,frame:f.frame};
 }
 return {ok:eq(state,t.initial),frames:t.frames.length,
   checked:t.frames.length,phaseCertificate:true};
}
export function buildMultiTimeline({
 start=18,end=36,seed=17,threshold=3072,incomingAngles=null,
 targetTurns=3,minTurns=1
}={}){
 if(start<0||start>N0||end<=N0+4||end>128)
  throw Error('Invalid frame span');
 const opts={seed,threshold};
 const selected=chooseCollisionChannels(N0,DEMO_SITE,incomingAngles);
 let ids=Uint32Array.from(ID_POOL.subarray(0,2));
 let initial=new Uint32Array(8);
 initial.set(packE8(DEMO_SITE,selected.a),0);
 initial.set(packE8(DEMO_SITE,selected.b),4);
 const planned=[];
 let next=N0+1;
 while(planned.length<targetTurns){
  let found=null;
  for(let frame=next;frame<Math.min(next+7,end-1);frame++){
    found=findCompanion(initial,ids,frame,opts);
    if(found)break;
  }
  if(!found)break;
  ids=found.ids;initial=found.initial;
  planned.push({
   frame:found.frame,stableA:found.stableA,stableB:found.stableB,
   site:found.site,before:found.before,after:found.after
  });
  next=found.frame+1;
 }
 if(planned.length<minTurns)
  throw Error('No additional reversible collision could be constructed');
 let words=initial;
 for(let n=N0-1;n>=start;n--)
  words=autonomousFrameE8(words,ids,n,{...opts,reverse:true}).words;
 const first=words.slice(),stages=[],frames=[];
 let collisionCount=0,holdCount=0,hopCount=0;
 for(let n=start;n<end;n++){
  const before=words.slice(),c=collide(before,ids,n);
  const canonical=autonomousFrameE8(before,ids,n,opts).words;
  const manual=c.words.slice(),motions=[];
  for(let i=0;i<ids.length;i++){
   const p=unpackE8(c.words,i);
   const after=stepE8(p,n,opts);
   const moved=!eq(p.coords,after.coords);
   motions.push({frame:n,id:ids[i],moved,
     from:p.coords,to:after.coords,channel:p.ch});
   if(moved)hopCount++;else holdCount++;
   manual.set(packE8(after.coords,after.ch),4*i);
  }
  if(!eq(canonical,manual))throw Error('Collision/transport parity failed at '+n);
  collisionCount+=c.changes.length;
  for(const [phase,snapshot] of [
    ['before',before],['collision',c.words],['stream',canonical]
  ])stages.push({frame:n,phase,words:snapshot.slice(),
    records:unpackRecords(snapshot,ids),changes:c.changes,motions});
  frames.push({frame:n,before,afterCollision:c.words,
    afterStream:canonical,changes:c.changes,motions});
  words=canonical;
 }
 const result={mode:'multi',ids,selected,initial:first,final:words,
  seed,threshold,start,end,planned,frames,stages,
  collisionCount,holdCount,hopCount};
 const proof=verifyMultiTimeline(result);
 if(!proof.ok)throw Error('Multi inverse did not restore packed words');
 for(const p of planned){
  const found=frames.find(f=>f.frame===p.frame)?.changes.find(e=>
   e.stableA===p.stableA&&e.stableB===p.stableB);
  if(!found)throw Error('A constructed collision did not execute');
 }
 return result;
}
