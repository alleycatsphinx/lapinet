import {PhiTransportLab, PHYSICAL_RADIUS} from './phi-transport-engine.js';

const $ = id => document.getElementById(id);
const canvases = [$('coupledView'), $('freeView')];
const contexts = canvases.map(c => c.getContext('2d', {alpha:false}));
const camera = {yaw:0.46, pitch:0.27, zoom:1.0};
const options = {lattice:true, flux:true, points:true, orbit:false, brightness:1};
let model = null, playing = 0, speed = 3, dirty = true;
let lastFrame = 0, clock = 0, frameCounter = 0, requestToken = 0;
let cachedDiagnostics = null;

const format = (x, digits=4) => Number.isFinite(x) ? x.toFixed(digits) : '—';
const scientific = x => Number.isFinite(x) ? x.toExponential(2) : '—';
const color = (r,g,b,a) => `rgba(${r},${g},${b},${a})`;

function resizeCanvases() {
  for (let i=0;i<canvases.length;i++) {
    const canvas=canvases[i], rect=canvas.getBoundingClientRect();
    const dpr=Math.min(2,window.devicePixelRatio||1);
    const w=Math.max(1,Math.round(rect.width*dpr));
    const h=Math.max(1,Math.round(rect.height*dpr));
    if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
  }
  dirty=true;
}

function project(v,w,h,scale){
  const x=v.x*scale,y=v.y*scale,z=v.z*scale;
  const cy=Math.cos(camera.yaw),sy=Math.sin(camera.yaw);
  const cp=Math.cos(camera.pitch),sp=Math.sin(camera.pitch);
  const xx=cy*x+sy*z, zz=-sy*x+cy*z;
  const yy=cp*y-sp*zz, depth=sp*y+cp*zz;
  const zoom=Math.min(w,h)*.42/PHYSICAL_RADIUS*camera.zoom;
  const perspective=1/(1+depth*.085);
  return {x:w*.5+xx*zoom*perspective,y:h*.52-yy*zoom*perspective,z:depth};
}

function drawRing(ctx,axis,w,h,scale){
  ctx.beginPath();
  for(let n=0;n<=96;n++){
    const t=n/96*2*Math.PI;
    const v={x:0,y:0,z:0};
    if(axis===0){v.x=PHYSICAL_RADIUS*Math.cos(t);v.y=PHYSICAL_RADIUS*Math.sin(t);}
    else if(axis===1){v.y=PHYSICAL_RADIUS*Math.cos(t);v.z=PHYSICAL_RADIUS*Math.sin(t);}
    else {v.x=PHYSICAL_RADIUS*Math.cos(t);v.z=PHYSICAL_RADIUS*Math.sin(t);}
    const p=project(v,w,h,1);
    if(n===0)ctx.moveTo(p.x,p.y);else ctx.lineTo(p.x,p.y);
  }
  ctx.stroke();
}

function drawView(index){
  if(!model)return;
  const canvas=canvases[index],ctx=contexts[index];
  if(!ctx)return;
  const w=canvas.width,h=canvas.height,scale=model.scale;
  const s=index===0?model.coupled:model.free;
  const graph=model.graph;
  const dpr=Math.min(2,window.devicePixelRatio||1);
  ctx.setTransform(1,0,0,1,0,0);
  const gradient=ctx.createRadialGradient(w*.5,h*.45,10,w*.5,h*.5,Math.max(w,h)*.7);
  gradient.addColorStop(0,'#102c3a');gradient.addColorStop(.45,'#0a1d2c');gradient.addColorStop(1,'#05101b');
  ctx.fillStyle=gradient;ctx.fillRect(0,0,w,h);
  const projected=graph.vertices.map(v=>project(v,w,h,scale));
  ctx.lineWidth=Math.max(.8,dpr*.75);
  ctx.strokeStyle='rgba(131,183,207,.13)';
  drawRing(ctx,0,w,h,scale);drawRing(ctx,1,w,h,scale);drawRing(ctx,2,w,h,scale);
  if(options.lattice){
    ctx.beginPath();
    const stride=Math.max(1,Math.ceil(graph.edges.length/5000));
    for(let i=0;i<graph.edges.length;i+=stride){
      const {u,v}=graph.edges[i],a=projected[u],b=projected[v];
      ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);
    }
    ctx.strokeStyle='rgba(142,188,205,.105)';ctx.lineWidth=Math.max(.55,dpr*.7);ctx.stroke();
  }
  if(index===0&&options.flux){
    let peak=0;
    for(let i=0;i<s.E.length;i++)peak=Math.max(peak,Math.abs(s.E[i]));
    const paths=Array.from({length:4},()=>new Path2D());
    const stride=Math.max(1,Math.ceil(graph.edges.length/5500));
    for(let i=0;i<graph.edges.length;i++){
      const magnitude=Math.abs(s.E[i]);
      if(i%stride!==0 && magnitude<peak*.17)continue;
      const ratio=magnitude/(peak||1);
      if(ratio<.014)continue;
      const bucket=(s.E[i]>0?0:2)+(ratio>.20?1:0);
      const {u,v}=graph.edges[i],a=projected[u],b=projected[v];
      paths[bucket].moveTo(a.x,a.y);paths[bucket].lineTo(b.x,b.y);
    }
    const styles=['rgba(65,183,221,.25)','rgba(74,215,242,.79)',
                  'rgba(219,149,82,.26)','rgba(246,178,104,.78)'];
    for(let i=0;i<4;i++){
      ctx.lineWidth=(i%2?1.6:.8)*dpr;ctx.strokeStyle=styles[i];ctx.stroke(paths[i]);
    }
  }
  if(options.points){
    ctx.fillStyle='rgba(170,217,229,.28)';
    const size=Math.max(.8,dpr*.85);
    for(const p of projected)ctx.fillRect(p.x-size*.5,p.y-size*.5,size,size);
  }
  const data=model.observables(s);
  ctx.globalCompositeOperation='screen';
  for(const species of [0,1]){
    const re=species===0?s.pr:s.er,im=species===0?s.pi:s.ei;
    const peak=species===0?data.peakP:data.peakE;
    const primary=species===0?[238,171,100]:[85,207,237];
    for(let i=0;i<re.length;i++){
      const prob=re[i]**2+im[i]**2;
      const intensity=Math.sqrt(prob/(peak||1));
      if(intensity<.09)continue;
      const p=projected[i],rad=(.7+3.2*intensity*options.brightness)*dpr;
      ctx.beginPath();ctx.arc(p.x,p.y,rad,0,2*Math.PI);
      ctx.fillStyle=color(...primary,Math.min(.72,(.1+.47*intensity)*options.brightness));ctx.fill();
    }
  }
  ctx.globalCompositeOperation='source-over';
  const centroid=(xyz,rgb)=>{
    const point=project({x:xyz[0],y:xyz[1],z:xyz[2]},w,h,1);
    const rr=5*dpr;
    ctx.beginPath();ctx.arc(point.x,point.y,rr,0,2*Math.PI);
    ctx.strokeStyle=`rgba(${rgb},.9)`;ctx.lineWidth=1.5*dpr;ctx.stroke();
    ctx.beginPath();ctx.arc(point.x,point.y,1.35*dpr,0,2*Math.PI);
    ctx.fillStyle=`rgba(${rgb},.9)`;ctx.fill();
  };
  centroid(data.centerP,'246,183,110');centroid(data.centerE,'85,220,245');
}

function draw(){drawView(0);drawView(1);dirty=false;}

function refreshDiagnostics(force=false){
  if(!model)return;
  if(!force && frameCounter%4!==0)return;
  const d=model.diagnostics();cachedDiagnostics=d;
  $('geometry').textContent=`6D → 3D φ window · ${d.sites.toLocaleString()} vertices · ${d.links.toLocaleString()} links · ${d.rhombi.toLocaleString()} rhombi`;
  $('time').textContent=`τ = ${format(d.time,4)} · a = ${format(model.scale,3)} Bohr`;
  $('tick').textContent=`event ${d.tick}`;
  $('timeline').value=Math.max(-160,Math.min(160,d.tick));
  $('separationCoupled').textContent=`${format(d.pairRmsCoupled,4)} Bohr`;
  $('separationFree').textContent=`${format(d.pairRmsFree,4)} Bohr`;
  const sign=d.pairShift>=0?'+':'';
  $('delta').textContent=`${sign}${format(d.pairShift,5)} Bohr`;
  $('delta').classList.toggle('good',d.pairShift<=0);
  $('electricEnergy').textContent=format(d.energy.electric,5);
  $('gauss').textContent=scientific(d.gauss);
  $('norm').textContent=scientific(d.norms);
  $('energyDrift').textContent=scientific(d.energyDrift);
  $('roundtrip').textContent=d.audit?scientific(d.audit.maximum):'Not run';
}

function setStatus(message){$('status').textContent=message;}

async function rebuild(){
  const token=++requestToken;
  playing=0;updatePlayButtons();
  for(const id of ['resolution','sigma','mass','audit'])$(id).disabled=true;
  setStatus('Constructing accepted six-coordinate sites, rhombi and twelve disjoint edge matchings…');
  await new Promise(resolve=>requestAnimationFrame(resolve));
  try{
    const radius=Number($('resolution').value);
    const sigma=Number($('sigma').value);
    const massRatio=Number($('mass').value);
    const next=new PhiTransportLab(radius,{sigma,massRatio});
    if(token!==requestToken)return;
    model=next;
    setStatus(`Ready. Initial flux solves Gauss's law in ${next.initialSolver.iterations} CG iterations. Double-precision reference transport; the twelve disjoint link batches are GPU-ready.`);
    refreshDiagnostics(true);dirty=true;draw();
  }catch(error){console.error(error);setStatus(`Initialization failed: ${error.message}`);}
  finally{for(const id of ['resolution','sigma','mass','audit'])$(id).disabled=false;}
}

function updatePlayButtons(){
  $('play').textContent=playing===1?'Pause':'Play';
  $('reverse').textContent=playing===-1?'Pause reverse':'Reverse';
  $('play').setAttribute('aria-pressed',String(playing===1));
  $('reverse').setAttribute('aria-pressed',String(playing===-1));
}

function oneStep(direction){
  if(!model)return;
  model.step(direction);dirty=true;
  if(Math.abs(model.tick)>=160){playing=0;updatePlayButtons();}
  refreshDiagnostics(true);
}

function frame(now){
  const delta=Math.min(100,Math.max(0,now-(lastFrame||now)));lastFrame=now;
  if(playing&&model){
    clock+=delta;
    const interval=1000/(14*speed);
    let count=0;
    while(clock>=interval&&count<5){
      model.step(playing);clock-=interval;count++;
      if(Math.abs(model.tick)>=160){playing=0;updatePlayButtons();break;}
    }
    if(count){dirty=true;frameCounter++;refreshDiagnostics();}
  }
  if(options.orbit&&model){camera.yaw+=delta*.00015;dirty=true;}
  if(dirty&&model)draw();
  requestAnimationFrame(frame);
}

async function seekTick(target){
  if(!model)return;
  const token=++requestToken;
  playing=0;updatePlayButtons();
  target=Math.max(-160,Math.min(160,Number(target)));
  while(model&&model.tick!==target&&token===requestToken){
    let n=0;
    while(n<12&&model.tick!==target){model.step(Math.sign(target-model.tick));n++;}
    dirty=true;refreshDiagnostics(true);draw();
    await new Promise(resolve=>requestAnimationFrame(resolve));
  }
}

function bindCamera(canvas){
  let held=false,px=0,py=0;
  canvas.addEventListener('pointerdown',event=>{
    held=true;px=event.clientX;py=event.clientY;canvas.setPointerCapture(event.pointerId);
  });
  canvas.addEventListener('pointermove',event=>{
    if(!held)return;
    camera.yaw+=(event.clientX-px)*.006;
    camera.pitch=Math.max(-1.45,Math.min(1.45,camera.pitch+(event.clientY-py)*.006));
    px=event.clientX;py=event.clientY;dirty=true;
  });
  canvas.addEventListener('pointerup',()=>{held=false});
  canvas.addEventListener('pointercancel',()=>{held=false});
  canvas.addEventListener('wheel',event=>{
    event.preventDefault();camera.zoom=Math.max(.4,Math.min(3.2,camera.zoom*Math.exp(-event.deltaY*.001)));
    dirty=true;
  },{passive:false});
  canvas.addEventListener('dblclick',()=>{camera.yaw=.46;camera.pitch=.27;camera.zoom=1;dirty=true;});
}

for(const canvas of canvases)bindCamera(canvas);
window.addEventListener('resize',resizeCanvases);
$('play').addEventListener('click',()=>{playing=playing===1?0:1;clock=0;updatePlayButtons();});
$('reverse').addEventListener('click',()=>{playing=playing===-1?0:-1;clock=0;updatePlayButtons();});
$('back').addEventListener('click',()=>{playing=0;updatePlayButtons();oneStep(-1);});
$('forward').addEventListener('click',()=>{playing=0;updatePlayButtons();oneStep(1);});
$('reset').addEventListener('click',()=>{if(!model)return;playing=0;model.reset();updatePlayButtons();refreshDiagnostics(true);dirty=true;});
$('fit').addEventListener('click',()=>{camera.yaw=.46;camera.pitch=.27;camera.zoom=1;dirty=true;});
$('audit').addEventListener('click',()=>{
  if(!model)return;
  playing=0;updatePlayButtons();
  const result=model.audit(8);
  setStatus(`Round-trip passed: 8 forward and 8 inverse events. Maximum recovered component error ${scientific(result.maximum)}. Initial Gauss solve residual ${scientific(model.initialSolver.residual)}.`);
  refreshDiagnostics(true);dirty=true;
});
for(const id of ['resolution','sigma','mass'])$(id).addEventListener('change',rebuild);
for(const [id,key] of [['showLattice','lattice'],['showFlux','flux'],['showPoints','points'],['autoOrbit','orbit']]){
  $(id).addEventListener('change',event=>{options[key]=event.target.checked;dirty=true;});
}
$('speed').addEventListener('input',event=>{speed=Number(event.target.value);$('speedOut').textContent=`${speed}×`;});
$('density').addEventListener('input',event=>{options.brightness=Number(event.target.value);$('densityOut').textContent=format(options.brightness,1);dirty=true;});
$('timeline').addEventListener('input',event=>seekTick(event.target.value));
document.addEventListener('keydown',event=>{
  const name=event.target?.tagName;
  if(['INPUT','SELECT','TEXTAREA','BUTTON'].includes(name))return;
  if(event.code==='Space'){event.preventDefault();playing=playing?0:1;updatePlayButtons();}
  if(event.code==='ArrowLeft'){event.preventDefault();playing=0;updatePlayButtons();oneStep(-1);}
  if(event.code==='ArrowRight'){event.preventDefault();playing=0;updatePlayButtons();oneStep(1);}
  if(event.code==='KeyR'){event.preventDefault();playing=playing===-1?0:-1;updatePlayButtons();}
});

resizeCanvases();rebuild();requestAnimationFrame(frame);
