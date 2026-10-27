/* Small data-only UI. No WolfSymb engine, backend scripts, or network access. */
(() => {
 'use strict';
 const host=acquireVsCodeApi(),$=id=>document.getElementById(id),fields=new Map(),slots=new Map();
 let state=null,pending=false,sequence=-1;
 const node=(tag,text)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=String(text);return n};
 const terminal=s=>['completed','failed','cancelled','disposed'].includes(s);
 function command(kind,payload={}){
  if(!state||pending||terminal(state.state))return;
  pending=true;$('ack').textContent='Awaiting acknowledgement…';
  host.postMessage({type:'command',command:{kind,payload,run_id:state.run_id,expected_revision:state.requested_revision,command_id:crypto.randomUUID()}});
 }
 for(const action of ['pause','resume','stop']){const b=node('button',action);b.id=action;b.onclick=()=>command(action);$('actions').append(b)}
 const apply=node('button','Apply edits');apply.id='apply';apply.onclick=()=>{
  const changes=Object.create(null);for(const [key,f] of fields)if(f.dirty){changes[key]=f.spec.kind==='select'||f.spec.digits?f.input.value:Number(f.input.value)}
  if(Object.keys(changes).length)command('set',changes);
 };$('actions').append(apply);
 function render(s){
  if(state&&s.run_id!==state.run_id)return;if(s.sequence<sequence)return;
  if(state)s.requested_revision=Math.max(s.requested_revision,state.requested_revision);
  state=s;sequence=s.sequence;
  $('state').textContent=`${s.state} · requested ${s.requested_revision} · applied ${s.applied_revision}`;
  for(const b of $('actions').children)b.disabled=terminal(s.state)||pending;
  for(const [key,spec] of Object.entries(s.controls)){
   let f=fields.get(key);
   if(!f){
    const label=node('label');label.append(node('span',spec.label||key));
    const input=node(spec.kind==='select'?'select':spec.kind==='button'?'button':'input');input.dataset.control=key;input.setAttribute('aria-label',spec.label||key);
    if(spec.kind==='select')for(const value of spec.options){const o=node('option',value);o.value=value;input.append(o)}
    if(spec.kind==='slider'||spec.kind==='number'){input.type=spec.kind==='slider'?'range':spec.digits?'text':'number';if(!spec.digits){input.min=spec.minimum;input.max=spec.maximum;input.step=spec.step||'any'}}
    if(spec.kind==='button'){input.textContent=spec.label||key;input.onclick=()=>command('press',{key})}
    f={input,dirty:false,spec,value:node('small')};input.oninput=()=>{f.dirty=true};label.append(input,f.value);fields.set(key,f);$('controls').append(label);
   }
   f.spec=spec;f.input.disabled=terminal(s.state)||pending;
   if(spec.kind!=='button'&&!f.dirty&&document.activeElement!==f.input)f.input.value=spec.value;
   f.value.textContent=` Applied: ${spec.value}`;
  }
  for(const [key,v] of Object.entries(s.canvas.slots)){
   let slot=slots.get(key);if(!slot){const box=node('section'),title=node('h3',key),body=node('div');box.append(title,body);$('slots').append(box);slot={box,body};slots.set(key,slot)}
   const body=slot.body;
   if(v.kind==='series'&&Array.isArray(v.points)&&v.points.length<=10000){
    if(!slot.svg){slot.svg=document.createElementNS('http://www.w3.org/2000/svg','svg');slot.svg.setAttribute('viewBox','0 0 600 180');slot.svg.setAttribute('role','img');slot.svg.setAttribute('aria-label',key);slot.line=document.createElementNS(slot.svg.namespaceURI,'polyline');slot.line.setAttribute('fill','none');slot.line.setAttribute('stroke','#3184ce');slot.line.setAttribute('stroke-width','2');slot.svg.append(slot.line);body.replaceChildren(slot.svg)}
    const p=v.points.filter(p=>Array.isArray(p)&&p.length===2&&p.every(Number.isFinite));
    const xs=p.map(p=>p[0]),ys=p.map(p=>p[1]),a=Math.min(...xs),b=Math.max(...xs),c=Math.min(...ys),d=Math.max(...ys);
    const scale=(x,a,b)=>a===b?.5:Number.isFinite(b-a)?(x-a)/(b-a):(x/2-a/2)/(b/2-a/2);
    slot.line.setAttribute('points',p.map(p=>`${10+580*scale(p[0],a,b)},${170-160*scale(p[1],c,d)}`).join(' '));
   }else if(v.kind==='progress'){if(!slot.progress){slot.progress=node('progress');slot.progress.max=1;slot.progress.setAttribute('aria-label',key);body.replaceChildren(slot.progress)}if(v.value===null)slot.progress.removeAttribute('value');else slot.progress.value=v.value}
   else if(v.kind==='text')body.textContent=v.text;
   else if(v.kind==='metric')body.textContent=typeof v.value==='object'?JSON.stringify(v.value):String(v.value);
   else if(v.kind==='table')body.textContent=JSON.stringify({columns:v.columns,rows:v.rows});
   else if(v.kind==='figure')body.textContent='Portable figure retained by the runtime; use its HTML export for the full renderer.';
  }
  if(s.error)$('error').textContent=s.error;
  const last=s.commands?.at(-1);if(last&&!pending)$('ack').textContent=`${last.kind}: ${last.status}`;
 }
 window.addEventListener('message',({data})=>{
  if(data.kind==='snapshot')render(data.snapshot);
  if(data.kind==='ack'){
   pending=false;if(state)state.requested_revision=Math.max(state.requested_revision,data.ack.revision||0);
   if(data.ack.kind==='set')for(const f of fields.values())f.dirty=false;
   $('error').textContent='';$('ack').textContent=`${data.ack.kind}: ${data.ack.status}`;if(state)render(state);
  }
  if(data.kind==='error'){pending=false;$('error').textContent=data.message;if(state)render(state)}
 });
 host.postMessage({type:'ready'});
})();
