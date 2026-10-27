/* Original host adapter: all commands are data; only the backend applies values. */
(() => {
  'use strict';
  const $=id=>document.getElementById(id), viewId=crypto.randomUUID(), controls=new Map();
  const canvas=WolfLive.mount($('canvas'));let latest=null,closed=false,timer=null,editTimer=null,draft={},sending=false;
  const base=new URL('.',location.href);
  async function request(part,payload){
    const response=await fetch(new URL(part,base),payload===undefined?{cache:'no-store'}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(payload)});
    const result=await response.json();if(!response.ok)throw Error(result.error||'Transport failed');return result;
  }
  async function command(kind,payload={}){
    if(!latest)return;
    return request('command',{kind,payload,run_id:latest.run_id,expected_revision:latest.requested_revision,command_id:crypto.randomUUID()});
  }
  function report(error){$('error').textContent=error.message||String(error)}
  async function sendEdits(){
    clearTimeout(editTimer);if(sending||!Object.keys(draft).length||!latest)return;
    const changes=draft;draft={};sending=true;
    try{const ack=await command('set',changes);latest.requested_revision=ack.revision;$('commands').textContent=`Accepted edit ${ack.revision}; awaiting checkpoint`; $('error').textContent='';}
    catch(error){report(error)}finally{sending=false;if(Object.keys(draft).length)editTimer=setTimeout(sendEdits,120)}
  }
  function edit(key,value){draft[key]=value;clearTimeout(editTimer);editTimer=setTimeout(sendEdits,120)}
  function render(s){
    if(latest && (latest.run_id!==s.run_id||s.sequence<latest.sequence))return;
    // A GET already in flight may predate a concurrently accepted POST.
    if(latest)s.requested_revision=Math.max(s.requested_revision,latest.requested_revision);
    latest=s;
    $('status').textContent=`${s.state} · requested revision ${s.requested_revision} · applied revision ${s.applied_revision}`;
    const terminal=['completed','failed','cancelled','disposed'].includes(s.state);
    for(const id of ['pause','resume','stop'])$(id).disabled=terminal||s.state==='stopping';
    $('pause').disabled||=s.state==='paused'||s.state==='pausing';$('resume').disabled||=s.state!=='paused'&&s.state!=='pausing';
    for(const [key,spec] of Object.entries(s.controls)){
      let c=controls.get(key);
      if(!c){
        const label=document.createElement('label'),name=document.createElement('span');name.textContent=spec.label;label.append(name);
        let input=document.createElement(spec.kind==='select'?'select':spec.kind==='button'?'button':'input');input.dataset.control=key;input.setAttribute('aria-label',spec.label);
        if(spec.kind==='select')for(const choice of spec.options){const o=document.createElement('option');o.value=choice;o.textContent=choice;input.append(o)}
        if(spec.kind==='slider'||spec.kind==='number'){
          input.type=spec.kind==='slider'?'range':spec.digits?'text':'number';
          if(!spec.digits){input.min=spec.minimum;input.max=spec.maximum;input.step=spec.step||'any'}
        }
        if(spec.kind==='button'){input.textContent=spec.label;input.onclick=()=>command('press',{key}).catch(report)}
        else input.addEventListener(spec.kind==='slider'?'input':'change',()=>edit(key,spec.kind==='select'||spec.digits?input.value:Number(input.value)));
        label.append(input);const value=document.createElement('output');label.append(value);
        const policy=document.createElement('small');policy.textContent=spec.policy+(spec.digits?` · ${spec.digits}-digit text`:'');label.append(policy);
        $('controls').append(label);c={input,value};controls.set(key,c);
      }
      c.input.disabled=terminal||s.state==='stopping';
      if(spec.kind!=='button'&&document.activeElement!==c.input&&!Object.hasOwn(draft,key))c.input.value=spec.value;
      c.value.textContent=`applied: ${spec.value}`;
    }
    const last=s.commands.at(-1);if(last)$('commands').textContent=`${last.kind}: ${last.status} · revision ${last.revision} · ${s.commands.length} command(s)`;
    if(s.error)$('error').textContent=s.error;
    canvas.update(s.canvas);
    if(terminal)closed=true;
  }
  async function poll(){
    if(closed)return;
    try{render(await request('snapshot?view='+encodeURIComponent(viewId)))}catch(error){report(error)}
    if(!closed)timer=setTimeout(poll,100);
  }
  for(const id of ['pause','resume','stop'])$(id).onclick=()=>command(id).catch(report);
  $('dispose').onclick=async()=>{try{await request('dispose',{});closed=true;clearTimeout(timer);clearTimeout(editTimer);for(const e of document.querySelectorAll('button,input,select'))e.disabled=true;$('status').textContent='disposed · final snapshot retained'}catch(e){report(e)}};
  window.addEventListener('pagehide',()=>{closed=true;clearTimeout(timer);clearTimeout(editTimer);navigator.sendBeacon(new URL('detach',base),new Blob([JSON.stringify({view:viewId})],{type:'application/json'}));canvas.destroy()},{once:true});
  poll();
})();
