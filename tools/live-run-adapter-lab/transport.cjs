'use strict';
const http=require('node:http');
const crypto=require('node:crypto');
const TERMINAL=new Set(['completed','cancelled','failed','disposed']);
function endpoint(text){
  const u=new URL(text);
  if(u.protocol!=='http:'||u.hostname!=='127.0.0.1'||!u.port||u.username||u.password||u.search||u.hash||
     !/^\/[a-f0-9]{48}\/[a-f0-9]{32}\/$/.test(u.pathname))throw Error('Use the exact local run URL from session.serve(run).');
  return u;
}
function request(base,route,payload,signal){
  const body=payload===undefined?null:JSON.stringify(payload);
  if(body && Buffer.byteLength(body)>16384)return Promise.reject(Error('Command exceeds adapter budget'));
  return new Promise((resolve,reject)=>{
    const req=http.request(new URL(route,base),{method:body?'POST':'GET',signal,
      headers:body?{'Origin':base.origin,'Content-Type':'application/json','Content-Length':Buffer.byteLength(body)}:{}},res=>{
      let size=0,chunks=[];
      res.on('data',chunk=>{size+=chunk.length;if(size>18*1024*1024){res.destroy();reject(Error('Snapshot exceeds adapter budget'))}else chunks.push(chunk)});
      res.on('error',()=>reject(Error('Local transport interrupted')));
      res.on('end',()=>{
        if(res.statusCode!==200){reject(Error('Local transport rejected request ('+res.statusCode+')'));return}
        try{resolve(JSON.parse(Buffer.concat(chunks).toString('utf8')))}catch{reject(Error('Invalid snapshot response'))}
      });
    });
    req.setTimeout(2000,()=>req.destroy(Error('Local transport timed out')));
    // Error text is intentionally sanitized: never expose/log a capability URL.
    req.on('error',()=>reject(Error('Local transport unavailable')));
    if(body)req.write(body);req.end();
  });
}
function validate(s,id){
  if(!s||s.schema!=='wolfsymb.live-run/1'||s.run_id!==id||!Number.isSafeInteger(s.sequence)||s.sequence<0||
    !Number.isSafeInteger(s.requested_revision)||!Number.isSafeInteger(s.applied_revision)||
    !['created','running','pausing','paused','stopping',...TERMINAL].includes(s.state)||
    !s.canvas||s.canvas.schema!=='wolfsymb.live/1'||s.canvas.run_id!==id||
    !s.canvas.slots||Array.isArray(s.canvas.slots)||typeof s.canvas.slots!=='object'||Object.keys(s.canvas.slots).length>256||
    !s.controls||Array.isArray(s.controls)||typeof s.controls!=='object'||Object.keys(s.controls).length>32)
    throw Error('Unsupported or mismatched live-run snapshot');
  for(const [key,c] of Object.entries(s.controls))if(key.length>256||!c||!['slider','number','select','button'].includes(c.kind))throw Error('Unsupported control declaration');
  for(const c of Object.values(s.controls))if(c.kind==='select'&&(!Array.isArray(c.options)||c.options.length>32||!c.options.every(x=>typeof x==='string')))throw Error('Invalid selector');
  return s;
}
class Connection{
  constructor(url,emit){
    this.base=endpoint(url);this.id=this.base.pathname.split('/')[2];this.view=crypto.randomUUID();this.emit=emit;
    this.closed=false;this.busy=false;this.latest=null;this.timer=null;this.abort=new AbortController();
  }
  start(){if(this.started||this.closed)return;this.started=true;void this.poll()}
  async poll(){
    if(this.closed)return;
    try{
      const s=validate(await request(this.base,'snapshot?view='+this.view,undefined,this.abort.signal),this.id);
      if(!this.closed && (!this.latest||s.sequence>=this.latest.sequence)){
        this.latest=s;this.emit({kind:'snapshot',snapshot:s});
      }
      if(TERMINAL.has(s.state))return;
    }catch{if(!this.closed)this.emit({kind:'error',message:'Disconnected or incompatible backend. Close and explicitly attach again.'});return}
    if(!this.closed)this.timer=setTimeout(()=>this.poll(),100);
  }
  async command(message){
    if(this.closed||!this.latest)throw Error('No attached run');
    if(this.busy)throw Error('A command is still being acknowledged');
    if(!message||!['set','press','pause','resume','stop'].includes(message.kind)||message.run_id!==this.id||
       !Number.isSafeInteger(message.expected_revision)||typeof message.command_id!=='string'||
       !/^[A-Za-z0-9_-]{1,64}$/.test(message.command_id)||!message.payload||Array.isArray(message.payload)||typeof message.payload!=='object')throw Error('Invalid command');
    // Never forward extra webview fields, endpoints or code.
    const payload={kind:message.kind,run_id:this.id,expected_revision:message.expected_revision,
      command_id:message.command_id,payload:message.payload};
    this.busy=true;
    try{return await request(this.base,'command',payload,this.abort.signal)}finally{this.busy=false}
  }
  close(){
    if(this.closing)return this.closing;
    this.closed=true;clearTimeout(this.timer);this.abort.abort();
    // Detach this view only; the runtime applies its last-view grace policy.
    this.closing=request(this.base,'detach',{view:this.view}).catch(()=>{});
    return this.closing;
  }
}
module.exports={endpoint,request,validate,Connection};
