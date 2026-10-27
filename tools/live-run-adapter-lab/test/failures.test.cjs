'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const http=require('node:http');
const {endpoint,request,Connection}=require('../transport.cjs');
const token='a'.repeat(48),id='b'.repeat(32);
async function fixture(handler){
 const server=http.createServer(handler);await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
 return {url:`http://127.0.0.1:${server.address().port}/${token}/${id}/`,close:()=>new Promise(resolve=>{server.close(resolve);server.closeAllConnections()})};
}
const frame={schema:'wolfsymb.live-run/1',run_id:id,sequence:1,requested_revision:0,applied_revision:0,state:'running',controls:{},canvas:{schema:'wolfsymb.live/1',run_id:id,slots:{}}};
test('malformed, truncated and oversized responses reject without leaking capability',async()=>{
 for(const mode of ['malformed','truncated','oversized']){
  const f=await fixture((req,res)=>{
   if(mode==='malformed')res.end('{');
   if(mode==='truncated'){res.writeHead(200,{'Content-Length':1000});res.end('{}')}
   if(mode==='oversized')res.end(Buffer.alloc(18*1024*1024+1,32));
  });
  try{await assert.rejects(request(endpoint(f.url),'snapshot'),error=>!error.message.includes(token))}finally{await f.close()}
 }
});
test('backend failure freezes last snapshot and stops polling; close aborts in-flight commands',async()=>{
 let snapshots=0,commandReceived;
 const commandStarted=new Promise(resolve=>commandReceived=resolve);
 const messages=[];
 const f=await fixture((req,res)=>{
  if(req.url.includes('snapshot')){snapshots++;res.end(snapshots===1?JSON.stringify(frame):'{')}
  else if(req.url.endsWith('command'))commandReceived();
  else res.end('{}');
 });
 const c=new Connection(f.url,m=>messages.push(m));
 try{
  await c.poll();clearTimeout(c.timer);
  await c.poll();
  assert.equal(c.latest.sequence,1);assert.equal(messages.at(-1).kind,'error');
  const count=snapshots;await new Promise(resolve=>setTimeout(resolve,150));assert.equal(snapshots,count);
  const command=c.command({kind:'pause',run_id:id,expected_revision:0,command_id:'pause',payload:{}});
  const rejected=assert.rejects(command);
  await commandStarted;await c.close();await rejected;
  assert.equal(c.busy,false);assert.equal(c.closed,true);
 }finally{await c.close();await f.close()}
});
