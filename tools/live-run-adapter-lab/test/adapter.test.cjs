'use strict';
const {test}=require('node:test'),assert=require('node:assert/strict'),http=require('node:http');
const {endpoint,request,validate,Connection}=require('../transport.cjs');
const token='a'.repeat(48),id='b'.repeat(32),prefix='/'+token+'/'+id+'/';
const frame=(sequence=1)=>({schema:'wolfsymb.live-run/1',run_id:id,sequence,requested_revision:0,applied_revision:0,state:'running',controls:{},canvas:{schema:'wolfsymb.live/1',run_id:id,slots:{}},commands:[]});
async function server(fn){const s=http.createServer(fn);await new Promise(r=>s.listen(0,'127.0.0.1',r));return {s,url:`http://127.0.0.1:${s.address().port}${prefix}`,close:()=>new Promise(r=>{s.close(r);s.closeAllConnections()})}}
const delay=ms=>new Promise(r=>setTimeout(r,ms));
test('only exact IPv4 loopback capabilities are accepted',()=>{
 assert.equal(endpoint('http://127.0.0.1:1234'+prefix).hostname,'127.0.0.1');
 for(const url of ['https://127.0.0.1:1234'+prefix,'http://example.com:1234'+prefix,'http://localhost:1234'+prefix,'http://127.0.0.1:1234'+prefix+'?next=x','http://u:p@127.0.0.1:1234'+prefix,'http://127.0.0.1:1234/x/'])assert.throws(()=>endpoint(url));
});
test('protocol mismatch and cross-run frames fail closed',()=>{
 validate(frame(),id);for(const s of [{...frame(),schema:'future/2'},{...frame(),run_id:'c'.repeat(32)},{...frame(),sequence:-1},{...frame(),controls:{x:{kind:'executeCode'}}}])assert.throws(()=>validate(s,id));
});
test('redirects are not followed and errors do not reveal capabilities',async()=>{
 let count=0;const fixture=await server((req,res)=>{count++;res.writeHead(302,{Location:'http://example.invalid/'+token});res.end()});
 try{await assert.rejects(request(endpoint(fixture.url),'snapshot'),error=>!error.message.includes(token));assert.equal(count,1)}finally{await fixture.close()}
});
test('commands are bounded and preserve IDs/revisions; extra fields are not forwarded',async()=>{
 let received;const fixture=await server((req,res)=>{let body='';req.on('data',x=>body+=x);req.on('end',()=>{received={origin:req.headers.origin,value:JSON.parse(body)};res.end(JSON.stringify({status:'accepted'}))})});
 const c=new Connection(fixture.url,()=>{});c.latest=frame();
 try{
  const cmd={kind:'set',run_id:id,expected_revision:0,command_id:'unique',payload:{x:1},url:'https://evil.invalid'};
  await c.command(cmd);assert.equal(received.origin,new URL(fixture.url).origin);assert.equal(received.value.url,undefined);assert.equal(received.value.command_id,'unique');
  await assert.rejects(c.command({...cmd,run_id:'wrong'}));await assert.rejects(c.command({...cmd,kind:'execute'}));
  await assert.rejects(c.command({...cmd,payload:{x:'x'.repeat(17000)}}));
 }finally{await c.close();await fixture.close()}
});
test('one polling loop, stale snapshot rejection, bounded command concurrency, disposal',async()=>{
 let gets=0,detaches=0,commands=0;const frames=[];
 const fixture=await server((req,res)=>{
  if(req.url.includes('snapshot')){gets++;res.end(JSON.stringify(frame(gets===1?2:1)))}
  else if(req.url.endsWith('detach')){detaches++;res.end('{}')}
  else{commands++;setTimeout(()=>res.end('{"status":"accepted"}'),80)}
 });
 const c=new Connection(fixture.url,m=>frames.push(m));
 try{
  c.start();c.start();await delay(150);assert.equal(frames.filter(m=>m.kind==='snapshot').length,1);
  const cmd={kind:'pause',run_id:id,expected_revision:0,command_id:'p',payload:{}};
  const running=c.command(cmd);await assert.rejects(c.command({...cmd,command_id:'p2'}));await running;
  await c.close();await c.close();const before=gets;await delay(150);assert.equal(gets,before);assert.equal(detaches,1);assert.equal(commands,1);
 }finally{await c.close();await fixture.close()}
});
test('release is blocked and there is no runtime or Wolfbook extension dependency',()=>{
 const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process');
 const p=require('../package.json');assert.equal(p.private,true);assert.equal(p.dependencies,undefined);assert.equal(p.extensionDependencies,undefined);assert.equal(p.extensionPack,undefined);
 assert.equal(spawnSync(process.execPath,[path.join(__dirname,'../release-blocked.cjs')]).status,1);
 assert(!fs.readFileSync(path.join(__dirname,'../media/panel.js'),'utf8').includes('fetch('));
});
test('extension lifecycle keeps capabilities out of the webview and detaches on close',async()=>{
 const {activate,deactivate}=require('../extension.cjs');let attach,receiver,dispose,html;
 const fixture=await server((req,res)=>res.end('{}'));
 const panel={dispose(){dispose?.()},webview:{asWebviewUri:x=>String(x),postMessage:async()=>true,onDidReceiveMessage:fn=>{receiver=fn;return{dispose(){}}},set html(value){html=value}},onDidDispose:fn=>dispose=fn};
 const api={workspace:{isTrusted:true},ViewColumn:{Beside:2},Uri:{joinPath:(...x)=>x.join('/')},commands:{registerCommand:(id,fn)=>{attach=fn;return{dispose(){}}}},window:{showInputBox:async()=>fixture.url,createWebviewPanel:()=>panel,showErrorMessage(){throw Error('unexpected')}}};
 try{const context={subscriptions:[],extensionUri:'/isolated-extension'};activate(context,api);await attach();assert.equal(context.subscriptions.length,2);assert(!html.includes(token));assert(html.includes("connect-src 'none'"));assert.equal(typeof receiver,'function');dispose();await deactivate()}finally{await fixture.close()}
});
test('repeated close waits for the same outstanding detach',async()=>{
 let detached=false;const fixture=await server((req,res)=>setTimeout(()=>{detached=true;res.end('{}')},80));
 try{const c=new Connection(fixture.url,()=>{});const first=c.close(),second=c.close();assert.equal(first,second);await second;assert(detached)}finally{await fixture.close()}
});
test('private API enforces trust and panel limits without accumulating subscriptions',async()=>{
 const {activate,deactivate}=require('../extension.cjs');const fixture=await server((req,res)=>res.end('{}'));
 let made=0;
 const api={workspace:{isTrusted:true},ViewColumn:{Beside:2},Uri:{joinPath:(...x)=>x.join('/')},commands:{registerCommand:()=>({dispose(){}})},window:{createWebviewPanel:()=>{
  made++;let done;return{dispose(){done?.()},onDidDispose(fn){done=fn},webview:{asWebviewUri:x=>String(x),postMessage:async()=>true,onDidReceiveMessage:()=>({dispose(){}})}}
 }}};
 const context={subscriptions:[],extensionUri:'/fixture'},handles=activate(context,api);
 try{
  api.workspace.isTrusted=false;assert.throws(()=>handles.attachLocalRun(fixture.url));assert.equal(made,0);api.workspace.isTrusted=true;
  for(let i=0;i<30;i++){const p=handles.attachLocalRun(fixture.url);p.dispose()}
  assert.equal(context.subscriptions.length,2);assert.equal(handles.activeCount,0);
  for(let i=0;i<4;i++)handles.attachLocalRun(fixture.url);assert.throws(()=>handles.attachLocalRun(fixture.url));
  await deactivate();assert.equal(handles.activeCount,0);assert.throws(()=>handles.attachLocalRun(fixture.url));
 }finally{await deactivate();await fixture.close()}
});
