/* Runs inside the actual VS Code Extension Development Host, no mock VS Code API. */
'use strict';
const vscode=require('vscode'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
async function until(fn,label,ms=15000){const stop=Date.now()+ms;while(Date.now()<stop){const v=await fn();if(v)return v;await sleep(30)}throw Error('Timed out: '+label)}
exports.run=async()=>{
 const folder=process.env.LIVE_ADAPTER_NATIVE_FIXTURE;
 const read=()=>JSON.parse(fs.readFileSync(path.join(folder,'states.json'),'utf8'));
 const urls=JSON.parse(fs.readFileSync(path.join(folder,'urls.json'),'utf8'));
 const extension=vscode.extensions.getExtension('wolfsymb-dev.live-run-adapter-lab');
 assert(extension);const api=await extension.activate();const checks=[];
 try{
  assert(vscode.workspace.isTrusted);assert(!vscode.extensions.getExtension('wolfbook.wolfbook'));
  assert.equal(api.activeCount,0);checks.push('isolated trusted host; no Wolfbook extension loaded');
  const panel=api.attachLocalRun(urls[0]);assert.equal(api.activeCount,1);
  // Inject a test-owned DOM driver under the panel's existing nonce. It clicks
  // real production controls and uses the real VS Code message API. No test
  // commands or source execution hooks are added to the shipped panel script.
  const nonce=panel.webview.html.match(/nonce-([a-f0-9]+)/)[1];
  const driver=`const realHost=acquireVsCodeApi();window.acquireVsCodeApi=()=>realHost;
    window.addEventListener('error',e=>realHost.postMessage({nativeTest:'error',message:e.message}));
    window.addEventListener('unhandledrejection',e=>realHost.postMessage({nativeTest:'error',message:String(e.reason)}));
    window.addEventListener('load',async()=>{
      const wait=async f=>{const end=Date.now()+15000;while(Date.now()<end){if(f())return;await new Promise(r=>setTimeout(r,25))}throw Error('DOM wait timed out')};
      try{
        await wait(()=>document.querySelector('[data-control=drive]')&&!document.querySelector('#pause').disabled);
        const control=document.querySelector('[data-control=drive]');
        document.querySelector('#pause').click();
        await wait(()=>document.querySelector('#state').textContent.startsWith('paused')&&!document.querySelector('#apply').disabled);
        control.value='.4';control.dispatchEvent(new Event('input',{bubbles:true}));document.querySelector('#apply').click();
        await wait(()=>document.querySelector('#state').textContent.includes('applied 1')&&!document.querySelector('#resume').disabled);
        if(control!==document.querySelector('[data-control=drive]'))throw Error('Control DOM replaced');
        document.querySelector('#resume').click();await wait(()=>document.querySelector('#state').textContent.startsWith('running'));
        realHost.postMessage({nativeTest:'done'});
      }catch(e){realHost.postMessage({nativeTest:'error',message:e.message})}
    });`;
  let outcome=null;
  const listener=panel.webview.onDidReceiveMessage(m=>{if(m.nativeTest)outcome=m});
  panel.webview.html=panel.webview.html.replace('<h1>',`<script nonce="${nonce}">${driver}</script><h1>`);
  await until(()=>outcome,'native webview controls');assert.equal(outcome.nativeTest,'done',outcome.message);
  assert.equal(read()[0].applied_revision,1);checks.push('real webview resource/CSP/message path; pause/edit/resume; stable control DOM');listener.dispose();
  const peer=api.attachLocalRun(urls[0]);await until(()=>peer.visible,'second panel visible');await sleep(400);
  panel.dispose();await sleep(1300);assert.equal(read()[0].state,'running');checks.push('closing one of two real panels preserves run');
  const other=api.attachLocalRun(urls[1]);await sleep(400);assert.equal(api.activeCount,2);
  peer.dispose();await until(()=>read()[0].state==='cancelled','last-view cancellation');
  assert.equal(read()[1].state,'running');checks.push('last-view cancellation isolates the other run');
  // Repeated opening/closing of terminal snapshots must not accumulate context
  // subscriptions, polling loops, or hidden active panels.
  for(let i=0;i<12;i++){const p=api.attachLocalRun(urls[0]);p.dispose()}
  assert.equal(api.activeCount,1);checks.push('twelve real panel disposal cycles');
  const document=await vscode.workspace.openTextDocument({language:'plaintext',content:'Isolated native adapter fixture'});
  await vscode.window.showTextDocument(document,vscode.ViewColumn.One);other.reveal(vscode.ViewColumn.Two);
  await api.closeAll();await api.closeAll();assert.equal(api.activeCount,0);
  await until(()=>read()[1].state==='cancelled','closeAll detachment');checks.push('idempotent closeAll detaches and disposes native panels');
  fs.writeFileSync(path.join(folder,'native-receipt.json'),JSON.stringify({vscode:vscode.version,platform:process.platform,arch:process.arch,checks,backend:'actual separately started N2 workers',ui_driver:'test-owned nonce script clicking production controls; real VS Code message API'},null,2));
 }finally{await api.closeAll();fs.writeFileSync(path.join(folder,'finish'),'done')}
};
