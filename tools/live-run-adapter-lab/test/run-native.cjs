/* Explicit dev-host launch using the already installed Code executable. No install/download. */
'use strict';
const fs=require('node:fs'),os=require('node:os'),path=require('node:path'),{spawn}=require('node:child_process');
const sleep=ms=>new Promise(r=>setTimeout(r,ms));
(async()=>{
 const [code,python,output]=process.argv.slice(2);
 if(!code||!python||!output)throw Error('Usage: node test/run-native.cjs /absolute/Code /absolute/test-python /absolute/results-directory');
 const folder=fs.mkdtempSync(path.join(os.tmpdir(),'live-adapter-native-'));fs.chmodSync(folder,0o700);
 const extension=path.resolve(__dirname,'..');fs.mkdirSync(path.join(folder,'workspace'));fs.mkdirSync(path.join(folder,'extensions'));
 let backend,editor;
 function start(executable,args,env,name){
  const stream=fs.openSync(path.join(folder,name+'.log'),'w',0o600);
  const child=spawn(executable,args,{env,stdio:['ignore',stream,stream],detached:process.platform!=='win32'});fs.closeSync(stream);child.on('error',error=>{child.launchError=error});return child;
 }
 async function exit(child,timeout){const end=Date.now()+timeout;while(!child.launchError&&child.exitCode===null&&child.signalCode===null&&Date.now()<end)await sleep(100);if(child.launchError)throw Error('Owned process could not start');if(child.exitCode===null&&child.signalCode===null)throw Error('Owned test process timed out');return child.exitCode}
 function signalOwned(child,signal){
  if(!child?.pid)return;
  try{if(process.platform==='win32')child.kill(signal);else process.kill(-child.pid,signal)}catch(e){if(e.code!=='ESRCH')throw e}
 }
 async function stopOwned(child){
  if(!child)return;
  if(child.exitCode===null&&child.signalCode===null){
   signalOwned(child,'SIGTERM');
   try{await exit(child,3000)}catch{signalOwned(child,'SIGKILL');await exit(child,2000).catch(()=>{})}
  }
  // These groups were created by this runner, never the user's existing Code.
  signalOwned(child,'SIGTERM');
 }
 try{
  backend=start(python,[path.join(__dirname,'native-backend.py'),folder],process.env,'backend');
  const ready=Date.now()+10000;while(!fs.existsSync(path.join(folder,'states.json'))&&Date.now()<ready)await sleep(50);
  if(!fs.existsSync(path.join(folder,'states.json')))throw Error('Backend did not become ready');
  const env={...process.env,LIVE_ADAPTER_NATIVE_FIXTURE:folder};delete env.ELECTRON_RUN_AS_NODE;delete env.VSCODE_IPC_HOOK_CLI;
  editor=start(code,[`--user-data-dir=${path.join(folder,'profile')}`,`--extensions-dir=${path.join(folder,'extensions')}`,
    `--extensionDevelopmentPath=${extension}`,`--extensionTestsPath=${path.join(__dirname,'native-suite.cjs')}`,
    '--disable-workspace-trust','--skip-welcome','--skip-release-notes','--disable-updates','--disable-telemetry',path.join(folder,'workspace')],env,'code');
  if(await exit(editor,70000)!==0)throw Error('Native extension tests failed');
  fs.writeFileSync(path.join(folder,'finish'),'done');await exit(backend,5000);
  const receipt=JSON.parse(fs.readFileSync(path.join(folder,'native-receipt.json')));
  receipt.cleanup={...JSON.parse(fs.readFileSync(path.join(folder,'cleanup.json'))),...JSON.parse(fs.readFileSync(path.join(folder,'host-cleanup.json'))),editor_exited:editor.exitCode===0};
  fs.mkdirSync(output,{recursive:true});fs.writeFileSync(path.join(output,'native-receipt.json'),JSON.stringify(receipt,null,2)+'\n');
  console.log(JSON.stringify(receipt,null,2));
 }catch(e){console.error('Native test diagnostics retained at '+folder);throw e}
 finally{
  fs.writeFileSync(path.join(folder,'finish'),'done');
  if(backend)try{await exit(backend,4000)}catch{}
  await stopOwned(backend);await stopOwned(editor);
  // Keep private diagnostics for troubleshooting; no profile is reused or installed.
 }
})().catch(e=>{console.error(e.message);process.exitCode=1});
