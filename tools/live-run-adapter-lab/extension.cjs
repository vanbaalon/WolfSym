'use strict';
const crypto=require('node:crypto');
const {endpoint,Connection}=require('./transport.cjs');
const connections=new Set();
function activate(context,vscode=require('vscode')){
  context.subscriptions.push(vscode.commands.registerCommand('liveRunLab.attach',async()=>{
    if(!vscode.workspace.isTrusted){vscode.window.showErrorMessage('Use a trusted local workspace for this development adapter.');return}
    if(connections.size>=4){vscode.window.showErrorMessage('Close a live-run panel before attaching another (limit: four).');return}
    const input=await vscode.window.showInputBox({title:'Attach to an existing local live run',password:true,ignoreFocusOut:true,
      prompt:'Paste the URL returned by session.serve(run). It is kept in memory only.',
      validateInput:value=>{try{endpoint(value);return null}catch{return 'Expected an exact http://127.0.0.1:PORT/TOKEN/RUN_ID/ URL'}}});
    if(!input)return;
    if(connections.size>=4){vscode.window.showErrorMessage('The four-panel limit was reached while attaching.');return}
    const panel=vscode.window.createWebviewPanel('liveRunLab','Live Run Lab',vscode.ViewColumn.Beside,
      {enableScripts:true,retainContextWhenHidden:true,localResourceRoots:[vscode.Uri.joinPath(context.extensionUri,'media')]});
    context.subscriptions.push(panel);
    const connection=new Connection(input,message=>panel.webview.postMessage(message));connections.add(connection);
    const script=panel.webview.asWebviewUri(vscode.Uri.joinPath(context.extensionUri,'media','panel.js'));
    const nonce=crypto.randomBytes(24).toString('hex');
    // No token, host URL, remote code, frame or network permission enters the webview.
    panel.webview.html=`<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'nonce-${nonce}'; style-src 'unsafe-inline'; connect-src 'none';">
<style>body{font:14px var(--vscode-font-family,system-ui);padding:16px;color:var(--vscode-editor-foreground);background:var(--vscode-editor-background)}button,input,select{font:inherit;margin:4px;padding:4px}label{display:block;margin:8px 0}label span{display:inline-block;min-width:150px}#error{color:var(--vscode-errorForeground,#b3261e)}pre{white-space:pre-wrap}svg{width:100%;max-width:640px;display:block}section{margin:14px 0}output{display:block;margin:6px 0}</style>
<h1>Live run · development adapter</h1><output id="state" role="status">Connecting…</output><div id="actions"></div><div id="controls"></div><output id="ack" aria-live="polite"></output><p id="error" role="alert"></p><main id="slots"></main><script nonce="${nonce}" src="${script}"></script></html>`;
    const receiver=panel.webview.onDidReceiveMessage(async message=>{
      if(message?.type==='ready'){connection.start();return}
      if(message?.type!=='command')return;
      try{const ack=await connection.command(message.command);if(!connection.closed)await panel.webview.postMessage({kind:'ack',ack})}
      catch(error){if(!connection.closed)await panel.webview.postMessage({kind:'error',message:error.message})}
    });
    panel.onDidDispose(()=>{receiver.dispose();connections.delete(connection);void connection.close()});
  }));
}
async function deactivate(){await Promise.allSettled([...connections].map(c=>c.close()));connections.clear()}
module.exports={activate,deactivate};
