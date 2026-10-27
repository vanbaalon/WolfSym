/* Browser UI + actual N2 transport, but not a claim of native VS Code host QA. */
const {chromium}=require('@playwright/test'),{Connection}=require('../transport.cjs');
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
(async()=>{
 const browser=await chromium.launch({headless:true});let c;
 try{
  const page=await browser.newPage({viewport:{width:900,height:1000}});const errors=[];page.on('pageerror',e=>{errors.push(e.message);console.error(e.message)});
  await page.route('http://127.0.0.1:31999/lab',r=>r.fulfill({body:'<!doctype html><title>Adapter test</title>',contentType:'text/html'}));
  await page.goto('http://127.0.0.1:31999/lab');
  await page.setContent('<div id="state"></div><div id="actions"></div><div id="controls"></div><div id="ack"></div><div id="error"></div><main id="slots"></main>');
  c=new Connection(fs.readFileSync(process.argv[2],'utf8').trim(),m=>void page.evaluate(m=>window.postMessage(m,'*'),m));
  await page.exposeFunction('adapterMessage',async m=>{if(m.type==='ready')return c.start();try{const ack=await c.command(m.command);await page.evaluate(ack=>window.postMessage({kind:'ack',ack},'*'),ack)}catch(e){await page.evaluate(message=>window.postMessage({kind:'error',message},'*'),e.message)}});
  await page.evaluate(()=>window.acquireVsCodeApi=()=>({postMessage:m=>window.adapterMessage(m)}));
  await page.addScriptTag({path:path.join(__dirname,'../media/panel.js')});
  await page.locator('[data-control=drive]').waitFor();await page.locator('#pause').click();
  await page.waitForFunction(()=>document.querySelector('#state').textContent.startsWith('paused'));
  await page.locator('[data-control=drive]').evaluate(el=>{el.value='.4';el.dispatchEvent(new Event('input'))});
  await page.locator('#apply').click();await page.waitForFunction(()=>document.querySelector('#state').textContent.includes('applied 1'));
  await page.locator('#resume').click();await page.waitForFunction(()=>document.querySelector('#state').textContent.startsWith('running'));
  await page.locator('#stop').click();await page.waitForFunction(()=>document.querySelector('#state').textContent.startsWith('cancelled'));
  assert.deepEqual(errors,[]);await page.screenshot({path:'/tmp/live-adapter-lab.png',fullPage:true});
  console.log(JSON.stringify({browser:await browser.version(),transport:'actual N2 HTTP backend',host:'simulated VS Code message API in Chromium',checks:['attach','pause','atomic parameter edit','resume','stop','no page errors']},null,2));
 }finally{if(c)await c.close();await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
