/* Actual HTTP controls with a spawned compute worker. No mocked transport. */
const {chromium}=require('@playwright/test');
const fs=require('node:fs');const path=require('node:path');const crypto=require('node:crypto');const assert=require('node:assert/strict');
(async()=>{
 const url=fs.readFileSync(process.argv[2],'utf8').trim();
 const browser=await chromium.launch({headless:true});
 try{
  const page=await browser.newPage({viewport:{width:1000,height:1050}}),errors=[];
  page.on('pageerror',e=>errors.push(e.message));
  await page.goto(url);
  await page.locator('[data-control=drive]').waitFor();
  const first=await page.evaluate(()=>{window.initialSlider=document.querySelector('[data-control=drive]');return document.querySelector('[role=status]').textContent});
  await page.locator('#pause').click();
  await page.waitForFunction(()=>document.querySelector('#status').textContent.startsWith('paused'));
  const pausedStep=await page.locator('[data-slot=step]').textContent();
  await page.waitForTimeout(200);assert.equal(await page.locator('[data-slot=step]').textContent(),pausedStep);
  await page.locator('[data-control=drive]').evaluate(el=>{el.value='0.4';el.dispatchEvent(new Event('input',{bubbles:true}))});
  await page.waitForFunction(()=>document.querySelector('#status').textContent.includes('applied revision 1'));
  assert.equal(await page.locator('[data-slot=step]').textContent(),pausedStep);
  await page.locator('[data-control=mark]').click();
  await page.waitForFunction(()=>document.querySelector('#commands').textContent.startsWith('press: applied'));
  assert(await page.evaluate(()=>initialSlider===document.querySelector('[data-control=drive]')));
  await page.screenshot({path:process.argv[3]||'/tmp/physics-n2-controls.png',fullPage:true});
  // A second view reconnects to the same live run; no extra worker is created.
  const other=await browser.newPage();await other.goto(url);await other.locator('[data-control=drive]').waitFor();
  assert.equal(await other.locator('[data-control=drive]').inputValue(),'0.4');
  await page.close();await other.locator('#resume').click();
  await other.waitForFunction(()=>document.querySelector('#status').textContent.startsWith('running'));
  await other.waitForTimeout(150);
  assert.notEqual(await other.locator('[data-slot=step]').textContent(),pausedStep);
  await other.locator('#stop').click();
  await other.waitForFunction(()=>document.querySelector('#status').textContent.startsWith('cancelled'));
  assert.deepEqual(errors,[]);
  const root=path.resolve(__dirname,'../..'),sha256={};
  for(const f of ['python/wolfsymb/live/controls.js','python/wolfsymb/live/host.py','python/wolfsymb/live/viewer.js','tests/benchmarks/physics_n2_browser.cjs'])sha256[f]=crypto.createHash('sha256').update(fs.readFileSync(path.join(root,f))).digest('hex');
  console.log(JSON.stringify({browser:await browser.version(),initial_status:first,sha256,checks:['actual HTTP controls during worker execution','pause preserves state','parameter applied while paused','button acknowledgement','stable control DOM','two views share a run','one view closing does not stop another','resume advances state','targeted stop','no page errors']},null,2));
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
