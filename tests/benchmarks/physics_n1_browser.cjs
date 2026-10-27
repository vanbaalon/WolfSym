/* Run with NODE_PATH pointing to graphics/node_modules; no package download. */
const {chromium}=require('@playwright/test');
const fs=require('node:fs');
const path=require('node:path');
const crypto=require('node:crypto');
const assert=require('node:assert/strict');
(async()=>{
  const browser=await chromium.launch({headless:true});
  try {
    const page=await browser.newPage({viewport:{width:900,height:1000}});
    const errors=[];page.on('pageerror',e=>errors.push(e.message));
    await page.setContent('<main id="host"></main>');
    const root=path.resolve(__dirname,'../..');
    await page.addScriptTag({path:path.join(root,'python/wolfsymb/viz/_assets/wolfviz.js')});
    await page.addScriptTag({path:path.join(root,'python/wolfsymb/live/viewer.js')});
    const snapshot=JSON.parse(fs.readFileSync(process.argv[2]||'/tmp/physics-n1-live.json','utf8'));
    const receipt=await page.evaluate(s=>{
      const assert=(v,m)=>{if(!v)throw Error(m)};
      const view=WolfLive.mount(document.querySelector('main'));window.view=view;
      s.status='running';s.title='Live calculation · renderer test';
      s.slots.phase={kind:'text',text:'<img src=x onerror="window.injected=true">'};
      s.slots.progress.value=.25;
      assert(view.update(s),'first frame');
      const progress=document.querySelector('progress'),line=document.querySelector('polyline');
      assert(!document.querySelector('img')&&!window.injected,'escaped text');
      const timings=[];
      for(let i=0;i<100;i++){
        s.sequence++;s.slots.progress.value=i/100;
        const start=performance.now();view.update(s);timings.push(performance.now()-start);
      }
      assert(progress===document.querySelector('progress')&&line===document.querySelector('polyline'),'stable slot DOM');
      assert(!view.update(s),'duplicate rejected');
      const seq=view.sequence;
      let rejected=false;try{view.update({...s,run_id:'f'.repeat(32),sequence:seq+1})}catch(e){rejected=true}
      assert(rejected&&seq===view.sequence,'cross-run isolation');
      rejected=false;try{view.update({...s,sequence:seq+1,slots:{progress:{kind:'text',text:'wrong'}}})}catch(e){rejected=true}
      assert(rejected&&progress===document.querySelector('progress'),'kind change is atomic');
      // Compact curve handles subnormal coordinates without a NaN SVG path.
      const original=s.slots.position.points;s.slots.position.points=[[0,0],[5e-324,5e-324]];s.sequence++;view.update(s);
      assert(!/NaN|Infinity/.test(line.getAttribute('points')),'subnormal coordinates');
      s.slots.position.points=original;s.sequence++;s.status='completed';view.update(s);
      window.last=s;
      timings.sort((a,b)=>a-b);
      return {frames:100,points:original.length,median_ms:timings[50],p95_ms:timings[95],checks:['stable DOM','escaped text','duplicate rejection','cross-run rejection','kind stability','subnormal coordinates']};
    },snapshot);
    {
      const figures=JSON.parse(fs.readFileSync(path.join(__dirname,'fixtures/physics-n1-figures.json'),'utf8'));
      await page.evaluate(async figs=>{
        const original=WolfViz.mount,handles=[];window.figureHandles=handles;
        globalThis.WolfViz={...WolfViz,mount:(...args)=>{const h=original(...args);handles.push(h);return h}};
        last.sequence++;last.slots.figure={kind:'figure',spec:figs[0]};view.update(last);
        if(handles.length!==1)throw Error('figure not mounted');
        handles[0].setState({domain:[-.5,.5],yrange:[0,1]});
        last.sequence++;view.update(last);
        if(handles.length!==1)throw Error('unchanged figure remounted');
        last.slots.figure.spec=figs[1];last.sequence++;view.update(last);
        if(handles.length!==2||JSON.stringify(handles[1].state.domain)!=='[-0.5,0.5]')throw Error('figure camera lost');
        await new Promise(requestAnimationFrame);
      },figures);
      await page.waitForFunction(()=>!figureHandles.at(-1).report().jobs.pending);
      receipt.checks.push('real WolfViz figure replacement','unchanged figure retained','leaf camera preserved');
    }
    await page.screenshot({path:process.argv[3]||'/tmp/physics-n1-browser.png',fullPage:true});
    await page.evaluate(()=>{view.destroy();view.destroy();if(document.querySelector('main').children.length)throw Error('leaked view')});
    await page.goto(require('node:url').pathToFileURL(process.argv[4]||'/tmp/physics-n1-live.html').href);
    await page.waitForFunction(()=>window.liveView && liveView.sequence>=0);
    assert.equal(await page.locator('[role=status]').textContent(),'completed');
    receipt.checks.push('offline HTML export');
    assert.deepEqual(errors,[]);receipt.checks.push('idempotent disposal','no browser errors');
    receipt.browser=await browser.version();
    receipt.sha256={};
    for(const f of ['python/wolfsymb/live/viewer.js','python/wolfsymb/viz/_assets/wolfviz.js','tests/benchmarks/physics_n1_browser.cjs','tests/benchmarks/fixtures/physics-n1-figures.json'])receipt.sha256[f]=crypto.createHash('sha256').update(fs.readFileSync(path.join(root,f))).digest('hex');
    console.log(JSON.stringify(receipt,null,2));
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
