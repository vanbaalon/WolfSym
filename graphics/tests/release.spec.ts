import {test,expect,type Page} from '@playwright/test';
import {execFileSync} from 'node:child_process';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {createHash} from 'node:crypto';
const gallery=resolve('build/release-gallery');
test.beforeAll(()=>{
 execFileSync('../.venv/bin/python',['../examples/graphics_release.py','--output',gallery,'--vector-previews'],{timeout:120000});
 const source=readFileSync(gallery+'/wasm.html','utf8');writeFileSync(gallery+'/wasm-denied.html',source.replaceAll(" &#x27;wasm-unsafe-eval&#x27;",''));
 const mime=JSON.parse(readFileSync(gallery+'/notebook-mime.json','utf8'));writeFileSync(gallery+'/notebook-host.html','<!doctype html><html lang="en"><meta charset="utf-8"><title>Notebook MIME fixture</title>'+mime['text/html']+'</html>');
});
async function settled(page:Page){await expect(page.locator('.plot[aria-busy=true]')).toHaveCount(0);await expect(page.locator('.plot').first()).toBeVisible();}
async function open(page:Page,name:string){await page.goto('file://'+gallery+'/'+name+'.html');await settled(page);}
async function mount(page:Page){await page.evaluate(()=>{const spec=JSON.parse(document.querySelector('script[data-wolfviz]')!.textContent!);document.querySelectorAll('[data-wolfviz-host]').forEach(e=>e.remove());const host=document.createElement('div');document.body.append(host);(window as any).h=(window as any).WolfViz.mount(host,spec);});await settled(page);}
async function diagnostic(page:Page){return page.locator('.inspector pre').evaluate(e=>JSON.parse(e.textContent!));}
async function range(page:Page,x:number[],y?:number[]){await page.evaluate(({x,y})=>{const h=(window as any).h;h.state.domain=x;if(y)h.state.yrange=y;h.zoom(1);},{x,y});await settled(page);}
async function download(page:Page,name:string){const p=page.waitForEvent('download');await page.locator('.export-menu>summary').filter({visible:true}).click();await page.getByRole('button',{name,exact:true}).filter({visible:true}).click();const path=await(await p).path();return readFileSync(path!,'utf8');}
test('release gallery remains offline with vector math, compact controls and explicit numeric scope',async({page})=>{
 const errors:string[]=[],http:string[]=[];page.on('pageerror',e=>errors.push(e.message));page.on('request',r=>{if(/^https?:/.test(r.url()))http.push(r.url());});
 for(const name of ['large-line','large-scatter','large-heatmap','core-special','enclosures','pole-enclosures','wasm']){await open(page,name);await expect(page.locator('.plot [data-mml-node]').first()).toBeVisible();await expect(page.locator('.bar>button')).toHaveCount(3);await expect(page.getByRole('status')).toHaveCount(1);}
 await open(page,'core-special');await expect(page.getByRole('status')).toContainText('point samples');await open(page,'enclosures');await expect(page.getByRole('status')).toContainText('fixed-box enclosures');await expect(page.locator('.inspector pre')).toContainText('not topology');expect(errors).toEqual([]);expect(http).toEqual([]);
});
test('large line zoom refines into stable original rows and portable state',async({page})=>{
 await open(page,'large-line');await mount(page);let d=(await diagnostic(page)).scientific[0];expect(d.source_rows).toBe(180000);expect(d.representation).toBe('pixel-minmax-envelope');expect(d.display_rows).toBeLessThan(4500);
 await range(page,[49.99,50.2]);d=(await diagnostic(page)).scientific[0];expect(d.representation).toBe('original-rows');expect(d.individual_identity).toBe(true);expect(d.display_rows).toBeLessThan(500);
 const saved=JSON.parse(await download(page,'JSON'));expect(saved.domain[0]).toBeCloseTo(49.99);expect(saved.plots[0].packed.shape).toEqual([180000,2]);execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;f=viz.Figure.from_json(sys.stdin.read());assert len(viz.unpack_data(f))==180000'],{input:JSON.stringify(saved)});
});
test('scatter aggregation counts observations, carries no individual identity and refines on zoom',async({page})=>{
 await open(page,'large-scatter');await mount(page);let d=(await diagnostic(page)).scientific[0];expect(d.representation).toBe('screen-cell-counts');expect(d.aggregate_bins.reduce((n:number,b:any)=>n+b.count,0)).toBe(120000);expect(d.individual_identity).toBe(false);
 await range(page,[-.1,.1],[-.1,.1]);d=(await diagnostic(page)).scientific[0];expect(d.representation).toBe('original-rows');expect(d.individual_identity).toBe(true);expect(d.display_rows).toBeLessThan(2001);
});
test('heatmap tiles retain source counts and exact cell ranges through semantic zoom',async({page})=>{
 await open(page,'large-heatmap');await mount(page);let d=(await diagnostic(page)).scientific[0];expect(d.representation).toBe('visible-cell-means');expect(d.tile_counts.flat().reduce((a:number,b:number)=>a+b,0)).toBe(512*512);
 await range(page,[0,.25],[0,.25]);d=(await diagnostic(page)).scientific[0];expect(d.representation).toBe('source-cells');expect(d.tile_counts.flat().every((n:number)=>n===1)).toBe(true);expect(d.tile_ranges.flat().every((r:number[])=>r[0]===r[1])).toBe(true);
});
test('optional WASM reports actual execution and CSP denial keeps the arithmetic viewer working',async({page})=>{
 await open(page,'wasm');expect((await diagnostic(page)).scientific[0].numeric_backend.actual).toBe('wasm');
 await open(page,'wasm-denied');const d=(await diagnostic(page)).scientific[0].numeric_backend;expect(d.actual).toBe('javascript');expect(d.fallback_evaluations).toBeGreaterThan(0);await expect(page.locator('.plot image')).toHaveCount(1);
});
test('browser manifests hash actual frozen JSON and vector SVG exports',async({page})=>{
 await open(page,'notebook');await mount(page);const json=await download(page,'JSON'),svg=await download(page,'SVG'),manifest=JSON.parse(await download(page,'Manifest'));
 const hash=(s:string)=>createHash('sha256').update(s).digest('hex');expect(manifest.files['wolfsymb-figure.json'].sha256).toBe(hash(json));expect(manifest.files['wolfsymb-figure.svg'].sha256).toBe(hash(svg));expect(manifest.metadata.rasterized_layers).toEqual([]);
});
test('notebook MIME runs inside an opaque sandbox with no kernel or network',async({page})=>{
 const requests:string[]=[];page.on('request',r=>{if(/^https?:/.test(r.url()))requests.push(r.url());});await page.goto('file://'+gallery+'/notebook-host.html');const iframe=page.locator('iframe');await expect(iframe).toHaveAttribute('sandbox','allow-scripts allow-downloads');const frame=page.frameLocator('iframe');await expect(frame.locator('.plot>svg')).toBeVisible();await expect(frame.locator('.plot[aria-busy=true]')).toHaveCount(0);await frame.getByRole('button',{name:'Zoom in',exact:true}).click();await expect(frame.locator('.plot[aria-busy=true]')).toHaveCount(0);expect(requests).toEqual([]);
});
test('keyboard zoom, focus and narrow layout retain compact effective controls',async({page})=>{
 await open(page,'notebook');await mount(page);const before=await page.evaluate(()=>(window as any).h.state.domain);await page.locator('.plot').focus();await page.keyboard.press('+');await settled(page);const after=await page.evaluate(()=>(window as any).h.state.domain);expect(after[1]-after[0]).toBeLessThan(before[1]-before[0]);await page.keyboard.press('Home');await settled(page);await page.setViewportSize({width:390,height:844});expect(await page.evaluate(()=>document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);await expect(page.getByRole('status')).toBeVisible();await expect(page.locator('.bar>button')).toHaveCount(3);
});
test('large-data worker supersession remains bounded and snapshots reopen offline',async({page})=>{
 await open(page,'large-line');await mount(page);await page.evaluate(()=>{const h=(window as any).h;for(let i=0;i<8;i++)h.zoom(.9);});await settled(page);const d=await diagnostic(page);expect(d.jobs.cache_bytes).toBeLessThanOrEqual(16*1024*1024);const saved=await download(page,'HTML');writeFileSync(gallery+'/reopened.html',saved);await open(page,'reopened');expect((await diagnostic(page)).scientific[0].source_rows).toBe(180000);
});
test('composed 2D/3D publication supports the same portable spec and browser manifest',async({page})=>{
 await open(page,'publication');await expect(page.locator('.document-panel')).toHaveCount(2);await expect(page.locator('.plot3d')).toHaveCount(1);const saved=JSON.parse(await download(page,'JSON'));expect(saved.schema).toBe('wolfsymb.visual/3');expect(saved.panels.map((p:any)=>p.figure.schema)).toEqual(['wolfsymb.visual/2','wolfsymb.visual/5']);const before=saved.panels[1].figure.three.camera.position;await page.locator('.plot3d').focus();await page.keyboard.press('ArrowRight');await settled(page);const changed=JSON.parse(await download(page,'JSON'));expect(changed.panels[1].figure.three.camera.position).not.toEqual(before);const m=JSON.parse(await download(page,'Manifest'));expect(m.format).toBe('wolfviz.browser-export/1');
});
