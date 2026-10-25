import {test,expect,type Page} from '@playwright/test';
import {execFileSync} from 'node:child_process';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {createHash} from 'node:crypto';
const gallery=resolve('build/advanced-gallery');
test.beforeAll(()=>execFileSync('../.venv/bin/python',['../examples/graphics_advanced3d.py','--output',gallery],{timeout:120000}));
async function open(page:Page,name:string){await page.goto('file://'+gallery+'/'+name+'.html');await expect(page.locator('.plot3d').first()).toHaveAttribute('data-triangles',/\d+/);await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);}
async function remount(page:Page){await page.evaluate(()=>{const spec=JSON.parse(document.querySelector('script[data-wolfviz]')!.textContent!);document.querySelectorAll('[data-wolfviz-host]').forEach(e=>e.remove());const host=document.createElement('div');document.body.append(host);(window as any).handle=(window as any).WolfViz.mount(host,spec);});await expect(page.locator('.plot3d')).toHaveAttribute('data-triangles',/\d+/);await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);}
async function menu(page:Page){await page.locator('.view-menu>summary').filter({visible:true}).click();await page.locator('.advanced3d>summary').filter({visible:true}).click();}
async function data(page:Page,name:string){return JSON.parse((await page.locator('.plot3d').first().getAttribute('data-'+name))!);}
async function exported(page:Page,format:string){const pending=page.waitForEvent('download');await page.locator('.export-menu>summary').filter({visible:true}).click();await page.getByRole('button',{name:format,exact:true}).filter({visible:true}).click();const download=await pending;return readFileSync((await download.path())!,'utf8');}
function validatePython(s:any){execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'],{input:JSON.stringify(s)});}
test('all advanced families render offline with math, compact controls and no shader errors',async({page})=>{
 const errors:string[]=[],requests:string[]=[];page.on('pageerror',e=>errors.push(e.message));page.on('console',m=>{if(m.type()==='error')errors.push(m.text());});page.on('request',r=>{if(/^https?:/.test(r.url()))requests.push(r.url());});
 for(const name of ['clipping','mesh-section','implicit-sphere','implicit-torus','oblique-slice','vector-field','streamlines','volume-mip','volume-iso','supplied-volume','masked-slice','shared-scales','volume-comparison']){await open(page,name);await expect(page.locator('.plot3d[data-backend="webgl2"]').first()).toBeVisible();await expect(page.locator('.bar>button').filter({visible:true})).toHaveCount(3);}
 expect(errors).toEqual([]);expect(requests).toEqual([]);
});
test('oblique clipping and mesh sections update without numeric resampling and survive undo',async({page})=>{
 await open(page,'clipping');await remount(page);const before=await page.evaluate(()=>(window as any).handle.report());await menu(page);await page.getByLabel('Plane 1 offset',{exact:true}).fill('0.45');await expect.poll(async()=>(await data(page,'planes'))[0].offset).toBe(.45);await page.getByLabel('Plane 1 direction',{exact:true}).selectOption('z');await expect.poll(async()=>(await data(page,'planes'))[0].normal).toEqual([0,0,1]);
 const after=await page.evaluate(()=>(window as any).handle.report());expect(after.jobs.started).toBe(before.jobs.started);const spec=JSON.parse(await exported(page,'JSON'));expect(spec.three.clipping[0].normal).toEqual([0,0,1]);validatePython(spec);
 await page.locator('.interact-menu>summary').click();await page.getByRole('button',{name:'Undo',exact:true}).click();await expect.poll(async()=>(await data(page,'planes'))[0].normal).not.toEqual([0,0,1]);
});
test('implicit levels and parameters remain current during worker cancellation',async({page})=>{
 await open(page,'implicit-sphere');await remount(page);await page.evaluate(async()=>{const h=(window as any).handle,id=Object.keys(h.state.fields3d)[0],parameter=Object.keys(h.state.parameters)[0];for(let i=0;i<10;i++){h.setParameter(parameter,.5+i*.08);h.setField(id,{level:-.5+i*.08});await new Promise(r=>setTimeout(r,3));}h.setParameter(parameter,1.4,false);h.setField(id,{level:.25},false);});
 await expect.poll(async()=>Object.values(await data(page,'fields'))).toEqual([{level:.25}]);await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);const s=JSON.parse(await exported(page,'JSON'));expect(s.three.nodes[0].level).toBe(.25);expect(s.inputs[1].value).toBe(1.4);validatePython(s);const report=await page.evaluate(()=>(window as any).handle.report());expect(report.jobs.cancelled).toBeGreaterThan(0);writeFileSync(resolve('build/stage6-worker-stress.json'),JSON.stringify(report,null,2));
});
test('arbitrary scalar slice direction, offset and value inspection persist offline',async({page})=>{
 await open(page,'oblique-slice');await menu(page);await page.getByLabel('Scalar slice direction',{exact:true}).selectOption('z');await page.getByLabel('Scalar slice offset',{exact:true}).fill('0.6');await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);const s=JSON.parse(await exported(page,'JSON'));expect(s.three.nodes[0].plane.normal).toEqual([0,0,1]);expect(s.three.nodes[0].plane.offset).toBe(.6);validatePython(s);const svg=await exported(page,'Vector SVG');expect(svg).toContain('data-colorbar3d');expect(new Set([...svg.matchAll(/fill:rgb\(([^)]+)\)/g)].map(m=>m[1])).size).toBeGreaterThan(10);const b=await page.locator('.plot3d').boundingBox();await page.mouse.click(b!.x+b!.width*.5,b!.y+b!.height*.43);await expect(page.locator('.inspector pre')).toContainText('field_value');
});
test('volume uses the GPU ray marcher, switches mode locally and explicitly exports vector slices',async({page})=>{
 const errors:string[]=[];page.on('console',m=>{if(m.type()==='error')errors.push(m.text());});await open(page,'volume-mip');await remount(page);await expect(page.locator('.plot3d')).toHaveAttribute('data-volumes','1');const before=await page.evaluate(()=>(window as any).handle.report());await menu(page);await expect(page.getByLabel('Density level',{exact:true})).toBeDisabled();await page.getByLabel('Density volume mode',{exact:true}).selectOption('iso');await expect(page.getByLabel('Density level',{exact:true})).toBeEnabled();await page.getByLabel('Density level',{exact:true}).fill('0.4');const after=await page.evaluate(()=>(window as any).handle.report());expect(after.jobs.started).toBe(before.jobs.started);
 const vector=await exported(page,'Vector SVG');expect(vector).toContain('Volume preview: three orthogonal slices');expect(vector).toContain('not the volume projection');expect(vector).not.toContain('<image');const raster=await exported(page,'Raster SVG');expect(raster).toContain('webgl2-raster');expect(raster).toContain('data:image/png;base64,');const s=JSON.parse(await exported(page,'JSON'));expect(s.three.nodes[0].mode).toBe('iso');expect(s.three.nodes[0].level).toBe(.4);validatePython(s);expect(errors).toEqual([]);
});
test('volume context loss falls back to labeled slices and restores mode, camera and planes',async({page})=>{
 await open(page,'volume-iso');await remount(page);const camera=await data(page,'camera'),planes=await data(page,'planes'),fields=await data(page,'fields');await page.evaluate(()=>{const canvas=document.querySelector('[data-wolfviz-host]')!.shadowRoot!.querySelector('canvas')!;(window as any).lost=canvas.getContext('webgl2')!.getExtension('WEBGL_lose_context');(window as any).lost.loseContext();});await expect(page.locator('.plot3d')).toHaveAttribute('data-backend','projected-vector');await expect(page.locator('[data-volume-preview-label]')).toBeVisible();await page.waitForTimeout(150);await page.evaluate(()=>(window as any).lost.restoreContext());await expect(page.locator('.plot3d')).toHaveAttribute('data-backend','webgl2');expect(await data(page,'camera')).toEqual(camera);expect(await data(page,'planes')).toEqual(planes);expect(await data(page,'fields')).toEqual(fields);writeFileSync(resolve('build/stage6-volume-recovery.json'),JSON.stringify({camera:true,planes:true,fields:true,report:await page.evaluate(()=>(window as any).handle.report())},null,2));
});
test('shared scalar color scale and active slice controls survive mixed-document export and reopen',async({page})=>{
 await open(page,'shared-scales');await expect(page.locator('.document-backdrop [data-colorbar]')).toHaveCount(1);await menu(page);await page.getByLabel('X slice slice offset',{exact:true}).filter({visible:true}).fill('0.35');await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);const s=JSON.parse(await exported(page,'JSON'));expect(s.panels[0].figure.three.nodes[0].plane.offset).toBe(.35);expect(s.colorbars[0].domain).toEqual([-2,2]);validatePython(s);const html=await exported(page,'HTML'),file=resolve('build/reopened-advanced.html');writeFileSync(file,html);await page.goto('file://'+file);await expect(page.locator('.plot3d[data-backend="webgl2"]')).toHaveCount(2);expect((await data(page,'fields'))['object:0'].plane.offset).toBe(.35);
});
test('WebGL-unavailable browsers retain volume slice previews and movable sections',async({page})=>{
 await page.addInitScript(()=>{const old=HTMLCanvasElement.prototype.getContext;HTMLCanvasElement.prototype.getContext=function(this:HTMLCanvasElement,type:string,...args:any[]){if(type==='webgl2'||type==='webgl')return null;return (old as any).call(this,type,...args);}as any;});await open(page,'supplied-volume');await expect(page.locator('.plot3d')).toHaveAttribute('data-backend','projected-vector');await expect(page.locator('[data-volume-preview-label]')).toBeVisible();await menu(page);await page.getByLabel('Dataset volume mode',{exact:true}).selectOption('iso');const s=JSON.parse(await exported(page,'JSON'));expect(s.three.nodes[0].mode).toBe('iso');validatePython(s);
});

test('mixed volume document raster SVG and PNG retain the GPU projection with panel metadata',async({page})=>{
 await open(page,'volume-comparison');const svg=await exported(page,'Raster SVG');expect(svg.includes('data:image/png;base64,')).toBe(true);expect(svg.includes('webgl2-raster')).toBe(true);expect(svg.includes('panel:0/object:0')).toBe(true);expect(svg.includes('Volume preview: three orthogonal slices')).toBe(false);
 const pending=page.waitForEvent('download');await page.locator('.export-menu>summary').filter({visible:true}).click();await page.getByRole('button',{name:'PNG',exact:true}).filter({visible:true}).click();const download=await pending;expect(readFileSync((await download.path())!).subarray(0,8).toString('hex')).toBe('89504e470d0a1a0a');
});

test('an immediate vector export flushes pending plane geometry',async({page})=>{
 await open(page,'clipping');await remount(page);const equal=await page.evaluate(async()=>{const h=(window as any).handle,planes=structuredClone(h.state.planes3d);planes[0].offset=.7;h.setPlanes(planes);const immediate=h.renderVector();await new Promise(requestAnimationFrame);return immediate===h.renderVector();});expect(equal).toBe(true);
});

test('narrow views keep expanded field controls reachable outside the short plot card',async({page})=>{
 await page.setViewportSize({width:430,height:950});await open(page,'clipping');await menu(page);const slider=page.getByLabel('Plane 1 offset',{exact:true});await slider.scrollIntoViewIfNeeded();const b=await slider.boundingBox();expect(b!.y+b!.height).toBeLessThan(950);await page.mouse.click(b!.x+b!.width*.7,b!.y+b!.height/2);await expect.poll(async()=>(await data(page,'planes'))[0].offset).not.toBe(0);
});

test('gallery thumbnails reproduce the initial GPU scenes, including implicit lighting and volumes',async({page})=>{
 const manifest=JSON.parse(readFileSync(resolve(gallery,'thumbnails/manifest.json'),'utf8'));
 expect(manifest.renderer).toBe('offline-browser');expect(manifest.entries).toHaveLength(13);
 const sha=(data:Buffer)=>createHash('sha256').update(data).digest('hex');
 for(const entry of manifest.entries){
  expect(entry.backend).toBe('webgl2');
  expect(sha(readFileSync(resolve(gallery,entry.file)))).toBe(entry.pngSha256);
  expect(sha(readFileSync(resolve(gallery,entry.name+'.html')))).toBe(entry.htmlSha256);
  expect(sha(readFileSync(resolve(gallery,entry.name+'.json')))).toBe(entry.specSha256);
 }
 await page.goto('file://'+gallery+'/index.html');
 await expect(page.locator('.cards img')).toHaveCount(13);
 expect(await page.locator('.cards img').evaluateAll(images=>images.every(image=>{
  const img=image as HTMLImageElement;return img.complete&&img.naturalWidth>0&&img.src.includes('/thumbnails/');
 }))).toBe(true);
 for(const name of ['implicit-torus','volume-mip','volume-comparison']){
  const entry=manifest.entries.find((e:any)=>e.name===name);
  await page.setViewportSize(entry.viewport);await open(page,name);
  await page.evaluate(width=>{document.body.style.margin='0';(document.querySelector('[data-wolfviz-host]') as HTMLElement).style.width=width+'px';},entry.figureWidth);
  const plots=page.locator('.plot3d');await expect(plots).toHaveCount(name==='volume-comparison'?2:1);
  for(const plot of await plots.all())await expect(plot).toHaveAttribute('data-backend','webgl2');
  await page.evaluate(async()=>{await document.fonts.ready;await new Promise(requestAnimationFrame);await new Promise(requestAnimationFrame);});
  const scene=page.locator(name==='volume-comparison'?'.document-canvas':'.plot3d').first();
  const actual=await scene.screenshot({animations:'disabled',scale:'css'});
  writeFileSync(resolve('build/thumbnail-actual-'+name+'.png'),actual);
  const difference=await page.evaluate(async urls=>{
   const images=await Promise.all(urls.map(async src=>{const image=new Image();image.src=src;await image.decode();return image;}));
   if(images[0].width!==images[1].width||images[0].height!==images[1].height)throw new Error('Thumbnail dimensions differ');
   const pixels=images.map(image=>{const canvas=document.createElement('canvas');canvas.width=image.width;canvas.height=image.height;const ctx=canvas.getContext('2d')!;ctx.drawImage(image,0,0);return ctx.getImageData(0,0,image.width,image.height).data;});
   let changed=0,error=0;
   for(let i=0;i<pixels[0].length;i+=4){let max=0;for(let c=0;c<3;c++){const d=Math.abs(pixels[0][i+c]-pixels[1][i+c]);max=Math.max(max,d);error+=d;}if(max>32)changed++;}
   return {changed:changed/(pixels[0].length/4),mean:error/(pixels[0].length/4*3)};
  },[actual,readFileSync(resolve(gallery,entry.file))].map(buffer=>'data:image/png;base64,'+buffer.toString('base64')));
  // Allow tiny antialiasing differences while rejecting missing shading, a
  // changed camera, a loading placeholder or orthogonal volume slice previews.
  expect(difference.changed,name+' changed pixel fraction').toBeLessThan(.0005);
  expect(difference.mean,name+' mean channel error').toBeLessThan(.1);
 }
});
