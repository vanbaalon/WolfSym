import {PerspectiveCamera,Vector3} from 'three';
import {test,expect,type Page} from '@playwright/test';
import {execFileSync} from 'node:child_process';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
const gallery=resolve('build/complex-gallery');
test.beforeAll(()=>execFileSync('../.venv/bin/python',['../examples/graphics_complex.py','--output',gallery,'--vector-previews'],{timeout:120000}));
async function open(page:Page,name:string){await page.goto('file://'+gallery+'/'+name+'.html');await expect(page.locator('.plot[data-complex-status]').first()).toHaveAttribute('data-complex-status','complete');await expect(page.locator('.plot[aria-busy=true]')).toHaveCount(0);}
async function mount(page:Page){await page.evaluate(()=>{const spec=JSON.parse(document.querySelector('script[data-wolfviz]')!.textContent!);document.querySelectorAll('[data-wolfviz-host]').forEach(e=>e.remove());const host=document.createElement('div');document.body.append(host);(window as any).h=(window as any).WolfViz.mount(host,spec);});await expect(page.locator('.plot[aria-busy=true]')).toHaveCount(0);}
async function menu(page:Page){await page.locator('.view-menu>summary').filter({visible:true}).click();await page.locator('.complex-options>summary').filter({visible:true}).click();}
async function settled(page:Page){await expect(page.locator('.plot[aria-busy=true]')).toHaveCount(0);}
async function exported(page:Page,format:string){const pending=page.waitForEvent('download');await page.locator('.export-menu>summary').filter({visible:true}).click();await page.getByRole('button',{name:format,exact:true}).filter({visible:true}).click();const d=await pending;return readFileSync((await d.path())!,'utf8');}
test('all complex laboratories render offline with vector math, correct monodromy and compact controls',async({page})=>{
 const errors:string[]=[],requests:string[]=[];page.on('pageerror',e=>errors.push(e.message));page.on('request',r=>{if(/^https?:/.test(r.url()))requests.push(r.url());});
 for(const name of ['log','sqrt','nested','two-cuts','zeros-poles','hpl','gpl']){await open(page,name);await expect(page.locator('[data-complex-analysis]')).toHaveCount(1);await expect(page.locator('.plot [data-mml-node]').first()).toBeVisible();await expect(page.locator('.bar>button')).toHaveCount(3);await expect(page.getByLabel('Path position',{exact:true})).toHaveCount(1);}
 await open(page,'log');expect(JSON.parse((await page.locator('.plot').getAttribute('data-complex-sheets'))!)).toEqual([2]);
 await open(page,'zeros-poles');await expect(page.locator('[data-complex-feature="zero"]')).toHaveCount(2);await expect(page.locator('[data-complex-feature="pole"]')).toHaveCount(1);
 expect(errors).toEqual([]);expect(requests).toEqual([]);
});
test('cut, starting sheet and scrub position edit locally and update linked values',async({page})=>{
 await open(page,'log');await mount(page);await menu(page);await page.getByLabel('Cut angle (degrees)',{exact:true}).fill('0');await page.getByLabel('Cut angle (degrees)',{exact:true}).press('Tab');await page.getByLabel('Starting sheet',{exact:true}).fill('1');await page.getByLabel('Starting sheet',{exact:true}).press('Enter');await page.getByRole('button',{name:'Fit path',exact:true}).click();await page.locator('.view-menu>summary').click();
 await page.getByLabel('Path position',{exact:true}).fill('0');await settled(page);
 const value=JSON.parse((await page.locator('.plot').getAttribute('data-complex-value'))!);expect(value[1]).toBeCloseTo(4*Math.PI,8);
 const snapshot=await page.evaluate(()=>(window as any).h.snapshot());expect(snapshot.complex_analysis.initial.cut_angle).toBe(0);expect(snapshot.complex_analysis.initial.sheets).toEqual([1]);expect(snapshot.domain[1]).toBeCloseTo(1.56,8);await expect(page.locator('.inspector pre')).toContainText('expression_hash');
});
test('dragging and keyboard editing retain stable points and support undo',async({page})=>{
 await open(page,'sqrt');await mount(page);const before=await page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.path);
 const handle=page.locator('[data-complex-handle="6"]'),box=await handle.boundingBox();await page.mouse.move(box!.x+box!.width/2,box!.y+box!.height/2);await page.mouse.down();await page.mouse.move(box!.x+60,box!.y+12,{steps:5});await page.mouse.up();await settled(page);
 let after=await page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.path);expect(after[6]).not.toEqual(before[6]);
 await page.evaluate(()=>(window as any).h.undo());await settled(page);after=await page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.path);expect(after).toEqual(before);
 await page.locator('[data-complex-handle="6"]').focus();await page.keyboard.press('ArrowRight');await settled(page);await page.keyboard.press('ArrowRight');await settled(page);
 after=await page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.path);expect(after[6][0]).toBeCloseTo(before[6][0]+4.8/100,6);
 const first=await page.locator('[data-complex-handle="0"]').boundingBox();await page.mouse.move(first!.x+first!.width/2,first!.y+first!.height/2);await page.mouse.down();await page.mouse.move(first!.x+28,first!.y-8,{steps:3});await page.mouse.up();await settled(page);expect(await page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.path[0])).not.toEqual(before[0]);
});
test('current cut, path and sheet state survive JSON and offline HTML export with replay',async({page})=>{
 await open(page,'sqrt');await mount(page);await page.evaluate(()=>{const h=(window as any).h,s=structuredClone(h.state.complex);s.cursor=.37;s.sheets=[-1];s.cut_angle=.6;s.path[5]=[.4,1.4];h.setState({complex:s},true);});await settled(page);
 const json=await exported(page,'JSON'),snapshot=JSON.parse(json);execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'],{input:json});
 expect(snapshot.complex_analysis.initial.cursor).toBe(.37);expect(snapshot.interaction_history.entries.length).toBeGreaterThan(1);
 const html=await exported(page,'HTML'),file=resolve('build/reopened-complex.html');writeFileSync(file,html);await page.goto('file://'+file);await settled(page);await expect(page.locator('.plot')).toHaveAttribute('data-complex-status','complete');
 expect(await page.getByLabel('Path position',{exact:true}).inputValue()).toBe('0.37');
});
test('GPL seeds remain fixed while research paths update and retain suffix state',async({page})=>{
 await open(page,'hpl');await mount(page);await menu(page);await expect(page.getByLabel('Point real part',{exact:true})).toBeDisabled();await expect(page.getByLabel('Find zero/pole candidates',{exact:true})).toBeDisabled();
 await page.getByLabel('Path point',{exact:true}).selectOption('1');await page.getByLabel('Point real part',{exact:true}).fill('1.15');await page.getByLabel('Point real part',{exact:true}).press('Tab');await settled(page);
 const result=await page.evaluate(()=>(window as any).h.report().complex);expect(result.status).toBe('complete');expect(result.selected.system).toHaveLength(2);
 const snapshot=await page.evaluate(()=>(window as any).h.snapshot());expect(snapshot.complex_analysis.initial.path[0]).toEqual([.4,.2]);expect(snapshot.complex_analysis.function.seed.backend).toContain('arb');
});
test('rapid path edits fence superseded workers and stop at singularities',async({page})=>{
 await open(page,'sqrt');await mount(page);await page.evaluate(async()=>{const h=(window as any).h;for(let i=0;i<16;i++){const s=structuredClone(h.state.complex);s.path[5]=[.1+i*.02,1.1];s.cursor=i/20;h.setState({complex:s});await new Promise(r=>setTimeout(r,2));}const s=structuredClone(h.state.complex);s.path=[[1,0],[-1,0]];s.closed=false;s.cursor=1;h.setState({complex:s});});
 await expect(page.locator('.plot')).toHaveAttribute('data-complex-status',/singularity/);await settled(page);const report=await page.evaluate(()=>(window as any).h.report());expect(report.complex.selected.z).toEqual([1,0]);expect(report.jobs.cancelled).toBeGreaterThan(0);
});
test('composed laboratories expose the active controls and preserve independent paths on export',async({page})=>{
 await open(page,'comparison');await expect(page.locator('[data-complex-analysis]')).toHaveCount(2);await page.getByLabel('Active panel',{exact:true}).selectOption('panel:1');await page.getByLabel('Path position',{exact:true}).filter({visible:true}).fill('0.25');await settled(page);
 const json=await exported(page,'JSON'),s=JSON.parse(json);expect(s.panels[1].figure.complex_analysis.initial.cursor).toBe(.25);expect(s.panels[0].figure.complex_analysis.initial.cursor).toBe(1);execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'],{input:json});
});
test('narrow screens keep controls readable and allow horizontal access to linked views',async({page})=>{
 await page.setViewportSize({width:430,height:950});await open(page,'sqrt');await expect(page.locator('.bar>button')).toHaveCount(3);expect(await page.locator('.complex-scroll').evaluate(el=>el.scrollWidth>el.clientWidth)).toBe(true);
 await menu(page);const sheet=page.getByLabel('Starting sheet',{exact:true});await sheet.scrollIntoViewIfNeeded();const box=await sheet.boundingBox();expect(box!.x).toBeGreaterThanOrEqual(0);expect(box!.x+box!.width).toBeLessThanOrEqual(430);await sheet.fill('2');await sheet.press('Tab');await settled(page);
});

test('Riemann pane preserves camera and GPU meshes under scrubbing and exports its current view',async({page})=>{
 await open(page,'log');await mount(page);await page.getByLabel('Complex view',{exact:true}).selectOption('3d');await settled(page);
 const pane=page.locator('.riemann-pane');await expect(pane).toHaveAttribute('data-backend','webgl2');await expect(pane).toHaveAttribute('data-geometry-builds','1');
 const camera=await pane.getAttribute('data-camera'),box=await pane.boundingBox();
 await page.mouse.move(box!.x+box!.width*.5,box!.y+box!.height*.5);await page.mouse.down();await page.mouse.move(box!.x+box!.width*.5+75,box!.y+box!.height*.5+30,{steps:5});await page.mouse.up();
 await expect(pane).not.toHaveAttribute('data-camera',camera!);await expect.poll(()=>page.evaluate(()=>(window as any).h.snapshot().complex_analysis.initial.riemann.camera)).not.toEqual(JSON.parse(camera!));
 await page.waitForTimeout(180);await settled(page);const after=await pane.getAttribute('data-camera');
 await page.getByLabel('Path position',{exact:true}).fill('0.25');await settled(page);await expect(pane).toHaveAttribute('data-camera',after!);await expect(pane).toHaveAttribute('data-geometry-builds','1');
 const value=await page.evaluate(()=>(window as any).h.report().complex.selected);expect(JSON.parse((await pane.getAttribute('data-marker'))!)).toEqual([...value.z,value.value[1]]);
 const json=await exported(page,'JSON'),snapshot=JSON.parse(json);expect(snapshot.complex_analysis.initial.riemann.enabled).toBe(true);expect(snapshot.complex_analysis.initial.riemann.camera).toEqual(JSON.parse(after!));
 execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'],{input:json});
 const gpu=await pane.locator('canvas').evaluate(c=>(c as HTMLCanvasElement).toDataURL('image/png'));const svg=await exported(page,'Raster SVG');expect(svg).toContain(gpu);expect(svg).toContain('data-riemann-raster="true"');expect(svg).toContain('complex:riemann');expect(svg).not.toContain('complex:domain-colour');
 const vector=await exported(page,'SVG');expect(vector).toContain('data-riemann-path="true"');expect(vector).not.toContain('data-riemann-raster');
 const html=await exported(page,'HTML'),file=resolve('build/reopened-riemann.html');writeFileSync(file,html);await page.goto('file://'+file);await settled(page);await expect(page.locator('.riemann-pane')).toHaveAttribute('data-camera',after!);
 await page.getByLabel('Complex view',{exact:true}).selectOption('2d');await settled(page);await expect(page.locator('.riemann-pane')).toHaveCount(0);await expect(page.locator('[data-complex-handle="0"]')).toBeVisible();await expect(page.getByRole('group',{name:'Surface component',exact:true})).toBeHidden();
 await page.getByLabel('Complex view',{exact:true}).selectOption('3d');await settled(page);await expect(page.locator('.riemann-pane')).toHaveAttribute('data-camera',after!);
});
test('height and parameter edits rebuild surfaces and retain the camera',async({page})=>{
 await open(page,'riemann-two-cuts');await mount(page);const pane=page.locator('.riemann-pane');await expect(pane).toHaveAttribute('data-backend','webgl2');const camera=await pane.getAttribute('data-camera');
 await expect(page.getByRole('button',{name:'Plot imaginary part',exact:true})).toHaveAttribute('aria-pressed','true');await page.getByRole('button',{name:'Plot real part',exact:true}).click();await expect(page.getByRole('button',{name:'Plot real part',exact:true})).toHaveAttribute('aria-pressed','true');await settled(page);await expect(pane).toHaveAttribute('data-geometry-builds','2');await expect(pane).toHaveAttribute('data-camera',camera!);
 const marker=JSON.parse((await pane.getAttribute('data-marker'))!),selected=await page.evaluate(()=>(window as any).h.report().complex.selected);expect(marker[2]).toBe(selected.value[0]);await menu(page);await expect(page.getByLabel('Surface height',{exact:true})).toHaveValue('re');await page.locator('.view-menu>summary').click();
 await page.evaluate(()=>{const h=(window as any).h,key=Object.keys(h.state.parameters)[0];h.setParameter(key,1.2);});await settled(page);await expect(pane).toHaveAttribute('data-geometry-builds','3');
 await page.evaluate(()=>(window as any).h.undo());await settled(page);expect(await page.evaluate(()=>(window as any).h.state.complex.riemann.component)).toBe('re');
});
test('context loss has a projected fallback and recovers the surface with the same camera',async({page})=>{
 await open(page,'riemann-sqrt');const pane=page.locator('.riemann-pane');await expect(pane).toHaveAttribute('data-backend','webgl2');const camera=await pane.getAttribute('data-camera');
 await pane.locator('canvas').evaluate(c=>{const ext=(c as HTMLCanvasElement).getContext('webgl2')!.getExtension('WEBGL_lose_context')!;(window as any).restore=()=>ext.restoreContext();ext.loseContext();});
 await expect(pane).toHaveAttribute('data-backend','projected-vector');await expect(pane.locator('.riemann-vector [data-riemann-path]')).toHaveCount(1);
 await page.evaluate(()=>(window as any).restore());await expect(pane).toHaveAttribute('data-backend','webgl2');await expect(pane).toHaveAttribute('data-camera',camera!);
});
test('GPL view labels its local ribbon; composed panels export their active surface',async({page})=>{
 await open(page,'riemann-hpl');await expect(page.locator('.riemann-pane')).toHaveAttribute('data-backend','webgl2');await expect(page.locator('.riemann-labels')).toContainText('quadratic approximation');
 await open(page,'comparison');await page.getByLabel('Complex view',{exact:true}).filter({visible:true}).selectOption('3d');await settled(page);await expect(page.locator('.riemann-pane')).toHaveAttribute('data-backend','webgl2');
 const svg=await exported(page,'Raster SVG');expect(svg).toContain('data-riemann-raster="true"');const json=JSON.parse(await exported(page,'JSON'));expect(json.panels[0].figure.complex_analysis.initial.riemann.enabled).toBe(true);
});


test('Riemann views remain usable when WebGL is unavailable',async({page})=>{
 await page.addInitScript(()=>{const original=HTMLCanvasElement.prototype.getContext;HTMLCanvasElement.prototype.getContext=function(this:HTMLCanvasElement,kind:any,...args:any[]){if(kind==='webgl2'||kind==='webgl')return null;return original.call(this,kind,...args);} as any;});
 await open(page,'riemann-sqrt');const pane=page.locator('.riemann-pane');await expect(pane).toHaveAttribute('data-backend','projected-vector');await expect(pane.locator('[data-riemann-path]')).toHaveCount(1);await expect(pane.locator('.riemann-labels')).toContainText('vector fallback');
 const svg=await exported(page,'Raster SVG');expect(svg).not.toContain('data-riemann-raster');expect(svg).toContain('data-riemann-path');
});

test('nearer Riemann sheets occlude the path and cursor in the GPU image and vector fallback',async({page})=>{
 await open(page,'riemann-sqrt');await mount(page);
 await page.evaluate(()=>{const h=(window as any).h,c=structuredClone(h.state.complex);c.riemann.component='re';c.riemann.camera.position=[0,-3,5];c.cursor=1;h.setState({complex:c});});await settled(page);
 const pane=page.locator('.riemann-pane');await expect(pane).toHaveAttribute('data-backend','webgl2');
 async function redDistance(point?:number[]){
  const data=await page.evaluate(()=>{const h=(window as any).h,r=h.report().complex;return {bounds:r.riemann.bounds,marker:[...r.selected.z,r.selected.value[0]],camera:h.state.complex.riemann.camera};});
  const size=await pane.evaluate(e=>{const v=e.querySelector('.riemann-labels>svg') as SVGSVGElement;return {w:v.viewBox.baseVal.width,h:v.viewBox.baseVal.height};});
  const camera=new PerspectiveCamera(data.camera.fov,(size.w-32)/(size.h-54),.005,1000);camera.position.set(...data.camera.position as [number,number,number]);camera.up.set(...data.camera.up as [number,number,number]);camera.zoom=data.camera.zoom;camera.lookAt(new Vector3(...data.camera.target as [number,number,number]));camera.updateProjectionMatrix();camera.updateMatrixWorld(true);
  const scale=Math.max(...data.bounds.map((r:number[])=>r[1]-r[0]))/2,p=new Vector3(...(point??data.marker).map((x:number,k:number)=>(x-(data.bounds[k][0]+data.bounds[k][1])/2)/scale) as [number,number,number]).project(camera);
  return pane.locator('canvas').evaluate((c,position)=>{const canvas=c as HTMLCanvasElement,copy=document.createElement('canvas');copy.width=canvas.width;copy.height=canvas.height;const ctx=copy.getContext('2d')!;ctx.drawImage(canvas,0,0);const x=Math.round(position.x*canvas.width/position.w),y=Math.round(position.y*canvas.height/position.h),pixels=ctx.getImageData(x-1,y-1,3,3).data;let distance=Infinity;for(let i=0;i<pixels.length;i+=4)distance=Math.min(distance,Math.hypot(pixels[i]-184,pixels[i+1]-66,pixels[i+2]-34));return distance;},{x:16+(p.x+1)*(size.w-32)/2,y:32+(1-p.y)*(size.h-54)/2,...size});
 }
 expect(await redDistance([0,1.2,Math.sqrt(.6)])).toBeLessThan(15); // Front-sheet curve stays visible.
 expect(await redDistance()).toBeGreaterThan(35); // Lower-sheet endpoint is behind the upper sheet.
 expect(await redDistance([0,-1.2,-Math.sqrt(.6)])).toBeGreaterThan(35); // Hidden curve, away from its endpoint.
 const hiddenSVG=await exported(page,'SVG');expect(hiddenSVG).not.toContain('data-riemann-cursor');await page.locator('.plot').screenshot({path:resolve('build/riemann-occlusion.png')});writeFileSync(resolve('build/riemann-occlusion.json'),JSON.stringify(await page.evaluate(()=>(window as any).h.snapshot()),null,2));
 await page.getByLabel('Path position',{exact:true}).fill('0');await settled(page);expect(await redDistance()).toBeLessThan(10);
 const visibleSVG=await exported(page,'SVG');expect(visibleSVG).toContain('data-riemann-cursor');
 // Context-loss fallback applies the same sheet occlusion, rather than drawing an x-ray path.
 await page.getByLabel('Path position',{exact:true}).fill('1');await settled(page);
 await pane.locator('canvas').evaluate(c=>(c as HTMLCanvasElement).getContext('webgl2')!.getExtension('WEBGL_lose_context')!.loseContext());await expect(pane).toHaveAttribute('data-backend','projected-vector');await expect(pane.locator('[data-riemann-cursor]')).toHaveCount(0);
});
