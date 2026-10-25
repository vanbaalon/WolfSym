import { test, expect, type Page } from '@playwright/test';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
const gallery = resolve('build/three-gallery');
test.beforeAll(() => { execFileSync('../.venv/bin/python', ['../examples/graphics_3d.py', '--output', gallery], { timeout: 120000 }); });
async function open(page: Page, name: string) { await page.goto('file://' + gallery + '/' + name + '.html'); await expect(page.locator('.plot3d').first()).toHaveAttribute('data-triangles', /\d+/); await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0); }
async function exported(page: Page, format: string) { const download = page.waitForEvent('download'); await page.locator('.export-menu>summary').filter({ visible: true }).click(); await page.getByRole('button', { name: format, exact: true }).click(); return await download; }
async function data(page: Page, attr: string) { return JSON.parse((await page.locator('.plot3d').first().getAttribute('data-' + attr))!); }
async function remount(page: Page) { await page.evaluate(() => { const s = JSON.parse(document.querySelector('script[data-wolfviz]')!.textContent!); document.querySelectorAll('[data-wolfviz-host]').forEach(e => e.remove()); const host = document.createElement('div'); document.body.append(host); (window as any).handle = (window as any).WolfViz.mount(host, s); }); await expect(page.locator('.plot3d').first()).toHaveAttribute('data-triangles', /\d+/); await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0); }
test('native surface orbits, zooms, switches projection, edits ranges and reopens offline', async ({ page }) => {
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => { if (/^https?:/.test(r.url()))
        network.push(r.url()); });
    await open(page, 'surface');
    await expect(page.locator('.plot3d')).toHaveAttribute('data-backend', 'webgl2');
    await expect(page.locator('[data-label3d] [data-mml-node]').first()).toBeVisible();
    const before = await data(page, 'camera'), plot = page.locator('.plot3d'), b = await plot.boundingBox();
    await page.mouse.move(b!.x + b!.width * .5, b!.y + b!.height * .5);
    await page.mouse.down();
    await page.mouse.move(b!.x + b!.width * .65, b!.y + b!.height * .58, { steps: 5 });
    await page.mouse.up();
    await expect.poll(() => data(page, 'camera')).not.toEqual(before);
    const orbit = await data(page, 'camera');
    await page.mouse.wheel(0, -200);
    await expect.poll(() => data(page, 'camera')).not.toEqual(orbit);
    await page.locator('.view-menu>summary').click();
    await page.getByLabel('Projection', { exact: true }).selectOption('orthographic');
    await expect.poll(async () => (await data(page, 'camera')).projection).toBe('orthographic');
    await page.getByLabel('3D z minimum').fill('-0.5');
    await page.getByLabel('3D z maximum').fill('0.5');
    await page.getByLabel('3D z maximum').press('Enter');
    await expect(page.locator('.view-menu')).not.toHaveAttribute('open','');
    await expect.poll(async () => (await data(page, 'bounds'))[2]).toEqual([-.5, .5]);
    const json = await exported(page, 'JSON'), s = JSON.parse(readFileSync((await json.path())!, 'utf8'));
    expect(s.schema).toBe('wolfsymb.visual/5');
    expect(s.three.camera.projection).toBe('orthographic');
    expect(s.interaction_history.entries.length).toBeGreaterThan(1);
    execFileSync('../.venv/bin/python', ['-c', 'import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'], { input: JSON.stringify(s) });
    const html = await exported(page, 'HTML'), file = resolve('build/reopened-three.html');
    await html.saveAs(file);
    await page.goto('file://' + file);
    await expect(page.locator('.plot3d')).toHaveAttribute('data-backend', 'webgl2');
    await expect.poll(async () => (await data(page, 'bounds'))[2]).toEqual([-.5, .5]);
    await expect(page.locator('.bar>button')).toHaveCount(3);
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('ray picking returns a supplied face identity and selection survives SVG and JSON', async ({ page }) => {
    await open(page, 'indexed-mesh');
    await remount(page);
    const p = page.locator('.plot3d'), b = await p.boundingBox();
    await page.mouse.click(b!.x + b!.width * .5, b!.y + b!.height * .5);
    await expect(p).toHaveAttribute('data-selection3d', /object:/);
    await expect(page.locator('.inspector')).toHaveAttribute('open', '');
    await expect(page.locator('.inspector pre')).toContainText('face:');
    await expect(page.locator('.inspector pre')).toContainText('supplied_data');
    const json = await exported(page, 'JSON'), s = JSON.parse(readFileSync((await json.path())!, 'utf8'));
    expect(s.selection3d).toMatch(/object:/);
    const svg = await exported(page, 'Vector SVG'), text = readFileSync((await svg.path())!, 'utf8');
    expect(text).toContain('projected-vector');
    expect(text).toContain('selection3d');
    expect(text).not.toContain('<image');
});
test('WebGL context loss falls back to vectors and restores the same scene and camera', async ({ page }) => {
    const errors: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    await open(page, 'surface');
    await remount(page);
    const camera = await data(page, 'camera'), parameters = await data(page, 'parameters');
    await page.evaluate(() => { const canvas = document.querySelector('[data-wolfviz-host]')!.shadowRoot!.querySelector('canvas')!; (window as any).lost = canvas.getContext('webgl2')!.getExtension('WEBGL_lose_context'); (window as any).lost.loseContext(); });
    await expect(page.locator('.plot3d')).toHaveAttribute('data-backend', 'projected-vector');
    await expect(page.locator('.vector3d path').first()).toBeVisible();
    expect(await data(page, 'camera')).toEqual(camera);
    await page.waitForTimeout(150);
    await page.evaluate(() => (window as any).lost.restoreContext());
    await expect(page.locator('.plot3d')).toHaveAttribute('data-backend', 'webgl2');
    expect(await data(page, 'camera')).toEqual(camera);
    expect(await data(page, 'parameters')).toEqual(parameters);
    const report = await page.evaluate(() => (window as any).handle.report());
    expect(report.contexts.losses).toBe(1);
    expect(report.contexts.restores).toBe(1);
    writeFileSync(resolve('build/stage5-context-recovery.json'), JSON.stringify({ camera_preserved: true, parameters_preserved: true, contexts: report.contexts, errors }, null, 2));
    expect(errors).toEqual([]);
});
test('vector SVG and GPU raster SVG report their actual representation; PNG works', async ({ page }) => {
    await open(page, 'surface');
    const vector = await exported(page, 'Vector SVG'), v = readFileSync((await vector.path())!, 'utf8');
    expect(v).toContain('projected-vector');
    expect(v).toContain('data-mml-node');
    expect(v).not.toContain('<image');
    expect(v).toContain('Painter');
    const raster = await exported(page, 'Raster SVG'), r = readFileSync((await raster.path())!, 'utf8');
    expect(r).toContain('<image');
    expect(r).toContain('data:image/png;base64,');
    expect(r).toContain('webgl2-raster');
    expect(r).toContain('rasterized_layers');
    expect(r).toContain('object:0');
    const png = await exported(page, 'PNG');
    expect(readFileSync((await png.path())!).subarray(0, 8).toString('hex')).toBe('89504e470d0a1a0a');
});
test('mixed 2D/3D panels share native controls and undo the full document', async ({ page }) => {
    const errors: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    await open(page, 'mixed-document');
    await expect(page.locator('.document-panel .plot>svg').last()).toBeVisible();
    const slider = page.locator('.document-controls input[type=range]');
    await expect(slider).toHaveCount(1);
    await slider.fill('1.7');
    await expect.poll(async () => Object.values(await data(page, 'parameters'))).toEqual([1.7]);
    await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);
    await page.getByLabel('Active panel', { exact: true }).selectOption('panel:0');
    await page.locator('.view-menu>summary').filter({ visible: true }).click();
    await page.getByLabel('Projection', { exact: true }).selectOption('orthographic');
    await expect.poll(async () => (await data(page, 'camera')).projection).toBe('orthographic');
    await page.locator('.interact-menu>summary').filter({ visible: true }).click();
    await page.getByRole('button', { name: 'Undo', exact: true }).filter({ visible: true }).click();
    await expect.poll(async () => (await data(page, 'camera')).projection).toBe('perspective');
    const json = await exported(page, 'JSON'), s = JSON.parse(readFileSync((await json.path())!, 'utf8'));
    expect(s.panels[0].figure.schema).toBe('wolfsymb.visual/5');
    expect(s.panels[1].figure.schema).not.toBe('wolfsymb.visual/5');
    execFileSync('../.venv/bin/python', ['-c', 'import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'], { input: JSON.stringify(s) });
    const svg = await exported(page, 'SVG');
    expect(readFileSync((await svg.path())!, 'utf8')).toContain('data-three-vector');
    expect(errors).toEqual([]);
});
test('every reference family renders and default controls remain compact', async ({ page }) => {
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => { if (/^https?:/.test(r.url()))
        network.push(r.url()); });
    for (const name of ['surface', 'parametric-surface', 'parametric-curve', 'primitives', 'indexed-mesh', 'point-cloud', 'overlay', 'guarded-surface']) {
        await open(page, name);
        await expect(page.locator('.plot3d canvas')).toBeVisible();
        await expect(page.locator('.bar>button')).toHaveCount(3);
        await expect(page.locator('.plot3d [data-label3d]').first()).toBeVisible();
    }
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('worker resampling keeps the latest parameter while the camera stays interactive', async ({ page }) => {
    await open(page, 'surface');
    await remount(page);
    const before = await data(page, 'camera');
    await page.evaluate(async () => { const w = window as any, h = w.handle, id = Object.keys(h.state.parameters)[0]; w.ticks = 0; w.timer = setInterval(() => w.ticks++, 10); h.setParameter(id,.26); h.setParameter(id,.27); for (let i = 0; i < 12; i++) {
        h.setParameter(id, .3 + i * .15);
        await new Promise(r => setTimeout(r, 10));
    } h.zoom(.8); h.setParameter(id, 2.3, false); });
    await expect.poll(async () => Object.values(await data(page, 'parameters')), { timeout: 15000 }).toEqual([2.3]);
    await expect(page.locator('.plot3d[aria-busy=true]')).toHaveCount(0);
    expect(await data(page, 'camera')).not.toEqual(before);
    const m = await page.evaluate(() => { const w = window as any; clearInterval(w.timer); return { ticks: w.ticks, report: w.handle.report() }; });
    expect(m.ticks).toBeGreaterThan(5);
    expect(m.report.jobs.cancelled).toBeGreaterThan(0);
    expect(m.report.jobs.cache_bytes).toBeLessThanOrEqual(16 * 1024 * 1024);
    writeFileSync(resolve('build/stage5-worker-stress.json'), JSON.stringify(m, null, 2));
});
test('GPU context pool is bounded across a multi-panel view', async ({ page }) => {
    await open(page, 'surface');
    await page.evaluate(() => { const spec = JSON.parse(document.querySelector('script[data-wolfviz]')!.textContent!), handles = []; spec.three.nodes = [spec.three.nodes[0]]; spec.three.nodes[0].resolution = 8; spec.three.nodes[0].label = ''; spec.axes = false; spec.title = ''; document.querySelectorAll('[data-wolfviz-host]').forEach(e => e.remove()); for (let i = 0; i < 6; i++) {
        const host = document.createElement('div');
        host.style.cssText = 'position:absolute;top:0;left:0;width:500px';
        document.body.append(host);
        handles.push((window as any).WolfViz.mount(host, spec));
    } (window as any).handles = handles; });
    await expect(page.locator('.plot3d[data-backend]')).toHaveCount(6, { timeout: 15000 });
    await expect.poll(() => page.locator('.plot3d[data-backend="webgl2"]').count()).toBeLessThanOrEqual(4);
    const reports = await page.evaluate(() => (window as any).handles.map((h: any) => h.report()));
    expect(reports.every((r: any) => r.contexts.pool_size <= 4)).toBe(true);
    await page.evaluate(() => (window as any).handles.forEach((h: any) => h.destroy()));
    await expect(page.locator('.plot3d')).toHaveCount(0);
});
test('a browser without WebGL retains projected-vector orbit, labels and exports', async ({ page }) => {
    await page.addInitScript(() => { const old = HTMLCanvasElement.prototype.getContext; HTMLCanvasElement.prototype.getContext = function (this: HTMLCanvasElement, type: string, ...args: any[]) { if (type === 'webgl2' || type === 'webgl')
        return null; return (old as any).call(this, type, ...args); } as any; });
    await open(page, 'indexed-mesh');
    await expect(page.locator('.plot3d')).toHaveAttribute('data-backend', 'projected-vector');
    await expect(page.locator('.vector3d path').first()).toBeVisible();
    const before = await data(page, 'camera'), b = await page.locator('.plot3d').boundingBox();
    await page.mouse.move(b!.x + b!.width * .45, b!.y + b!.height * .5);
    await page.mouse.down();
    await page.mouse.move(b!.x + b!.width * .6, b!.y + b!.height * .6, { steps: 3 });
    await page.mouse.up();
    await expect.poll(() => data(page, 'camera')).not.toEqual(before);
    const d = await exported(page, 'Vector SVG');
    expect(readFileSync((await d.path())!, 'utf8').includes('projected-vector')).toBe(true);
});

test('shared document View retains range input focus and applies 3D bounds with Enter',async({page})=>{
    await open(page,'mixed-document');
    await page.locator('.view-menu>summary').filter({visible:true}).click();
    const lo=page.getByLabel('3D z minimum').filter({visible:true}),hi=page.getByLabel('3D z maximum').filter({visible:true});
    await lo.fill('-0.4');await hi.fill('0.4');await expect(hi).toBeFocused();await hi.press('Enter');
    await expect(page.locator('.view-menu').filter({visible:true})).not.toHaveAttribute('open','');
    await expect.poll(async()=>(await data(page,'bounds'))[2]).toEqual([-.4,.4]);
});

test('camera motion defers collision routing and does not rebuild geometry',async({page})=>{
 await open(page,'surface');await remount(page);const result=await page.evaluate(async()=>{const h=(window as any).handle,before=h.report();for(let i=0;i<24;i++){h.setCamera({position:[3.2+i*.025,-4.5,3]});await new Promise(requestAnimationFrame);}const during=h.report();await new Promise(r=>setTimeout(r,250));return {before,during,after:h.report()};});
 expect(result.during.rendering.interactive_frames-result.before.rendering.interactive_frames).toBeGreaterThan(15);
 expect(result.during.rendering.full_label_layouts).toBe(result.before.rendering.full_label_layouts);
 expect(result.after.rendering.full_label_layouts).toBeGreaterThan(result.during.rendering.full_label_layouts);
 expect(result.after.rendering.geometry_builds).toBe(result.before.rendering.geometry_builds);
 expect(result.after.jobs.started).toBe(result.before.jobs.started);
});
test('colored lights edit locally, undo and persist in leaf and mixed-document exports',async({page})=>{
 for(const name of ['surface','mixed-document']){
  await open(page,name);await page.locator('.view-menu>summary').filter({visible:true}).click();await page.locator('.lighting3d>summary').filter({visible:true}).click();
  await expect(page.getByLabel('Lighting preset',{exact:true}).filter({visible:true})).toHaveValue('studio');await page.getByLabel('Lighting preset',{exact:true}).filter({visible:true}).selectOption('neutral');await expect(page.getByLabel('Light 2 color',{exact:true}).filter({visible:true})).toHaveValue('#ffffff');
  await page.getByLabel('Light 2 color',{exact:true}).filter({visible:true}).fill('#ff6688');await page.getByLabel('Light 2 intensity',{exact:true}).filter({visible:true}).fill('3.5');
  const download=await exported(page,'JSON'),s=JSON.parse(readFileSync((await download.path())!,'utf8')),leaf=s.schema==='wolfsymb.visual/3'?s.panels[0].figure:s;
  expect(leaf.three.lights[1].color).toBe('#ff6688');expect(leaf.three.lights[1].intensity).toBe(3.5);execFileSync('../.venv/bin/python',['-c','import sys;from wolfsymb import viz;viz.Figure.from_json(sys.stdin.read())'],{input:JSON.stringify(s)});
  await page.locator('.interact-menu>summary').filter({visible:true}).click();await page.getByRole('button',{name:'Undo',exact:true}).filter({visible:true}).click();
  const restored=await exported(page,'JSON'),t=JSON.parse(readFileSync((await restored.path())!,'utf8')),v=t.schema==='wolfsymb.visual/3'?t.panels[0].figure:t;expect(v.three.lights[1].intensity).not.toBe(3.5);
 }
});

test('surface overlay curve has a clearly visible screen-width stroke in the GPU image',async({page})=>{
 await open(page,'overlay');const count=await page.evaluate(()=>{const c=document.querySelector('[data-wolfviz-host]')!.shadowRoot!.querySelector('canvas')!,gl=c.getContext('webgl2')!,pixels=new Uint8Array(c.width*c.height*4);gl.readPixels(0,0,c.width,c.height,gl.RGBA,gl.UNSIGNED_BYTE,pixels);let count=0;for(let i=0;i<pixels.length;i+=4)if(pixels[i]>100&&pixels[i]>pixels[i+1]*1.5&&pixels[i]>pixels[i+2]*1.5)count++;return count;});expect(count).toBeGreaterThan(400);
});
