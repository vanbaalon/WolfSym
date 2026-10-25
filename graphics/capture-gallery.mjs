// Gallery previews use the same offline renderer, initial camera and lighting as the page.
// This development tool deliberately fails if WebGL is unavailable; a vector fallback
// must be requested and labeled explicitly by the gallery generator.
import {chromium} from 'playwright';
import {readFile, writeFile, mkdir, rename} from 'node:fs/promises';
import {createHash} from 'node:crypto';
import {resolve, join} from 'node:path';
import {pathToFileURL} from 'node:url';

const hash = data => createHash('sha256').update(data).digest('hex');
const countPlots = spec => spec.panels
  ? spec.panels.reduce((n, panel) => n + countPlots(panel.figure), 0)
  : spec.three || spec.complex_analysis?.initial.riemann?.enabled ? 1 : 0;
const countLeaves = spec => spec.panels ? spec.panels.reduce((n,p) => n+countLeaves(p.figure),0) : 1;

export async function captureScene(page, directory, name) {
  if (!/^[a-z0-9-]+$/.test(name)) throw new Error('Invalid gallery scene name');
  const json = await readFile(join(directory, name + '.json'));
  const html = await readFile(join(directory, name + '.html'));
  const spec = JSON.parse(json);
  const gpuPlots = countPlots(spec);
  const viewport = {width: Math.max(800, spec.width + 64), height: spec.height + 200};
  await page.setViewportSize(viewport);
  await page.goto(pathToFileURL(join(directory, name + '.html')).href);
  await page.locator('[data-wolfviz-host]').first().waitFor();
  await page.evaluate(width => {
    document.body.style.margin = '0';
    document.querySelector('[data-wolfviz-host]').style.width = width + 'px';
  }, spec.width);
  // Walk shadow roots, including nested document panels. Wait for every worker
  // and GPU scene instead of capturing a loading frame or vector placeholder.
  await page.waitForFunction(expected => {
    const plots = [];
    function visit(root) {
      plots.push(...root.querySelectorAll('.plot3d,.riemann-pane'));
      for (const el of root.querySelectorAll('*')) if (el.shadowRoot) visit(el.shadowRoot);
    }
    visit(document);
    return plots.length === expected && plots.every(p =>
      p.dataset.backend === 'webgl2' && p.hasAttribute('data-triangles') &&
      (p.matches('.riemann-pane') || p.getAttribute('aria-busy') === 'false'));
  }, gpuPlots, {timeout: 30000});
  await page.waitForFunction(expected => {
    const plots=[];
    function visit(root) {
      plots.push(...root.querySelectorAll('.plot'));
      for(const el of root.querySelectorAll('*'))if(el.shadowRoot)visit(el.shadowRoot);
    }
    visit(document);
    return plots.length===expected && plots.every(p=>p.getAttribute('aria-busy')==='false'&&p.querySelector('svg'));
  },countLeaves(spec));
  if (!gpuPlots) {
    await page.locator('.plot svg').first().waitFor();
    await page.locator('.plot[aria-busy="false"]').first().waitFor();
  }
  await page.evaluate(async () => {
    await document.fonts.ready;
    await new Promise(requestAnimationFrame);
    await new Promise(requestAnimationFrame);
  });
  const scene = page.locator(spec.panels ? '.document-canvas' : spec.three ? '.plot3d' : '.plot').first();
  const png = await scene.screenshot({animations: 'disabled', scale: 'css'});
  return {png, metadata: {
    name, file: `thumbnails/${name}.png`, backend: gpuPlots ? 'webgl2' : 'svg',
    viewport, figureWidth: spec.width,
    width: png.readUInt32BE(16), height: png.readUInt32BE(20),
    htmlSha256: hash(html), specSha256: hash(json), pngSha256: hash(png),
  }};
}

export async function captureGallery(directory, names) {
  directory = resolve(directory);
  await mkdir(join(directory, 'thumbnails'), {recursive: true});
  const browser = await chromium.launch();
  const entries = [];
  try {
    const page = await browser.newPage({deviceScaleFactor: 1});
    const errors = [];
    page.on('pageerror', error => errors.push(error.message));
    // Generated galleries are standalone. Catch accidental remote dependencies.
    await page.route(/^https?:/, route => {
      errors.push(`Unexpected remote request: ${route.request().url()}`);
      return route.abort();
    });
    for (const name of names) {
      const {png, metadata} = await captureScene(page, directory, name);
      if (errors.length) throw new Error(errors.join('\n'));
      const target = join(directory, metadata.file);
      await writeFile(target + '.tmp', png);
      await rename(target + '.tmp', target);
      entries.push(metadata);
    }
    await writeFile(join(directory, 'thumbnails/manifest.json'), JSON.stringify({
      renderer: 'offline-browser', chromium: browser.version(), entries,
    }, null, 2) + '\n');
  } finally {
    await browser.close();
  }
}

if (process.argv[1] && import.meta.url === pathToFileURL(resolve(process.argv[1])).href) {
  const [directory, ...names] = process.argv.slice(2);
  if (!directory || !names.length) throw new Error('Usage: node capture-gallery.mjs DIRECTORY SCENE...');
  await captureGallery(directory, names);
}
