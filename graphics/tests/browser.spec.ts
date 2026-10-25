import { test, expect, type Page } from '@playwright/test';
import { execFileSync } from 'node:child_process';
import { resolve } from 'node:path';
import { readFileSync, writeFileSync } from 'node:fs';
const fixture = resolve('build/browser-fixture.html');
async function chooseExport(page: Page, format: string) { await page.locator('.export-menu summary').filter({ visible: true }).click(); await page.getByRole('button', { name: format, exact: true }).click(); }
test.beforeAll(() => {
    execFileSync('../.venv/bin/python', ['../examples/graphics_primitives.py', '--output', resolve('build/primitive-gallery')]);
    execFileSync('../.venv/bin/python', ['../examples/graphics_composition.py', '--output', resolve('build/composition-gallery')]);
    execFileSync('../.venv/bin/python', ['../examples/graphics_2d.py', '--output', resolve('build/scientific-gallery')]);
    execFileSync('../.venv/bin/python', ['-c', `from wolfsymb import symbols,sin\nfrom wolfsymb import viz\nx,a,b=symbols('x a b')\nviz.explore(sin(a*x)/(1+b*x*x),x=(-8,8),parameters={a:viz.slider(.2,5,value=1.5),b:viz.slider(0,2,value=.25)},title=r'f(x;a,b)=\\frac{\\sin(ax)}{1+b x^2}').save(${JSON.stringify(fixture)})`]);
});
test('offline controls, pan/zoom, isolation, vector export and latest slider state', async ({ page }) => {
    const errors: string[] = [], requests: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => {
        if (/^https?:/.test(r.url()))
            requests.push(r.url());
    });
    await page.goto('file://' + fixture);
    await expect(page.locator('.plot svg').first()).toBeVisible();
    await expect(page.locator('input[type=range]')).toHaveCount(2);
    const path = page.locator('path[data-layer]').first(), before = await path.getAttribute('d');
    await page.getByRole('slider', { name: 'a', exact: true }).evaluate((el: HTMLInputElement) => {
        for (const n of [1, 2, 4, 2.7]) {
            el.value = String(n);
            el.dispatchEvent(new Event('input'));
        }
        el.dispatchEvent(new Event('change'));
    });
    await expect(page.locator('output').first()).toHaveText('2.7');
    await expect.poll(() => path.getAttribute('d')).not.toBe(before);
    await page.waitForTimeout(180);
    await expect(page.locator('.footer')).toContainText('Adaptive');
    await page.locator('.plot').focus();
    await page.keyboard.press('+');
    await expect.poll(() => path.getAttribute('d')).not.toBe(before);
    const htmlPromise = page.waitForEvent('download');
    await chooseExport(page, 'HTML');
    const htmlDownload = await htmlPromise;
    const savedHtml = resolve('build/reopened.html');
    await htmlDownload.saveAs(savedHtml);
    const reopened = await page.context().newPage();
    await reopened.goto('file://' + savedHtml);
    await expect(reopened.locator('.plot svg').first()).toBeVisible();
    await expect(reopened.locator('output').first()).toHaveText('2.7');
    await reopened.close();
    const downloadPromise = page.waitForEvent('download');
    await chooseExport(page, 'SVG');
    const download = await downloadPromise;
    const svg = readFileSync((await download.path())!, 'utf8');
    expect(svg).toContain('<metadata>');
    expect(svg).toContain('data-mml-node');
    expect(svg).not.toContain('<image');
    await page.getByRole('button', { name: /Toggle/ }).click();
    await expect(page.locator('path[data-layer]')).toHaveCount(0);
    await page.getByRole('button', { name: /Toggle/ }).click();
    await expect(page.locator('path[data-layer]')).not.toHaveCount(0);
    await page.screenshot({ path: 'build/browser-gallery.png', fullPage: true });
    await expect(page).toHaveScreenshot('explore.png', { fullPage: true, maxDiffPixelRatio: .01 });
    expect(errors).toEqual([]);
    expect(requests).toEqual([]);
});
test('sandboxed notebook HTML runs without a kernel or network', async ({ page }) => {
    const frameHtml = execFileSync('../.venv/bin/python', ['-c', "from wolfsymb import symbol,sin; from wolfsymb import viz; x=symbol('x'); print(viz.plot(sin(x),x=(-3,3))._repr_html_())"], { encoding: 'utf8', maxBuffer: 16 * 1024 * 1024 });
    await page.setContent(frameHtml);
    await expect(page.frameLocator('iframe').locator('.plot svg').first()).toBeVisible();
    expect(await page.locator('iframe').getAttribute('sandbox')).toBe('allow-scripts allow-downloads');
});
test('numeric expression content cannot inject script or external requests', async ({ page }) => {
    const hostile = execFileSync('../.venv/bin/python', ['-c', `from wolfsymb import symbol; from wolfsymb import viz; x=symbol('x'); print(viz.plot(x,x=(-1,1),title='</script><img src=https://example.invalid onerror=alert(1)>').to_html())`], { encoding: 'utf8', maxBuffer: 16 * 1024 * 1024 });
    let dialogs = 0;
    page.on('dialog', d => { dialogs++; d.dismiss(); });
    await page.setContent(hostile);
    await expect(page.locator('.plot svg').first()).toBeVisible();
    expect(dialogs).toBe(0);
    await expect(page.locator('img')).toHaveCount(0);
});
test('primitive gallery stays offline, selects nodes and reopens its scene snapshot', async ({ page }) => {
    const fixture = resolve('build/primitive-gallery');
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => {
        if (/^https?:/.test(r.url()))
            network.push(r.url());
    });
    await page.goto('file://' + fixture + '/primitives.html');
    await expect(page.locator('[data-scene-id]').first()).toBeVisible();
    for (const kind of ['point', 'line', 'arrow', 'polygon', 'rectangle', 'circle', 'ellipse', 'disk', 'path', 'text', 'image', 'group'])
        await expect(page.locator(`[data-kind="${kind}"]`).first()).toBeVisible();
    await expect(page.locator('.footer')).toContainText('Scene');
    await expect(page.locator('input[type=range]')).toHaveCount(0);
    await page.locator('[data-kind="point"] circle').first().click();
    await expect(page.locator('.inspector')).toHaveAttribute('open', '');
    await expect(page.locator('pre')).toContainText('user_geometry');
    const pixel = await page.locator('[data-scene-id="pixel-label"] text').evaluate(e => [e.getAttribute('x'), e.getAttribute('y')]);
    const panel = await page.locator('[data-scene-id="panel-label"] text').evaluate(e => [e.getAttribute('x'), e.getAttribute('y')]);
    await page.locator('.plot').focus();
    await page.keyboard.press('+');
    await expect(page.locator('.footer')).toContainText('Scene');
    await page.waitForTimeout(160);
    expect(await page.locator('[data-scene-id="pixel-label"] text').evaluate(e => [e.getAttribute('x'), e.getAttribute('y')])).toEqual(pixel);
    expect(await page.locator('[data-scene-id="panel-label"] text').evaluate(e => [e.getAttribute('x'), e.getAttribute('y')])).toEqual(panel);
    const count = await page.locator('[data-scene-id]').count();
    await page.getByRole('button', { name: 'Reset view', exact: true }).click();
    await expect(page.locator('[data-scene-id]')).toHaveCount(count);
    const event = page.waitForEvent('download');
    await chooseExport(page, 'HTML');
    const file = await event;
    const saved = resolve('build/reopened-primitives.html');
    await file.saveAs(saved);
    const reopened = await page.context().newPage();
    await reopened.goto('file://' + saved);
    await expect(reopened.locator('[data-scene-id]')).toHaveCount(count);
    await reopened.close();
    await page.locator('.inspector summary').click();
    await page.screenshot({ path: 'build/primitive-gallery.png', fullPage: true });
    await expect(page).toHaveScreenshot('primitives.png', { fullPage: true, maxDiffPixelRatio: .01 });
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('curve annotations preserve data links and remain inspectable', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/annotated-curve.html'));
    await expect(page.locator('path[data-layer]').first()).toBeVisible();
    await page.locator('[data-scene-id="origin"] circle').click();
    await expect(page.locator('pre')).toContainText('Marked zero');
    await expect(page.locator('pre')).toContainText('user annotation');
});
test('compact View controls edit ranges, reject invalid bounds and persist the camera', async ({ page }) => {
    await page.goto('file://' + fixture);
    await expect(page.locator('.bar > button')).toHaveCount(3);
    await expect(page.getByLabel('x minimum', { exact: true })).not.toBeVisible();
    const before = await page.locator('path[data-layer]').first().getAttribute('d');
    await page.getByRole('button', { name: 'Zoom in', exact: true }).click();
    await expect.poll(() => page.locator('path[data-layer]').first().getAttribute('d')).not.toBe(before);
    await page.locator('.view-menu summary').click();
    await page.getByLabel('x minimum', { exact: true }).fill('-2');
    await page.getByLabel('x maximum', { exact: true }).fill('4');
    await page.getByLabel('y minimum', { exact: true }).fill('-0.5');
    await page.getByLabel('y maximum', { exact: true }).fill('0.75');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await expect(page.locator('.view-menu')).not.toHaveAttribute('open', '');
    await page.locator('.view-menu summary').click();
    await expect(page.getByLabel('x minimum', { exact: true })).toHaveValue('-2');
    await expect(page.getByLabel('x maximum', { exact: true })).toHaveValue('4');
    await page.getByLabel('x minimum', { exact: true }).fill('10');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await expect(page.getByRole('alert')).toContainText('min < max');
    await page.keyboard.press('Escape');
    const event = page.waitForEvent('download');
    await chooseExport(page, 'JSON');
    const file = await event;
    const spec = JSON.parse(readFileSync((await file.path())!, 'utf8'));
    expect(spec.domain).toEqual([-2, 4]);
    expect(spec.yrange).toEqual([-.5, .75]);
    expect(spec.aspect).toBe('auto');
    const htmlEvent = page.waitForEvent('download');
    await chooseExport(page, 'HTML');
    const html = await htmlEvent;
    const saved = resolve('build/ranges.html');
    await html.saveAs(saved);
    const reopened = await page.context().newPage();
    await reopened.goto('file://' + saved);
    await reopened.locator('.view-menu summary').click();
    await expect(reopened.getByLabel('x maximum', { exact: true })).toHaveValue('4');
    await expect(reopened.getByLabel('y maximum', { exact: true })).toHaveValue('0.75');
    await reopened.close();
    await page.getByRole('button', { name: 'Reset view', exact: true }).click();
    await page.locator('.view-menu summary').click();
    await expect(page.getByLabel('x minimum', { exact: true })).toHaveValue('-8');
    await page.screenshot({ path: 'build/view-controls.png', fullPage: true });
});
test('equal-scale lock can be released for exact independent ranges', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/primitives.html'));
    await page.locator('.view-menu summary').click();
    await expect(page.getByRole('checkbox', { name: 'Equal scale' })).toBeChecked();
    await page.getByLabel('x minimum', { exact: true }).fill('-1');
    await page.getByLabel('x maximum', { exact: true }).fill('1');
    await page.getByLabel('y minimum', { exact: true }).fill('-1');
    await page.getByLabel('y maximum', { exact: true }).fill('1');
    await page.getByRole('checkbox', { name: 'Equal scale' }).uncheck();
    await expect(page.getByLabel('x minimum', { exact: true })).toHaveValue('-1');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await page.locator('.view-menu summary').click();
    await expect(page.getByLabel('x minimum', { exact: true })).toHaveValue('-1');
    await expect(page.getByLabel('x maximum', { exact: true })).toHaveValue('1');
    await expect(page.getByLabel('y minimum', { exact: true })).toHaveValue('-1');
    await expect(page.getByLabel('y maximum', { exact: true })).toHaveValue('1');
});
async function hoverCurve(page: Page) {
    const point = await page.locator('path[data-layer]').first().evaluate((el: SVGPathElement) => { const p = el.getPointAtLength(el.getTotalLength() * .42), m = el.getScreenCTM()!, v = new DOMPoint(p.x, p.y).matrixTransform(m); return { x: v.x, y: v.y }; });
    await page.mouse.move(point.x, point.y);
    return point;
}
test('hover tooltips typeset LaTeX offline with readable contrast', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/annotated-curve.html'));
    await hoverCurve(page);
    const tip = page.getByRole('tooltip');
    await expect(tip).toBeVisible();
    await expect(tip.locator('.tooltip-formula svg path').first()).toBeVisible();
    await expect(tip.locator('.tooltip-values')).toContainText('x =');
    await expect(tip.locator('.tooltip-note')).toContainText('53-bit');
    expect(await tip.textContent()).not.toContain('\\sin');
    expect(await tip.locator('svg').evaluate(el => getComputedStyle(el).color)).toBe('rgb(255, 255, 255)');
    await page.screenshot({ path: 'build/typeset-tooltip.png', fullPage: true });
});
test('annotation labels avoid the curve after zoom and in exported SVG', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/annotated-curve.html'));
    const annotation = page.locator('[data-kind=text] [data-label-box]').last();
    await expect(annotation).toHaveAttribute('data-label-conflicts', '0');
    await expect(annotation).toHaveAttribute('data-label-moved', 'true');
    const before = await annotation.getAttribute('data-label-box');
    await page.getByRole('button', { name: 'Zoom in', exact: true }).click();
    await expect.poll(() => annotation.getAttribute('data-label-box')).not.toBe(before);
    await expect(annotation).toHaveAttribute('data-label-conflicts', '0');
    const event = page.waitForEvent('download');
    await chooseExport(page, 'SVG');
    const file = await event;
    const svg = readFileSync((await file.path())!, 'utf8');
    expect(svg).toContain('candidates-grid-v2');
    expect(svg).toContain('data-label-moved="true"');
});
test('callout text, shaft and arrowhead stay clear of the curve and remain connected', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/annotated-curve.html'));
    async function checkCallout() {
        const annotation = page.locator('[data-scene-id="zero-callout"] [data-label-box]');
        await expect(annotation).toHaveAttribute('data-label-conflicts', '0');
        await expect(annotation).toHaveAttribute('data-leader-conflicts', '0');
        const geometry = await page.locator('.plot svg').first().evaluate(root => {
            const label = root.querySelector('[data-scene-id="zero-callout"] [data-label-box]')!;
            const [x, y, w, h] = label.getAttribute('data-label-box')!.split(' ').map(Number);
            const shaft = root.querySelector('[data-annotation-leader]') as SVGPathElement, head = root.querySelector('[data-annotation-head]') as SVGPathElement;
            const a = shaft.getPointAtLength(0), b = shaft.getPointAtLength(shaft.getTotalLength()), dx = b.x - a.x, dy = b.y - a.y;
            const manifest = JSON.parse(root.querySelector('metadata')!.textContent!), placement = manifest.label_layout.placements.find((p: any) => p.id === 'zero-callout');
            const [tx, ty] = placement.leader.target;
            let textHits = 0, arrowHits = 0;
            for (const curve of Array.from(root.querySelectorAll<SVGPathElement>('path[data-layer]'))) {
                const length = curve.getTotalLength(), steps = Math.ceil(length * 2);
                for (let i = 0; i <= steps; i++) {
                    const p = curve.getPointAtLength(length * i / steps);
                    if (p.x > x - 2 && p.x < x + w + 2 && p.y > y - 2 && p.y < y + h + 2)
                        textHits++;
                    if (Math.hypot(p.x - tx, p.y - ty) < 10)
                        continue;
                    const t = Math.max(0, Math.min(1, ((p.x - a.x) * dx + (p.y - a.y) * dy) / (dx * dx + dy * dy)));
                    if (Math.hypot(p.x - a.x - t * dx, p.y - a.y - t * dy) < 2.5 || head.isPointInFill(new DOMPoint(p.x, p.y)))
                        arrowHits++;
                }
            }
            return { textHits, arrowHits, gap: Math.hypot(Math.max(x - a.x, 0, a.x - x - w), Math.max(y - a.y, 0, a.y - y - h)), targetGap: Math.hypot(b.x - tx, b.y - ty), nativeTitles: root.querySelectorAll('title').length };
        });
        expect(geometry.textHits).toBe(0);
        expect(geometry.arrowHits).toBe(0);
        expect(geometry.gap).toBeGreaterThanOrEqual(5.99);
        expect(geometry.gap).toBeLessThanOrEqual(8.5);
        expect(geometry.targetGap).toBeCloseTo(8, 3);
        expect(geometry.nativeTitles).toBe(0);
    }
    await checkCallout();
    await page.screenshot({ path: 'build/annotation-layout.png', fullPage: true });
    for (let i = 0; i < 2; i++) {
        const previous = await page.locator('[data-annotation-leader]').getAttribute('d');
        await page.getByRole('button', { name: 'Zoom in', exact: true }).click();
        await expect.poll(() => page.locator('[data-annotation-leader]').getAttribute('d')).not.toBe(previous);
        await checkCallout();
    }
    await page.locator('.view-menu summary').click();
    for (const [name, value] of [['x minimum', '-3'], ['x maximum', '5'], ['y minimum', '-1.3'], ['y maximum', '1.3']])
        await page.getByLabel(name, { exact: true }).fill(value);
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await checkCallout();
});
test('tooltip placement clears the hovered curve when a free nearby position exists', async ({ page }) => {
    await page.goto('file://' + resolve('build/primitive-gallery/annotated-curve.html'));
    await hoverCurve(page);
    const tooltip = await page.getByRole('tooltip').boundingBox();
    expect(tooltip).not.toBeNull();
    const hits = await page.locator('path[data-layer]').first().evaluate((el: SVGPathElement, box) => {
        const m = el.getScreenCTM()!, length = el.getTotalLength();
        let hits = 0;
        for (let i = 0; i <= 1000; i++) {
            const p = el.getPointAtLength(length * i / 1000), v = new DOMPoint(p.x, p.y).matrixTransform(m);
            if (v.x > box!.x && v.x < box!.x + box!.width && v.y > box!.y && v.y < box!.y + box!.height)
                hits++;
        }
        return hits;
    }, tooltip);
    expect(hits).toBe(0);
});
async function panelMetadata(page: Page, id: string) {
    return page.locator(`.document-panel[data-panel-id="${id}"] .plot>svg>metadata`).first().evaluate(el => JSON.parse(el.textContent!));
}
test('linked document shares one control and camera, preserves latest state and stays offline', async ({ page }) => {
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => {
        if (/^https?:/.test(r.url()))
            network.push(r.url());
    });
    await page.goto('file://' + resolve('build/composition-gallery/linked.html'));
    await expect(page.locator('.document-panel')).toHaveCount(2);
    await expect(page.locator('.document-controls input[type=range]')).toHaveCount(1);
    await expect(page.getByRole('button', { name: 'Zoom in', exact: true })).toHaveCount(1);
    await expect.poll(async () => JSON.stringify((await panelMetadata(page, 'panel:1')).domain)).toBe('[-6,6]');
    const first = await panelMetadata(page, 'panel:0');
    await page.getByRole('button', { name: 'Zoom in', exact: true }).click();
    await expect.poll(async () => JSON.stringify((await panelMetadata(page, 'panel:0')).domain)).not.toBe(JSON.stringify(first.domain));
    await expect.poll(async () => JSON.stringify((await panelMetadata(page, 'panel:1')).domain)).toBe(JSON.stringify((await panelMetadata(page, 'panel:0')).domain));
    const box = await page.locator('.document-panel[data-panel-id="panel:0"] .plot').boundingBox();
    const beforePan = (await panelMetadata(page, 'panel:0')).domain;
    await page.mouse.move(box!.x + box!.width * .5, box!.y + box!.height * .6);
    await page.mouse.down();
    await page.mouse.move(box!.x + box!.width * .5 + 40, box!.y + box!.height * .6 + 15, { steps: 4 });
    await page.mouse.up();
    await expect.poll(async () => (await panelMetadata(page, 'panel:0')).domain).not.toEqual(beforePan);
    await expect.poll(async () => (await panelMetadata(page, 'panel:1')).domain).toEqual((await panelMetadata(page, 'panel:0')).domain);
    await expect.poll(async () => (await panelMetadata(page, 'panel:1')).yrange).toEqual((await panelMetadata(page, 'panel:0')).yrange);
    const before = await page.locator('.document-panel[data-panel-id="panel:1"] path[data-layer]').getAttribute('d');
    await page.locator('.document-controls input[type=range]').evaluate((el: HTMLInputElement) => {
        for (const value of [1.3, 2.7, 1.6, 2.3]) {
            el.value = String(value);
            el.dispatchEvent(new Event('input'));
        }
        el.dispatchEvent(new Event('change'));
    });
    await expect.poll(() => page.locator('.document-panel[data-panel-id="panel:1"] path[data-layer]').getAttribute('d')).not.toBe(before);
    await page.getByLabel('Active panel', { exact: true }).selectOption('panel:1');
    await page.locator('.view-menu').filter({ visible: true }).locator('summary').click();
    for (const [name, value] of [['x minimum', '-2'], ['x maximum', '3'], ['y minimum', '-1.5'], ['y maximum', '1.5']])
        await page.getByLabel(name, { exact: true }).filter({ visible: true }).fill(value);
    await expect(page.getByLabel('Equal scale', { exact: true }).filter({ visible: true })).toBeDisabled();
    await page.getByLabel('x maximum', { exact: true }).filter({ visible: true }).fill('-3');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await expect(page.getByRole('alert').filter({ visible: true })).toContainText('finite bounds');
    await page.getByLabel('x maximum', { exact: true }).filter({ visible: true }).fill('3');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    for (const id of ['panel:0', 'panel:1'])
        await expect.poll(async () => (await panelMetadata(page, id)).domain).toEqual([-2, 3]);
    await page.locator('.document-backdrop [data-legend-key]').first().click();
    await expect(page.locator('.document-panel[data-panel-id="panel:0"] path[data-layer]')).toHaveCount(0);
    const jsonEvent = page.waitForEvent('download');
    await chooseExport(page, 'JSON');
    const saved = JSON.parse(readFileSync((await (await jsonEvent).path())!, 'utf8'));
    expect(saved.schema).toBe('wolfsymb.visual/3');
    expect(saved.active).toBe('panel:1');
    expect(saved.bindings[0].value).toBe(2.3);
    expect(saved.panels[0].figure.hidden_layers).toEqual(['curve:0']);
    expect(saved.panels[1].figure.domain).toEqual([-2, 3]);
    const htmlEvent = page.waitForEvent('download');
    await chooseExport(page, 'HTML');
    const savedHTML = resolve('build/reopened-document.html');
    writeFileSync(savedHTML, readFileSync((await (await htmlEvent).path())!));
    const reopened = await page.context().newPage();
    await reopened.goto('file://' + savedHTML);
    await expect(reopened.locator('.document-panel')).toHaveCount(2);
    await expect(reopened.locator('.document-controls input[type=range]')).toHaveValue('2.3');
    await expect(reopened.locator('.document-panel[data-panel-id="panel:0"] path[data-layer]')).toHaveCount(0);
    await expect.poll(async () => (await panelMetadata(reopened, 'panel:1')).domain).toEqual([-2, 3]);
    await reopened.close();
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('independent controls and inset cameras remain independent', async ({ page }) => {
    await page.goto('file://' + resolve('build/composition-gallery/independent.html'));
    const sliders = page.locator('.document-controls input[type=range]');
    await expect(sliders).toHaveCount(2);
    const before = await page.locator('.document-panel[data-panel-id="panel:1"] path[data-layer]').getAttribute('d');
    await sliders.first().fill('2.5');
    await sliders.first().dispatchEvent('input');
    await expect(sliders.last()).toHaveValue('1');
    await expect(page.locator('.document-panel[data-panel-id="panel:1"] path[data-layer]')).toHaveAttribute('d', before!);
    await page.goto('file://' + resolve('build/composition-gallery/inset.html'));
    await expect(page.locator('.document-panel[data-inset=true]')).toHaveCount(1);
    const main = await panelMetadata(page, 'main'), detail = page.locator('.document-panel[data-panel-id="detail"] .plot'), box = await detail.boundingBox();
    await page.mouse.move(box!.x + box!.width * .5, box!.y + box!.height * .5);
    await page.mouse.wheel(0, -200);
    await expect.poll(async () => JSON.stringify((await panelMetadata(page, 'detail')).domain)).not.toBe('[-0.8,0.8]');
    expect((await panelMetadata(page, 'main')).domain).toEqual(main.domain);
    await expect(page.getByLabel('Active panel', { exact: true })).toHaveValue('detail');
    await expect(page.locator('.document-panel[data-panel-id="main"] [data-label-box]')).toHaveAttribute('data-label-conflicts', '0');
    await page.getByLabel('Active panel', { exact: true }).selectOption('main');
    await page.getByRole('button', { name: 'Zoom in', exact: true }).click();
    await expect.poll(async () => (await panelMetadata(page, 'main')).domain).not.toEqual(main.domain);
    await expect(page.locator('.document-panel[data-panel-id="main"] [data-label-box]')).toHaveAttribute('data-label-conflicts', '0');
});
test('mixed document renders shared vector guides and exports all panels to SVG and PNG', async ({ page }) => {
    const errors: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.goto('file://' + resolve('build/composition-gallery/composition.html'));
    await expect(page.locator('.document-panel')).toHaveCount(5);
    await expect(page.locator('.document-backdrop [data-colorbar]')).toHaveCount(1);
    await expect(page.locator('.document-controls input[type=range]')).toHaveCount(1);
    await expect(page.locator('.document-panel .plot>svg')).toHaveCount(5);
    await page.screenshot({ path: 'build/composition.png', fullPage: true });
    const event = page.waitForEvent('download');
    await chooseExport(page, 'SVG');
    const svg = readFileSync((await (await event).path())!, 'utf8');
    expect((svg.match(/data-panel-id=/g) || []).length).toBe(5);
    expect(svg).toContain('data-colorbar');
    expect(svg).toContain('data-annotation-leader');
    const ids = [...svg.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    expect(new Set(ids).size).toBe(ids.length);
    for (const m of svg.matchAll(/url\(#([^)]*)\)/g))
        expect(ids).toContain(m[1]);
    expect(svg).not.toMatch(/foreignObject|<script|NaN/);
    const pngEvent = page.waitForEvent('download');
    await chooseExport(page, 'PNG');
    const png = readFileSync((await (await pngEvent).path())!);
    expect(png.subarray(0, 8).toString('hex')).toBe('89504e470d0a1a0a');
    expect(errors).toEqual([]);
});
test('panel legends toggle curves by pointer and keyboard and preserve their state', async ({ page }) => {
    await page.goto('file://' + resolve('build/composition-gallery/panel-legends.html'));
    const curves = page.locator('.document-panel[data-panel-id="panel:0"] path[data-layer]'), entry = page.locator('.document-panel[data-panel-id="panel:0"] [data-layer-legend]').first();
    await expect(curves).toHaveCount(2);
    await entry.click();
    await expect(curves).toHaveCount(1);
    await expect(entry).toHaveAttribute('aria-pressed', 'false');
    await entry.press('Enter');
    await expect(curves).toHaveCount(2);
    await expect(entry).toHaveAttribute('aria-pressed', 'true');
});
test('scientific density and contour resample offline, inspect typed values, and reopen v4', async ({ page }) => {
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => {
        if (/^https?:/.test(r.url()))
            network.push(r.url());
    });
    await page.goto('file://' + resolve('build/scientific-gallery/interactive-field.html'));
    await expect(page.locator('.plot svg').first()).toBeVisible();
    await expect(page.locator('[data-scientific-colorbar]')).toHaveCount(1);
    await expect(page.locator('input[type=range]')).toHaveCount(1);
    const image = page.locator('.plot image').first(), before = await image.getAttribute('href');
    await page.getByRole('slider', { name: 'a', exact: true }).evaluate((el: HTMLInputElement) => { el.value = '2'; el.dispatchEvent(new Event('input')); el.dispatchEvent(new Event('change')); });
    await expect.poll(() => image.getAttribute('href')).not.toBe(before);
    await expect(page.locator('.footer')).toContainText('local');
    const box = (await page.locator('.plot').boundingBox())!;
    await page.mouse.click(box.x + box.width * .55, box.y + box.height * .45);
    await expect(page.locator('.inspector pre')).toContainText('outputs');
    await expect(page.locator('.inspector pre')).toContainText('sampled');
    await page.locator('.plot').focus();
    await page.keyboard.press('+');
    await page.waitForTimeout(200);
    const jsonPromise = page.waitForEvent('download');
    await chooseExport(page, 'JSON');
    const jsonFile = await jsonPromise;
    const snapshot = JSON.parse(readFileSync((await jsonFile.path())!, 'utf8'));
    expect(snapshot.schema).toBe('wolfsymb.visual/4');
    expect(snapshot.domain[1] - snapshot.domain[0]).toBeLessThan(6);
    expect(snapshot.inputs[1].value).toBe(2);
    expect(snapshot.plots).toHaveLength(2);
    const htmlPromise = page.waitForEvent('download');
    await chooseExport(page, 'HTML');
    const saved = resolve('build/scientific-reopened.html');
    await (await htmlPromise).saveAs(saved);
    await page.goto('file://' + saved);
    await expect(page.locator('.plot image').first()).toBeVisible();
    await expect(page.locator('output').first()).toHaveText('2');
    await expect(page.locator('[data-scientific-colorbar]')).toHaveCount(1);
    const svgPromise = page.waitForEvent('download');
    await chooseExport(page, 'SVG');
    const svg = readFileSync((await (await svgPromise).path())!, 'utf8');
    expect(svg).toContain('rasterized_layers');
    expect(svg).toContain('scientific');
    expect(svg).toContain('data-mml-node');
    expect(svg).not.toContain('<foreignObject');
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('every scientific gallery page renders all panels without kernel or network', async ({ page }) => {
    test.setTimeout(60000);
    const errors: string[] = [], network: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => {
        if (/^https?:/.test(r.url()))
            network.push(r.url());
    });
    const inventory: Record<string, {
        panels: number;
    }> = JSON.parse(readFileSync(resolve('build/scientific-gallery/inventory.json'), 'utf8'));
    for (const [name, data] of Object.entries(inventory)) {
        await page.goto('file://' + resolve('build/scientific-gallery/' + name + '.html'));
        await expect(page.locator('[data-panel-id] .plot>svg')).toHaveCount(data.panels);
        await expect(page.getByRole('combobox', { name: 'Active panel' })).toHaveCount(1);
        await expect(page.locator('.error')).toHaveCount(0);
        const metadata = await page.locator('[data-panel-id] .plot>svg>metadata').allTextContents();
        expect(metadata).toHaveLength(data.panels);
        expect(metadata.every(m => m.includes('scientific'))).toBeTruthy();
    }
    expect(errors).toEqual([]);
    expect(network).toEqual([]);
});
test('logarithmic camera edits reject nonpositive bounds and zoom geometrically', async ({ page }) => {
    const file = resolve('build/scientific-log.html');
    execFileSync('../.venv/bin/python', ['-c', `from wolfsymb import viz\nviz.list_line([(1,1),(10,10),(100,100)],xscale='log',yscale='log').save(${JSON.stringify(file)})`]);
    await page.goto('file://' + file);
    await page.getByText('View', { exact: true }).click();
    const fields = page.locator('.range-grid input');
    await fields.nth(0).fill('-1');
    await fields.nth(1).fill('100');
    await fields.nth(2).fill('1');
    await fields.nth(3).fill('100');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await expect(page.locator('.range-error')).toContainText('positive');
    await fields.nth(0).fill('1');
    await page.getByRole('button', { name: 'Apply ranges', exact: true }).click();
    await page.locator('.plot').focus();
    await page.keyboard.press('+');
    await page.waitForTimeout(180);
    await page.getByText('View', { exact: true }).click();
    const lo = Number(await fields.nth(0).inputValue()), hi = Number(await fields.nth(1).inputValue());
    expect(Math.abs(Math.log10(hi / lo) - 1.6)).toBeLessThan(1e-9);
    await expect(page.getByRole('checkbox', { name: /Equal/ })).toBeDisabled();
});
test('two touch pointers pinch the scientific camera without adding toolbar controls', async ({ page }) => {
    await page.goto('file://' + resolve('build/scientific-gallery/interactive-field.html'));
    const plot = page.locator('.plot');
    await expect(plot.locator('svg').first()).toBeVisible();
    await plot.evaluate(el => {
        const r = el.getBoundingClientRect();
        const send = (type: string, id: number, x: number) => el.dispatchEvent(new PointerEvent(type, { bubbles: true, pointerType: 'touch', pointerId: id, clientX: r.left + r.width * x, clientY: r.top + r.height * .5 }));
        // Synthetic events do not establish a native pointer capture.
        el.setPointerCapture = () => { };
        send('pointerdown', 101, .4);
        send('pointerdown', 102, .6);
        send('pointermove', 101, .3);
        send('pointermove', 102, .7);
        send('pointerup', 101, .3);
        send('pointerup', 102, .7);
    });
    await page.waitForTimeout(180);
    await page.getByText('View', { exact: true }).click();
    const fields = page.locator('.range-grid input');
    expect(Number(await fields.nth(1).inputValue()) - Number(await fields.nth(0).inputValue())).toBeLessThan(4);
    await expect(page.locator('.bar>button')).toHaveCount(3);
});
test('native core piecewise runs lazily offline and exports its catalogue semantics', async ({ page }) => {
    const file = resolve('build/native-piecewise.html'), errors: string[] = [];
    page.on('pageerror', e => errors.push(e.message));
    execFileSync('../.venv/bin/python', ['-c', "from wolfsymb import symbol,piecewise,le,log;from wolfsymb import viz;x=symbol('x');viz.plot(piecewise([(0,le(x,0))],default=log(x)),x=(-2,2)).save(" + JSON.stringify(file) + ")"]);
    await page.goto('file://' + file);
    await expect(page.locator('.plot>svg')).toBeVisible();
    const meta = JSON.parse((await page.locator('.plot>svg>metadata').textContent())!);
    expect(meta.scientific[0].invalid_samples).toBe(0);
    expect(meta.plots[0].program.function_semantics.some((s: any) => s.head === 'piecewise')).toBeTruthy();
    expect(meta.plots[0].program.instructions.some((n: any) => n.op === 'select')).toBeTruthy();
    const commands = await page.locator('[data-kind=path] path').first().getAttribute('d');
    expect((commands?.match(/M/g) ?? []).length).toBeGreaterThanOrEqual(2);
    expect(errors).toEqual([]);
});
