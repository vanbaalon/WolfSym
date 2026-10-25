import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Layer, Spec, evaluate, sample, validate, initialState, autoRange, validRange } from '../src/engine';
import { render } from '../src/render';
const x = { op: 'input', id: 'x' }, one = { op: 'number', value: 1 };
const pole: Layer = { id: 'c', label: '1/(x-1)', source: { expression: '1/(x-1)', latex: '\\frac{1}{x-1}', expression_hash: 'abc', context_hash: 'ctx' }, program: [x, one, { op: 'number', value: -1 }, { op: 'add', args: [0, 2] }, { op: 'pow', args: [3, 2] }], output: 4, guards: [{ node: 3, kind: 'nonzero', root: 1 }], exclusions: [] };
const spec: Spec = { schema: 'wolfsymb.visual/1', title: 'f(x)', xlabel: 'x', ylabel: 'f(x)', width: 840, height: 500, domain: [-3, 3], yrange: null, inputs: [{ id: 'x', name: 'x', latex: 'x' }], layers: [pole], theme: 'paper', quality: 'adaptive' };
test('allowlisted evaluator uses backward references', () => { assert.equal(evaluate(pole.program, { x: 3 })[4], .5); validate(spec); });
test('no segment bridges a declared reciprocal guard', () => {
    const r = sample(pole, 'x', [-3, 3], {});
    assert.ok(r.exclusions.includes(1));
    assert.ok(r.segments.length >= 2);
    for (const s of r.segments)
        assert.ok(!(s[0][0] < 1 && s.at(-1)![0] > 1));
});
test('oscillations expose unresolved intervals and bounded work', () => { const l = { ...pole, program: [x, { op: 'number', value: -1 }, { op: 'pow', args: [0, 1] }, { op: 'sin', args: [2] }], output: 3, guards: [{ node: 0, root: 0, kind: 'nonzero' as const }] }; const r = sample(l, 'x', [-1, 1], {}); assert.ok(r.unresolved.length > 0); assert.ok(r.evaluations <= 8192); });
test('overflow never reaches SVG geometry', () => { const l = { ...pole, program: [x, { op: 'number', value: 1000 }, { op: 'mul', args: [0, 1] }, { op: 'exp', args: [2] }], output: 3, guards: [] }; const r = sample(l, 'x', [0, 2], {}); assert.ok(r.segments.flat().every(p => p.every(Number.isFinite))); });
test('hostile opcodes, references, payloads and versions rejected', () => {
    for (const mutate of [(s: any) => s.schema = '2', (s: any) => s.layers[0].program[0] = { op: 'eval', value: 'alert(1)' }, (s: any) => s.layers[0].program[0] = { op: 'sin', args: [100] }, (s: any) => s.width = 1e9, (s: any) => s.layers[0].guards[0].node = -1, (s: any) => s.title = 'x'.repeat(4097)]) {
        const s = structuredClone(spec);
        mutate(s);
        assert.throws(() => validate(s));
    }
});
test('publication SVG contains vector math and source manifest', () => { const r = render(spec, initialState(spec)); assert.match(r.svg, /<metadata>/); assert.match(r.svg, /data-mml-node/); assert.match(r.svg, /expression_hash/); assert.doesNotMatch(r.svg, /<image|<foreignObject|<script/); assert.equal(r.svg, render(spec, initialState(spec)).svg); });
test('labels escape markup and reject HTML TeX commands', () => { const r = render({ ...spec, title: '<script>alert(1)</script>' }, initialState(spec)); assert.doesNotMatch(r.svg, /<script>/); assert.throws(() => render({ ...spec, title: '\\href{javascript:alert(1)}{x}' }, initialState(spec))); });
import { SceneNode, validateScene, multiply, transform, identity } from '../src/scene';
import { renderScene } from '../src/scene-render';
const scenePoint: SceneNode = { id: 'p', name: 'point', kind: 'point', position: [0, 0], coordinates: 'inherit', style: {}, transform: identity, clip: null, metadata: {} };
const sceneSpec: Spec = { ...spec, schema: 'wolfsymb.visual/2', inputs: [], layers: [], scene: [scenePoint], axes: true, aspect: 'equal', clip_to_view: true, yrange: [-2, 2] };
test('v2 scene-only figures and v1 curve figures both validate', () => { validate(spec); validate(sceneSpec); const r = render(sceneSpec, initialState(sceneSpec)); assert.match(r.svg, /data-scene-id="p"/); assert.match(r.svg, /user_geometry/); assert.deepEqual(r.data, []); });
test('affine transforms compose rightmost first and retain screen point sizes', () => {
    assert.deepEqual(transform(multiply([1, 0, 0, 1, 2, 3], [2, 0, 0, 2, 0, 0]), [1, 1]), [4, 5]);
    const node = { ...scenePoint, transform: [2, 0, 0, 2, 1, 1] as typeof identity };
    const r = renderScene([node], { width: 300, height: 300, left: 0, top: 0, plotWidth: 200, plotHeight: 200, domain: [0, 2], yrange: [0, 2], foreground: 'black', clipToView: true });
    assert.match(r.svg, /cx="100" cy="100" r="4"/);
});
test('scene clipping, styles and identity are declarative', () => {
    const group: SceneNode = { ...scenePoint, id: 'g', kind: 'group', style: { opacity: .5, stroke: 'red' }, children: [scenePoint], clip: [-1, -1, 1, 1] };
    validateScene([group]);
    const r = render({ ...sceneSpec, scene: [group] }, initialState(sceneSpec));
    assert.match(r.svg, /clipPathUnits="userSpaceOnUse"/);
    assert.match(r.svg, /opacity="0.5"/);
    assert.match(r.svg, /stroke="red"/);
    assert.throws(() => validateScene([scenePoint, scenePoint]));
});
test('untrusted primitives, attributes and geometry budgets fail closed', () => {
    for (const mutation of [(n: any) => n.kind = 'script', (n: any) => n.position = [NaN, 0], (n: any) => n.style = { fill: 'url(javascript:x)' }, (n: any) => n.transform = [1], (n: any) => n.coordinates = 'unknown']) {
        const n = structuredClone(scenePoint);
        mutation(n);
        assert.throws(() => validateScene([n]));
    }
    assert.throws(() => validateScene(Array.from({ length: 513 }, (_, i) => ({ ...scenePoint, id: String(i) }))));
    assert.throws(() => validateScene([{ ...scenePoint, kind: 'image', bounds: [0, 0, 1, 1], data: 'data:image/svg+xml;base64,PHN2Zy8+' }]));
});
test('SVG conics are native ellipses with equal physical aspect', () => {
    const node: SceneNode = { ...scenePoint, kind: 'circle', center: [0, 0], radii: [1, 1] };
    const r = render({ ...sceneSpec, scene: [node] }, initialState(sceneSpec));
    const m = /<ellipse[^>]*rx="([^"]+)" ry="([^"]+)"/.exec(r.svg)!;
    assert.ok(Math.abs(Number(m[1]) - Number(m[2])) < 1e-10);
    assert.equal(r.svg, render({ ...sceneSpec, scene: [node] }, initialState(sceneSpec)).svg);
});
test('large constant curves produce finite editable camera ranges', () => {
    const layer = { ...pole, program: [{ op: 'number', value: 1e100 }], output: 0, guards: [] };
    const data = sample(layer, 'x', [-1, 1], {});
    assert.ok(validRange(autoRange([data])));
});
import { placeLabels, clipSegment, overlaps, SegmentIndex, type LabelRequest } from '../src/label-layout';
import { inlineMathSVG, mathDimensions } from '../src/math';
const canvas = { x: 0, y: 0, width: 400, height: 300 };
const request: LabelRequest = { id: 'label', preferred: [200, 150], width: 90, height: 22, anchor: 'middle', placement: 'auto', bounds: canvas };
test('automatic labels clear segments crossing their full boxes, not just sampled vertices', () => {
    const curve = { a: [0, 150] as [
            number,
            number
        ], b: [400, 150] as [
            number,
            number
        ], padding: 2 };
    const placed = placeLabels([request], [curve], canvas)[0];
    assert.ok(placed.moved);
    assert.equal(placed.conflicts, 0);
    assert.equal(clipSegment(curve.a, curve.b, placed.box), null);
    assert.deepEqual(placeLabels([request], [curve], canvas), [placed]);
});
test('fixed labels reserve space and automatic labels avoid each other', () => {
    const fixed = { ...request, id: 'fixed', placement: 'fixed' as const }, auto = { ...request, id: 'auto' };
    const [a, b] = placeLabels([auto, fixed], [], canvas);
    assert.equal(b.moved, false);
    assert.equal(a.conflicts, 0);
    assert.equal(overlaps(a.box, b.box, 6), false);
});
test('view bounds, long segments and offscreen labels keep layout bounded', () => {
    const label = { ...request, preferred: [4, 8] as [
            number,
            number
        ] }, line = { a: [-1e100, 140] as [
            number,
            number
        ], b: [1e100, 160] as [
            number,
            number
        ] };
    const p = placeLabels([label], [line], canvas)[0];
    assert.equal(p.outside, false);
    const far = { ...request, id: 'far', preferred: [1e90, 1e90] as [
            number,
            number
        ] };
    const result = placeLabels([far], [line], canvas)[0];
    assert.equal(result.moved, false);
    assert.equal(result.outside, true);
});
test('crowded labels expose unresolved overlap rather than claiming a solution', () => {
    const tiny = { x: 0, y: 0, width: 100, height: 20 }, r = { ...request, preferred: [50, 10] as [
            number,
            number
        ], width: 100, height: 20, bounds: tiny };
    const result = placeLabels([{ ...r, id: 'one' }, { ...r, id: 'two' }], [], tiny);
    assert.ok(result[1].conflicts > 0);
});
test('inline tooltips use vector math with measured bounds and inherited contrast', () => {
    const tex = '\\sin\\left(x\\right)', svg = inlineMathSVG(tex, 16, '#ffffff');
    assert.match(svg, /<svg color="#ffffff"/);
    assert.match(svg, /data-mml-node/);
    assert.match(svg, /<path/);
    const bounds = mathDimensions(tex, 16);
    assert.ok(bounds.width > 10 && bounds.height > 5);
    assert.throws(() => inlineMathSVG('\\href{javascript:alert(1)}{x}'));
});
test('callouts move the label and attached arrow together when only the arrow crosses geometry', () => {
    const r = { ...request, preferred: [280, 150] as [
            number,
            number
        ], leader: { target: [80, 150] as [
                number,
                number
            ], headSize: 10, gap: 8, padding: 1 } };
    const wall = { a: [180, 25] as [
            number,
            number
        ], b: [180, 275] as [
            number,
            number
        ], padding: 2 };
    const p = placeLabels([r], [wall], canvas)[0];
    assert.equal(p.conflicts, 0);
    assert.equal(p.leaderConflicts, 0);
    assert.equal(p.outside, false);
    assert.ok(p.moved);
    assert.ok(p.leader);
    assert.equal(clipSegment(wall.a, wall.b, p.box), null);
    const [a, b] = p.leader.points;
    assert.ok(a[0] < 180 && b[0] < 180, 'the entire arrow stays on the target side of the obstacle');
    const distance = Math.hypot(Math.max(p.box.x - a[0], 0, a[0] - p.box.x - p.box.width), Math.max(p.box.y - a[1], 0, a[1] - p.box.y - p.box.height));
    assert.ok(distance >= 5.99 && distance <= 8.5, 'arrow begins immediately beside its label');
    assert.ok(Math.abs(Math.hypot(b[0] - 80, b[1] - 150) - 8) < 1e-8, 'target gap stays fixed');
    assert.deepEqual(placeLabels([r], [wall], canvas), [p]);
});
test('arrow collision queries allow target contact and still detect crossings elsewhere', () => {
    const index = new SegmentIndex([{ a: [50, 0], b: [50, 100] }], canvas);
    assert.equal(index.lineHits([20, 50], [48, 50], 1, [50, 50], 5), 0);
    index.add({ a: [35, 0], b: [35, 100] });
    assert.equal(index.lineHits([20, 50], [48, 50], 1, [50, 50], 5), 1);
});
test('fixed callouts keep the requested position and expose arrow crossings', () => {
    const r = { ...request, placement: 'fixed' as const, preferred: [280, 150] as [
            number,
            number
        ], leader: { target: [80, 150] as [
                number,
                number
            ], headSize: 10, gap: 8, padding: 1 } };
    const p = placeLabels([r], [{ a: [180, 0], b: [180, 300] }], canvas)[0];
    assert.equal(p.moved, false);
    assert.ok(p.leaderConflicts! > 0);
    assert.ok(p.conflicts > 0);
});
test('native SVG title tooltips do not expose raw LaTeX over interactive figures', () => {
    const r = render({ ...sceneSpec, title: '\\sin x', scene: [{ ...scenePoint, kind: 'text', text: 'x', math: true, offset: [0, 0], anchor: 'middle' }] }, initialState(sceneSpec));
    assert.doesNotMatch(r.svg, /<title>/);
    assert.match(r.svg, /aria-label="\\sin x"/);
    assert.match(r.svg, /data-mml-node/);
});
test('annotation targets and arrow dimensions validate before rendering imported JSON', () => {
    const callout = { ...scenePoint, kind: 'text', text: 'x', math: true, offset: [0, 0], anchor: 'middle', leader: { target: [0, 0], head_size: 10, target_gap: 8 } };
    validateScene([callout]);
    for (const leader of [null, { target: [0, 0] }, { target: [0, 0], head_size: 0, target_gap: 8 }, { target: [0, Infinity], head_size: 10, target_gap: 8 }, { target: [0, 0], head_size: 10, target_gap: -1 }, { target: [0, 0], head_size: 10, target_gap: 8, callback: 'no' }]) {
        assert.throws(() => validateScene([{ ...callout, leader }]));
    }
});
import { DocumentSpec, validateDocument, initialDocumentState, changeDocumentView, setDocumentParameter, documentSnapshot, renderDocument, namespaceSVG, renderPanel, resetDocumentView } from '../src/document';
const composed: DocumentSpec = { schema: 'wolfsymb.visual/3', title: 'f', theme: 'paper', width: 1000, height: 440, guides_top: 400, panels: [{ id: 'a', name: 'A', rect: [0, 0, 480, 380], figure: spec }, { id: 'b', name: 'B', rect: [500, 0, 480, 380], figure: { ...spec, domain: [-2, 4] } }], bindings: [], links: { x: [['a', 'b']], y: [['a', 'b']] }, legend: 'none', colorbars: [], active: 'a' };
test('document cameras share axes without sharing panel-local identities', () => {
    validateDocument(composed);
    const state = initialDocumentState(composed);
    assert.deepEqual(state.panels.a.domain, [-3, 4]);
    assert.deepEqual(state.panels.a.yrange, state.panels.b.yrange);
    changeDocumentView(composed, state, 'a', { domain: [-1, 2], yrange: [-4, 5] });
    assert.deepEqual(state.panels.b.domain, [-1, 2]);
    assert.deepEqual(state.panels.b.yrange, [-4, 5]);
    assert.throws(() => changeDocumentView(composed, state, 'a', { aspect: 'equal' }));
    const result = renderDocument(composed, state), ids = [...result.svg.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    assert.equal(ids.length, new Set(ids).size);
    for (const m of result.svg.matchAll(/url\(#([^)]*)\)/g))
        assert.ok(ids.includes(m[1]));
    assert.equal(result.svg, renderDocument(composed, state).svg);
    assert.match(result.svg, /data-layer="c"/);
    assert.match(result.svg, /data-panel-id="a"/);
});
test('initial shared y ranges retain explicitly requested ranges', () => {
    const s = structuredClone(composed);
    s.panels[0].figure.yrange = [-100, 100];
    s.panels[1].figure.yrange = [-5, 5];
    assert.deepEqual(initialDocumentState(s).panels.b.yrange, [-100, 100]);
});
test('shared parameter bindings update all targets and snapshots capture the latest values', () => {
    const s = structuredClone(composed), input = { id: 'p', name: 'p', latex: 'p', min: 0, max: 4, value: 1, step: null, fixed: false };
    for (const p of s.panels) {
        p.figure = { ...p.figure, inputs: [...p.figure.inputs, input], layers: [{ ...pole, program: [{ op: 'input', id: 'p' }], output: 0, guards: [] }] };
    }
    s.bindings = [{ ...input, id: 'control:0', identity: 'native:p', shared: true, targets: [{ panel: 'a', input: 'p' }, { panel: 'b', input: 'p' }] }];
    validateDocument(s);
    const state = initialDocumentState(s);
    setDocumentParameter(s, state, 'control:0', 2.75);
    assert.equal(state.panels.a.parameters.p, 2.75);
    assert.equal(state.panels.b.parameters.p, 2.75);
    const saved = documentSnapshot(s, state);
    validateDocument(saved);
    assert.equal(saved.bindings[0].value, 2.75);
    assert.equal(saved.panels[1].figure.inputs[1].value, 2.75);
    assert.equal(s.bindings[0].value, 1);
    assert.throws(() => setDocumentParameter(s, state, 'control:0', 9));
    assert.throws(() => setDocumentParameter(s, state, 'unknown', 1));
});
test('inset occlusions move a parent callout and scoped SVG IDs preserve data identities', () => {
    const requestWithLeader = { ...request, leader: { target: [50, 240] as [
                number,
                number
            ], headSize: 10, gap: 8, padding: 1 } }, inset = { x: 170, y: 80, width: 200, height: 120 };
    const p = placeLabels([requestWithLeader], [], canvas, [inset])[0];
    assert.equal(p.conflicts, 0);
    assert.equal(overlaps(p.box, inset, 6), false);
    assert.equal(clipSegment(...p.leader!.points, inset), null);
    const svg = namespaceSVG('<svg><defs><clipPath id="clip"/></defs><g data-scene-id="clip" clip-path="url(#clip)"/></svg>', 'panel-0-');
    assert.match(svg, /id="panel-0-clip"/);
    assert.match(svg, /data-scene-id="clip"/);
    assert.match(svg, /url\(#panel-0-clip\)/);
});
test('document link, binding, size and guide budgets validate before rendering', () => {
    for (const mutate of [(s: any) => s.panels.push({ ...s.panels[0] }), (s: any) => s.links.x = [['a', 'missing']], (s: any) => s.links.x = [['a', 'b'], ['a', 'b']], (s: any) => s.width = 999999, (s: any) => s.guides_top = 441, (s: any) => s.panels[0].figure = { schema: 'wolfsymb.visual/3' }, (s: any) => s.colorbars = [{ domain: [0, 1], label: 'u', colors: ['url(https://x)', 'red'], panels: [] }]]) {
        const s = structuredClone(composed);
        mutate(s);
        assert.throws(() => validateDocument(s));
    }
});
test('reset restores shared source ranges and rejects unknown camera targets', () => {
    const s = structuredClone(composed);
    s.panels[0].figure.yrange = [-100, 100];
    s.panels[1].figure.yrange = [-5, 5];
    const state = initialDocumentState(s);
    changeDocumentView(s, state, 'b', { domain: [0, 1], yrange: [0, 2] });
    resetDocumentView(s, state, 'b');
    assert.deepEqual(state.panels.a.domain, [-3, 4]);
    assert.deepEqual(state.panels.a.yrange, [-100, 100]);
    assert.throws(() => changeDocumentView(s, state, '__proto__', { aspect: 'auto' }));
});
// Stage 3: numeric, geometry, scale and export contracts.
import { execute, validateProgram, type NumericProgram } from '../src/numeric';
import { buildPlots, triangleContour, sampleValue, colorValue } from '../src/scientific';
import { pngRGBA } from '../src/png';
import { inflateSync } from 'node:zlib';
import { fraction, fromFraction, zoomRange, panRange } from '../src/scales';
import type { Plot } from '../src/scientific-model';
const numericSource = { expression: 'x^2+y^2', latex: 'x^2+y^2', expression_hash: 'circle', context_hash: 'test' };
const circleProgram: NumericProgram = { dtype: 'real', variables: [{ id: 'x', name: 'x', latex: 'x' }, { id: 'y', name: 'y', latex: 'y' }], instructions: [{ op: 'input', id: 'x' }, { op: 'input', id: 'y' }, { op: 'number', value: [2, 0] }, { op: 'pow', args: [0, 2] }, { op: 'pow', args: [1, 2] }, { op: 'add', args: [3, 4] }], outputs: [5], guards: [], sources: [numericSource], branch: 'principal; +i0' };
const scalarColors = { domain: [0, 2] as [
        number,
        number
    ], colors: ['#3067c9', '#b94d31'], norm: 'linear' as const, threshold: 1 };
const field: Plot = { id: 'field', kind: 'field', mode: 'contour', program: circleProgram, label: 'x^2+y^2', color: '#3067c9', width: 1.5, component: 're', resolution: 64, color_scale: scalarColors, levels: [1], show_colorbar: true };
const sci: Spec = { ...sceneSpec, schema: 'wolfsymb.visual/4', scene: [], inputs: [{ id: 'x', name: 'x', latex: 'x' }], domain: [-2, 2], yrange: [-2, 2], aspect: 'auto', plots: [field], scales: { x: { type: 'linear' }, y: { type: 'linear' } }, ticks: {}, units: {}, data_context: {} };
const sm = { left: 82, right: 100, top: 70, bottom: 64 };
test('typed numeric programs preserve multiple outputs and reject forward references', () => {
    validateProgram(circleProgram, []);
    const p = structuredClone(circleProgram);
    p.outputs = [3, 4, 5];
    assert.deepEqual(execute(p, { x: 2, y: 3 })!.outputs, [[4, 0], [9, 0], [13, 0]]);
    p.instructions[0] = { op: 'sin', args: [1] };
    assert.throws(() => validateProgram(p, []));
});
test('numeric phase is undefined at zero; log and sqrt use the upper side of the real cut', () => {
    const p: NumericProgram = { ...circleProgram, dtype: 'complex', variables: [circleProgram.variables[0]], instructions: [{ op: 'input', id: 'x' }, { op: 'arg', args: [0] }], outputs: [1] };
    assert.equal(execute(p, { x: [0, 0] }), null);
    assert.equal(execute(p, { x: [-1, -0] })!.outputs[0][0], Math.PI);
    p.instructions[1] = { op: 'log', args: [0] };
    assert.equal(execute(p, { x: [-1, -0] })!.outputs[0][1], Math.PI);
    p.instructions = [{ op: 'input', id: 'x' }, { op: 'input', id: 'y' }, { op: 'atan2', args: [0, 1] }];
    p.outputs = [2];
    assert.equal(execute(p, { x: 0, y: 0 }), null);
});
test('boolean mask guards belong to the evaluated operation and respect lazy branches', () => {
    const p: NumericProgram = { ...circleProgram, instructions: [{ op: 'input', id: 'x' }, { op: 'number', value: [0, 0] }, { op: 'gt', args: [0, 1] }, { op: 'log', args: [0] }, { op: 'number', value: [1, 0] }, { op: 'lt', args: [3, 4] }, { op: 'and', args: [2, 5] }], outputs: [6], guards: [{ node: 0, owner: 3, kind: 'positive' }] };
    assert.equal(execute(p, { x: -1 })!.outputs[0][0], 0);
    assert.equal(execute(p, { x: .5 })!.outputs[0][0], 1);
});
test('contour vertices follow the analytic circle within the declared sample resolution', () => {
    validate(sci);
    const r = buildPlots(sci, initialState(sci), sci.domain, sci.yrange!, false, sm), paths = r.scene.filter(n => n.kind === 'path');
    let count = 0;
    for (const node of paths)
        if (node.kind === 'path')
            for (const c of node.commands)
                if (c[0] === 'M' || c[0] === 'L') {
                    const x = c[1] as number, y = c[2] as number;
                    assert.ok(Math.abs(x * x + y * y - 1) < .003);
                    count++;
                }
    assert.ok(count > 100);
    assert.equal(r.diagnostics[0].raster, undefined);
    assert.deepEqual(triangleContour([[0, 0, 0], [1, 0, 1], [0, 1, 1]], .5), [[.5, 0], [0, .5]]);
});
test('analytic fills emit only a closed ribbon, with no unrelated coordinate curve', () => {
    const p: Plot = { ...field, kind: 'parametric', mode: 'fill-between', parameter_domain: [0, 1], fill: '#b8cdf0', program: { ...circleProgram, variables: [circleProgram.variables[0]], instructions: [{ op: 'number', value: [1, 0] }, { op: 'number', value: [0, 0] }], outputs: [0, 1] }, resolution: 64 };
    const s = { ...sci, plots: [p], domain: [0, 1] as [
            number,
            number
        ], yrange: [0, 1] as [
            number,
            number
        ] };
    const r = buildPlots(s, initialState(s), s.domain, s.yrange, false, sm);
    const paths = r.scene.filter(n => n.kind === 'path');
    assert.equal(paths.length, 1);
    if (paths[0].kind === 'path') {
        const pts = paths[0].commands.filter(c => c[0] !== 'Z').map(c => [c[1] as number, c[2] as number]);
        let area = 0;
        for (let i = 0; i < pts.length; i++) {
            const a = pts[i], b = pts[(i + 1) % pts.length];
            area += a[0] * b[1] - a[1] * b[0];
        }
        assert.ok(Math.abs(Math.abs(area) / 2 - 1) < 1e-12);
    }
});
test('supplied nonuniform grids use cell ownership and mask missing values', () => {
    const p: Plot = { ...field, mode: 'density', program: undefined, grid: [[1, null], [3, 4]], grid_axes: [[0, 1, 4], [0, 2, 3]], interpolation: 'nearest', grid_domain: [0, 4, 0, 3] };
    assert.equal(sampleValue(p, {}, .5, 1)!.outputs[0][0], 1);
    assert.equal(sampleValue(p, {}, 2, 1), null);
    assert.equal(sampleValue(p, {}, 1, 2)!.outputs[0][0], 4);
    assert.equal(sampleValue(p, {}, 4, 3)!.outputs[0][0], 4);
    assert.equal(sampleValue(p, {}, 5, 0), null);
});
test('PNG raster payload has correct dimensions, row order, alpha and decoded bytes', () => {
    const pixels = [255, 0, 0, 255, 0, 255, 0, 0, 0, 0, 255, 255, 255, 255, 255, 128], bytes = Buffer.from(pngRGBA(2, 2, pixels).split(',')[1], 'base64');
    assert.equal(bytes.readUInt32BE(16), 2);
    assert.equal(bytes.readUInt32BE(20), 2);
    const chunks: Buffer[] = [];
    for (let i = 8; i < bytes.length;) {
        const n = bytes.readUInt32BE(i), kind = bytes.toString('ascii', i + 4, i + 8);
        if (kind === 'IDAT')
            chunks.push(bytes.subarray(i + 8, i + 8 + n));
        i += 12 + n;
    }
    const raw = inflateSync(Buffer.concat(chunks));
    assert.deepEqual([...raw], [0, ...pixels.slice(0, 8), 0, ...pixels.slice(8)]);
});
test('colorbars are outer SVG guides and consume the same mapping as the scalar layer', () => {
    const r = render(sci, initialState(sci));
    const bar = r.svg.indexOf('data-scientific-colorbar="field"');
    assert.ok(bar > r.svg.indexOf('</svg>'));
    assert.ok(bar < r.svg.lastIndexOf('</svg>'));
    assert.deepEqual(colorValue(1, scalarColors), [117, 90, 125, 255]);
    assert.equal(colorValue(-1, { ...scalarColors, norm: 'log', domain: [1, 100] })[3], 0);
});
test('adaptive planar ODE trajectories preserve oscillator energy and report termination', () => {
    const program: NumericProgram = { ...circleProgram, instructions: [{ op: 'input', id: 'x' }, { op: 'input', id: 'y' }, { op: 'number', value: [-1, 0] }, { op: 'mul', args: [0, 2] }], outputs: [1, 3] };
    const p: Plot = { ...field, kind: 'vector', mode: 'phase-portrait', program, seeds: [[1, 0]], steps: 160, duration: 2 * Math.PI, normalize: false, resolution: 16 };
    const s = { ...sci, plots: [p] };
    const r = buildPlots(s, initialState(s), s.domain, s.yrange!, false, sm);
    assert.equal(r.diagnostics[0].termination[0].reason, 'duration');
    assert.ok(Math.abs(r.diagnostics[0].termination[0].time - 2 * Math.PI) < 1e-12);
    for (const n of r.scene)
        if (n.kind === 'path')
            for (const c of n.commands)
                if (c[0] === 'M' || c[0] === 'L')
                    assert.ok(Math.abs((c[1] as number) ** 2 + (c[2] as number) ** 2 - 1) < 2e-5);
});
test('log and symlog cameras round trip and zoom in transformed coordinates', () => {
    const log = { type: 'log' as const }, range: [
        number,
        number
    ] = [1, 1000];
    assert.equal(fraction(10, range, log), 1 / 3);
    assert.ok(Math.abs(fromFraction(1 / 3, range, log) - 10) < 1e-12);
    assert.deepEqual(panRange([1, 10], 1, log), [10, 100]);
    const zoom = zoomRange(range, .5, .5, log);
    assert.ok(Math.abs(zoom[1] / zoom[0] - Math.sqrt(1000)) < 1e-10);
    const symlog = { type: 'symlog' as const, threshold: 2 };
    assert.ok(Math.abs(fromFraction(fraction(-3, [-10, 10], symlog), [-10, 10], symlog) + 3) < 1e-12);
});
test('scientific payloads reject mismatched vector grids and incompatible modes', () => {
    for (const change of [(s: any) => s.plots[0].mode = 'scatter', (s: any) => s.plots[0].resolution = 999, (s: any) => s.scales.x = { type: 'log' }, (s: any) => s.plots[0].levels = [2, 1], (s: any) => s.plots[0].program.instructions[0] = { op: 'import', id: 'x' }]) {
        const s = structuredClone(sci);
        change(s);
        assert.throws(() => validate(s));
    }
});
test('equal-aspect scientific markers use the final camera before projection', () => {
    const program: NumericProgram = { ...circleProgram, variables: [circleProgram.variables[0]], instructions: [{ op: 'input', id: 'x' }, { op: 'number', value: [0, 0] }], outputs: [0, 1] };
    const p: Plot = { ...field, kind: 'parametric', mode: 'curve', parameter_domain: [-1, 1], program, markers: true, show_colorbar: false, resolution: 16 };
    const s: Spec = { ...sci, plots: [p], aspect: 'equal', domain: [-1, 1], yrange: [-1, 1] }, r = render(s, initialState(s));
    const first = r.scientific!.scene.find(n => n.kind === 'point')!;
    assert.equal(first.kind, 'point');
    if (first.kind === 'point')
        assert.ok(Math.abs(first.position[0] - (82 + fraction(-1, r.domain) * (s.width - 82 - 28))) < 1e-10);
});
test('piecewise branch changes split curves instead of drawing a false connecting segment', () => {
    const program: NumericProgram = { ...circleProgram, variables: [circleProgram.variables[0]], instructions: [{ op: 'input', id: 'x' }, { op: 'number', value: [0, 0] }, { op: 'lt', args: [0, 1] }, { op: 'number', value: [-1, 0] }, { op: 'number', value: [1, 0] }, { op: 'select', args: [2, 3, 4] }], outputs: [0, 5] };
    const p: Plot = { ...field, kind: 'parametric', mode: 'curve', parameter_domain: [-1, 1], program, resolution: 32 };
    const s = { ...sci, plots: [p], domain: [-1, 1] as [
            number,
            number
        ] };
    const r = buildPlots(s, initialState(s), s.domain, s.yrange!, false, sm);
    let moves = 0, previous: number | undefined;
    for (const node of r.scene)
        if (node.kind === 'path')
            for (const c of node.commands) {
                if (c[0] === 'M') {
                    moves++;
                    previous = c[2] as number;
                }
                else if (c[0] === 'L') {
                    assert.equal(c[2], previous);
                    previous = c[2] as number;
                }
            }
    assert.equal(moves, 2);
});
test('Kleene logical dominance and complex equality match native predicate domains', () => {
    const p: NumericProgram = { ...circleProgram, instructions: [{ op: 'input', id: 'x' }, { op: 'log', args: [0] }, { op: 'number', value: [1, 0] }, { op: 'lt', args: [1, 2] }, { op: 'number', value: [0, 0] }, { op: 'gt', args: [0, 4] }, { op: 'and', args: [3, 5] }], outputs: [6], guards: [{ node: 0, owner: 1, kind: 'positive' }] };
    assert.equal(execute(p, { x: -1 })!.outputs[0][0], 0);
    p.dtype = 'complex';
    p.instructions = [{ op: 'input', id: 'x' }, { op: 'number', value: [0, 1] }, { op: 'eq', args: [0, 1] }];
    p.outputs = [2];
    p.guards = [];
    assert.equal(execute(p, { x: [0, 1] })!.outputs[0][0], 1);
    assert.equal(execute(p, { x: [1, 0] })!.outputs[0][0], 0);
});
test('native floor steps leave gaps at discontinuities instead of false sloped joins', () => {
    const program: NumericProgram = { ...circleProgram, variables: [circleProgram.variables[0]], instructions: [{ op: 'input', id: 'x' }, { op: 'floor', args: [0] }], outputs: [0, 1] };
    const p: Plot = { ...field, kind: 'parametric', mode: 'curve', parameter_domain: [-.5, 1.5], program, resolution: 32 };
    const s = { ...sci, plots: [p], domain: [-.5, 1.5] as [
            number,
            number
        ] };
    const r = buildPlots(s, initialState(s), s.domain, s.yrange!, false, sm);
    let moves = 0, last: number | undefined;
    for (const n of r.scene)
        if (n.kind === 'path')
            for (const c of n.commands) {
                if (c[0] === 'M') {
                    moves++;
                    last = c[2] as number;
                }
                else if (c[0] === 'L')
                    assert.equal(c[2], last);
            }
    assert.equal(moves, 3);
});

import {History,boundedValue,validateInteractions,validateView} from '../src/interaction';
import {probeValues} from '../src/interaction-render';
test('interaction history coalesces gestures, branches after undo, and stays bounded',()=>{
 const h=new History({n:0});for(let i=1;i<200;i++)h.record('Drag',{n:i},true);assert.equal(h.journal.entries.length,2);assert.equal(h.step(-1).n,0);assert.equal(h.step(1).n,199);
 h.step(-1);h.record('Different',{n:12});assert.equal(h.journal.entries.length,2);assert.equal(h.step(1).n,12);
 for(let i=0;i<100;i++)h.record('Edit '+i,{n:i});assert.equal(h.journal.entries.length,64);assert.equal(h.journal.cursor,63);assert.equal(h.at(0).n,36);
});
test('selector values and locator bounds respect discrete controls and step sizes',()=>{
 assert.equal(boundedValue({min:-2,max:2,step:.25},.63),.75);assert.equal(boundedValue({min:0,max:4,choices:[{value:0,label:'a'},{value:2,label:'b'},{value:4,label:'c'}]},3.8),4);assert.equal(boundedValue({min:0,max:1},99),1);assert.throws(()=>boundedValue({min:0,max:1},NaN));
});
test('portable histories reject invalid identities, ranges and parameter assignments',()=>{
 const p={id:'a',name:'a',latex:'a',min:0,max:3,value:1,step:null,choices:[{value:1,label:'One'},{value:2,label:'Two'}]},s={...spec,inputs:[spec.inputs[0],p]},v=initialState(s);validateView(s,v);
 assert.throws(()=>validateView(s,{...v,parameters:{a:1.5}}));assert.throws(()=>validateView(s,{...v,domain:[2,1]}));assert.throws(()=>validateView(s,{...v,hidden:['missing']}));assert.throws(()=>validateInteractions({...s,interaction:{locators:[{id:'L',label:'L',x:'a',y:'missing'}]}}));
});
test('pinned probes distinguish undefined values at a guarded pole',()=>{
 const v=initialState(spec);assert.deepEqual(probeValues(spec,v,1,0).c,{status:'undefined_or_masked'});assert.equal(probeValues(spec,v,3,0).c,.5);
});
test('selection overlays use supplied row identities and never sampled analytic indices',()=>{
 const s:any={...sceneSpec,schema:'wolfsymb.visual/4',inputs:[{id:'x',name:'x',latex:'x'}],scene:[],plots:[{id:'rows',kind:'series',mode:'scatter',label:'rows',data:[[0,0],[1,1]],ids:['same','other'],color:'#3067c9'}],scales:{x:{type:'linear'},y:{type:'linear'}},ticks:{},units:{},data_context:{},interaction:{selection_group:'g'}};
 const v=initialState(s);v.interaction!.selection={group:'g',ids:['same']};const r=render(s,v);assert.match(r.svg,/data-selected-id="same"/);assert.doesNotMatch(r.svg,/data-selected-id="other"/);
});

import {type Bounds3,type Node3,validateCamera3,validateBounds3} from '../src/three-model';
import {sample3D} from '../src/three-geometry';
import {makeScene3,camera3,project3,viewport3,pick3,disposeScene3} from '../src/three-scene';
const node3=(patch:Partial<Node3>):Node3=>({id:'solid',kind:'mesh',name:'Mesh',label:'',style:{color:'#3067c9',opacity:1,wireframe:false,size:5,width:2},transform:[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1],metadata:{},...patch});
const threeSpec:Spec={...sceneSpec,schema:'wolfsymb.visual/5',scene:[],aspect:'auto',inputs:[],domain:[-2,2],yrange:[-2,2],three:{bounds:[[-2,2],[-2,2],[-2,2]],camera:{projection:'perspective',position:[3,-4,3],target:[0,0,0],up:[0,0,1],zoom:1,fov:42},zlabel:'z',nodes:[node3({vertices:[[-1,-1,0],[1,-1,0],[0,1,0]],faces:[[0,1,2]],ids:['face:one']})]}};
test('3D projection and normalization preserve physical coordinates and validate cameras',()=>{
 validate(threeSpec);assert.throws(()=>validate({...threeSpec,schema:'wolfsymb.visual/2'}));const v=initialState(threeSpec),data=sample3D(threeSpec,v),model=makeScene3(threeSpec,v,data),cam=camera3(v.camera3d!,1),viewport=viewport3(600,600),p=project3([0,0,0],cam,model.norm,viewport);assert.ok(Math.abs(p.nx)<1e-12&&Math.abs(p.ny)<1e-12);assert.deepEqual(model.norm.from(model.norm.to([.5,-1,1.5])),[.5,-1,1.5]);assert.throws(()=>validateCamera3({...v.camera3d,up:[0,0,0]}));assert.throws(()=>validateBounds3([[1,0],[-1,1],[-1,1]]));disposeScene3(model);
});
test('ray picking retains supplied face IDs and the actual 3D intersection',()=>{
 const v=initialState(threeSpec),data=sample3D(threeSpec,v),model=makeScene3(threeSpec,v,data),cam=camera3(v.camera3d!,1),hit=pick3(model,cam,0,0)!;assert.equal(hit.object,'solid');assert.equal(hit.element,'face:one');assert.ok(Math.abs(hit.point[2])<1e-6);assert.equal(hit.quality,'supplied_data');disposeScene3(model);
});
test('3D poles and selector boundaries leave sampled cells open',()=>{
 const program:NumericProgram={...circleProgram,instructions:[{op:'input',id:'x'},{op:'input',id:'y'},{op:'number',value:[-1,0]},{op:'pow',args:[0,2]}],outputs:[0,1,3],guards:[{kind:'nonzero',node:0,owner:3}]};
 const s={...threeSpec,three:{...threeSpec.three!,nodes:[node3({kind:'surface',program,ranges:[[-1,1],[-1,1]],resolution:12})]}},data=sample3D(s,initialState(s));assert.ok(data.diagnostics.invalid_samples>0);assert.ok(data.diagnostics.skipped_cells>0);assert.equal(data.diagnostics.evaluations,169);
 for(const object of data.objects)for(let i=0;i<object.indices.length;i+=3){const xs=object.indices.slice(i,i+3).map(j=>object.positions[j*3]);assert.ok(!(Math.min(...xs)<0&&Math.max(...xs)>0));}
});
test('bounds crop triangles and CPU picks consistently with the GPU scene',()=>{
 const v=initialState(threeSpec);v.bounds3d=[[-.1,.1],[-.1,.1],[-1,1]];const model=makeScene3(threeSpec,v,sample3D(threeSpec,v));for(const o of model.picks){const a=(o as any).geometry.getAttribute('position');for(let i=0;i<a.count;i++){assert.ok(Math.abs(a.getX(i))<=.100001);assert.ok(Math.abs(a.getY(i))<=.100001);}}assert.ok(model.clipped.triangles>0);disposeScene3(model);
});
test('SVG export preserves 3D provenance, vector math and explicit painter limitations',()=>{
 const r=render({...threeSpec,title:'\\boldsymbol{r}'},initialState(threeSpec));assert.match(r.svg,/data-three-vector/);assert.match(r.svg,/data-mml-node/);assert.doesNotMatch(r.svg,/<image|<foreignObject|<script/);assert.equal(r.three!.metadata.backend,'projected-vector');assert.deepEqual(r.three!.metadata.rasterized_layers,[]);assert.ok((r.three!.metadata.vector_limitations as string[]).length);assert.equal(r.svg,render({...threeSpec,title:'\\boldsymbol{r}'},initialState(threeSpec)).svg);
});

import {validateLights3, DEFAULT_LIGHTS} from '../src/three-model';
test('colored lights validate and are retained in vector metadata',()=>{
 validateLights3(DEFAULT_LIGHTS);assert.throws(()=>validateLights3([...DEFAULT_LIGHTS,...DEFAULT_LIGHTS,...DEFAULT_LIGHTS]));assert.throws(()=>validateLights3([{kind:'directional',color:'#fff',intensity:2,position:[0,0,0]}]));
 const s={...threeSpec,three:{...threeSpec.three!,lights:[{kind:'directional' as const,color:'#ffbb88',intensity:2,position:[3,-4,6] as [number,number,number]}]}};validate(s);const v=initialState(s),m=makeScene3(s,v,sample3D(s,v));assert.equal(m.lights.children.length,1);assert.equal((m.lights.children[0] as any).color.getHexString(),'ffbb88');assert.deepEqual(render(s,v).three!.metadata.lights,s.three.lights);disposeScene3(m);
});
test('wide 3D curves use screen-space triangles with depth testing and export vector strokes',()=>{
 const s={...threeSpec,three:{...threeSpec.three!,nodes:[node3({kind:'line',points:[[-1,0,0],[1,0,0]],style:{...node3({}).style,width:4}})]}},v=initialState(s),m=makeScene3(s,v,sample3D(s,v)),line=m.picks[0] as any;
 assert.equal(line.isLineSegments2,true);assert.equal(line.material.linewidth,4);assert.equal(line.material.depthTest,true);assert.equal(line.material.worldUnits,false);const hit=pick3(m,camera3(v.camera3d!,1),0,0);assert.equal(hit?.object,'solid');assert.ok(Math.abs(hit!.point[1])<1e-9);assert.match(render(s,v).svg,/stroke-width:4/);disposeScene3(m);
});

import {clipHalfspaces3,clipLinePlanes3,sectionPolygon3} from '../src/three-clipping';
import {gridValue3,fieldGrid3} from '../src/three-fields';
import {Vector3} from 'three';
const scalarProgram3:NumericProgram={...circleProgram,variables:['x','y','z'].map(id=>({id,name:id,latex:id})),instructions:[{op:'input',id:'x'},{op:'input',id:'y'},{op:'input',id:'z'},{op:'number',value:[2,0]},{op:'pow',args:[0,3]},{op:'pow',args:[1,3]},{op:'pow',args:[2,3]},{op:'add',args:[4,5,6]}],outputs:[7]};
const fieldNode3=(patch:Partial<Node3>):Node3=>node3({kind:'implicit',name:'Field',program:scalarProgram3,ranges:[[-1.5,1.5],[-1.5,1.5],[-1.5,1.5]],resolution:16,level:1,color_scale:{domain:[0,3],colors:['#264b96','#37b8b1','#f5d06a'],label:'f',panels:[]},show_colorbar:true,...patch});
const advancedSpec3=(n:Node3):Spec=>({...threeSpec,three:{...threeSpec.three!,bounds:[[-1.5,1.5],[-1.5,1.5],[-1.5,1.5]],nodes:[n]}});
test('half-space clipping and sections preserve the actual oblique plane',()=>{
 const normal=new Vector3(1,1,1).normalize(),plane={normal,offset:0},tri=[new Vector3(-1,-1,-1),new Vector3(1,0,1),new Vector3(0,1,1)],poly=clipHalfspaces3(tri,[plane]);assert.ok(poly.every(p=>normal.dot(p)>=-1e-10));const section=sectionPolygon3(tri,plane)!;assert.equal(section.length,2);section.forEach(p=>assert.ok(Math.abs(normal.dot(p))<1e-12));assert.equal(clipLinePlanes3(new Vector3(-2,-2,-2),new Vector3(-1,-1,-1),[plane]),null);
});
test('clipped mesh geometry and ray picks agree; sections remain source-qualified',()=>{
 const s={...threeSpec,three:{...threeSpec.three!,clipping:[{normal:[1,0,0] as [number,number,number],offset:0,enabled:true,clip:true,section:true,color:'#ff3300'}]}},v=initialState(s),m=makeScene3(s,v,sample3D(s,v));for(const o of m.picks){const src=o.userData.source;if(src.kind==='line')continue;const a=(o as any).geometry.getAttribute('position');for(let i=0;i<a.count;i++)assert.ok(m.norm.from(new Vector3(a.getX(i),a.getY(i),a.getZ(i)))[0]>=-1e-7);}assert.ok(m.picks.some(o=>o.userData.source.metadata.derived==='sampled_mesh_section'));disposeScene3(m);
});
test('marching tetrahedra approximate a sphere and level changes reuse the sampled grid',()=>{
 const s=advancedSpec3(fieldNode3({})),v=initialState(s),a=sample3D(s,v);assert.ok(a.diagnostics.triangles>500);for(const o of a.objects)for(let i=0;i<o.positions.length;i+=3){const r=Math.hypot(...o.positions.slice(i,i+3));assert.ok(Math.abs(r-1)<.016);}
 v.fields3d!.solid.level=1.4;const b=sample3D(s,v);assert.equal(b.diagnostics.evaluations,0);for(const o of b.objects)for(let i=0;i<o.positions.length;i+=3)assert.ok(Math.abs(Math.hypot(...o.positions.slice(i,i+3))-Math.sqrt(1.4))<.016);
});
test('implicit guarded poles leave gaps instead of invented connecting sheets',()=>{
 const p:NumericProgram={...scalarProgram3,instructions:[{op:'input',id:'x'},{op:'number',value:[-1,0]},{op:'pow',args:[0,1]}],outputs:[2],guards:[{node:0,owner:2,kind:'nonzero'}]},s=advancedSpec3(fieldNode3({program:p,level:0,resolution:12})),d=sample3D(s,initialState(s));assert.ok(d.diagnostics.skipped_cells>0);assert.equal(d.diagnostics.triangles,0);
});
test('trilinear supplied grids retain axis order and conservatively reject missing cells',()=>{
 const g={size:[2,2,2] as [number,number,number],ranges:[[0,1],[0,1],[0,1]] as Bounds3,values:[0,1,2,3,4,5,6,7],signatures:Array(8).fill(''),guards:Array.from({length:8},()=>[])};assert.equal(gridValue3(g,[.5,.5,.5]),3.5);assert.equal(gridValue3({...g,values:[null,...g.values.slice(1)]},[.5,.5,.5]),null);assert.equal(gridValue3(g,[2,0,0]),null);
});
test('oblique scalar slices meet the plane and the full box boundary with color provenance',()=>{
 const normal:[number,number,number]=[Math.SQRT1_2,Math.SQRT1_2,0],s=advancedSpec3(fieldNode3({kind:'slice',resolution:12,plane:{normal,offset:.2,enabled:true,clip:false,section:false,color:'#ff3300'}})),v=initialState(s),d=sample3D(s,v);assert.ok(d.objects[0].face_colors!.length>0);let boundary=false;for(const o of d.objects)for(let i=0;i<o.positions.length;i+=3){const p=o.positions.slice(i,i+3);assert.ok(Math.abs(p.reduce((a,b,i)=>a+b*normal[i],0)-.2)<1e-10);assert.ok(p.every(n=>n>=-1.500001&&n<=1.500001));if(p.some(n=>Math.abs(Math.abs(n)-1.5)<1e-10))boundary=true;}assert.ok(boundary);assert.match(render(s,v).svg,/data-colorbar3d/);
});
test('vector arrows batch independent shafts and retain magnitude colors',()=>{
 const p:NumericProgram={...scalarProgram3,outputs:[0,1,2],sources:[numericSource,numericSource,numericSource]},s=advancedSpec3(fieldNode3({kind:'vector',program:p,resolution:3,vector_scale:.7})),d=sample3D(s,initialState(s));assert.equal(d.objects.length,2);assert.equal(d.objects[0].line_pairs,true);assert.equal(d.objects[0].segment_colors!.length,d.objects[0].positions.length/6);assert.ok(new Set(d.objects[0].segment_colors).size>1);
});
test('RK4 streamlines preserve planar oscillator radius with bounded evaluation',()=>{
 const p:NumericProgram={...scalarProgram3,instructions:[{op:'input',id:'x'},{op:'input',id:'y'},{op:'number',value:[-1,0]},{op:'mul',args:[1,2]},{op:'number',value:[0,0]}],outputs:[3,0,4],sources:[numericSource,numericSource,numericSource]},s=advancedSpec3(fieldNode3({kind:'stream',program:p,seeds:[[1,0,0]],steps:256,step_size:.04})),d=sample3D(s,initialState(s));assert.equal(d.objects.length,1);const positions=d.objects[0].positions;for(let i=0;i<positions.length;i+=3)assert.ok(Math.abs(Math.hypot(positions[i],positions[i+1])-1)<1e-6);assert.ok(d.diagnostics.evaluations<=1026);assert.equal(d.objects[0].metadata.termination,'step_budget');
});
test('volume ray marcher has bounded textures and vector export visibly declares its preview',()=>{
 const s=advancedSpec3(fieldNode3({kind:'volume',mode:'mip',level:1,resolution:8})),v=initialState(s),d=sample3D(s,v),m=makeScene3(s,v,d);assert.equal(m.volume.objects.length,1);assert.equal((m.volume.textures[0].image as {data:Uint8Array}).data.length,9**3*2);const r=render(s,v);assert.match(r.svg,/Volume preview: three orthogonal slices/);assert.equal((r.three!.metadata.volumes as any[])[0].scalar_texture_bits,8);disposeScene3(m);
});
test('field and clipping journals reject unknown objects and invalid control shapes',()=>{
 const s=advancedSpec3(fieldNode3({})),v=initialState(s);assert.throws(()=>validateView(s,{...v,fields3d:{absent:{level:1}}}));assert.throws(()=>validateView(s,{...v,fields3d:{solid:{mode:'mip'}}}));assert.throws(()=>validateView(s,{...v,planes3d:[{normal:[2,0,0],offset:0,enabled:true,clip:true,section:true,color:'#f00'}]}));
});

import './complex.test';

import './algebra.test';

import './scale.test';
