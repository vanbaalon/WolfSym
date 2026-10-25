import {exportManifest} from './export-manifest';
import {accessibleStatus,accessibilityCSS} from './accessibility';
import { validatePlanes3, validateFieldView3, initialFields3, fieldSnapshot3, fieldKinds, type Plane3, type FieldControl3 } from './three-fields-model';
/** Compact kernel-independent 3D viewer. GPU contexts are pooled and recoverable. */
import * as T from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { SVGRenderer } from 'three/examples/jsm/renderers/SVGRenderer.js';
import { validate, initialState, type Spec, type ViewState } from './engine';
import { DEFAULT_LIGHTS, validateLights3, type Light3, validateCamera3, validateBounds3, flatten3, type Camera3, type Bounds3 } from './three-model';
import { setVolumeBackend3, setSceneLights3, makeScene3, disposeScene3, camera3, cameraValue3, viewport3, labels3, pick3, type Scene3 } from './three-scene';
import { metadata3, svg3, vectorBody3 } from './three-render';
import type { Data3 } from './three-geometry';
import { RenderJobs } from './render-jobs';
import { interactionUI, interactionCSS, type Mode } from './interaction-ui';
import { viewValue, validateView, boundedValue } from './interaction';
import { inlineMathSVG, escape } from './math';
import type { MountOptions } from './browser';
const clone = <T>(v: T): T => JSON.parse(JSON.stringify(v));
const pool = new Map<HTMLElement, () => void>();
const MAX_CONTEXTS = 4;
export function releaseContext(host: HTMLElement) { pool.delete(host); }
export function reserveContext(host: HTMLElement, suspend: () => void) {
    pool.delete(host);
    while (pool.size >= MAX_CONTEXTS) {
        const [old, release] = pool.entries().next().value!;
        pool.delete(old);
        release();
    }
    pool.set(host, suspend);
}
function el<K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', text = '') { const e = document.createElement(tag); e.className = cls; e.textContent = text; return e; }
function download(body: BlobPart, name: string, type: string) { const url = URL.createObjectURL(new Blob([body], { type })), a = el('a'); a.href = url; a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(url), 2000); }
export function mountThree(host: HTMLElement, input: Spec, options: MountOptions, baseStyle: string) {
    validate(input);
    const source = clone(input), spec = clone(input), size = [spec.width, spec.height];
    if (options.viewport)
        [spec.width, spec.height] = options.viewport;
    const state = initialState(spec);
    host.dataset.wolfvizHost = 'three';
    const root = host.attachShadow({ mode: 'open' }), style = el('style');
    style.textContent = baseStyle + interactionCSS + `
 .wolfviz{overflow:visible}.plot3d{position:relative;touch-action:none;outline-offset:-3px;overflow:hidden}.plot3d canvas,.vector3d,.overlay3d{position:absolute;inset:0;width:100%;height:100%}.plot3d canvas{display:block}.overlay3d{pointer-events:none}.overlay3d>svg,.vector3d>svg{width:100%;height:100%;display:block}.vector3d{pointer-events:none}.camera-popup select{width:100%;padding:6px;border:1px solid #cbd6e3;border-radius:5px;margin:4px 0 10px}.camera-popup label{font-size:11px;color:#64758a}.camera-popup{max-height:min(650px,75vh);overflow:auto}.advanced3d{padding-top:12px}.advanced3d[open]{max-height:350px;overflow:auto}.advanced3d fieldset{border:1px solid #dde4ef;margin:8px 0;padding:8px;border-radius:5px}.advanced3d input[type=range]{width:100%}.normal-row{display:flex;gap:4px}.normal-row input{width:30%;min-width:0}.advanced3d output{font:11px system-ui;color:#62758b}.lighting3d{padding-top:12px}.lighting3d[open]{max-height:300px;overflow:auto}.light-row{display:grid;grid-template-columns:75px 30px 1fr 25px;gap:5px;align-items:center;margin-top:8px;font:10px system-ui}.light-row input[type=color]{width:28px;height:24px;padding:0;border:0}.light-row input[type=range]{min-width:50px;width:100%}.layers3d{padding:12px 0 0}.layers3d[open]{max-height:190px;overflow:auto}.layers3d svg{max-height:25px}.camera-popup .range-grid input{padding:5px}.camera-popup .range-grid{gap:7px}.camera-popup .range-actions{flex-wrap:wrap}.camera-error{color:#b94d31;font-size:11px}.pick-formula svg{max-width:100%;height:auto}.pick-formula{padding:8px 0}.view-popup-3d:empty{display:none}[hidden]{display:none!important}.gpu-badge{font-size:10px;color:#62758b;letter-spacing:.04em}.three-tip{position:absolute;z-index:3;pointer-events:none;background:#172236;color:white;max-width:280px;border-radius:6px;padding:8px 10px;font:12px system-ui}.three-tip svg{display:block;max-width:100%;height:auto}
 `;
    if (options.embedded)
        style.textContent += ' .wolfviz{margin:0;border:0;border-radius:0;max-width:none;box-shadow:none}.bar,.controls,.footer,.inspector{display:none}';
    style.textContent+=accessibilityCSS;
    root.append(style);
    const shell = el('section', 'wolfviz ' + (spec.theme === 'dark' ? 'dark' : '')), bar = el('div', 'bar'), brand = el('span', 'brand', 'WolfViz'), badge = el('span', 'badge', 'LOCAL · NO KERNEL');
    bar.append(brand, badge);
    shell.append(bar);
    root.append(shell);
    const plot = el('div', 'plot plot3d');
    plot.style.aspectRatio = spec.width + '/' + spec.height;
    plot.tabIndex = 0;
    plot.setAttribute('aria-label', '3D plot. Arrow keys orbit; drag to orbit; scroll or pinch to zoom; Shift drag to pan; Home resets.');
    plot.setAttribute('aria-busy', 'true');
    const vector = el('div', 'vector3d'), overlay = el('div', 'overlay3d');
    plot.append(vector, overlay);
    shell.append(plot);
    const controlsHost = el('div', 'controls'), footer = el('div', 'footer'), status = el('span', '', 'Preparing 3D geometry…'), hint = el('span', 'hint', 'Drag to orbit · scroll to zoom · Shift drag to pan');
    accessibleStatus(status);
    footer.append(status, hint);
    const inspector = el('details', 'inspector'), summary = el('summary', '', 'Geometry & source'), formula = el('div', 'pick-formula'), pre = el('pre');
    inspector.append(summary, formula, pre);
    inspector.addEventListener('toggle', () => { if (inspector.open)
        updateInspector(); });
    shell.append(controlsHost, footer, inspector);
    const tip = el('div', 'three-tip');
    tip.hidden = true;
    plot.append(tip);
    const v = viewport3(spec.width, spec.height, options.renderOptions?.compact, flatten3(spec.three!.nodes).some(n => !!n.color_scale && n.show_colorbar !== false));
    let camera = camera3(state.camera3d!, v.width / v.height), orbit: OrbitControls, model: Scene3 | undefined, data: Data3 | undefined, renderer: T.WebGLRenderer | undefined, canvas: HTMLCanvasElement | undefined, contextLost = false, destroyed = false, suspended = false, visible = true, frame = 0, refine = 0, serial = 0, poseSilent = false, stateSilent = false, boundsDirty = false, drawSvg = '', layout: ReturnType<typeof labels3> | undefined;
    let moving = false, settle = 0;
    const rendering = { frames: 0, interactive_frames: 0, full_label_layouts: 0, geometry_builds: 0, last_frame_ms: 0, max_frame_ms: 0 };
    function cameraMotion() { moving = true; clearTimeout(settle); settle = window.setTimeout(() => { moving = false; queueDraw(); }, 150); }
    let lastSelection: Record<string, unknown> | null = null;
    let ui: ReturnType<typeof interactionUI<ViewState>> | undefined;
    const jobs = new RenderJobs(source, options.renderOptions, [spec.width, spec.height]);
    const emit = (type: string, detail: unknown = {}) => host.dispatchEvent(new CustomEvent(type, { bubbles: true, detail: { revision: state.revision, ...detail as object } }));
    const contextInfo = { created: 0, losses: 0, restores: 0, suspensions: 0 };
    function snapshot(): Spec { return { ...clone(source), schema: 'wolfsymb.visual/5', domain: clone(state.bounds3d![0]), yrange: clone(state.bounds3d![1]), hidden_layers: [...state.hidden], selection3d: state.selection3d ?? null, three: { ...clone(source.three!), nodes: fieldSnapshot3(source, state), clipping: clone(state.planes3d ?? []), camera: clone(state.camera3d!), lights: clone(state.lights3d!), bounds: clone(state.bounds3d!) }, inputs: source.inputs.map((p, i) => i ? { ...p, value: state.parameters[p.id] } : p), interaction_state: clone(state.interaction!), ...(!options.embedded && ui ? { interaction_history: ui.snapshot() } : {}) }; }
    function report() {
        return { rendering: { ...rendering }, jobs: { ...jobs.metrics, pending: jobs.busy }, three: data?.diagnostics, backend: renderer && !contextLost ? 'webgl2' : 'projected-vector', contexts: { ...contextInfo, pool_size: pool.size, pool_limit: MAX_CONTEXTS }, scientific: undefined, quality: 'sampled-or-supplied-data', evaluations: [data?.diagnostics.evaluations ?? 0], unresolved_intervals: [[] as [
                    number,
                    number
                ][]], exclusions: [[] as number[]], warnings: [data?.diagnostics.warnings ?? []], label_layout: layout?.layout ?? [], sources: [] as Spec['layers'][number]['source'][] };
    }
    function updateInspector(selection?: unknown) {
        if (!data || !inspector.open)
            return;
        if (selection)
            lastSelection = { ...selection as Record<string, unknown>, picked_parameters: clone(state.parameters) };
        if (lastSelection && lastSelection.object === state.selection3d)
            pre.textContent = JSON.stringify({ selection: lastSelection, current_parameters: state.parameters, report: report() }, null, 2);
        else
            pre.textContent = JSON.stringify({ ...metadata3(spec, state, data), report: report(), label_layout: layout?.layout }, null, 2);
    }
    function button(text: string, run: () => void, parent: HTMLElement = bar, aria = text) {
        const b = el('button', '', text);
        b.type = 'button';
        b.setAttribute('aria-label', aria);
        b.title = aria;
        b.onclick = () => {
            try {
                run();
            }
            catch (e) {
                status.textContent = String(e);
                emit('wolfviz:error', { message: String(e) });
            }
        };
        parent.append(b);
        return b;
    }
    function suspend() {
        if (!renderer)
            return;
        contextInfo.suspensions++;
        suspended = true;
        const old = renderer;
        renderer = undefined;
        contextLost = false;
        old.dispose();
        old.forceContextLoss();
        old.domElement.remove();
        canvas = undefined;
        releaseContext(host);
        queueDraw();
    }
    function ensureGPU() {
        if (renderer || destroyed || !visible)
            return;
        try {
            reserveContext(host, suspend);
            canvas = el('canvas');
            canvas.setAttribute('aria-label', 'WebGL 3D scene');
            renderer = new T.WebGLRenderer({ canvas, antialias: true, alpha: false, preserveDrawingBuffer: true, powerPreference: 'low-power' });
            renderer.setPixelRatio(Math.min(flatten3(spec.three!.nodes).some(n => n.kind === 'volume') ? 1 : 2, globalThis.devicePixelRatio || 1));
            renderer.setSize(spec.width, spec.height, false);
            renderer.setClearColor(spec.theme === 'dark' ? '#151e2c' : '#ffffff', 1);
            renderer.autoClear = false;
            renderer.outputColorSpace = T.SRGBColorSpace;
            contextInfo.created++;
            contextLost = false;
            suspended = false;
            plot.insertBefore(canvas, overlay);
            const ownCanvas = canvas;
            canvas.addEventListener('webglcontextlost', e => {
                e.preventDefault();
                if (canvas !== ownCanvas)
                    return;
                contextLost = true;
                contextInfo.losses++;
                tip.hidden = true;
                emit('wolfviz:context', { state: 'lost' });
                queueDraw();
            });
            canvas.addEventListener('webglcontextrestored', () => {
                if (canvas !== ownCanvas)
                    return;
                contextLost = false;
                contextInfo.restores++;
                emit('wolfviz:context', { state: 'restored' });
                queueDraw();
            });
        }
        catch (e) {
            renderer?.dispose();
            renderer = undefined;
            canvas?.remove();
            canvas = undefined;
            releaseContext(host);
            status.textContent = 'Vector fallback · WebGL2 unavailable';
            emit('wolfviz:backend', { backend: 'projected-vector', reason: String(e) });
        }
    }
    function updateStatus() {
        if (!data)
            return;
        if (jobs.busy) {
            status.textContent = 'Updating · local worker · previous 3D view';
            return;
        }
        const backend = renderer && !contextLost ? 'WebGL2' : contextLost ? 'Vector fallback · context lost' : suspended ? 'Vector fallback · GPU suspended' : 'Vector fallback';
        status.textContent = `${backend} · ${data.diagnostics.triangles} triangles · float64 · ${data.diagnostics.invalid_samples} invalid samples${data.volumes?.length ? (renderer && !contextLost ? ' · volume ray march' : ' · volume slice preview') : ''}${data.diagnostics.skipped_cells ? ' · ' + data.diagnostics.skipped_cells + ' skipped cells' : ''}`;
    }
    function draw() {
        const started = performance.now();
        if (destroyed || !model || !data)
            return;
        camera.updateMatrixWorld(true);
        setVolumeBackend3(model, !!renderer && !contextLost);
        plot.dataset.volumes = String(model.volume.objects.length);
        plot.dataset.fields = JSON.stringify(state.fields3d ?? {});
        plot.dataset.planes = JSON.stringify(state.planes3d ?? []);
        if (renderer && !contextLost) {
            const volumeRatio = Math.min(1, globalThis.devicePixelRatio || 1, Math.sqrt(1.5e6 / spec.width / spec.height)), ratio = data.volumes?.length ? volumeRatio * (moving ? .75 : 1) : Math.min(2, globalThis.devicePixelRatio || 1);
            if (renderer.getPixelRatio() !== ratio)
                renderer.setPixelRatio(ratio);
            renderer.setScissorTest(false);
            renderer.clear();
            renderer.setViewport(v.x, spec.height - v.y - v.height, v.width, v.height);
            renderer.render(model.scene, camera);
            vector.innerHTML = '';
        }
        else
            vector.innerHTML = svg3(spec, vectorBody3(model, camera, v), '', metadata3(spec, state, data));
        layout = labels3(spec, state, data, model, camera, v, options.renderOptions?.legend !== 'none', moving);
        if (moving)
            rendering.interactive_frames++;
        else
            rendering.full_label_layouts++;
        overlay.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${spec.width} ${spec.height}" aria-label="3D mathematical labels">${layout.svg}</svg>`;
        plot.dataset.backend = renderer && !contextLost ? 'webgl2' : 'projected-vector';
        plot.dataset.selection3d = state.selection3d ?? '';
        plot.dataset.camera = JSON.stringify(state.camera3d);
        plot.dataset.parameters = JSON.stringify(state.parameters);
        plot.dataset.bounds = JSON.stringify(state.bounds3d);
        plot.dataset.triangles = String(data.diagnostics.triangles);
        plot.setAttribute('aria-busy', jobs.busy ? 'true' : 'false');
        updateStatus();
        if (cameraPopup.closest('details')?.open)
            syncCameraFields();
        if (!moving)
            updateInspector();
        rendering.frames++;
        rendering.last_frame_ms = performance.now() - started;
        rendering.max_frame_ms = Math.max(rendering.max_frame_ms, rendering.last_frame_ms);
    }
    function queueDraw() { cancelAnimationFrame(frame); frame = requestAnimationFrame(draw); }
    function changed(label: string, notify = true) {
        if (label === 'Camera')
            cameraMotion();
        state.revision++;
        if (notify && !stateSilent) {
            ui?.changed(label, true);
            options.onState?.(clone(state));
        }
        tip.hidden = true;
        queueDraw();
    }
    function orbitSetup() {
        orbit?.dispose();
        orbit = new OrbitControls(camera, plot);
        orbit.enableDamping = false;
        orbit.minDistance = .03;
        orbit.maxDistance = 100;
        orbit.minZoom = .05;
        orbit.maxZoom = 100;
        orbit.target.set(...state.camera3d!.target);
        orbit.listenToKeyEvents(plot);
        orbit.addEventListener('change', () => {
            if (poseSilent || destroyed)
                return;
            state.camera3d = cameraValue3(camera, orbit.target, state.camera3d!);
            changed('Camera');
        });
        poseSilent = true;
        orbit.update();
        poseSilent = false;
    }
    function setCamera(patch: Partial<Camera3>, notify = true) { const next = { ...state.camera3d!, ...clone(patch) }; validateCamera3(next); state.camera3d = next; camera = camera3(next, v.width / v.height); orbitSetup(); changed('Camera', notify); }
    function rebuild() {
        clipDirty = false;
        if (!data)
            return;
        if (model)
            disposeScene3(model);
        model = makeScene3(spec, state, data);
        rendering.geometry_builds++;
        draw();
    }
    async function evaluate(preview = false) {
        const token = ++serial, key = JSON.stringify([state.parameters, state.hidden, state.fields3d]);
        plot.setAttribute('aria-busy', 'true');
        status.textContent = 'Updating · local worker · previous 3D view';
        try {
            const result = await jobs.run(clone(state), preview);
            if (!result?.three || destroyed || token !== serial || key !== JSON.stringify([state.parameters, state.hidden, state.fields3d]))
                return;
            data = result.three.data;
            if (!renderer && !suspended && visible)
                ensureGPU();
            rebuild();
            emit('wolfviz:rendered', { quality: preview ? 'preview' : 'sampled', jobs: { ...jobs.metrics }, three: data.diagnostics });
            options.onRendered?.();
        }
        catch (e) {
            status.textContent = String(e);
            plot.setAttribute('aria-busy', 'false');
            emit('wolfviz:error', { message: String(e) });
            options.onError?.(String(e));
        }
    }
    function sample(preview = false) {
        jobs.cancel();
        clearTimeout(refine);
        changed('Parameter');
        evaluate(preview);
        if (preview)
            refine = window.setTimeout(() => evaluate(false), 120);
    }
    let clipFrame = 0, clipDirty = false;
    function setPlanes(planes: Plane3[], notify = true) { validatePlanes3(planes); state.planes3d = clone(planes); clipDirty = true; changed('Clipping', notify); cancelAnimationFrame(frame); cancelAnimationFrame(clipFrame); clipFrame = requestAnimationFrame(() => { rebuild(); syncAdvanced(); }); }
    function setField(id: string, patch: FieldControl3, preview = true) { const node = flatten3(spec.three!.nodes).find(n => n.id === id); if (!node || !fieldKinds.has(node.kind))
        throw Error('Unknown field'); const next = { ...state.fields3d, [id]: { ...state.fields3d?.[id], ...clone(patch) } }; validateFieldView3(spec, { fields3d: next }); state.fields3d = next; if (node.kind === 'volume') {
        changed('Volume');
        if (jobs.busy)
            evaluate(false);
        else
            rebuild();
    }
    else
        sample(preview); syncAdvanced(); }
    function syncControls() {
        for (const p of spec.inputs.slice(1)) {
            const node = controlsHost.querySelector<HTMLInputElement>('[data-input-id="' + CSS.escape(p.id) + '"]');
            if (node) {
                node.value = String(state.parameters[p.id]);
                node.parentElement!.querySelector('output')!.textContent = Number(state.parameters[p.id].toPrecision(5)).toString();
            }
        }
    }
    function setParameter(id: string, n: number, preview = true) {
        const input = spec.inputs.slice(1).find(p => p.id === id && !p.fixed);
        if (!input)
            throw Error('Unknown editable 3D parameter');
        state.parameters[id] = boundedValue(input, n);
        syncControls();
        sample(preview);
        emit('wolfviz:parameter', { symbol: id, value: state.parameters[id] });
    }
    function resetView() { boundsDirty = false; state.bounds3d = clone(source.three!.bounds); state.domain = clone(state.bounds3d[0]); state.yrange = clone(state.bounds3d[1]); state.camera3d = clone(source.three!.camera); camera = camera3(state.camera3d, v.width / v.height); orbitSetup(); changed('Camera'); rebuild(); }
    function zoom(factor: number) {
        const c = clone(state.camera3d!);
        if (c.projection === 'orthographic')
            c.zoom = Math.max(.05, Math.min(100, c.zoom / factor));
        else {
            const target = new T.Vector3(...c.target), position = new T.Vector3(...c.position).sub(target), length = position.length();
            position.multiplyScalar(Math.max(.03, Math.min(100, length * factor)) / length).add(target);
            c.position = position.toArray() as [
                number,
                number,
                number
            ];
        }
        setCamera(c);
    }
    button('−', () => zoom(1.25), bar, 'Zoom out');
    button('+', () => zoom(.8), bar, 'Zoom in');
    button('↺', resetView, bar, 'Reset view');
    const view = el('details', 'menu view-menu'), viewSummary = el('summary', '', 'View'), viewHolder = el('div', 'popup');
    view.append(viewSummary, viewHolder);
    bar.append(view);
    const cameraPopup = el('div', 'camera-popup view-popup-3d'), projectionLabel = el('label', '', 'Projection'), projection = el('select');
    projection.setAttribute('aria-label', 'Projection');
    for (const [value, name] of [['perspective', 'Perspective'], ['orthographic', 'Orthographic']]) {
        const o = el('option', '', name);
        o.value = value;
        projection.append(o);
    }
    projectionLabel.append(projection);
    cameraPopup.append(projectionLabel);
    viewHolder.append(cameraPopup);
    projection.onchange = () => setCamera({ projection: projection.value as Camera3['projection'] });
    const presetLabel = el('label', '', 'Orientation'), presets = el('select');
    presets.setAttribute('aria-label', 'Camera orientation');
    for (const [value, name] of [['custom', 'Custom'], ['isometric', 'Isometric'], ['front', 'Front'], ['top', 'Top']]) {
        const o = el('option', '', name);
        o.value = value;
        presets.append(o);
    }
    presetLabel.append(presets);
    cameraPopup.append(presetLabel);
    presets.onchange = () => {
        if (presets.value === 'custom')
            return;
        const c = clone(state.camera3d!), target = new T.Vector3(...c.target), distance = new T.Vector3(...c.position).distanceTo(target), direction = new T.Vector3(...(presets.value === 'top' ? [0, 0, 1] : presets.value === 'front' ? [0, -1, 0] : [3, -4, 3]) as [
            number,
            number,
            number
        ]);
        c.position = direction.normalize().multiplyScalar(distance).add(target).toArray() as [
            number,
            number,
            number
        ];
        c.up = presets.value === 'top' ? [0, 1, 0] : [0, 0, 1];
        setCamera(c);
    };
    const grid = el('div', 'range-grid'), fields: HTMLInputElement[] = [];
    for (const axis of ['x', 'y', 'z'])
        for (const side of ['minimum', 'maximum']) {
            const label = el('label', '', axis + ' ' + (side === 'minimum' ? 'min' : 'max')), input = el('input');
            input.type = 'number';
            input.step = 'any';
            input.setAttribute('aria-label', '3D ' + axis + ' ' + side);
            input.oninput = () => { boundsDirty = true; input.removeAttribute('aria-invalid'); cameraError.textContent = ''; };
            fields.push(input);
            label.append(input);
            grid.append(label);
        }
    cameraPopup.append(grid);
    const cameraError = el('div', 'camera-error'), actions = el('div', 'range-actions');
    cameraError.setAttribute('role', 'alert');
    cameraPopup.append(cameraError, actions);
    function setBounds(bounds: Bounds3, notify = true) { validateBounds3(bounds); state.bounds3d = clone(bounds); state.domain = clone(bounds[0]); state.yrange = clone(bounds[1]); boundsDirty = false; changed('3D bounds', notify); rebuild(); }
    function applyBounds3() {
        const bounds = [0, 1, 2].map(i => [fields[2 * i].valueAsNumber, fields[2 * i + 1].valueAsNumber]) as Bounds3;
        try {
            setBounds(bounds);
            cameraError.textContent = '';
            view.open = false;
            cameraPopup.dispatchEvent(new CustomEvent('wolfviz:camera-apply', { bubbles: true }));
        }
        catch {
            cameraError.textContent = 'Enter finite bounds with min < max.';
            fields.forEach(f => f.setAttribute('aria-invalid', 'true'));
        }
    }
    button('Apply', applyBounds3, actions, 'Apply 3D ranges');
    cameraPopup.addEventListener('keydown', e => { if (e.key === 'Enter' && fields.includes(e.target as HTMLInputElement)) {
        e.preventDefault();
        e.stopPropagation();
        applyBounds3();
    } });
    button('Fit 3D', () => {
        if (!data)
            return;
        setBounds(data.bounds);
        const direction = new T.Vector3(...state.camera3d!.position).sub(new T.Vector3(...state.camera3d!.target)).normalize().multiplyScalar(6);
        setCamera({ target: [0, 0, 0], position: direction.toArray() as [
                number,
                number,
                number
            ], zoom: 1 });
    }, actions);
    button('Use GPU', () => {
        if (contextLost && renderer) {
            renderer.dispose();
            renderer = undefined;
            canvas?.remove();
            canvas = undefined;
            releaseContext(host);
        }
        suspended = false;
        ensureGPU();
        queueDraw();
    }, actions);
    function setLights(lights: Light3[], notify = true) { validateLights3(lights); state.lights3d = clone(lights); if (model)
        setSceneLights3(model.lights, state.lights3d); changed('Lighting', notify); syncLightFields(); }
    const lighting = el('details', 'lighting3d'), lightingTitle = el('summary', '', 'Lighting'), lightPreset = el('select'), lightRows = el('div');
    lightPreset.setAttribute('aria-label', 'Lighting preset');
    for (const [value, label] of [['studio', 'Warm / cool'], ['neutral', 'Neutral'], ['custom', 'Custom']]) {
        const option = el('option', '', label);
        option.value = value;
        lightPreset.append(option);
    }
    const presetRow = el('label', '', 'Preset');
    presetRow.append(lightPreset);
    lighting.append(lightingTitle, presetRow, lightRows);
    cameraPopup.append(lighting);
    const neutral: Light3[] = [{ kind: 'ambient', color: '#ffffff', intensity: .4, position: [0, 0, 0] }, { kind: 'directional', color: '#ffffff', intensity: 2, position: [3, -4, 6] }, { kind: 'directional', color: '#ffffff', intensity: .8, position: [-4, 2, 3] }];
    lightPreset.onchange = () => { if (lightPreset.value !== 'custom')
        setLights(lightPreset.value === 'studio' ? DEFAULT_LIGHTS : neutral); };
    let lightSignature = '';
    function syncLightFields() {
        const lights = state.lights3d ?? DEFAULT_LIGHTS, signature = lights.map(l => l.kind).join(',');
        const key = (a: Light3[]) => JSON.stringify(a.map(l => [l.kind, l.color, l.intensity, l.position]));
        lightPreset.value = key(lights) === key(DEFAULT_LIGHTS) ? 'studio' : key(lights) === key(neutral) ? 'neutral' : 'custom';
        if (signature !== lightSignature || lightRows.childElementCount !== lights.length) {
            lightSignature = signature;
            lightRows.replaceChildren();
            lights.forEach((l, i) => {
                const row = el('div', 'light-row'), label = el('span', '', l.kind + ' ' + (i + 1)), color = el('input'), intensity = el('input'), value = el('output');
                color.type = 'color';
                color.setAttribute('aria-label', 'Light ' + (i + 1) + ' color');
                intensity.type = 'range';
                intensity.min = '0';
                intensity.max = '10';
                intensity.step = '.05';
                intensity.setAttribute('aria-label', 'Light ' + (i + 1) + ' intensity');
                color.oninput = () => { const next = clone(state.lights3d!); next[i].color = color.value; setLights(next); };
                intensity.oninput = () => { const next = clone(state.lights3d!); next[i].intensity = Number(intensity.value); setLights(next); };
                row.append(label, color, intensity, value);
                lightRows.append(row);
            });
        }
        Array.from(lightRows.children).forEach((row, i) => { const inputs = row.querySelectorAll('input'); inputs[0].value = '#' + new T.Color(lights[i].color).getHexString(); inputs[1].value = String(lights[i].intensity); row.querySelector('output')!.textContent = String(lights[i].intensity); });
    }
    syncLightFields();
    const advanced = el('details', 'advanced3d'), advancedSummary = el('summary', '', 'Fields & sections'), advancedRows = el('div');
    advanced.append(advancedSummary, advancedRows);
    cameraPopup.append(advanced);
    advanced.hidden = !state.planes3d?.length && !flatten3(spec.three!.nodes).some(n => fieldKinds.has(n.kind));
    const advancedSync: Array<() => void> = [];
    function planeRow(title: string, get: () => Plane3, set: (p: Plane3) => void, ranges: Bounds3, flags: boolean) {
        const row = el('fieldset'), legend = el('legend', '', title), enabled = el('input'), offset = el('input'), output = el('output'), direction = el('select');
        enabled.type = 'checkbox';
        enabled.setAttribute('aria-label', title + ' enabled');
        offset.type = 'range';
        offset.step = 'any';
        offset.setAttribute('aria-label', title + ' offset');
        direction.setAttribute('aria-label', title + ' direction');
        for (const [value, label] of [['custom', 'Custom normal'], ['x', 'X normal'], ['y', 'Y normal'], ['z', 'Z normal']]) {
            const o = el('option', '', label);
            o.value = value;
            direction.append(o);
        }
        const normalInputs = [0, 1, 2].map(i => { const input = el('input'); input.type = 'number'; input.step = 'any'; input.setAttribute('aria-label', title + ' normal ' + ['x', 'y', 'z'][i]); input.onchange = () => { const v = normalInputs.map(n => n.valueAsNumber), length = Math.hypot(...v); if (!Number.isFinite(length) || length < 1e-10) {
            status.textContent = 'Enter a finite nonzero plane normal.';
            return;
        } set({ ...get(), normal: v.map(n => n / length) as [
                number,
                number,
                number
            ] }); }; return input; });
        enabled.onchange = () => set({ ...get(), enabled: enabled.checked });
        offset.oninput = () => set({ ...get(), offset: Number(offset.value) });
        direction.onchange = () => { if (direction.value === 'custom')
            return; set({ ...get(), normal: ['x', 'y', 'z'].map(a => a === direction.value ? 1 : 0) as [
                number,
                number,
                number
            ] }); };
        row.append(legend);
        if (flags) {
            const on = el('label', '', 'Enabled');
            on.append(enabled);
            row.append(on);
            for (const key of ['clip', 'section'] as const) {
                const label = el('label', '', key === 'clip' ? ' Clip' : ' Section'), input = el('input');
                input.type = 'checkbox';
                input.setAttribute('aria-label', title + ' ' + key);
                input.onchange = () => set({ ...get(), [key]: input.checked });
                label.append(input);
                row.append(label);
                advancedSync.push(() => input.checked = get()[key]);
            }
        }
        const normalRow = el('div', 'normal-row');
        normalRow.append(...normalInputs);
        row.append(direction, normalRow, offset, output);
        advancedRows.append(row);
        advancedSync.push(() => { const p = get(); enabled.checked = p.enabled; normalInputs.forEach((e, i) => { if (root.activeElement !== e)
            e.value = String(Number(p.normal[i].toPrecision(5))); }); const project = (lo: boolean) => ranges.reduce((s, r, i) => s + p.normal[i] * (p.normal[i] >= 0 ? r[lo ? 0 : 1] : r[lo ? 1 : 0]), 0); offset.min = String(project(true)); offset.max = String(project(false)); offset.value = String(p.offset); output.textContent = Number(p.offset.toPrecision(5)).toString(); direction.value = ['x', 'y', 'z'].find((a, i) => p.normal[i] === 1 && p.normal.every((v, j) => j === i || v === 0)) ?? 'custom'; });
    }
    (state.planes3d ?? []).forEach((p, i) => planeRow('Plane ' + (i + 1), () => state.planes3d![i], p => { const next = clone(state.planes3d!); next[i] = p; setPlanes(next); }, state.bounds3d!, true));
    for (const n of flatten3(spec.three!.nodes).filter(n => fieldKinds.has(n.kind))) {
        if (n.kind === 'slice')
            planeRow(n.name + ' slice', () => state.fields3d?.[n.id]?.plane ?? n.plane!, plane => setField(n.id, { plane }), n.ranges! as Bounds3, false);
        if (n.level !== undefined) {
            const row = el('label', '', n.name + (n.kind==='volume'?' threshold (iso)':' level')), input = el('input'), output = el('output');
            input.type = 'range';
            input.step = 'any';
            input.min = String(n.color_scale!.domain[0]);
            input.max = String(n.color_scale!.domain[1]);
            input.setAttribute('aria-label', n.name + ' level');
            input.oninput = () => setField(n.id, { level: Number(input.value) });
            row.append(input, output);
            advancedRows.append(row);
            advancedSync.push(() => { const value = state.fields3d?.[n.id]?.level ?? n.level!; input.value = String(value);input.disabled=n.kind==='volume'&&(state.fields3d?.[n.id]?.mode??n.mode)==='mip';input.title=input.disabled?'Threshold applies in iso mode':''; output.textContent = Number(value.toPrecision(5)).toString(); });
        }
        if (n.kind === 'volume') {
            const row = el('label', '', 'Volume mode'), input = el('select');
            input.setAttribute('aria-label', n.name + ' volume mode');
            for (const [value, label] of [['mip', 'Maximum intensity'], ['iso', 'Threshold isosurface']]) {
                const o = el('option', '', label);
                o.value = value;
                input.append(o);
            }
            input.onchange = () => setField(n.id, { mode: input.value as 'mip' | 'iso' });
            row.append(input);
            advancedRows.append(row);
            advancedSync.push(() => input.value = state.fields3d?.[n.id]?.mode ?? n.mode!);
        }
    }
    function syncAdvanced() { advancedSync.forEach(f => f()); }
    syncAdvanced();
    const layerDetails = el('details', 'layers3d'), layerSummary = el('summary', '', 'Objects');
    layerDetails.append(layerSummary);
    cameraPopup.append(layerDetails);
    for (const node of flatten3(spec.three!.nodes)) {
        const row = el('label'), check = el('input');
        check.type = 'checkbox';
        check.dataset.objectId = node.id;
        check.checked = !state.hidden.includes(node.id);
        check.setAttribute('aria-label', 'Show ' + node.name);
        row.style.display = 'flex';
        row.style.gap = '6px';
        row.style.alignItems = 'center';
        row.style.marginTop = '7px';
        const label = el('span');
        if (node.label)
            label.innerHTML = inlineMathSVG(node.label, 12, spec.theme === 'dark' ? '#e3e8f0' : '#172236', 220);
        else
            label.textContent = node.name;
        check.onchange = () => { state.hidden = check.checked ? state.hidden.filter(id => id !== node.id) : [...state.hidden, node.id]; sample(false); };
        row.append(check, label);
        layerDetails.append(row);
    }
    function syncCameraFields() {
        syncAdvanced();
        syncLightFields();
        for (const node of Array.from(layerDetails.querySelectorAll<HTMLInputElement>('input')))
            node.checked = !state.hidden.includes(node.dataset.objectId!);
        projection.value = state.camera3d!.projection;
        if (!boundsDirty)
            fields.forEach((f, i) => f.value = String(state.bounds3d![Math.floor(i / 2)][i % 2]));
    }
    const exports = el('details', 'menu export-menu'), exportSummary = el('summary', '', 'Export'), exportPopup = el('div', 'popup export-options');
    exports.append(exportSummary, exportPopup);
    bar.append(exports);
    function vectorSVG() {
        if (clipDirty) {
            cancelAnimationFrame(clipFrame);
            rebuild();
        }
        if (!data || !model)
            throw Error('Wait for 3D geometry to finish.');
        const labels = labels3(spec, state, data, model, camera, v, options.renderOptions?.legend !== 'none');
        return svg3(spec, vectorBody3(model, camera, v), labels.svg, { ...metadata3(spec, state, data), label_layout: labels.layout });
    }
    function rasterSVG() {
        if (clipDirty) {
            cancelAnimationFrame(clipFrame);
            rebuild();
        }
        if (!data || !model)
            throw Error('Wait for 3D geometry to finish.');
        ensureGPU();
        if (!renderer || contextLost)
            throw Error('Raster SVG needs WebGL2; projected vector SVG remains available.');
        moving = false;
        draw();
        const ids = [...new Set(data.objects.map(o => o.id))], image = renderer.domElement.toDataURL('image/png');
        return svg3(spec, `<image width="${spec.width}" height="${spec.height}" href="${image}"/>`, layout!.svg, { ...metadata3(spec, state, data, ids), raster_resolution_px: [renderer.domElement.width, renderer.domElement.height] });
    }
    async function fresh() {
        if (jobs.busy) {
            const requested = JSON.stringify(viewValue(state)), result = await jobs.run(clone(state), false);
            if (!result?.three || requested !== JSON.stringify(viewValue(state)))
                throw Error('View changed while exporting; export the settled view again.');
            data = result.three.data;
            rebuild();
        }
    }
    function exportButton(name: string, run: () => void | Promise<void>) { button(name, () => { Promise.resolve(fresh()).then(run).then(() => exports.open = false).catch(e => { status.textContent = String(e); emit('wolfviz:error', { message: String(e) }); }); }, exportPopup); }
    exportButton('Vector SVG', () => download(vectorSVG(), 'wolfsymb-3d-vector.svg', 'image/svg+xml'));
    exportButton('Raster SVG', () => download(rasterSVG(), 'wolfsymb-3d-raster.svg', 'image/svg+xml'));
    exportButton('Manifest',()=>download(JSON.stringify(exportManifest(snapshot(),vectorSVG(),['wolfsymb-3d.json','wolfsymb-3d-vector.svg']),null,2),'wolfsymb-manifest.json','application/json'));
    exportButton('JSON', () => download(JSON.stringify(snapshot(), null, 2), 'wolfsymb-3d.json', 'application/json'));
    exportButton('HTML', () => {
        const html = document.documentElement.cloneNode(true) as HTMLElement, payload = html.querySelector('script[data-wolfviz]');
        if (!payload)
            throw Error('Save an offline figure before exporting HTML.');
        payload.textContent = JSON.stringify(snapshot()).replace(/</g, '\\u003c').replace(/>/g, '\\u003e').replace(/&/g, '\\u0026');
        html.querySelectorAll('[data-wolfviz-host]').forEach(e => e.remove());
        download('<!doctype html>' + html.outerHTML, 'wolfsymb-3d.html', 'text/html');
    });
    exportButton('PNG', () => new Promise<void>((resolve, reject) => {
        const svg = renderer && !contextLost ? rasterSVG() : vectorSVG(), url = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })), image = new Image();
        image.onload = () => {
            const output = el('canvas'), scale = Math.min(2, Math.sqrt(16e6 / spec.width / spec.height));
            output.width = Math.round(spec.width * scale);
            output.height = Math.round(spec.height * scale);
            output.getContext('2d')!.drawImage(image, 0, 0, output.width, output.height);
            output.toBlob(blob => {
                if (blob)
                    download(blob, 'wolfsymb-3d.png', 'image/png');
                else
                    reject(Error('PNG conversion failed'));
                URL.revokeObjectURL(url);
                resolve();
            }, 'image/png');
        };
        image.onerror = () => { URL.revokeObjectURL(url); reject(Error('PNG conversion failed')); };
        image.src = url;
    }));
    for (const p of spec.inputs.slice(1).filter(p => !p.fixed)) {
        const row = el('label', 'control'), name = el('span'), input = p.choices ? el('select') : el('input'), output = el('output', '', String(p.value));
        name.innerHTML = inlineMathSVG(p.latex, 19, spec.theme === 'dark' ? '#e3e8f0' : '#172236', 100);
        if (p.choices)
            for (const c of p.choices) {
                const o = el('option', '', c.label);
                o.value = String(c.value);
                input.append(o);
            }
        else {
            const slider = input as HTMLInputElement;
            slider.type = 'range';
            slider.min = String(p.min);
            slider.max = String(p.max);
            slider.step = p.step === null ? 'any' : String(p.step);
        }
        input.setAttribute('aria-label', p.name);
        input.dataset.inputId = p.id;
        input.value = String(p.value);
        input.oninput = () => setParameter(p.id, Number(input.value), true);
        input.onchange = () => evaluate(false);
        row.append(name, input, output);
        controlsHost.append(row);
    }
    function restore(next: ViewState) {
        validateView(spec, next);
        const fields = JSON.stringify(state.fields3d) !== JSON.stringify(next.fields3d), parameters = JSON.stringify(state.parameters) !== JSON.stringify(next.parameters), hidden = JSON.stringify(state.hidden) !== JSON.stringify(next.hidden);
        Object.assign(state, clone(next));
        state.lights3d = clone(next.lights3d ?? source.three!.lights ?? DEFAULT_LIGHTS);
        state.fields3d = clone(next.fields3d ?? initialFields3(source));
        state.planes3d = clone(next.planes3d ?? source.three!.clipping ?? []);
        camera = camera3(state.camera3d!, v.width / v.height);
        orbitSetup();
        syncControls();
        syncLightFields();
        changed('Restore');
        if (parameters || hidden || fields)
            evaluate(false);
        else
            rebuild();
        options.onState?.(clone(state));
    }
    ui = interactionUI(bar, shell, { capture: () => viewValue(state), restore, saved: spec.interaction_history, modes: ['pan', 'select'], modeNames: { pan: 'Orbit / inspect', select: 'Pick object' }, mode: () => { }, clear: () => { state.selection3d = null; changed('Selection'); rebuild(); }, probes: () => [], animation: () => { const a = spec.interaction?.animation, p = a && spec.inputs.find(p => p.id === a.input); return a && p ? { id: p.id, name: p.name, min: p.min!, max: p.max!, value: state.parameters[p.id], seconds: a.seconds, loop: a.loop } : undefined; }, parameter: setParameter, busy: () => jobs.busy });
    function pointer(e: PointerEvent) { const box = plot.getBoundingClientRect(), px = (e.clientX - box.left) * spec.width / box.width, py = (e.clientY - box.top) * spec.height / box.height; return { px, py, nx: 2 * (px - v.x) / v.width - 1, ny: 1 - 2 * (py - v.y) / v.height }; }
    let down: [
        number,
        number
    ] | null = null, moved = false;
    plot.addEventListener('pointerdown', e => { options.onActivate?.(); ensureGPU(); const p = pointer(e); down = [p.px, p.py]; moved = false; tip.hidden = true; });
    plot.addEventListener('wheel', () => { options.onActivate?.(); ensureGPU(); }, { passive: true });
    plot.addEventListener('focus', () => options.onActivate?.());
    plot.addEventListener('pointermove', e => {
        const p = pointer(e);
        if (down) {
            if (Math.hypot(p.px - down[0], p.py - down[1]) > 3)
                moved = true;
            return;
        }
        if (!model || jobs.busy || Math.abs(p.nx) > 1 || Math.abs(p.ny) > 1) {
            tip.hidden = true;
            return;
        }
        if (moving)
            return;
        const hit = pick3(model, camera, p.nx, p.ny);
        if (!hit) {
            tip.hidden = true;
            return;
        }
        const node = flatten3(spec.three!.nodes).find(n => n.id === hit.object)!;
        tip.replaceChildren();
        const label = el('div');
        if (node.label)
            label.innerHTML = inlineMathSVG(node.label, 15, 'white', 250);
        else
            label.textContent = node.name;
        const values = el('div', '', hit.point.map((n, i) => ['x', 'y', 'z'][i] + ' = ' + Number(n.toPrecision(5))).join(' · '));
        values.style.marginTop = '5px';
        tip.append(label, values);
        if (hit.field_value !== undefined) {
            const value = el('div', '', 'f = ' + JSON.stringify(hit.field_value));
            tip.append(value);
        }
        tip.hidden = false;
        const box = plot.getBoundingClientRect();
        tip.style.left = Math.max(4, Math.min((e.clientX - box.left) + 12, box.width - tip.offsetWidth - 8)) + 'px';
        tip.style.top = Math.max(4, Math.min((e.clientY - box.top) + 12, box.height - tip.offsetHeight - 8)) + 'px';
    });
    plot.addEventListener('pointerup', e => {
        const click = !!down && !moved;
        down = null;
        if (!click || !model || jobs.busy)
            return;
        const legend = (e.target as Element).closest('[data-layer-legend]')?.getAttribute('data-layer-legend');
        if (legend) {
            state.hidden = state.hidden.includes(legend) ? state.hidden.filter(id => id !== legend) : [...state.hidden, legend];
            sample(false);
            return;
        }
        const p = pointer(e), hit = pick3(model, camera, p.nx, p.ny);
        if (!hit)
            return;
        state.selection3d = hit.object;
        changed('Selection');
        rebuild();
        const node = flatten3(spec.three!.nodes).find(n => n.id === hit.object)!;
        formula.innerHTML = node.label ? inlineMathSVG(node.label, 18, spec.theme === 'dark' ? '#e3e8f0' : '#172236', 500) : '';
        inspector.open = true;
        updateInspector(hit);
        emit('wolfviz:selection', hit);
    });
    plot.addEventListener('pointercancel', () => down = null);
    plot.addEventListener('pointerleave', () => tip.hidden = true);
    plot.addEventListener('keydown', e => {
        if(e.target===plot&&['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key)){
            e.preventDefault();
            const c=clone(state.camera3d!),target=new T.Vector3(...c.target),position=new T.Vector3(...c.position).sub(target),q=new T.Quaternion().setFromUnitVectors(camera.up,new T.Vector3(0,1,0)),spherical=new T.Spherical().setFromVector3(position.applyQuaternion(q));
            spherical.theta+=(e.key==='ArrowLeft'?-1:e.key==='ArrowRight'?1:0)*Math.PI/24;
            spherical.phi=T.MathUtils.clamp(spherical.phi+(e.key==='ArrowUp'?-1:e.key==='ArrowDown'?1:0)*Math.PI/24,.02,Math.PI-.02);
            c.position=new T.Vector3().setFromSpherical(spherical).applyQuaternion(q.invert()).add(target).toArray() as [number,number,number];
            state.camera3d=c;camera=camera3(c,v.width/v.height);orbitSetup();changed('Camera');rebuild();
        }
        if (['+', '=', '-', 'Home'].includes(e.key))
            e.preventDefault();
        if (e.key === '+' || e.key === '=')
            zoom(.8);
        if (e.key === '-')
            zoom(1.25);
        if (e.key === 'Home')
            resetView();
        const legend = (e.target as Element).closest('[data-layer-legend]')?.getAttribute('data-layer-legend');
        if (legend && (e.key === 'Enter' || e.key === ' ')) {
            e.preventDefault();
            state.hidden = state.hidden.includes(legend) ? state.hidden.filter(id => id !== legend) : [...state.hidden, legend];
            sample(false);
        }
    });
    view.ontoggle = () => {
        if (view.open) {
            exports.open = false;
            syncCameraFields();
        }
    };
    exports.ontoggle = () => {
        if (exports.open)
            view.open = false;
    };
    shell.addEventListener('pointerdown', e => {
        if (!view.contains(e.target as Node))
            view.open = false;
        if (!exports.contains(e.target as Node))
            exports.open = false;
    });
    shell.addEventListener('keydown', e => {
        if (e.key === 'Escape') {
            view.open = false;
            exports.open = false;
            boundsDirty = false;
            syncCameraFields();
        }
    });
    const observer = typeof IntersectionObserver === 'undefined' ? undefined : new IntersectionObserver(entries => {
        for (const entry of entries) {
            visible = entry.isIntersecting;
            if (!visible)
                suspend();
            else if (!renderer) {
                suspended = false;
                ensureGPU();
                queueDraw();
            }
        }
    }, { rootMargin: '80px' });
    observer?.observe(host);
    orbitSetup();
    syncCameraFields();
    evaluate(spec.quality === 'preview');
    return { state, snapshot, zoom, resetView, report, setParameter, setMode: (_mode: Mode) => { }, undo: () => ui!.undo(), redo: () => ui!.redo(), cameraPopup, setCamera, setBounds, setLights, setPlanes, setField, prepareExport: fresh, renderVector: vectorSVG, renderRaster: rasterSVG,
        setState: (patch: Partial<ViewState>, notify = false) => {
            validateView(spec, { ...state, ...patch });
            const numeric = JSON.stringify(state.parameters) !== JSON.stringify(patch.parameters ?? state.parameters) || JSON.stringify(state.hidden) !== JSON.stringify(patch.hidden ?? state.hidden) || JSON.stringify(state.fields3d) !== JSON.stringify(patch.fields3d ?? state.fields3d);
            Object.assign(state, clone(patch));
            camera = camera3(state.camera3d!, v.width / v.height);
            orbitSetup();
            syncControls();
            stateSilent = !notify;
            changed('View', notify);
            stateSilent = false;
            if (numeric || !data)
                evaluate(false);
            else
                rebuild();
        },
        destroy: () => {
            destroyed = true;
            serial++;
            jobs.destroy();
            ui?.destroy();
            clearTimeout(refine);
            clearTimeout(settle);
            cancelAnimationFrame(frame);
            cancelAnimationFrame(clipFrame);
            orbit.dispose();
            observer?.disconnect();
            releaseContext(host);
            if (renderer) {
                renderer.dispose();
                renderer.forceContextLoss();
            }
            if (model)
                disposeScene3(model);
            host.remove();
        } };
}
