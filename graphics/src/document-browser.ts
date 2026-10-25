import {exportManifest} from './export-manifest';
import {accessibleStatus,accessibilityCSS} from './accessibility';
import {algebraCSS} from './algebra-ui';
import {complexCSS} from './complex-ui';
import { DEFAULT_LIGHTS } from './three-model';
import { interactionUI, interactionCSS } from './interaction-ui';
import { viewValue, boundedValue } from './interaction';
import { probeValues } from './interaction-render';
/** One compact document toolbar, isolated interactive panels, shared guides. */
import type { mountFigure } from './browser';
import type { Spec, ViewState } from './engine';
import { validRange } from './engine';
import { DocumentSpec, validateDocument, initialDocumentState, changeDocumentView, resetDocumentView, linkedPanels, setDocumentParameter, documentSnapshot, renderDocument, documentDecorations, legendEntries, panelOptions } from './document';
import { mathLabel } from './math';
import { numberLabel } from './render';
function element<K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', label = '') { const e = document.createElement(tag); e.className = cls; e.textContent = label; return e; }
function download(content: BlobPart, name: string, type: string) { const url = URL.createObjectURL(new Blob([content], { type })), a = element('a'); a.href = url; a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(url), 2000); }
const clone = <T>(value: T): T => JSON.parse(JSON.stringify(value));
export function mountDocument(host: HTMLElement, input: DocumentSpec, mountLeaf: typeof mountFigure, baseStyle: string) {
    validateDocument(input);
    const spec = clone(input), state = initialDocumentState(spec);
    host.dataset.wolfvizHost = 'document';
    const root = host.attachShadow({ mode: 'open' }), css = element('style');
    css.textContent = baseStyle + complexCSS + algebraCSS + interactionCSS+' .range-grid[hidden],.equal-scale[hidden],.range-error[hidden],.range-actions[hidden]{display:none!important}' + `
    .wolfviz{overflow:visible;max-width:${Math.min(1600, spec.width)}px}.document-canvas{position:relative;width:100%;aspect-ratio:${spec.width}/${spec.height};background:white}
    .document-backdrop{position:absolute;inset:0}.document-backdrop>svg{display:block;width:100%;height:100%}.document-backdrop [data-legend-key]{cursor:pointer}
    .document-panel{position:absolute;min-width:0;outline-offset:1px}.document-panel[data-active=true]{outline:1px solid #b8cae5}.document-panel[data-inset=true]{border:1px solid #aab8ca;box-shadow:0 2px 8px #17223618}
    .panel-picker{max-width:160px;min-width:85px;border:1px solid #d5deea;border-radius:6px;padding:6px;color:#273d58;background:white;font-size:12px}
    .binding-scope{font-size:10px;color:#62758b;overflow:hidden;text-overflow:ellipsis;max-width:110px}.control-name{display:flex;align-items:center;flex-direction:column}.document-controls:empty{display:none}.dark .panel-picker{background:#202e42;color:#e3e8f0;border-color:#3b4d65}
    .range-grid[hidden],.range-actions[hidden],.equal-scale[hidden],.range-error[hidden]{display:none}.camera-popup select{width:100%;padding:5px;margin:4px 0 8px}.camera-popup label{font-size:11px}.camera-popup .range-actions{display:flex;flex-wrap:wrap}
    @media(max-width:600px){.panel-picker{max-width:100px}.document-canvas{min-width:640px}.document-scroll{overflow-x:auto}.document-controls{padding:4px 12px}}
    `;
    css.textContent+=accessibilityCSS;
    root.append(css);
    const shell = element('section', 'wolfviz ' + (spec.theme === 'dark' ? 'dark' : ''));
    root.append(shell);
    const bar = element('div', 'bar'), brand = element('span', 'brand', 'WolfViz'), badge = element('span', 'badge', 'LOCAL · NO KERNEL'), picker = element('select', 'panel-picker');
    picker.setAttribute('aria-label', 'Active panel');
    for (const p of spec.panels) {
        const option = element('option', '', p.name);
        option.value = p.id;
        picker.append(option);
    }
    bar.append(brand, badge, picker);
    shell.append(bar);
    const scroll = element('div', 'document-scroll'), canvas = element('div', 'document-canvas'), backdrop = element('div', 'document-backdrop');
    canvas.append(backdrop);
    scroll.append(canvas);
    shell.append(scroll);
    const controls = element('div', 'controls document-controls'), footer = element('div', 'footer'), status = element('span'), hint = element('span', 'hint', 'Scroll to zoom · drag a panel to pan');
    const inspector = element('details', 'document-inspector'), summary = element('summary', '', 'Panels, bindings & source'), pre = element('pre');
    inspector.append(summary, pre);
    accessibleStatus(status);
    footer.append(status, hint);
    shell.append(controls, footer, inspector);
    const handles = new Map<string, ReturnType<typeof mountFigure>>(), wrappers = new Map<string, HTMLElement>();
    const panelErrors = new Map<string, string>();
    let ui: ReturnType<typeof interactionUI<typeof state>> | undefined;
    let destroyed = false, rangesDirty = false, guideFrame = 0;
    function emit(type: string, detail: unknown = {}) { host.dispatchEvent(new CustomEvent(type, { bubbles: true, detail: { revision: state.revision, ...detail as object } })); }
    function button(label: string, action: () => void, parent: HTMLElement = bar, aria = label) { const b = element('button', '', label); b.type = 'button'; b.setAttribute('aria-label', aria); b.onclick = action; parent.append(b); return b; }
    function updateDecorations() {
        if (destroyed)
            return;
        backdrop.innerHTML = documentDecorations(spec, state);
        backdrop.querySelectorAll<SVGGElement>('[data-legend-key]').forEach(g => {
            function toggle() {
                const entry = legendEntries(spec).find(e => e.id === g.dataset.legendKey)!;
                const hidden = entry.targets.every(t => state.panels[t.panel].hidden.includes(t.layer));
                for (const t of entry.targets) {
                    const v = state.panels[t.panel];
                    v.hidden = hidden ? v.hidden.filter(id => id !== t.layer) : [...new Set([...v.hidden, t.layer])];
                }
                state.revision++;
                syncChildren(new Set(entry.targets.map(t => t.panel)));
                updateDecorations();
                emit('wolfviz:legend', { legend: entry.id, hidden: !hidden });
            }
            g.onclick = toggle;
            g.onkeydown = e => {
                if (e.key === 'Enter' || e.key === ' ') {
                    e.preventDefault();
                    toggle();
                }
            };
        });
        const reports = [...handles].filter(([id]) => !panelErrors.has(id)).map(([id, h]) => ({ id, ...h.report() }));
        const evaluations = reports.reduce((n, r) => n + r.evaluations.reduce((a, b) => a + b, 0), 0), unresolved = reports.reduce((n, r) => n + r.unresolved_intervals.reduce((a, b) => a + b.length, 0), 0);
        status.textContent = `${spec.panels.length} panels · float64 · ${evaluations} evaluations · ${unresolved} unresolved intervals${panelErrors.size ? ' · ' + panelErrors.size + ' panel errors' : ''}`;
        ui?.update();
        pre.textContent = JSON.stringify({ active: state.active, links: spec.links, bindings: spec.bindings.map(b => ({ ...b, value: state.panels[b.targets[0].panel].parameters[b.targets[0].input] })), panels: spec.panels.map(p => ({ id: p.id, name: p.name, view: state.panels[p.id], report: reports.find(r => r.id === p.id), error: panelErrors.get(p.id) })) }, null, 2);
    }
    function scheduleGuides() { cancelAnimationFrame(guideFrame); guideFrame = requestAnimationFrame(updateDecorations); }
    function activate(id: string) {
        state.active = id;
        picker.value = id;
        rangesDirty = false;
        wrappers.forEach((e, key) => e.dataset.active = String(key === id));
        syncRanges();
        ui?.changed('Active panel', false);
        emit('wolfviz:panel', { panel: id });
    }
    picker.onchange = () => activate(picker.value);
    function syncChildren(ids?: Set<string>) {
        for (const [id, handle] of handles)
            if (!ids || ids.has(id))
                handle.setState(clone(state.panels[id]));
        scheduleGuides();
        ui?.changed('Document');
        syncControls();
    }
    function panelChanged(id: string, next: ViewState) {
        const old = state.panels[id], parametersChanged = JSON.stringify(state.panels[id].parameters) !== JSON.stringify(next.parameters), patch: Partial<ViewState> = {};
        if (JSON.stringify(old.domain) !== JSON.stringify(next.domain))
            patch.domain = next.domain;
        if (JSON.stringify(old.yrange) !== JSON.stringify(next.yrange))
            patch.yrange = next.yrange;
        if (old.aspect !== next.aspect)
            patch.aspect = next.aspect;
        if (JSON.stringify(old.interaction) !== JSON.stringify(next.interaction))
            patch.interaction = next.interaction;
        for (const b of spec.bindings) {
            const t = b.targets.find(t => t.panel === id);
            if (t && next.parameters[t.input] !== old.parameters[t.input])
                setDocumentParameter(spec, state, b.id, next.parameters[t.input]);
        }
        for(const key of ['algebra','complex','camera3d','bounds3d','selection3d','lights3d','planes3d','fields3d'] as const)if(JSON.stringify(old[key])!==JSON.stringify(next[key]))(patch as any)[key]=next[key];
        if (JSON.stringify(old.hidden) !== JSON.stringify(next.hidden))
            patch.hidden = next.hidden;
        changeDocumentView(spec, state, id, patch);
        // Apply links without triggering callbacks back into the source panel.
        const affected = new Set([...(patch.domain ? linkedPanels(spec, id, 'x') : []), ...(patch.yrange !== undefined ? linkedPanels(spec, id, 'y') : [])]);
        if (patch.interaction || parametersChanged)
            spec.panels.forEach(p => affected.add(p.id));
        affected.delete(id);
        syncChildren(affected);
        scheduleGuides();
        ui?.changed('Panel interaction');
        syncControls();
        emit('wolfviz:view', { panel: id, view: clone(state.panels[id]) });
    }
    function snapshot() { return { ...documentSnapshot(spec, state), ...(ui ? { interaction_history: ui.snapshot() } : {}) }; }
    function resetView() {
        resetDocumentView(spec, state, state.active);
        rangesDirty = false;
        syncChildren();
    }
    button('−', () => handles.get(state.active)!.zoom(1.25), bar, 'Zoom out');
    button('+', () => handles.get(state.active)!.zoom(.8), bar, 'Zoom in');
    button('↺', resetView, bar, 'Reset view');
    const view = element('details', 'menu view-menu'), viewSummary = element('summary', '', 'View'), popup = element('div', 'popup'), rangeGrid = element('div', 'range-grid'), fields: HTMLInputElement[] = [];
    view.append(viewSummary, popup);
    bar.append(view);
    for (const name of ['x minimum', 'x maximum', 'y minimum', 'y maximum']) {
        const label = element('label', '', name.replace('minimum', 'min').replace('maximum', 'max')), input = element('input');
        input.type = 'number';
        input.step = 'any';
        input.setAttribute('aria-label', name);
        input.oninput = () => { rangesDirty = true; error.textContent = ''; input.removeAttribute('aria-invalid'); };
        label.append(input);
        rangeGrid.append(label);
        fields.push(input);
    }
    const equalLabel = element('label', 'equal-scale'), equal = element('input');
    equal.type = 'checkbox';
    equal.setAttribute('aria-label', 'Equal scale');
    equalLabel.append(equal, document.createTextNode(' Equal scale'));
    const error = element('div', 'range-error'), actions = element('div', 'range-actions');
    error.setAttribute('role', 'alert');
    popup.append(rangeGrid, equalLabel, error, actions);
    function syncRanges() {
        const handle = handles.get(state.active);
        if (!handle || rangesDirty)
            return;
        const lab='complexPopup' in handle?handle.complexPopup:undefined,labControls='complexControls' in handle?handle.complexControls:undefined;
        const oldLab=popup.querySelector('.complex-options');if(oldLab&&oldLab!==lab)oldLab.remove();if(lab&&lab.parentElement!==popup)popup.append(lab);
        const oldControls=controls.querySelector('.complex-scrub');if(oldControls&&oldControls!==labControls)oldControls.remove();if(labControls&&labControls.parentElement!==controls)controls.append(labControls);
        const extra='cameraPopup' in handle?handle.cameraPopup:undefined;
        const diagram=!!spec.panels.find(p=>p.id===state.active)!.figure.algebra;rangeGrid.hidden=!!extra||diagram;equalLabel.hidden=!!extra||diagram;error.hidden=!!extra||diagram;actions.hidden=!!extra||diagram;
        if(extra){const old=popup.querySelector('.view-popup-3d');if(old&&old!==extra)old.remove();if(extra.parentElement!==popup)popup.append(extra);return;}popup.querySelector('.view-popup-3d')?.remove();
        const current = handle.snapshot(), values = [...current.domain, ...current.yrange!];
        fields.forEach((f, i) => { f.value = String(values[i]); f.removeAttribute('aria-invalid'); });
        equal.checked = current.aspect === 'equal';
        equal.disabled = linkedPanels(spec, state.active, 'x').length > 1 || linkedPanels(spec, state.active, 'y').length > 1;
        equalLabel.title = equal.disabled ? 'Shared axes use independent axis scales.' : '';
    }
    function applyRanges() {
        const values = fields.map(f => f.valueAsNumber), x: [
            number,
            number
        ] = [values[0], values[1]], y: [
            number,
            number
        ] = [values[2], values[3]];
        if (!validRange(x) || !validRange(y)) {
            error.textContent = 'Enter finite bounds with min < max.';
            fields.forEach(f => f.setAttribute('aria-invalid', 'true'));
            return;
        }
        changeDocumentView(spec, state, state.active, { domain: x, yrange: y, aspect: equal.checked ? 'equal' : 'auto' });
        rangesDirty = false;
        syncChildren();
        view.open = false;
    }
    button('Apply', applyRanges, actions, 'Apply ranges');
    button('Fit y', () => { changeDocumentView(spec, state, state.active, { yrange: null }); rangesDirty = false; syncChildren(); view.open = false; }, actions);
    equal.onchange = () => {
        if (!rangesDirty) {
            changeDocumentView(spec, state, state.active, { aspect: equal.checked ? 'equal' : 'auto' });
            syncChildren(new Set([state.active]));
        }
    };
    popup.addEventListener('wolfviz:camera-apply', () => { view.open = false; });
    popup.onkeydown = e => {
        if (e.key === 'Enter' && !(e.target as Element).closest('.complex-options') && !spec.panels.find(p => p.id === state.active)!.figure.three) {
            e.preventDefault();
            applyRanges();
        }
    };
    const exports = element('details', 'menu export-menu'), exportSummary = element('summary', '', 'Export'), exportPopup = element('div', 'popup export-options');
    exports.append(exportSummary, exportPopup);
    bar.append(exports);
    function exportButton(name: string, action: () => void|Promise<void>) {
        button(name, () => { Promise.resolve().then(action).then(()=>exports.open=false).catch(e=>{status.textContent=String(e);emit('wolfviz:error',{message:String(e)});}); },exportPopup);
    }
    async function viewSVG(){
        const key=JSON.stringify(capture());
        await Promise.all([...handles.values()].map(h=>'prepareExport' in h?h.prepareExport():undefined));
        if(key!==JSON.stringify(capture()))throw Error('View changed while exporting; export the settled view again.');
        const overrides:Record<string,{svg:string;metadata:Record<string,unknown>;rasterized:string[]}>={};
        for(const [id,h] of handles){if(!('renderRaster' in h))continue;let svg:string;try{svg=h.renderRaster();}catch{svg=h.renderVector();}const doc=new DOMParser().parseFromString(svg,'image/svg+xml'),metadata=JSON.parse(doc.querySelector('metadata')!.textContent!);overrides[id]={svg,metadata,rasterized:metadata.rasterized_layers??[]};}
        return renderDocument(spec,state,false,overrides).svg;
    }
    if(spec.panels.some(p=>p.figure.three||p.figure.complex_analysis))exportButton('Raster SVG',async()=>download(await viewSVG(),'wolfsymb-document-view.svg','image/svg+xml'));
    exportButton('SVG', () => download(renderDocument(spec, state).svg, 'wolfsymb-document.svg', 'image/svg+xml'));
    exportButton('Manifest',()=>download(JSON.stringify(exportManifest(snapshot(),renderDocument(spec,state).svg,['wolfsymb-document.json','wolfsymb-document.svg']),null,2),'wolfsymb-manifest.json','application/json'));
    exportButton('JSON', () => download(JSON.stringify(snapshot(), null, 2), 'wolfsymb-document.json', 'application/json'));
    exportButton('HTML', () => {
        const html = document.documentElement.cloneNode(true) as HTMLElement, payload = html.querySelector('script[data-wolfviz]');
        if (!payload)
            throw Error('Save an offline figure document before exporting HTML.');
        payload.textContent = JSON.stringify(snapshot()).replace(/</g, '\\u003c').replace(/>/g, '\\u003e').replace(/&/g, '\\u0026');
        html.querySelectorAll('[data-wolfviz-host]').forEach(e => e.remove());
        download('<!doctype html>' + html.outerHTML, 'wolfsymb-document.html', 'text/html');
    });
    exportButton('PNG', async () => {
        const svg = spec.panels.some(p=>p.figure.three||p.figure.complex_analysis)?await viewSVG():renderDocument(spec, state).svg, image = new Image(), url = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' }));
        image.onload = () => {
            const canvas = element('canvas'), scale = Math.min(2, Math.sqrt(16e6 / (spec.width * spec.height)));
            canvas.width = Math.round(spec.width * scale);
            canvas.height = Math.round(spec.height * scale);
            canvas.getContext('2d')!.drawImage(image, 0, 0, canvas.width, canvas.height);
            canvas.toBlob(blob => {
                if (blob)
                    download(blob, 'wolfsymb-document.png', 'image/png');
            }, 'image/png');
            URL.revokeObjectURL(url);
        };
        image.onerror = () => { URL.revokeObjectURL(url); status.textContent = 'PNG export failed; SVG remains available.'; };
        image.src = url;
    });
    view.ontoggle = () => {
        if (view.open) {
            exports.open = false;
            syncRanges();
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
            rangesDirty = false;
            error.textContent = '';
            syncRanges();
        }
    });
    for (const binding of spec.bindings.filter(b => !b.fixed)) {
        const row = element('label', 'control'), name = element('span', 'control-name'), scope = element('span', 'binding-scope'), math = element('span'), slider = binding.choices ? element('select') : element('input'), value = element('output', '', numberLabel(binding.value));
        const ambiguous = spec.bindings.filter(b => b.name === binding.name).length > 1;
        const panels = [...new Set(binding.targets.map(t => t.panel))].map(id => spec.panels.find(p => p.id === id)!.name);
        const accessible = ambiguous ? panels.join(', ') + ': ' + binding.name : binding.name;
        math.innerHTML = '<svg xmlns="http://www.w3.org/2000/svg" width="105" height="32">' + mathLabel(binding.latex, 50, 16, 19, 'middle', spec.theme === 'dark' ? '#e3e8f0' : '#172236', 100) + '</svg>';
        if (ambiguous) {
            scope.textContent = panels.join(', ');
            name.append(scope);
        }
        name.append(math);
        if (binding.choices) {
            for (const c of binding.choices) {
                const o = element('option', '', c.label);
                o.value = String(c.value);
                slider.append(o);
            }
        }
        else
            (slider as HTMLInputElement).type = 'range';
        (slider as HTMLInputElement).min = String(binding.min);
        (slider as HTMLInputElement).max = String(binding.max);
        (slider as HTMLInputElement).step = binding.step === null ? 'any' : String(binding.step);
        slider.value = String(binding.value);
        slider.setAttribute('aria-label', accessible);
        slider.dataset.bindingId = binding.id;
        slider.oninput = () => { const current = Number(slider.value); setDocumentParameter(spec, state, binding.id, current); value.textContent = numberLabel(current); syncChildren(new Set(binding.targets.map(t => t.panel))); emit('wolfviz:parameter', { binding: binding.id, value: current }); };
        slider.onchange = () => syncChildren(new Set(binding.targets.map(t => t.panel)));
        row.append(name, slider, value);
        controls.append(row);
    }
    function syncControls() { for (const b of spec.bindings) {
        const input = controls.querySelector<HTMLInputElement>('[data-binding-id="' + CSS.escape(b.id) + '"]');
        if (input) {
            const n = state.panels[b.targets[0].panel].parameters[b.targets[0].input];
            input.value = String(n);
            const out = input.parentElement?.querySelector('output');
            if (out)
                out.textContent = numberLabel(n);
        }
    } }
    for (const panel of spec.panels) {
        const wrapper = element('div', 'document-panel'), [x, y, w, h] = panel.rect;
        wrapper.dataset.panelId = panel.id;
        wrapper.dataset.inset = String(!!panel.inset);
        wrapper.style.left = x / spec.width * 100 + '%';
        wrapper.style.top = y / spec.height * 100 + '%';
        wrapper.style.width = w / spec.width * 100 + '%';
        wrapper.style.height = h / spec.height * 100 + '%';
        canvas.append(wrapper);
        wrappers.set(panel.id, wrapper);
        const handle = mountLeaf(wrapper, panel.figure, { embedded: true, viewport: [w, h], renderOptions: panelOptions(spec, panel), onActivate: () => activate(panel.id), onState: next => panelChanged(panel.id, next), onRendered: () => {
                panelErrors.delete(panel.id);
                if (panel.id === state.active)
                    syncRanges();
                scheduleGuides();
                emit('wolfviz:rendered', { panel: panel.id });
            }, onError: message => { panelErrors.set(panel.id, message); scheduleGuides(); emit('wolfviz:error', { panel: panel.id, message }); } });
        handles.set(panel.id, handle);
        handle.setState(clone(state.panels[panel.id]));
    }
    function capture() { return { ...clone(state), revision: 0, panels: Object.fromEntries(Object.entries(state.panels).map(([id, v]) => [id, viewValue(v)])) }; }
    ui = interactionUI(bar, shell, { capture, saved: spec.interaction_history, restore: v => { Object.assign(state, clone(v)); for(const p of spec.panels)if(p.figure.three)state.panels[p.id].lights3d??=clone(p.figure.three.lights??DEFAULT_LIGHTS); syncChildren(); activate(v.active); }, mode: m => handles.forEach(h => h.setMode(m)), clear: () => { for (const v of Object.values(state.panels))
            v.interaction = { selection: null, probes: [] }; syncChildren(); }, probes: () => spec.panels.flatMap(p => state.panels[p.id].interaction!.probes.map(probe => ({ panel: p.name, id: probe.id, ...probeValues(p.figure, state.panels[p.id], probe.x, probe.y) }))), animation: () => { const p = spec.panels.find(p => p.id === state.active)!, a = p.figure.interaction?.animation, b = a && spec.bindings.find(b => b.targets.some(t => t.panel === p.id && t.input === a.input)); return a && b ? { id: b.id, name: b.name, min: b.min, max: b.max, value: state.panels[b.targets[0].panel].parameters[b.targets[0].input], seconds: a.seconds, loop: a.loop } : undefined; }, parameter: (id, n) => { const b = spec.bindings.find(b => b.id === id)!; setDocumentParameter(spec, state, id, boundedValue(b, n)); syncChildren(); }, busy: () => [...handles.values()].some(h => h.report().jobs.pending) });
    activate(state.active);
    updateDecorations();
    return { state, snapshot, setParameter: (id: string, value: number) => { setDocumentParameter(spec, state, id, value); syncChildren(); }, setView: (id: string, patch: Partial<ViewState>) => { changeDocumentView(spec, state, id, patch); syncChildren(); }, destroy: () => { destroyed = true; ui?.destroy(); cancelAnimationFrame(guideFrame); handles.forEach(h => h.destroy()); host.remove(); } };
}
