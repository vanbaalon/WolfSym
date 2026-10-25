import {exportManifest} from './export-manifest';
import {accessibleStatus,accessibilityCSS} from './accessibility';
import {algebraUI,algebraCSS} from './algebra-ui';
import {defaultRiemann} from './complex-model';
import {mountRiemann} from './riemann-browser';
import {pathRange} from './complex-analysis';
import {complexUI,complexCSS} from './complex-ui';
import {mountThree} from './three-browser';
import { RenderJobs } from './render-jobs';
import { interactionUI, interactionCSS, type Mode } from './interaction-ui';
import { viewValue, boundedValue, validateView } from './interaction';
import { interactionOverlay, probeValues } from './interaction-render';
import { fraction, fromFraction, zoomRange, panRange, scaleRange } from './scales';
import { sampleValue, component } from './scientific';
import { SegmentIndex, overlaps, type Box } from './label-layout';
import { findNode, flattenScene } from './scene';
import { Spec, ViewState, validate, initialState, validRange, evaluate } from './engine';
import { render, plotMargin, colors, numberLabel, type RenderOptions } from './render';
import { mathLabel, inlineMathSVG } from './math';
import { type DocumentSpec } from './document';
import { mountDocument } from './document-browser';
export const style = `
*{box-sizing:border-box}body{margin:0;background:#edf1f5;color:#172236;font:14px system-ui,sans-serif}.wolfviz{font:14px system-ui,sans-serif;max-width:1100px;margin:24px auto;border:1px solid #d7dfe9;border-radius:12px;background:white;overflow:hidden;box-shadow:0 8px 35px #1e38500b}.bar{display:flex;gap:8px;align-items:center;padding:13px 18px;border-bottom:1px solid #e8edf3;flex-wrap:wrap}.brand{font-weight:650;letter-spacing:.03em;margin-right:auto}.badge{font-size:11px;letter-spacing:.08em;color:#62758b}button{background:#fff;border:1px solid #d5deea;border-radius:6px;padding:6px 11px;color:#273d58;cursor:pointer}button:hover{background:#edf3fc}button:focus-visible,input:focus-visible,.plot:focus-visible{outline:3px solid #3067c9;outline-offset:2px}.plot{touch-action:none;cursor:crosshair;position:relative}.plot>svg{display:block;width:100%;height:auto;font:13px Georgia,serif}.controls{padding:6px 20px}.control{display:grid;grid-template-columns:110px 1fr 72px;align-items:center;gap:14px;padding:10px 0}.control svg{max-width:105px;max-height:32px}input[type=range]{width:100%;accent-color:#3067c9}output{font-variant-numeric:tabular-nums;text-align:right}.legend:empty,.controls:empty{display:none}.legend{display:flex;gap:10px;padding:12px 18px;flex-wrap:wrap}.legend button{border:none;display:flex;align-items:center;gap:8px}.legend>button>span>svg{max-width:300px}.swatch{width:18px;height:3px}.footer{border-top:1px solid #e8edf3;padding:12px 18px;color:#64758a;font-size:12px;display:flex;gap:14px;flex-wrap:wrap}.hint{margin-left:auto}details{padding:0 18px 14px;color:#465d76}summary{cursor:pointer;font-size:12px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px;max-height:270px;overflow:auto}.tooltip{position:absolute;background:#172236;color:white;padding:7px 10px;border-radius:5px;pointer-events:none;max-width:300px;font:12px system-ui;white-space:normal;z-index:2}.tooltip-formula svg{display:block;max-width:100%;height:auto}.tooltip-values{white-space:nowrap;margin-top:4px;font-variant-numeric:tabular-nums}.tooltip-note{font-size:11px;opacity:.8;margin-top:3px}.dark{background:#151e2c;color:#e3e8f0}.dark button{background:#202e42;color:#e3e8f0;border-color:#3b4d65}.dark .bar,.dark .footer{border-color:#344256}.dark details{color:#c9d5e4}@media(max-width:600px){.wolfviz{margin:0;border-radius:0}.bar{padding:8px}.control{grid-template-columns:70px 1fr 50px}.hint{display:none}}

.menu{position:relative;padding:0;color:inherit}.menu>summary{list-style:none;border:1px solid #d5deea;border-radius:6px;padding:6px 11px;font-size:12px;line-height:17px;background:#fff}.menu>summary::-webkit-details-marker{display:none}.menu>summary:after{content:'⌄';margin-left:6px;color:#6d7f94}.menu>summary:focus-visible{outline:3px solid #3067c9}.popup{position:absolute;right:0;top:36px;width:274px;padding:14px;background:white;border:1px solid #d5deea;border-radius:8px;box-shadow:0 8px 28px #1b304129;z-index:5;color:#172236}.range-grid{display:grid;grid-template-columns:1fr 1fr;gap:10px}.range-grid label{font-size:11px;color:#64758a}.range-grid input{display:block;width:100%;margin-top:4px;border:1px solid #cbd6e3;border-radius:4px;padding:7px;font:12px system-ui;color:#172236}.range-grid input[aria-invalid=true]{border-color:#b94d31}.equal-scale{display:flex;align-items:center;gap:5px;font-size:12px;margin-top:12px}.range-actions{display:flex;gap:8px;margin-top:10px}.range-error{font-size:11px;color:#a63d27;margin-top:6px}.export-options{width:128px;padding:6px;display:grid;gap:3px}.export-options button{border:0;text-align:left}.dark .popup,.dark .menu>summary{background:#202e42;color:#e3e8f0;border-color:#3b4d65}.dark .range-grid input{background:#151e2c;color:#e3e8f0;border-color:#3b4d65}.dark .range-grid label{color:#bac8d9}@media(max-width:430px){.bar{gap:5px}.badge{display:none}.popup{width:245px}.export-options{width:110px}.bar button,.menu>summary{padding:6px 8px}}

`;
let instance = 0;
function element<K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', label = '') { const e = document.createElement(tag); e.className = cls; e.textContent = label; return e; }
function download(content: BlobPart, name: string, type: string) { const url = URL.createObjectURL(new Blob([content], { type })), a = document.createElement('a'); a.href = url; a.download = name; a.click(); setTimeout(() => URL.revokeObjectURL(url), 2000); }
export type MountOptions = {
    embedded?: boolean;
    viewport?: [
        number,
        number
    ];
    renderOptions?: RenderOptions;
    onActivate?: () => void;
    onState?: (state: ViewState) => void;
    onRendered?: () => void;
    onError?: (message: string) => void;
};
export function mountFigure(host: HTMLElement, spec: Spec, options: MountOptions = {}) {
    if(spec.three)return mountThree(host,spec,options,style);
    validate(spec);
    spec = JSON.parse(JSON.stringify(spec));
    const originalSize = [spec.width, spec.height], margin = plotMargin(spec, options.renderOptions);
    if (options.viewport)
        [spec.width, spec.height] = options.viewport;
    // Each host is isolated, including SVG clip IDs and styles.
    host.dataset.wolfvizHost = String(++instance);
    const root = host.attachShadow({ mode: 'open' }), css = element('style');
    css.textContent = accessibilityCSS + style + complexCSS + algebraCSS + interactionCSS;
    if (options.embedded)
        css.textContent += '\n.wolfviz{margin:0;border:0;border-radius:0;box-shadow:none;max-width:none}.bar,.controls,.legend,.footer,.inspector{display:none}.plot{outline-offset:-3px}';
    root.append(css);
    const shell = element('section', 'wolfviz ' + (spec.theme === 'dark' ? 'dark' : ''));
    root.append(shell);
    const state = initialState(spec), bar = element('div', 'bar'), brand = element('span', 'brand', 'WolfViz'), badge = element('span', 'badge', 'LOCAL · NO KERNEL');
    bar.append(brand, badge);
    shell.append(bar);
    const plot = element('div', 'plot');
    plot.tabIndex = 0;
    plot.setAttribute('aria-label', 'Interactive plot. Arrow keys pan; plus and minus zoom; Home resets.');
    const controls = element('div', 'controls'), legend = element('div', 'legend'), footer = element('div', 'footer'), status = element('span'), hint = element('span', 'hint', 'Scroll to zoom · drag to pan · click to inspect');
    const details = element('details', 'inspector'), summary = element('summary', '', spec.layers.length || spec.plots?.length ? 'Sampling & source' : 'Scene & objects'), inspector = element('pre');
    details.append(summary, inspector);
    shell.append(plot, controls, legend, footer, details);
    accessibleStatus(status);
    footer.append(status, hint);
    let result: ReturnType<typeof render>, frame = 0, refineTimer = 0;
    let rangesDirty = false;
    let tooltipIndex: SegmentIndex | undefined;
    const id = instance;
    function emit(type: string, detail: unknown) { host.dispatchEvent(new CustomEvent(type, { detail: { figure: id, revision: state.revision, ...(detail as object) }, bubbles: true })); }
    const jobs = new RenderJobs({ ...spec, width: originalSize[0], height: originalSize[1] }, {...options.renderOptions,liveRiemann:true}, [spec.width, spec.height]);
    let riemannPane:ReturnType<typeof mountRiemann>|undefined,riemannHost:HTMLElement|undefined;
    let renderedRevision = -1;
    let destroyed = false, mode: Mode = 'pan', ui: ReturnType<typeof interactionUI<ViewState>> | undefined;
    function refreshMarks() { if (!result)
        return; const focused = root.activeElement as Element | null, attr = focused?.hasAttribute('data-locator-id') ? 'data-locator-id' : focused?.hasAttribute('data-probe-id') ? 'data-probe-id' : null, id = attr && focused?.getAttribute(attr); plot.querySelector('[data-interaction-overlay]')?.remove(); const svg = plot.querySelector('svg'); svg?.insertAdjacentHTML('beforeend', interactionOverlay(spec, state, result, options.renderOptions)); if (attr && id)
        (plot.querySelector('[' + attr + '="' + CSS.escape(id) + '"]') as SVGElement)?.focus({ preventScroll: true }); ui?.update(); }
    function applyResult(next: ReturnType<typeof render>, preview: boolean) {
        result = next;
        renderedRevision = state.revision;
        plot.setAttribute('aria-busy', 'false');
        const focusId = (root.activeElement as Element | null)?.getAttribute('data-locator-id');
        const previous=plot.querySelector(':scope > svg');
        if(previous)previous.remove();
        plot.insertAdjacentHTML('afterbegin',result.svg);
        if(result.riemann&&state.complex?.riemann?.enabled){
            result.riemann.state.camera3d=JSON.parse(JSON.stringify(state.complex.riemann.camera));
            if(!riemannHost){riemannHost=element('div','riemann-pane');plot.append(riemannHost);}
            Object.assign(riemannHost.style,{left:margin.left/spec.width*100+'%',top:margin.top/spec.height*100+'%',width:(spec.width-margin.left-margin.right)/spec.width*100+'%',height:(spec.height-margin.top-margin.bottom)/spec.height*100+'%'});
            if(!riemannPane)riemannPane=mountRiemann(riemannHost,result.riemann,(camera,commit)=>{state.complex!.riemann!.camera=camera;if(commit)schedule(false,'3D camera');},()=>options.onActivate?.());else riemannPane.update(result.riemann);
        }else{riemannPane?.destroy();riemannPane=undefined;riemannHost=undefined;}
        tooltip.hidden = true;
        tooltipIndex = undefined;
        state.domain = [...result.domain];
        if (state.yrange)
            state.yrange = [...result.yrange];
        status.textContent = `${preview ? 'Preview' : 'Adaptive'} · float64 · ${result.data.reduce((n, d) => n + d.evaluations, 0)} evaluations · ${result.data.reduce((n, d) => n + d.unresolved.length, 0)} unresolved intervals`;
        if (result.scientific)
            status.textContent = `${preview ? 'Preview' : 'Sampled / supplied data'} · local · ${result.scientific.diagnostics.reduce((n, d) => n + d.evaluations, 0)} evaluations · ${result.scientific.diagnostics.reduce((n, d) => n + d.unresolved_cells.length, 0)} unresolved cells`;
        else if (!spec.layers.length)
            status.textContent = `Scene · ${flattenScene(spec.scene ?? []).length} objects · local rendering`;
        const numeric=spec.data_context?.numeric_service as any;
        if(numeric)status.textContent='Prepared core '+numeric.backend+' · '+(numeric.kind==='box-enclosures'?'fixed-box enclosures':'point samples')+' · '+Object.entries(numeric.counts).map(([k,v])=>v+' '+k).join(' · ');
        if(spec.plots?.some(p=>p.packed))status.textContent='Zoom to inspect · '+result.scientific?.diagnostics.map(d=>d.representation??'supplied data').join(' · ');
        const crowded = result.labelLayout.filter(p => p.placement === 'auto' && p.conflicts > 0 && !p.outside).length;
        if (crowded)
            status.textContent += ` · ${crowded} label overlaps unresolved`;
        inspector.textContent = JSON.stringify({ jobs: { ...jobs.metrics, pending: jobs.busy }, numeric_service:spec.data_context?.numeric_service, scientific: result.scientific?.diagnostics, label_layout: result.labelLayout, quality: spec.plots?.length ? 'sampled-or-supplied-data' : spec.layers.length ? 'sampled' : 'user_geometry', precision_bits: 53, view: state, scene: spec.scene ?? [], layers: spec.layers.map((l, i) => ({ source: l.source, exclusions: result.data[i].exclusions, warnings: result.data[i].warnings })) }, null, 2);
        legend.querySelectorAll<HTMLButtonElement>('button').forEach((b, i) => { const hidden = state.hidden.includes([...spec.layers, ...(spec.plots ?? [])].filter(l => l.label)[i].id); b.style.opacity = hidden ? '.4' : '1'; b.setAttribute('aria-pressed', String(!hidden)); });
        if (!rangesDirty)
            syncRanges();
        refreshMarks();
        labUI?.update();diagramUI?.update();if(diagramUI){status.textContent=diagramUI.status();hint.textContent='Select nodes · double-click to collapse · scroll to zoom';}
        if (result.complex) { status.textContent = result.complex.status + ' · numerical continuation · ' + result.complex.steps + ' steps'; inspector.textContent=JSON.stringify({complex:result.complex,complex_source:spec.complex_analysis?.function,view:state,jobs:jobs.metrics},null,2); }
        if (focusId)
            (plot.querySelector('[data-locator-id="' + CSS.escape(focusId) + '"]') as SVGElement)?.focus();
        emit('wolfviz:rendered', { quality: preview ? 'preview' : 'adaptive', jobs: { ...jobs.metrics } });
        options.onRendered?.();
    }
    async function draw(preview = false) {
        const revision = state.revision;
        try {
            const next = await jobs.run(JSON.parse(JSON.stringify(state)), preview);
            if (next && !destroyed && revision === state.revision)
                applyResult(next, preview);
        }
        catch (e) {
            plot.setAttribute('aria-busy', 'false');
            status.textContent = String(e);
            emit('wolfviz:error', { message: String(e) });
            options.onError?.(String(e));
        }
    }
    let silent = false;
    function schedule(preview = false, label = "View") {
        state.revision++;
        plot.setAttribute('aria-busy', 'true');
        status.textContent = 'Updating · local worker · previous view';
        jobs.cancel();
        if (!silent)
            ui?.changed(label, true);
        refreshMarks();
        if (!silent)
            options.onState?.(JSON.parse(JSON.stringify(state)));
        const revision = state.revision;
        cancelAnimationFrame(frame);
        clearTimeout(refineTimer);
        frame = requestAnimationFrame(() => {
            if (state.revision === revision)
                draw(preview);
        });
        if (preview)
            refineTimer = window.setTimeout(() => {
                if (state.revision === revision)
                    draw();
            }, 120);
    }
    function button(label: string, action: () => void, parent: HTMLElement = bar, aria?: string) {
        const b = element('button', '', label);
        b.type = 'button';
        b.onclick = action;
        if (aria) {
            b.setAttribute('aria-label', aria);
            b.title = aria;
        }
        parent.append(b);
        return b;
    }
    function snapshot(): Spec {
        return { ...spec, ...(spec.algebra?{algebra:{...spec.algebra,initial:JSON.parse(JSON.stringify(state.algebra))}}:{}), ...(spec.complex_analysis?{complex_analysis:{...spec.complex_analysis,initial:JSON.parse(JSON.stringify(state.complex))}}:{}), width: originalSize[0], height: originalSize[1], schema: spec.plots ? 'wolfsymb.visual/4' : 'wolfsymb.visual/2', scene: spec.scene ?? [], axes: spec.axes ?? true, hidden_layers: [...state.hidden],
            aspect: state.aspect ?? 'auto', clip_to_view: spec.clip_to_view ?? true, domain: [...state.domain], yrange: state.yrange ? [...state.yrange] : [...render(spec, state, false, options.renderOptions).yrange],
            interaction_state: JSON.parse(JSON.stringify(state.interaction)), ...(!options.embedded && ui ? { interaction_history: ui.snapshot() } : {}),
            inputs: spec.inputs.map((v, i) => i ? { ...v, value: state.parameters[v.id] } : v) };
    }
    function resetView() { if(state.complex?.riemann?.enabled)state.complex.riemann.camera=JSON.parse(JSON.stringify(spec.complex_analysis?.initial.riemann?.camera??defaultRiemann().camera)); rangesDirty = false; Object.assign(state, { domain: [...spec.domain], yrange: spec.yrange && [...spec.yrange], aspect: spec.aspect ?? 'auto' }); schedule(); }
    button('−', () => zoom(1.25), bar, 'Zoom out');
    button('+', () => zoom(.8), bar, 'Zoom in');
    button('↺', resetView, bar, 'Reset view');
    const viewMenu = element('details', 'menu view-menu'), viewSummary = element('summary', '', 'View'), viewPopup = element('div', 'popup');
    viewSummary.title = 'Axis ranges and aspect ratio';
    viewMenu.append(viewSummary, viewPopup);
    bar.append(viewMenu);
    const rangeFields: HTMLInputElement[] = [];
    const rangeGrid = element('div', 'range-grid');
    for (const [i, name] of ['x minimum', 'x maximum', 'y minimum', 'y maximum'].entries()) {
        const label = element('label', '', name.replace('minimum', 'min').replace('maximum', 'max')), input = element('input');
        input.type = 'number';
        input.step = 'any';
        input.setAttribute('aria-label', name);
        input.oninput = () => { rangesDirty = true; input.removeAttribute('aria-invalid'); rangeError.textContent = ''; };
        label.append(input);
        rangeGrid.append(label);
        rangeFields.push(input);
    }
    const equalLabel = element('label', 'equal-scale'), equal = element('input');
    equal.type = 'checkbox';
    equal.setAttribute('aria-label', 'Equal scale');
    equalLabel.title = 'Keep equal units on both axes; ranges may expand to fit.';
    equalLabel.append(equal, document.createTextNode(' Equal scale'));
    equal.onchange = () => {
        if (!rangesDirty) {
            state.aspect = equal.checked && !equal.disabled ? 'equal' : 'auto';
            schedule();
        }
    };
    const rangeError = element('div', 'range-error');
    rangeError.setAttribute('role', 'alert');
    const rangeActions = element('div', 'range-actions');
    viewPopup.append(rangeGrid, equalLabel, rangeError, rangeActions);
    equal.disabled = [spec.scales?.x, spec.scales?.y].some(s => s && ['log', 'symlog'].includes(s.type));
    function syncRanges() {
        if (!result)
            return;
        const values = [...state.domain, ...state.yrange ?? result.yrange];
        rangeFields.forEach((input, i) => { input.value = String(values[i]); input.removeAttribute('aria-invalid'); });
        equal.checked = state.aspect === 'equal';
    }
    function applyRanges() {
        const values = rangeFields.map(i => i.valueAsNumber), xr: [
            number,
            number
        ] = [values[0], values[1]], yr: [
            number,
            number
        ] = [values[2], values[3]];
        if (!validRange(xr) || !validRange(yr) || !scaleRange(xr, spec.scales?.x) || !scaleRange(yr, spec.scales?.y)) {
            rangeError.textContent = 'Enter finite bounds with min < max; logarithmic axes require positive bounds.';
            rangeFields.forEach(i => i.setAttribute('aria-invalid', 'true'));
            return;
        }
        state.domain = xr;
        state.yrange = yr;
        state.aspect = equal.checked && !equal.disabled ? 'equal' : 'auto';
        rangesDirty = false;
        rangeError.textContent = '';
        schedule();
        viewMenu.open = false;
        plot.focus();
    }
    button('Apply', applyRanges, rangeActions, 'Apply ranges');
    button('Fit y', () => { state.yrange = null; rangesDirty = false; schedule(); viewMenu.open = false; }, rangeActions);
    viewPopup.addEventListener('keydown', e => {
        if (e.key === 'Enter' && !(e.target as Element).closest('.complex-options')) {
            e.preventDefault();
            applyRanges();
        }
    });
    const exportMenu = element('details', 'menu export-menu'), exportSummary = element('summary', '', 'Export'), exportPopup = element('div', 'popup export-options');
    exportSummary.title = 'Save this view';
    exportMenu.append(exportSummary, exportPopup);
    bar.append(exportMenu);
    function exportButton(label: string, action: () => void) { button(label, () => { action(); exportMenu.open = false; }, exportPopup); }
    exportButton('SVG', () => download(renderVector(), 'wolfsymb-figure.svg', 'image/svg+xml'));
    if(spec.complex_analysis)exportButton('Raster SVG',()=>{prepareExport();download(renderRaster(),'wolfsymb-figure-view.svg','image/svg+xml');});
    exportButton('Manifest',()=>download(JSON.stringify(exportManifest(snapshot(),renderVector()),null,2),'wolfsymb-manifest.json','application/json'));
    exportButton('JSON', () => download(JSON.stringify(snapshot(), null, 2), 'wolfsymb-figure.json', 'application/json'));
    exportButton('HTML', () => {
        const clone = document.documentElement.cloneNode(true) as HTMLElement, payload = clone.querySelector('script[data-wolfviz]');
        if (!payload) {
            status.textContent = 'Standalone HTML export is available from an exported figure document.';
            return;
        }
        payload.textContent = JSON.stringify(snapshot()).replace(/</g, '\\u003c').replace(/>/g, '\\u003e').replace(/&/g, '\\u0026');
        clone.querySelectorAll('[data-wolfviz-host]').forEach(e => e.remove());
        download('<!doctype html>' + clone.outerHTML, 'wolfsymb-figure.html', 'text/html');
    });
    exportButton('PNG', () => {
        const image = new Image(), url = URL.createObjectURL(new Blob([(()=>{prepareExport();return renderRaster();})()], { type: 'image/svg+xml' }));
        image.onload = () => {
            const canvas = document.createElement('canvas');
            canvas.width = spec.width * 2;
            canvas.height = spec.height * 2;
            canvas.getContext('2d')!.drawImage(image, 0, 0, canvas.width, canvas.height);
            canvas.toBlob(b => {
                if (b)
                    download(b, 'wolfsymb-figure.png', 'image/png');
            }, 'image/png');
            URL.revokeObjectURL(url);
        };
        image.onerror = () => { status.textContent = 'PNG export failed; SVG remains available.'; URL.revokeObjectURL(url); };
        image.src = url;
    });
    viewMenu.ontoggle = () => {
        if (viewMenu.open) {
            exportMenu.open = false;
            if (!rangesDirty)
                syncRanges();
        }
    };
    exportMenu.ontoggle = () => {
        if (exportMenu.open)
            viewMenu.open = false;
    };
    shell.addEventListener('pointerdown', e => {
        const target = e.target as Node;
        if (!viewMenu.contains(target))
            viewMenu.open = false;
        if (!exportMenu.contains(target))
            exportMenu.open = false;
    });
    shell.addEventListener('keydown', e => {
        if (e.key === 'Escape') {
            viewMenu.open = false;
            exportMenu.open = false;
            rangesDirty = false;
            syncRanges();
        }
    });
    plot.ondblclick = e => { e.preventDefault(); resetView(); };
    function toggleLayer(id: string) { state.hidden = state.hidden.includes(id) ? state.hidden.filter(x => x !== id) : [...state.hidden, id]; schedule(); }
    plot.addEventListener('pointerdown', e => {
        const id = (e.target as Element).closest('[data-layer-legend]')?.getAttribute('data-layer-legend');
        if (id) {
            e.preventDefault();
            e.stopImmediatePropagation();
            options.onActivate?.();
            toggleLayer(id);
        }
    });
    const labUI=spec.complex_analysis?complexUI(spec,state,plot,controls,viewPopup,schedule,()=>result,margin,()=>options.onActivate?.(),()=>{rangesDirty=false;state.domain=pathRange(state.complex!,0);state.yrange=pathRange(state.complex!,1);schedule(false,'Fit complex path');}):undefined;
    if(spec.algebra){for(const e of [rangeGrid,equalLabel,rangeError,rangeActions])e.style.display='none';summary.textContent='Diagram & source';}
    const diagramUI=spec.algebra?algebraUI(spec,state,plot,controls,viewPopup,details,inspector,schedule,()=>options.onActivate?.(),resetView):undefined;
    if(spec.complex_analysis&&!options.embedded){const scroll=element('div','complex-scroll');plot.replaceWith(scroll);scroll.append(plot);}
    spec.inputs.slice(1).filter(v => !v.fixed).forEach(v => {
        const row = element('label', 'control'), name = element('span');
        name.innerHTML = mathLabel(v.latex, 50, 16, 19, 'middle', spec.theme === 'dark' ? '#e3e8f0' : '#172236', 100).replace(/^/, '<svg xmlns="http://www.w3.org/2000/svg" width="105" height="32">') + '</svg>';
        const slider = v.choices ? element('select') : element('input');
        if (v.choices) {
            for (const choice of v.choices) {
                const o = element('option', '', choice.label);
                o.value = String(choice.value);
                slider.append(o);
            }
        }
        else
            (slider as HTMLInputElement).type = 'range';
        (slider as HTMLInputElement).min = String(v.min);
        (slider as HTMLInputElement).max = String(v.max);
        (slider as HTMLInputElement).step = v.step === null ? 'any' : String(v.step);
        slider.value = String(v.value);
        slider.dataset.inputId = v.id;
        slider.setAttribute('aria-label', v.name);
        const value = element('output', '', numberLabel(v.value!));
        slider.oninput = () => { state.parameters[v.id] = Number(slider.value); value.textContent = numberLabel(state.parameters[v.id]); schedule(true, "Parameter"); emit('wolfviz:parameter', { symbol: v.id, value: state.parameters[v.id] }); };
        slider.onchange = () => schedule();
        row.append(name, slider, value);
        controls.append(row);
    });
    [...spec.layers, ...(spec.plots ?? [])].filter(l => l.label).forEach((l, i) => {
        const b = element('button'), swatch = element('span', 'swatch'), label = element('span');
        swatch.style.background = l.color ?? colors[i];
        const labelMarkup = mathLabel(l.label, 0, 24, 17, 'start', spec.theme === 'dark' ? '#e3e8f0' : '#172236', 280);
        const labelWidth = Number(labelMarkup.match(/width="([0-9.]+)"/)?.[1] ?? 150) + 4;
        label.innerHTML = '<svg xmlns="http://www.w3.org/2000/svg" width="' + labelWidth + '" height="48">' + labelMarkup + '</svg>';
        b.type = 'button';
        b.title = 'source' in l ? l.source.expression : `Toggle ${l.mode}`;
        b.setAttribute('aria-label', `Toggle ${l.label}`);
        b.setAttribute('aria-pressed', 'true');
        b.append(swatch, label);
        b.onclick = () => toggleLayer(l.id);
        legend.append(b);
    });
    function coords(e: PointerEvent | WheelEvent): [
        number,
        number
    ] { const r = plot.getBoundingClientRect(); return [(e.clientX - r.left) * spec.width / r.width, (e.clientY - r.top) * spec.height / r.height]; }
    function zoom(f: number, cx = .5, cy = .5) { if(state.complex?.riemann?.enabled){state.complex.riemann.camera.zoom=Math.max(.05,Math.min(100,state.complex.riemann.camera.zoom/f));schedule(false,'3D zoom');return;}
        if (!result)
            return;
        const xr = zoomRange(state.domain, f, cx, spec.scales?.x), yr = zoomRange(state.yrange ?? result.yrange, f, 1 - cy, spec.scales?.y);
        if (validRange(xr) && validRange(yr) && scaleRange(xr, spec.scales?.x) && scaleRange(yr, spec.scales?.y)) {
            state.domain = xr;
            state.yrange = yr;
            schedule(true);
        }
    }
    plot.addEventListener('wheel', e => { e.preventDefault(); options.onActivate?.(); const [px, py] = coords(e); zoom(Math.exp(Math.max(-1, Math.min(1, e.deltaY * .0015))), (px - margin.left) / (spec.width - margin.left - margin.right), (py - margin.top) / (spec.height - margin.top - margin.bottom)); }, { passive: false });
    let pickedNode: string | null = null;
    let drag: {
        px: number;
        py: number;
        domain: [
            number,
            number
        ];
        yrange: [
            number,
            number
        ];
        moved: boolean;
    } | null = null;
    plot.onfocus = () => options.onActivate?.();
    const touches = new Map<number, [
        number,
        number
    ]>();
    let pinch: {
        distance: number;
        center: [
            number,
            number
        ];
        domain: [
            number,
            number
        ];
        yrange: [
            number,
            number
        ];
    } | null = null;
    let probeSerial=0;
    let locatorDrag: string | null = null, probeDrag: string | null = null, brushStart: [
        number,
        number
    ] | null = null;
    function dataPosition(e: PointerEvent) { const [px, py] = coords(e), pw = spec.width - margin.left - margin.right, ph = spec.height - margin.top - margin.bottom; return [fromFraction(Math.max(0,Math.min(1,(px - margin.left) / pw)), result.domain, spec.scales?.x), fromFraction(Math.max(0,Math.min(1,1 - (py - margin.top) / ph)), result.yrange, spec.scales?.y)] as [
        number,
        number
    ]; }
    function setParameter(input: string, n: number, preview = true) { const p = spec.inputs.find(p => p.id === input && !p.fixed); if (!p)
        throw Error('Unknown editable parameter'); state.parameters[input] = boundedValue(p, n); syncControls(); schedule(preview, 'Parameter'); emit('wolfviz:parameter', { symbol: input, value: state.parameters[input] }); }
    function syncControls() { for (const p of spec.inputs.slice(1)) {
        const input = controls.querySelector<HTMLInputElement>('[data-input-id="' + CSS.escape(p.id) + '"]');
        if (input) {
            input.value = String(state.parameters[p.id]);
            const out = input.parentElement?.querySelector('output');
            if (out)
                out.textContent = numberLabel(state.parameters[p.id]);
        }
    } }
    function moveLocator(id: string, x: number, y: number) { const l = spec.interaction?.locators?.find(l => l.id === id); if (!l)
        return; for (const [key, value] of [[l.x, x], [l.y, y]] as const) {
        const p = spec.inputs.find(p => p.id === key)!;
        state.parameters[key] = boundedValue(p, value);
    } syncControls(); schedule(true, 'Locator'); emit('wolfviz:locator', { id, values: [state.parameters[l.x], state.parameters[l.y]] }); }
    function selectIds(ids: string[]) { const group = spec.interaction?.selection_group ?? 'local'; state.interaction!.selection = { group, ids: [...new Set(ids)].slice(0, 256).filter((id, i, all) => JSON.stringify(all.slice(0, i + 1)).length <= 2048) }; schedule(false, 'Selection'); emit('wolfviz:selection', { group, ids: state.interaction!.selection.ids }); }
    plot.onpointerdown = e => {
        if (!result)
            return;
        options.onActivate?.();
        const pinned = (e.target as Element).closest('[data-probe-id]')?.getAttribute('data-probe-id');
        if (pinned) {
            probeDrag = pinned;
            plot.setPointerCapture(e.pointerId);
            e.preventDefault();
            return;
        }
        const locator = (e.target as Element).closest('[data-locator-id]')?.getAttribute('data-locator-id');
        if (locator) {
            locatorDrag = locator;
            plot.setPointerCapture(e.pointerId);
            e.preventDefault();
            return;
        }
        if (mode === 'probe') {
            const [x, y] = dataPosition(e);
            if (state.interaction!.probes.length < 16) {
                let id:string;do{id='Probe '+(++probeSerial);}while(state.interaction!.probes.some(p=>p.id===id));
                state.interaction!.probes.push({ id, x, y });
                schedule(false, 'Probe');
                emit('wolfviz:probe', { x, y, values: probeValues(spec, state, x, y) });
            }
            return;
        }
        if (mode === 'select') {
            brushStart = coords(e);
            plot.setPointerCapture(e.pointerId);
            e.preventDefault();
            return;
        }
        if (e.pointerType === 'touch') {
            touches.set(e.pointerId, coords(e));
            if (touches.size === 2) {
                const [a, b] = [...touches.values()];
                pinch = { distance: Math.hypot(a[0] - b[0], a[1] - b[1]), center: [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], domain: [...result.domain], yrange: [...result.yrange] };
                drag = null;
                plot.setPointerCapture(e.pointerId);
                return;
            }
        }
        pickedNode = (e.target as Element).closest('[data-scene-id]')?.getAttribute('data-scene-id') ?? null;
        const [px, py] = coords(e);
        drag = { px, py, domain: [...result.domain], yrange: [...result.yrange], moved: false };
        plot.setPointerCapture(e.pointerId);
    };
    const tooltip = element('div', 'tooltip');
    tooltip.hidden = true;
    tooltip.setAttribute('role', 'tooltip');
    const tipFormula = element('div', 'tooltip-formula'), tipValues = element('div', 'tooltip-values'), tipNote = element('div', 'tooltip-note');
    tooltip.append(tipFormula, tipValues, tipNote);
    let lastTipLabel = '', lastTipMath = false;
    function tooltipContent(label: string, math: boolean, values = '', note = '') {
        if (label !== lastTipLabel || math !== lastTipMath) {
            tipFormula.removeAttribute('data-math-error');
            if (math) {
                tipFormula.setAttribute('role', 'math');
                tipFormula.setAttribute('aria-label', label);
                try {
                    tipFormula.innerHTML = inlineMathSVG(label, 16, '#ffffff', 276);
                }
                catch {
                    tipFormula.textContent = 'Unsupported math label';
                    tipFormula.setAttribute('data-math-error', 'true');
                }
            }
            else {
                tipFormula.removeAttribute('role');
                tipFormula.removeAttribute('aria-label');
                tipFormula.textContent = label;
            }
            lastTipLabel = label;
            lastTipMath = math;
        }
        tipValues.hidden = !values;
        tipValues.textContent = values;
        tipNote.hidden = !note;
        tipNote.textContent = note;
        tooltip.hidden = false;
    }
    function positionTooltip(e: PointerEvent) {
        tooltip.style.position = 'fixed';
        tooltip.style.left = '0px';
        tooltip.style.top = '0px';
        const box = tooltip.getBoundingClientRect(), plotBox = plot.getBoundingClientRect(), sx = spec.width / plotBox.width, sy = spec.height / plotBox.height;
        tooltipIndex ??= new SegmentIndex(result.labelObstacles, { x: 0, y: 0, width: spec.width, height: spec.height });
        const preferred: [
            number,
            number
        ] = [e.clientX + 14, e.clientY - box.height - 12];
        const candidates: [
            number,
            number
        ][] = [preferred, [e.clientX + 14, e.clientY + 14], [e.clientX - box.width - 14, e.clientY - box.height - 12], [e.clientX - box.width - 14, e.clientY + 14], [e.clientX - box.width / 2, e.clientY - box.height - 20], [e.clientX - box.width / 2, e.clientY + 20]];
        let best = candidates[0], score = Infinity;
        for (const [x, y] of candidates) {
            const left = Math.max(8, Math.min(x, window.innerWidth - box.width - 8)), top = Math.max(8, Math.min(y, window.innerHeight - box.height - 8));
            const rect: Box = { x: (left - plotBox.left) * sx, y: (top - plotBox.top) * sy, width: box.width * sx, height: box.height * sy };
            const hits = tooltipIndex.hits(rect), labels = result.labelLayout.filter(p => overlaps(rect, p.box, 4)).length + (options.renderOptions?.occlusions ?? []).filter(b => overlaps(rect, b, 4)).length;
            const candidateScore = (hits ? 1e6 + hits * 100 : 0) + labels * 1e7 + (left - preferred[0]) ** 2 + (top - preferred[1]) ** 2;
            if (candidateScore < score) {
                score = candidateScore;
                best = [left, top];
            }
        }
        tooltip.style.left = best[0] + 'px';
        tooltip.style.top = best[1] + 'px';
    }
    shell.append(tooltip);
    const inspect = (e: PointerEvent, select = false) => {
        if(renderedRevision!==state.revision){tooltip.hidden=true;return;}
        const sceneId = select ? pickedNode : (e.target as Element).closest('[data-scene-id]')?.getAttribute('data-scene-id');
        if (sceneId) {
            const node = findNode(spec.scene ?? [], sceneId);
            if (node) {
                tooltip.hidden = !select;
                if (select) {
                    details.open = true;
                    inspector.textContent = JSON.stringify({ selection: { kind: 'primitive', node, quality: node.metadata.quality ?? 'user_geometry' } }, null, 2);
                    emit('wolfviz:selection', { primitive: node.id, node });
                }
                else {
                    const math = node.kind === 'text' && node.math;
                    tooltipContent(math && node.kind === 'text' ? node.text : node.name, math, '', node.metadata.quality ? 'Derived from supplied data' : 'User geometry');
                    positionTooltip(e);
                }
                return;
            }
        }
        const [px, py] = coords(e), pw = spec.width - margin.left - margin.right, ph = spec.height - margin.top - margin.bottom;
        const x = fromFraction(Math.max(0,Math.min(1,(px - margin.left) / pw)), result.domain, spec.scales?.x), y = fromFraction(Math.max(0,Math.min(1,1 - (py - margin.top) / ph)), result.yrange, spec.scales?.y);
        if (result.scientific) {
            let nearest: typeof result.scientific.hits[number] | undefined, dist = 25;
            for (const hit of result.scientific.hits) {
                const d = Math.hypot(margin.left + fraction(hit.x, result.domain, spec.scales?.x) * pw - px, spec.height - margin.bottom - fraction(hit.y, result.yrange, spec.scales?.y) * ph - py);
                if (d < dist) {
                    dist = d;
                    nearest = hit;
                }
            }
            let layer = nearest ? spec.plots?.find(p => p.id === nearest!.layer) : [...(spec.plots ?? [])].reverse().find(p => p.kind === 'field' || p.kind === 'vector'), values: Record<string, unknown> | undefined = nearest?.values;
            if (!nearest && layer) {
                const v = sampleValue(layer, state.parameters, x, y);
                if (v)
                    values = { outputs: v.outputs, component: component(v.outputs[0], layer.component) };
            }
            if (layer && values && px >= margin.left && px <= spec.width - margin.right && py >= margin.top && py <= spec.height - margin.bottom) {
                const selection = { layer: layer.id, id: nearest?.id, x: nearest?.x ?? x, y: nearest?.y ?? y, values, quality: layer.program ? 'sampled' : 'supplied_data', sources: layer.program?.sources, parameters: state.parameters };
                const out = (values.outputs as number[][] | undefined)?.[0];
                const extra = out ? `   f = ${numberLabel(out[0])}${out[1] ? ` + (${numberLabel(out[1])})i` : ''}` : '';
                tooltipContent(layer.label, true, `x = ${numberLabel(selection.x)}   y = ${numberLabel(selection.y)}${extra}`, layer.program ? 'Sampled · float64' : 'Supplied data');
                positionTooltip(e);
                if (select) {
                    details.open = true;
                    inspector.textContent = JSON.stringify({ selection }, null, 2);
                    emit('wolfviz:selection', selection);
                }
                return;
            }
        }
        let nearest: {
            layer: number;
            point: [
                number,
                number
            ];
            distance: number;
        } | null = null;
        result.data.forEach((d, i) => {
            if (state.hidden.includes(spec.layers[i].id))
                return;
            for (const seg of d.segments)
                for (const p of seg) {
                    const sx = margin.left + fraction(p[0], result.domain, spec.scales?.x) * pw, sy = spec.height - margin.bottom - fraction(p[1], result.yrange, spec.scales?.y) * ph, dist = Math.hypot(sx - px, sy - py);
                    if (!nearest || dist < nearest.distance)
                        nearest = { layer: i, point: p, distance: dist };
                }
        });
        const n = nearest as {
            layer: number;
            point: [
                number,
                number
            ];
            distance: number;
        } | null;
        if (!n || n.distance > 24) {
            tooltip.hidden = true;
            return;
        }
        const l = spec.layers[n.layer];
        tooltipContent(l.source.latex, true, `x = ${numberLabel(n.point[0])}   y = ${numberLabel(n.point[1])}`, 'Sampled · 53-bit arithmetic');
        positionTooltip(e);
        if (select) {
            details.open = true;
            inspector.textContent = JSON.stringify({ selection: { layer: l.id, point: n.point, quality: 'sampled', source: l.source, parameters: state.parameters } }, null, 2);
            emit('wolfviz:selection', { layer: l.id, source: l.source, point: n.point });
        }
    };
    plot.onpointermove = e => { if((e.target as Element).closest('.riemann-pane'))return;
        if (!result)
            return;
        if (probeDrag) {
            const p = state.interaction!.probes.find(p => p.id === probeDrag);
            if (p) {
                [p.x, p.y] = dataPosition(e);
                refreshMarks();
                ui?.changed('Probe');
                options.onState?.(viewValue(state));
            }
            return;
        }
        if (locatorDrag) {
            const [x, y] = dataPosition(e);
            moveLocator(locatorDrag, x, y);
            return;
        }
        if (brushStart) {
            const [x, y] = coords(e);
            plot.querySelector('.brush')?.remove();
            plot.querySelector('svg')?.insertAdjacentHTML('beforeend', `<rect class="brush" x="${Math.min(x, brushStart[0])}" y="${Math.min(y, brushStart[1])}" width="${Math.abs(x - brushStart[0])}" height="${Math.abs(y - brushStart[1])}"/>`);
            return;
        }
        if (touches.has(e.pointerId))
            touches.set(e.pointerId, coords(e));
        if (pinch && touches.size >= 2) {
            const [a, b] = [...touches.values()], distance = Math.hypot(a[0] - b[0], a[1] - b[1]), cx = (a[0] + b[0]) / 2, cy = (a[1] + b[1]) / 2, pw = spec.width - margin.left - margin.right, ph = spec.height - margin.top - margin.bottom;
            const f = pinch.distance / Math.max(1, distance), xr = panRange(zoomRange(pinch.domain, f, (pinch.center[0] - margin.left) / pw, spec.scales?.x), (pinch.center[0] - cx) / pw, spec.scales?.x), yr = panRange(zoomRange(pinch.yrange, f, 1 - (pinch.center[1] - margin.top) / ph, spec.scales?.y), (cy - pinch.center[1]) / ph, spec.scales?.y);
            if (validRange(xr) && validRange(yr) && scaleRange(xr, spec.scales?.x) && scaleRange(yr, spec.scales?.y)) {
                state.domain = xr;
                state.yrange = yr;
                schedule(true);
            }
            tooltip.hidden = true;
            return;
        }
        if (!drag) {
            if (renderedRevision !== state.revision) {
                tooltip.hidden = true;
                return;
            }
            inspect(e);
            return;
        }
        const [px, py] = coords(e), dx = px - drag.px, dy = py - drag.py;
        if (Math.hypot(dx, dy) > 3)
            drag.moved = true;
        if (!drag.moved)
            return;
        tooltip.hidden = true;
        const xr = panRange(drag.domain, -dx / (spec.width - margin.left - margin.right), spec.scales?.x), yr = panRange(drag.yrange, dy / (spec.height - margin.top - margin.bottom), spec.scales?.y);
        if (validRange(xr) && validRange(yr) && scaleRange(xr, spec.scales?.x) && scaleRange(yr, spec.scales?.y)) {
            state.domain = xr;
            state.yrange = yr;
            schedule(true);
        }
    };
    plot.onpointerup = e => { if((e.target as Element).closest('.riemann-pane'))return;
        if (probeDrag) {
            probeDrag = null;
            schedule(false, 'Probe');
            return;
        }
        if (locatorDrag) {
            locatorDrag = null;
            schedule(false, 'Locator');
            return;
        }
        if (mode === 'probe')
            return;
        if (brushStart) {
            const [x, y] = coords(e), a = brushStart;
            brushStart = null;
            plot.querySelector('.brush')?.remove();
            const pw = spec.width - margin.left - margin.right, ph = spec.height - margin.top - margin.bottom, click = Math.hypot(x - a[0], y - a[1]) < 4;
            const ids = (result.scientific?.hits ?? []).filter(h => { if (!spec.plots?.some(p => p.id === h.layer && p.kind === 'series') || state.hidden.includes(h.layer))
                return false; const px = margin.left + fraction(h.x, result.domain, spec.scales?.x) * pw, py = spec.height - margin.bottom - fraction(h.y, result.yrange, spec.scales?.y) * ph; return click ? Math.hypot(px - x, py - y) < 12 : px >= Math.min(a[0], x) && px <= Math.max(a[0], x) && py >= Math.min(a[1], y) && py <= Math.max(a[1], y); }).map(h => h.id);
            selectIds(e.shiftKey ? [...state.interaction!.selection?.ids ?? [], ...ids] : ids);
            return;
        }
        touches.delete(e.pointerId);
        if (pinch) {
            if (touches.size < 2)
                pinch = null;
            drag = null;
            schedule();
            return;
        }
        const moved = drag?.moved;
        drag = null;
        if (moved)
            schedule();
        else
            inspect(e, true);
    };
    plot.onpointercancel = e => { if((e.target as Element).closest('.riemann-pane'))return; locatorDrag = null; probeDrag = null; brushStart = null; plot.querySelector('.brush')?.remove(); touches.delete(e.pointerId); pinch = null; drag = null; };
    plot.onpointerleave = () => { tooltip.hidden = true; };
    plot.onkeydown = e => {
        const pinned = (e.target as Element).closest('[data-probe-id]')?.getAttribute('data-probe-id');
        if (pinned && (e.key === 'Delete' || e.key === 'Backspace')) {
            e.preventDefault();
            state.interaction!.probes = state.interaction!.probes.filter(p => p.id !== pinned);
            schedule(false, 'Probe');
            return;
        }
        const locator = (e.target as Element).closest('[data-locator-id]')?.getAttribute('data-locator-id');
        if (locator && e.key.startsWith('Arrow')) {
            e.preventDefault();
            const l = spec.interaction!.locators!.find(l => l.id === locator)!, a = spec.inputs.find(p => p.id === l.x)!, b = spec.inputs.find(p => p.id === l.y)!;
            moveLocator(locator, state.parameters[l.x] + (e.key === 'ArrowRight' ? 1 : e.key === 'ArrowLeft' ? -1 : 0) * (a.step ?? (a.max! - a.min!) / 100), state.parameters[l.y] + (e.key === 'ArrowUp' ? 1 : e.key === 'ArrowDown' ? -1 : 0) * (b.step ?? (b.max! - b.min!) / 100));
            return;
        }
        if (!result)
            return;
        const legendId = (e.target as Element).closest('[data-layer-legend]')?.getAttribute('data-layer-legend');
        if (legendId && (e.key === 'Enter' || e.key === ' ')) {
            e.preventDefault();
            toggleLayer(legendId);
            return;
        }
        if (['+', '=', '-', 'Home', 'ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown'].includes(e.key))
            e.preventDefault();
        if (e.key === '+' || e.key === '=')
            zoom(.8);
        else if (e.key === '-')
            zoom(1.25);
        else if (e.key === 'Home') {
            resetView();
        }
        else if (e.key.startsWith('Arrow')) {
            const xr = panRange(state.domain, e.key === 'ArrowLeft' ? -.1 : e.key === 'ArrowRight' ? .1 : 0, spec.scales?.x), yr = panRange(result.yrange, e.key === 'ArrowDown' ? -.1 : e.key === 'ArrowUp' ? .1 : 0, spec.scales?.y);
            if (validRange(xr) && validRange(yr) && scaleRange(xr, spec.scales?.x) && scaleRange(yr, spec.scales?.y)) {
                state.domain = xr;
                state.yrange = yr;
                schedule(true);
            }
        }
    };
    // The initial frame also uses the worker. Keep a stable placeholder during startup.
    plot.setAttribute('aria-busy', 'true');
    plot.style.aspectRatio = spec.width + '/' + spec.height;
    status.textContent = 'Rendering locally…';
    function capture() { return viewValue(state); }
    function restore(v: ViewState) { validateView(spec, v); Object.assign(state, JSON.parse(JSON.stringify(v))); syncControls(); silent = true; schedule(); silent = false; options.onState?.(capture()); }
    ui = interactionUI(bar, shell, { capture, restore, saved: spec.interaction_history, mode: m => mode = m, clear: () => { state.interaction = { selection: null, probes: [] }; schedule(false, 'Clear marks'); }, probes: () => state.interaction!.probes.map(p => ({ id: p.id, ...probeValues(spec, state, p.x, p.y) })), animation: () => { const a = spec.interaction?.animation, p = a && spec.inputs.find(p => p.id === a.input); return a && p ? { id: p.id, name: p.name, min: p.min!, max: p.max!, value: state.parameters[p.id], seconds: a.seconds, loop: a.loop } : undefined; }, parameter: setParameter, busy: () => jobs.busy });
    draw(spec.quality === 'preview');
    function renderVector(){return render(spec,state,false,options.renderOptions).svg;}
    function prepareExport(){riemannPane?.flush();if(state.complex?.riemann?.enabled)applyResult(render(spec,state,false,{...options.renderOptions,liveRiemann:true}),false);}
    function renderRaster(){
        const svg=renderVector();if(!state.complex?.riemann?.enabled||!riemannPane)return svg;
        const doc=new DOMParser().parseFromString(svg,'image/svg+xml'),target=doc.querySelector('[data-riemann-vector]');if(!target)return svg;
        try{target.innerHTML=riemannPane.raster();const metadata=doc.querySelector('metadata')!,value=JSON.parse(metadata.textContent!);value.rasterized_layers=[...value.rasterized_layers,'complex:riemann'];value.riemann_backend='webgl2-raster';metadata.textContent=JSON.stringify(value);return new XMLSerializer().serializeToString(doc);}catch{return svg;}
    }
    return { snapshot, state, zoom, resetView,prepareExport,renderRaster,renderVector,complexPopup:labUI?.popup??diagramUI?.popup,complexControls:labUI?.controls??diagramUI?.controls,
        report: () => ({ algebra:result?.algebra,complex:result?.complex,riemann:riemannPane?.report(),jobs: { ...jobs.metrics, pending: jobs.busy }, scientific: result?.scientific?.diagnostics, quality: spec.plots?.length ? 'sampled-or-supplied-data' : spec.layers.length ? 'sampled' : 'user_geometry', evaluations: (result?.data ?? []).map(d => d.evaluations), unresolved_intervals: (result?.data ?? []).map(d => d.unresolved), exclusions: (result?.data ?? []).map(d => d.exclusions), warnings: (result?.data ?? []).map(d => d.warnings), label_layout: result?.labelLayout ?? [], sources: spec.layers.map(l => l.source) }),
        setMode: (next: Mode) => { mode = next; },
        undo: () => ui!.undo(), redo: () => ui!.redo(),
        setParameter,
        setState: (patch: Partial<ViewState>, notify = false) => {
            if (patch.domain && (!validRange(patch.domain) || !scaleRange(patch.domain, spec.scales?.x)) || patch.yrange !== undefined && patch.yrange !== null && (!validRange(patch.yrange) || !scaleRange(patch.yrange, spec.scales?.y)))
                throw Error('Invalid camera range');
            validateView(spec, { ...state, ...patch });
            Object.assign(state, JSON.parse(JSON.stringify(patch)));
            syncControls();
            silent = !notify;
            schedule();
            silent = false;
        },
        destroy: () => { destroyed = true; riemannPane?.destroy(); jobs.destroy(); ui?.destroy(); cancelAnimationFrame(frame); clearTimeout(refineTimer); host.remove(); } };
}
export function mount(host: HTMLElement, spec: Spec | DocumentSpec): ReturnType<typeof mountFigure> | ReturnType<typeof mountDocument> {
    return spec.schema === 'wolfsymb.visual/3' ? mountDocument(host, spec as DocumentSpec, mountFigure, style) : mountFigure(host, spec as Spec);
}
function boot() {
    document.querySelectorAll<HTMLScriptElement>('script[data-wolfviz]').forEach(node => {
        try {
            const data = JSON.parse(node.textContent ?? '');
            const host = element('div');
            node.before(host);
            mount(host, data);
        }
        catch (e) {
            const error = element('pre', '', String(e));
            node.before(error);
        }
    });
}
if (document.readyState === 'loading')
    document.addEventListener('DOMContentLoaded', boot, { once: true });
else
    boot();
(globalThis as any).WolfViz = { mount };
