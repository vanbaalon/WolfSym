import {packedSummary,specBudget} from './packed';
import {validateAlgebraState} from './algebra-model';
import {validateComplexState} from './complex-model';
import { fieldSnapshot3 } from './three-fields-model';
import {DEFAULT_LIGHTS,validateThreeView,threeLegend} from './three-model';
import { validateJournal, validateView, type Journal } from './interaction';
import { scaleRange } from './scales';
/** Portable multi-panel documents. No kernel handles or executable bindings. */
import { Spec, ViewState, Input, validate, initialState, validRange } from './engine';
import { render, colors, numberLabel, RenderOptions } from './render';
import { flattenScene, validateStyle } from './scene';
import { escape, mathLabel } from './math';
export type Panel = {
    id: string;
    name: string;
    rect: [
        number,
        number,
        number,
        number
    ];
    figure: Spec;
    inset?: boolean;
};
export type Binding = {
    id: string;
    identity: string;
    shared: boolean;
    name: string;
    latex: string;
    min: number;
    max: number;
    value: number;
    step: number | null;
    fixed: boolean;
    choices?: {
        value: number;
        label: string;
    }[];
    targets: {
        panel: string;
        input: string;
    }[];
};
export type ColorBar = {
    domain: [
        number,
        number
    ];
    label: string;
    colors: string[];
    panels: string[];
};
export type DocumentSpec = {
    schema: 'wolfsymb.visual/3';
    interaction_history?: Journal<DocumentState>;
    title: string;
    theme: string;
    width: number;
    height: number;
    guides_top: number;
    panels: Panel[];
    bindings: Binding[];
    links: {
        x: string[][];
        y: string[][];
    };
    legend: 'shared' | 'panel' | 'none';
    colorbars: ColorBar[];
    active: string;
};
export type DocumentState = {
    panels: Record<string, ViewState>;
    active: string;
    revision: number;
};
export type LegendEntry = {
    id: string;
    label: string;
    color: string;
    targets: {
        panel: string;
        layer: string;
    }[];
};
const invalid = (): never => { throw Error('Malformed or oversized VisualSpec document'); };
const text = (v: any, max = 4096) => typeof v === 'string' && v.length <= max;
const signature = (v: any) => JSON.stringify([v.min, v.max, v.value, v.step, v.fixed ?? false, v.name, v.latex, v.choices ?? null]);
export function legendEntries(spec: DocumentSpec): LegendEntry[] {
    const entries = new Map<string, LegendEntry>();
    for (const p of spec.panels)
        [...p.figure.layers, ...(p.figure.plots ?? []),...threeLegend(p.figure)].forEach((l, i) => {
            if (!l.label)
                return;
            const color = l.color ?? colors[i], key = JSON.stringify([("source" in l ? l.source : l.program?.sources[0]), l.label, color]);
            if (!entries.has(key))
                entries.set(key, { id: 'legend:' + entries.size, label: l.label, color, targets: [] });
            entries.get(key)!.targets.push({ panel: p.id, layer: l.id });
        });
    return [...entries.values()];
}
export function guideHeight(spec: DocumentSpec) {
    return (spec.legend === 'shared' ? Math.ceil(legendEntries(spec).length / Math.max(1, Math.floor((spec.width - 32) / 280))) * 34 : 0) + spec.colorbars.length * 76 + 16;
}
export function validateDocument(s: any): asserts s is DocumentSpec {
    if (!s || s.schema !== 'wolfsymb.visual/3' || JSON.stringify(s).length > specBudget(s) || !text(s.title) || !['paper', 'dark', 'explore', 'talk'].includes(s.theme) || !['shared', 'panel', 'none'].includes(s.legend))
        invalid();
    if (!['width', 'height'].every(k => Number.isInteger(s[k]) && s[k] >= 240 && s[k] <= 4800) || !Number.isInteger(s.guides_top) || s.guides_top < 0 || s.guides_top > s.height)
        invalid();
    if (!Array.isArray(s.panels) || !s.panels.length || s.panels.length > 16)
        invalid();
    const ids = new Set<string>(), inputs = new Map<string, Map<string, Input>>();
    let layers = 0, nodes = 0;
    for (const p of s.panels) {
        if (!p || !text(p.id, 128) || !p.id || ids.has(p.id) || !text(p.name, 128) || !Array.isArray(p.rect) || p.rect.length !== 4 || !p.rect.every(Number.isInteger))
            invalid();
        const [x, y, w, h] = p.rect;
        if (x < 0 || y < 0 || w < (p.inset ? 160 : 240) || h < (p.inset ? 140 : 200) || w > 2400 || h > 2400 || x + w > s.width || y + h > s.guides_top || (p.inset !== undefined && typeof p.inset !== 'boolean'))
            invalid();
        validate(p.figure);
        if(p.figure.algebra&&(w<640||h<420))throw Error('Algebra diagram panels need at least 640×420 pixels');
        if(p.figure.complex_analysis&&(w<760||h<600))throw Error('Complex laboratory panels need at least 760×600 pixels');
        ids.add(p.id);
        inputs.set(p.id, new Map(p.figure.inputs.slice(1).map((v: Input) => [v.id, v])));
        layers += p.figure.layers.length + (p.figure.plots?.length ?? 0);
        nodes += flattenScene(p.figure.scene ?? []).length;
    }
    if(s.panels.reduce((n:number,p:any)=>n+(p.figure.plots??[]).reduce((k:number,q:any)=>k+(q.packed?.bytes??0),0),0)>8*1024*1024)throw Error("Document packed buffers exceed 8 MiB");
    if (layers > 64 || nodes > 2048 || !ids.has(s.active) || !Array.isArray(s.bindings) || s.bindings.length > 64)
        invalid();
    const controls = new Set<string>(), assigned = new Set<string>();
    for (const b of s.bindings) {
        if (!b || !['id', 'identity', 'name', 'latex'].every(k => text(b[k], ['id', 'identity'].includes(k) ? 128 : 4096)) || !b.id || controls.has(b.id) || typeof b.shared !== 'boolean' || typeof b.fixed !== 'boolean' || !Array.isArray(b.targets) || !b.targets.length)
            invalid();
        controls.add(b.id);
        for (const t of b.targets) {
            const key = JSON.stringify([t.panel, t.input]), input = inputs.get(t.panel)?.get(t.input);
            if (!input || assigned.has(key) || signature(b) !== signature(input))
                invalid();
            assigned.add(key);
        }
    }
    if (assigned.size !== [...inputs.values()].reduce((n, m) => n + m.size, 0))
        invalid();
    if (!s.links || Object.keys(s.links).sort().join(',') !== 'x,y')
        invalid();
    for (const axis of ['x', 'y']) {
        const groups = s.links[axis], linked = new Set<string>();
        if (!Array.isArray(groups) || groups.length > 8)
            invalid();
        for (const g of groups) {
            if(Array.isArray(g)&&g.some((id:string)=>s.panels.find((p:Panel)=>p.id===id)?.figure.three))throw Error('Shared 2D axes cannot include 3D panels');
            if (Array.isArray(g) && new Set(g.map((id: string) => JSON.stringify(s.panels.find((p: Panel) => p.id === id)?.figure.scales?.[axis as 'x' | 'y'] ?? { type: 'linear' }))).size > 1)
                invalid();
            if (!Array.isArray(g) || g.length < 2 || new Set(g).size !== g.length || g.some((p: any) => !ids.has(p) || linked.has(p)))
                invalid();
            for (const id of g) {
                linked.add(id);
                if (s.panels.find((p: Panel) => p.id === id).figure.aspect === 'equal')
                    invalid();
            }
        }
    }
    if (!Array.isArray(s.colorbars) || s.colorbars.length > 4)
        invalid();
    for (const b of s.colorbars) {
        if (!b || !validRange(b.domain) || !text(b.label) || !Array.isArray(b.colors) || b.colors.length < 2 || b.colors.length > 16 || !Array.isArray(b.panels) || new Set(b.panels).size !== b.panels.length || b.panels.some((p: any) => !ids.has(p)))
            invalid();
        b.colors.forEach((c: any) => validateStyle({ stroke: c }));
    }
    if (s.interaction_history!==undefined)
        validateJournal<DocumentState>(s.interaction_history, v => { if (!v || !Number.isInteger(v.revision)||v.revision<0 || Object.keys(v.panels).sort().join() !== s.panels.map((p: Panel) => p.id).sort().join() || !ids.has(v.active))
            invalid(); for (const p of s.panels)
            validateView(p.figure, v.panels[p.id]); });
    if (s.guides_top + guideHeight(s) > s.height)
        invalid();
}
export function panelOptions(spec: DocumentSpec, panel: Panel): RenderOptions {
    const [x, y, w, h] = panel.rect, index = spec.panels.findIndex(p => p.id === panel.id);
    const occlusions = spec.panels.slice(index + 1).filter(p => { const [a, b, c, d] = p.rect; return a < x + w && a + c > x && b < y + h && b + d > y; }).map(p => ({ x: p.rect[0] - x, y: p.rect[1] - y, width: p.rect[2], height: p.rect[3] }));
    return { legend: spec.legend === 'panel' ? 'all' : 'none', compact: panel.inset, occlusions };
}
export function panelSpec(panel: Panel): Spec { return { ...panel.figure, width: panel.rect[2], height: panel.rect[3] }; }
export function renderPanel(spec: DocumentSpec, panel: Panel, state: ViewState, preview = false) { return render(panelSpec(panel), state, preview, panelOptions(spec, panel)); }
export function linkedPanels(spec: DocumentSpec, id: string, axis: 'x' | 'y') { return spec.links[axis].find(g => g.includes(id)) ?? [id]; }
export function initialDocumentState(spec: DocumentSpec): DocumentState {
    const state: DocumentState = { panels: Object.fromEntries(spec.panels.map(p => [p.id, initialState(p.figure)])), active: spec.active, revision: 0 };
    for (const group of spec.links.x) {
        const bounds = group.map(id => state.panels[id].domain), range: [
            number,
            number
        ] = [Math.min(...bounds.map(r => r[0])), Math.max(...bounds.map(r => r[1]))];
        group.forEach(id => state.panels[id].domain = [...range]);
    }
    for (const group of spec.links.y) {
        const ranges = group.map(id => renderPanel(spec, spec.panels.find(p => p.id === id)!, state.panels[id]).yrange);
        const range: [
            number,
            number
        ] = [Math.min(...ranges.map(r => r[0])), Math.max(...ranges.map(r => r[1]))];
        group.forEach(id => state.panels[id].yrange = [...range]);
    }
    return state;
}
export function fitDocumentY(spec: DocumentSpec, state: DocumentState, group: string[]) {
    const ranges = group.map(id => { const p = spec.panels.find(p => p.id === id)!; return renderPanel(spec, p, { ...state.panels[id], yrange: null }).yrange; });
    const range: [
        number,
        number
    ] = [Math.min(...ranges.map(r => r[0])), Math.max(...ranges.map(r => r[1]))];
    group.forEach(id => state.panels[id].yrange = [...range]);
}
export function changeDocumentView(spec: DocumentSpec, state: DocumentState, id: string, patch: Partial<ViewState>) {
    if (!spec.panels.some(p => p.id === id))
        throw Error('Unknown panel');
    const current = state.panels[id];
    if (!current)
        throw Error('Unknown panel');
    const figure = spec.panels.find(p => p.id === id)!.figure;
    if(patch.algebra&&figure.algebra){validateAlgebraState(figure.algebra,patch.algebra);current.algebra=JSON.parse(JSON.stringify(patch.algebra));}
    if(patch.complex&&figure.complex_analysis){validateComplexState(figure.complex_analysis,patch.complex);current.complex=JSON.parse(JSON.stringify(patch.complex));}
    if(figure.three){validateThreeView(figure,patch);for(const key of ['camera3d','bounds3d','selection3d','lights3d','planes3d','fields3d'] as const)if(patch[key]!==undefined)(current as any)[key]=JSON.parse(JSON.stringify(patch[key]));}
    if (patch.domain && !scaleRange(patch.domain, figure.scales?.x) || patch.yrange && !scaleRange(patch.yrange, figure.scales?.y))
        throw Error('Invalid nonlinear camera range');
    if ((patch.domain !== undefined && !validRange(patch.domain)) || (patch.yrange !== undefined && patch.yrange !== null && !validRange(patch.yrange)))
        throw Error('Invalid camera range');
    if (patch.aspect === 'equal' && (linkedPanels(spec, id, 'x').length > 1 || linkedPanels(spec, id, 'y').length > 1))
        throw Error('Shared axes require automatic aspect');
    if (patch.domain)
        for (const target of linkedPanels(spec, id, 'x'))
            state.panels[target].domain = [...patch.domain];
    if (patch.yrange !== undefined) {
        const group = linkedPanels(spec, id, 'y');
        if (patch.yrange === null && group.length > 1)
            fitDocumentY(spec, state, group);
        else
            for (const target of group)
                state.panels[target].yrange = patch.yrange && [...patch.yrange];
    }
    if (patch.aspect)
        current.aspect = patch.aspect;
    if (patch.hidden)
        current.hidden = [...patch.hidden];
    if (patch.interaction) {
        current.interaction = JSON.parse(JSON.stringify(patch.interaction));
        const group = patch.interaction.selection?.group ?? figure.interaction?.selection_group;
        if (group)
            for (const p of spec.panels)
                if (p.id !== id && p.figure.interaction?.selection_group === group)
                    state.panels[p.id].interaction!.selection = JSON.parse(JSON.stringify(patch.interaction.selection));
    }
    state.revision++;
}
export function resetDocumentView(spec: DocumentSpec, state: DocumentState, id: string) {
    const panel = spec.panels.find(p => p.id === id);
    if (!panel)
        throw Error('Unknown panel');
    if(panel.figure.three){const v=state.panels[id];v.camera3d=JSON.parse(JSON.stringify(panel.figure.three.camera));v.bounds3d=JSON.parse(JSON.stringify(panel.figure.three.bounds));v.domain=[...v.bounds3d![0]];v.yrange=[...v.bounds3d![1]];state.revision++;return;}
    const domains = linkedPanels(spec, id, 'x').map(id => spec.panels.find(p => p.id === id)!.figure.domain);
    changeDocumentView(spec, state, id, { domain: [Math.min(...domains.map(r => r[0])), Math.max(...domains.map(r => r[1]))], aspect: panel.figure.aspect ?? 'auto' });
    const group = linkedPanels(spec, id, 'y');
    if (group.length === 1)
        changeDocumentView(spec, state, id, { yrange: panel.figure.yrange });
    else {
        const ranges = group.map(id => { const p = spec.panels.find(p => p.id === id)!; return renderPanel(spec, p, { ...state.panels[id], yrange: p.figure.yrange }).yrange; });
        changeDocumentView(spec, state, id, { yrange: [Math.min(...ranges.map(r => r[0])), Math.max(...ranges.map(r => r[1]))] });
    }
}
export function setDocumentParameter(spec: DocumentSpec, state: DocumentState, id: string, value: number) {
    const b = spec.bindings.find(b => b.id === id);
    if (!b || typeof value !== 'number' || !Number.isFinite(value) || value < b.min || value > b.max || (b.fixed && value !== b.value) || (b.choices && !b.choices.some(c => c.value === value)) || (b.step !== null && Math.abs((value - b.min) / b.step - Math.round((value - b.min) / b.step)) > 1e-8))
        throw Error('Invalid bound parameter value');
    for (const target of b.targets)
        state.panels[target.panel].parameters[target.input] = value;
    state.revision++;
}
export function documentSnapshot(spec: DocumentSpec, state: DocumentState, views?: Record<string, Spec>): DocumentSpec {
    const snapshot: DocumentSpec = JSON.parse(JSON.stringify(spec));
    snapshot.active = state.active;
    for (const p of snapshot.panels) {
        const v = state.panels[p.id];
        if (views?.[p.id])
            p.figure = views[p.id];
        else {
            const r = p.figure.three?{domain:v.bounds3d![0],yrange:v.bounds3d![1]}:renderPanel(spec, p, v);
            p.figure = { ...p.figure,...(p.figure.algebra?{algebra:{...p.figure.algebra,initial:JSON.parse(JSON.stringify(v.algebra))}}:{}),...(p.figure.complex_analysis?{complex_analysis:{...p.figure.complex_analysis,initial:JSON.parse(JSON.stringify(v.complex))}}:{}), schema: p.figure.three?'wolfsymb.visual/5':p.figure.plots ? 'wolfsymb.visual/4' : 'wolfsymb.visual/2',...(p.figure.three?{three:{...p.figure.three,clipping:JSON.parse(JSON.stringify(v.planes3d??p.figure.three.clipping??[])),nodes:fieldSnapshot3(p.figure,v),lights:JSON.parse(JSON.stringify(v.lights3d??p.figure.three!.lights??DEFAULT_LIGHTS)),camera:JSON.parse(JSON.stringify(v.camera3d)),bounds:JSON.parse(JSON.stringify(v.bounds3d))},selection3d:v.selection3d??null}:{}), scene: p.figure.scene ?? [], axes: p.figure.axes ?? true, clip_to_view: p.figure.clip_to_view ?? true, aspect: v.aspect ?? 'auto', domain: r.domain, yrange: r.yrange, hidden_layers: [...v.hidden], interaction_state: JSON.parse(JSON.stringify(v.interaction)), inputs: p.figure.inputs.map((input, i) => i ? { ...input, value: v.parameters[input.id] } : input) };
        }
    }
    for (const b of snapshot.bindings)
        b.value = state.panels[b.targets[0].panel].parameters[b.targets[0].input];
    return snapshot;
}
/** Scope every referenced SVG ID; nested panel exports must never share clips. */
export function namespaceSVG(svg: string, prefix: string) {
    const ids = [...svg.matchAll(/ id="([^"]+)"/g)].map(m => m[1]);
    for (const id of new Set(ids)) {
        const escaped = id.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
        svg = svg.replace(new RegExp(' id="' + escaped + '"', 'g'), ' id="' + prefix + id + '"').replace(new RegExp('url\\(#' + escaped + '\\)', 'g'), 'url(#' + prefix + id + ')').replace(new RegExp('href="#' + escaped + '"', 'g'), 'href="#' + prefix + id + '"');
    }
    return svg;
}
function svgRoot(spec: DocumentSpec, content: string, metadata?: unknown) {
    return `<svg xmlns="http://www.w3.org/2000/svg" width="${spec.width}" height="${spec.height}" viewBox="0 0 ${spec.width} ${spec.height}" role="img" aria-label="${escape(spec.title || 'WolfSymb composed figure')}">${metadata ? '<metadata>' + escape(JSON.stringify(metadata)) + '</metadata>' : ''}${content}</svg>`;
}
export function documentDecorations(spec: DocumentSpec, state: DocumentState) {
    const fg = spec.theme === 'dark' ? '#e3e8f0' : '#172236', bg = spec.theme === 'dark' ? '#151e2c' : '#ffffff';
    let svg = `<rect width="${spec.width}" height="${spec.height}" fill="${bg}"/>`;
    if (spec.title)
        svg += mathLabel(spec.title, spec.width / 2, 24, 21, 'middle', fg, spec.width - 40);
    let y = spec.guides_top;
    if (spec.legend === 'shared') {
        const entries = legendEntries(spec), columns = Math.max(1, Math.floor((spec.width - 32) / 280)), cell = (spec.width - 32) / columns;
        entries.forEach((e, i) => {
            const x = 16 + i % columns * cell, cy = y + Math.floor(i / columns) * 34 + 17, hidden = e.targets.every(t => state.panels[t.panel].hidden.includes(t.layer));
            svg += `<g data-legend-key="${e.id}" role="button" tabindex="0" aria-label="${escape('Toggle ' + e.label)}" aria-pressed="${!hidden}" opacity="${hidden ? .35 : 1}"><rect x="${x}" y="${cy - 16}" width="${cell - 8}" height="32" fill="${bg}"/><path d="M${x + 6},${cy}h18" stroke="${escape(e.color)}" stroke-width="2"/>${mathLabel(e.label, x + 32, cy, 16, 'start', fg, cell - 45)}</g>`;
        });
        y += Math.ceil(entries.length / columns) * 34;
    }
    spec.colorbars.forEach((bar, i) => {
        const left = 72, width = spec.width - 144, top = y + 26, id = 'document-colorbar-' + i;
        svg += `<defs><linearGradient id="${id}">${bar.colors.map((c, j) => `<stop offset="${j / (bar.colors.length - 1)}" stop-color="${escape(c)}"/>`).join('')}</linearGradient></defs>`;
        const scope = bar.panels.length ? bar.panels.map(id => spec.panels.find(p => p.id === id)!.name).join(', ') : '';
        svg += mathLabel(bar.label, spec.width / 2, y + 12, 16, 'middle', fg, spec.width - 100);
        svg += `<g data-colorbar="${i}" aria-label="${escape(scope || 'Shared color scale')}"><rect x="${left}" y="${top}" width="${width}" height="10" fill="url(#${id})"/>`;
        for (let tick = 0; tick <= 4; tick++) {
            const x = left + width * tick / 4, value = bar.domain[0] + (bar.domain[1] - bar.domain[0]) * tick / 4;
            svg += `<path d="M${x},${top + 10}v4" stroke="${fg}"/><text x="${x}" y="${top + 28}" text-anchor="middle" fill="${fg}" font-family="system-ui" font-size="11">${escape(numberLabel(value))}</text>`;
        }
        if (scope)
            svg += `<text x="${spec.width / 2}" y="${top + 44}" text-anchor="middle" fill="${fg}" font-family="system-ui" font-size="10">${escape(scope)}</text>`;
        svg += '</g>';
        y += 76;
    });
    return svgRoot(spec, svg);
}
export function renderDocument(spec: DocumentSpec, state = initialDocumentState(spec), preview = false, overrides:Record<string,{svg:string;metadata:Record<string,unknown>;rasterized:string[]}>={}) {
    const results = spec.panels.map(p => {const result=renderPanel(spec,p,state.panels[p.id],preview),override=overrides[p.id];if(override){result.svg=override.svg;result.rasterized=override.rasterized;if(result.three)result.three.metadata=override.metadata;}return {panel:p,result};});
    const rasterized = results.flatMap(({ panel, result }) => result.rasterized.map(id => panel.id + '/' + id));
    const metadata = { schema: spec.schema, renderer: 'wolfviz-document/0.3', precision_bits: 53, figure_size_px: [spec.width, spec.height], theme: spec.theme, trust: 'sampled-and-user-geometry', bindings: spec.bindings.map(b => ({ ...b, value: state.panels[b.targets[0].panel].parameters[b.targets[0].input] })), links: spec.links, colorbars: spec.colorbars, legend: spec.legend, legend_entries: legendEntries(spec), active: state.active, rasterized_layers: rasterized,
        panels: results.map(({ panel, result }) => ({ id: panel.id, name: panel.name, rect: panel.rect, domain: result.domain, yrange: result.yrange, parameters: state.panels[panel.id].parameters, hidden_layers: state.panels[panel.id].hidden, overlay_sources: panel.figure.overlay_sources, sources: panel.figure.layers.map(l => l.source), layers: panel.figure.layers.map((l, i) => ({ id: l.id, label: l.label, color: l.color ?? colors[i], source: l.source })), scene: panel.figure.scene ?? [], plots: panel.figure.plots?.map(packedSummary), data_context: panel.figure.data_context, scales: panel.figure.scales, quality: panel.figure.layers.length ? 'sampled' : 'user_geometry', sampling_algorithm: panel.figure.layers.length ? 'adaptive1d-v1' : null, exclusions: result.data.map(d => d.exclusions), evaluations: result.data.map(d => d.evaluations), warnings: result.data.map(d => d.warnings), unresolved_intervals: result.data.map(d => d.unresolved), algebra:result.algebra,algebra_state:state.panels[panel.id].algebra,complex:result.complex,complex_state:state.panels[panel.id].complex,complex_source:panel.figure.complex_analysis?.function,three:result.three?.metadata,scientific: result.scientific?.diagnostics, label_layout: result.labelLayout })) };
    // Put the decorative guides after panels so even unusually placed insets
    // cannot obscure a shared legend or colorbar.
    const decorations = documentDecorations(spec, state).replace(/^<svg[^>]*>/, '').replace(/<\/svg>$/, '');
    const panels = results.map(({ panel, result }, i) => {
        const [x, y, w, h] = panel.rect, child = namespaceSVG(result.svg, 'panel-' + i + '-').replace('<svg ', '<svg x="' + x + '" y="' + y + '" ');
        return `<g data-panel-id="${escape(panel.id)}">${child}${panel.inset ? `<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="none" stroke="#aab8ca" stroke-width="1"/>` : ''}</g>`;
    }).join('');
    // The opaque canvas background belongs underneath panels, guides above.
    const background = decorations.match(/^<rect[^>]*\/>/)?.[0] ?? '';
    const svg = svgRoot(spec, background + panels + decorations.slice(background.length), metadata);
    return { svg, panels: results, metadata, rasterized };
}
