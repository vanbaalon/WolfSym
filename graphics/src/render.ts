import {algebraOverlay} from './algebra-render';
import {flattenScene} from './scene';
import {pathRange} from './complex-analysis';
import {render3D,type ThreeResult} from './three-render';
import {interactionOverlay} from './interaction-render';
import type { Segment } from './label-layout';
import { renderScene } from './scene-render';
import { Spec, ViewState, Sample, sample, autoRange, evaluate } from './engine';
import { escape, mathLabel } from './math';
import {packedSummary} from './packed';
import { buildPlots, colorValue, type ScientificResult } from './scientific';
import {complexOverlay} from './complex-render';
import { fraction, fromFraction, forward, inverse } from './scales';
export const colors = ['#3067c9', '#b94d31', '#168574', '#8354ac', '#a17e17', '#bd4480', '#4e7c91', '#777777'];
export const margin = { left: 82, right: 28, top: 70, bottom: 64 };
export const compactMargin = { left: 56, right: 12, top: 42, bottom: 50 };
export type RenderOptions = {
    liveRiemann?:boolean;
    legend?: 'all' | 'auto' | 'none';
    compact?: boolean;
    occlusions?: import('./label-layout').Box[];
};
function ticks(lo: number, hi: number, count = 6): number[] {
    const raw = (hi - lo) / count, p = 10 ** Math.floor(Math.log10(raw)), v = raw / p, step = (v <= 1 ? 1 : v <= 2 ? 2 : v <= 5 ? 5 : 10) * p;
    const ts = [];
    for (let k = Math.ceil(lo / step); k * step <= hi && ts.length < 20; k++)
        ts.push(k * step);
    return ts;
}
export function numberLabel(x: number) { return x === 0 ? '0' : Math.abs(x) >= 1e5 || Math.abs(x) < 1e-3 ? x.toExponential(1) : Number(x.toPrecision(5)).toString(); }
export function plotMargin(spec: Spec, options: RenderOptions = {}) {
    const m = options.compact ? compactMargin : margin, count = Math.min(2, spec.plots?.filter(p => p.show_colorbar).length ?? 0);
    if(spec.complex_analysis)return {...m,right:m.right+310};
    return count ? { ...m, right: m.right + count * (options.compact ? 58 : 72) } : m;
}
function axisTicks(r: [
    number,
    number
], scale: import('./scales').Scale | undefined, explicit?: [
    number,
    string
][]) {
    if (explicit)
        return explicit.map(t => t[0]).filter(t => t >= r[0] && t <= r[1]);
    if (scale?.type === 'log') {
        const a = Math.ceil(Math.log10(r[0])), b = Math.floor(Math.log10(r[1]));
        return b - a < 15 && b >= a ? Array.from({ length: b - a + 1 }, (_, i) => 10 ** (a + i)) : ticks(forward(r[0], scale), forward(r[1], scale)).map(v => inverse(v, scale));
    }
    if (scale?.type === 'symlog')
        return ticks(forward(r[0], scale), forward(r[1], scale)).map(v => inverse(v, scale));
    return ticks(...r, scale?.type === 'time' ? 3 : 6);
}
function axisLabel(t: number, scale: import('./scales').Scale | undefined, range: [
    number,
    number
]) { return scale?.type === 'time' ? new Intl.DateTimeFormat('en-GB', { timeZone: scale.timezone ?? 'UTC', month: 'short', day: 'numeric', ...(range[1] - range[0] < 3 * 86400 ? { hour: '2-digit', minute: '2-digit' } : {}) }).format(t * 1000) : numberLabel(t); }
function renderCore(spec: Spec, state: ViewState, preview = spec.quality === 'preview', options: RenderOptions = {}) {
    let scientific: ScientificResult | undefined;
    if (spec.schema === 'wolfsymb.visual/4') {
        let y = state.yrange ?? (spec.complex_analysis?pathRange(state.complex!,1):spec.yrange) ?? [-1, 1], domain: [
            number,
            number
        ] = [...state.domain];
        const equalCamera = () => {
            if ((state.aspect ?? spec.aspect) !== 'equal' || [spec.scales?.x, spec.scales?.y].some(s => s && s.type !== 'linear' && s.type !== 'time'))
                return;
            const m = plotMargin(spec, options), pw = spec.width - m.left - m.right, ph = spec.height - m.top - m.bottom, sx = pw / (domain[1] - domain[0]), sy = ph / (y[1] - y[0]);
            if (sx > sy) {
                const mid = (domain[0] + domain[1]) / 2, span = pw / sy;
                domain = [mid - span / 2, mid + span / 2];
            }
            else {
                const mid = (y[0] + y[1]) / 2, span = ph / sx;
                y = [mid - span / 2, mid + span / 2];
            }
        };
        equalCamera();
        scientific = buildPlots(spec, state, domain, y, preview, plotMargin(spec, options));
        if (state.yrange === null && spec.plots?.every(p => p.kind === 'series' || p.kind === 'parametric') && spec.plots.some(p => p.program || p.data?.length)) {
            y = scientific.bounds.y;
            equalCamera();
            scientific = buildPlots(spec, state, domain, y, preview, plotMargin(spec, options));
        }
        const base = { ...spec, source_scene: spec.source_scene ?? spec.scene ?? [], scientific_diagnostics: scientific.diagnostics, scene: [...scientific.scene, ...(spec.scene ?? [])] };
        const result = renderBasic(base, { ...state, domain, yrange: y }, preview, options);
        let bars = '';
        const m = plotMargin(spec, options), h = spec.height - m.top - m.bottom;
        scientific.colorbars.forEach((p, i) => {
            const scale = p.color_scale!, x = spec.width - m.right + 16 + i * (options.compact ? 58 : 72);
            bars += `<g data-scientific-colorbar="${escape(p.id)}">`;
            if (scale.norm === 'categorical') {
                const labels = scale.labels ?? scale.colors.map((_, i) => String(i)), step = h / labels.length;
                labels.forEach((label, k) => { bars += `<rect x="${x}" y="${m.top + k * step}" width="10" height="${step}" fill="${scale.colors[k]}"/>`; if (k % Math.max(1, Math.ceil(12 / step)) !== 0 && k !== labels.length - 1)
                    return; label = label.length > 9 ? label.slice(0, 8) + '…' : label; bars += `<text x="${x + 14}" y="${m.top + (k + .5) * step + 3}" font-size="10" fill="currentColor">${escape(label)}</text>`; });
                bars += '</g>';
                return;
            }
            for (let k = 0; k < 64; k++) {
                const t = k / 63, v = scale.norm === 'log' ? Math.exp(Math.log(scale.domain[0]) * (1 - t) + Math.log(scale.domain[1]) * t) : scale.norm === 'symlog' ? inverse(forward(scale.domain[0], { type: 'symlog', threshold: scale.threshold }) * (1 - t) + forward(scale.domain[1], { type: 'symlog', threshold: scale.threshold }) * t, { type: 'symlog', threshold: scale.threshold }) : scale.domain[0] * (1 - t) + scale.domain[1] * t, c = colorValue(v, scale);
                bars += `<rect x="${x}" y="${m.top + h * (1 - t) - h / 64}" width="10" height="${h / 64 + 1}" fill="rgb(${c.slice(0, 3).join(',')})"/>`;
            }
            for (const [v, t] of [[scale.domain[0], 1], [scale.domain[1], 0]])
                bars += `<text x="${x + 14}" y="${m.top + h * t + 4}" font-size="10" fill="currentColor">${escape(numberLabel(v))}</text>`;
            bars += '</g>';
        });
        return { ...result, svg: result.svg.slice(0, -6) + bars + '</svg>', scientific };
    }
    return { ...renderBasic(spec, state, preview, options), scientific };
}
function renderBasic(spec: Spec, state: ViewState, preview: boolean, options: RenderOptions) {
    let domain: [
        number,
        number
    ] = [...state.domain];
    let data = spec.layers.map(l => sample(l, spec.inputs[0].id, domain, state.parameters, preview));
    const shown = data.filter((_, i) => !state.hidden.includes(spec.layers[i].id));
    let yrange: [
        number,
        number
    ] = state.yrange ?? (spec.layers.length ? autoRange(shown) : spec.yrange ?? [-1, 1]);
    const W = spec.width, H = spec.height, m = plotMargin(spec, options), pw = W - m.left - m.right, ph = H - m.top - m.bottom;
    if ((state.aspect ?? spec.aspect) === 'equal' && ![spec.scales?.x, spec.scales?.y].some(s => s && s.type !== 'linear' && s.type !== 'time')) {
        const sx = pw / (domain[1] - domain[0]), sy = ph / (yrange[1] - yrange[0]);
        if (sx > sy) {
            const mid = (domain[0] + domain[1]) / 2, span = pw / sy;
            domain = [mid - span / 2, mid + span / 2];
        }
        else {
            const mid = (yrange[0] + yrange[1]) / 2, span = ph / sx;
            yrange = [mid - span / 2, mid + span / 2];
        }
        if (domain[0] !== state.domain[0] || domain[1] !== state.domain[1])
            data = spec.layers.map(l => sample(l, spec.inputs[0].id, domain, state.parameters, preview));
    }
    const [lo, hi] = domain, [yl, yh] = yrange;
    const X = (x: number) => m.left + fraction(x, domain, spec.scales?.x) * pw, Y = (y: number) => H - m.bottom - fraction(y, yrange, spec.scales?.y) * ph;
    const dark = spec.theme === 'dark', fg = dark ? '#e3e8f0' : '#172236', bg = dark ? '#151e2c' : '#ffffff', grid = dark ? '#2c394d' : '#e8edf3';
    const curveSegments: Segment[] = [];
    data.forEach((sample, i) => {
        if (state.hidden.includes(spec.layers[i].id))
            return;
        for (const segment of sample.segments)
            for (let j = 1; j < segment.length; j++) {
                const projected = (p: [
                    number,
                    number
                ]): [
                    number,
                    number
                ] => [X(p[0]), Math.max(-1e7, Math.min(1e7, Y(p[1])))];
                curveSegments.push({ a: projected(segment[j - 1]), b: projected(segment[j]), padding: 1.05 });
            }
    });
    const scene = renderScene(spec.scene ?? [], { width: W, height: H, left: m.left, top: m.top, plotWidth: pw, plotHeight: ph, domain, yrange, project: (p) => [X(p[0]), Y(p[1])], nonlinear: [spec.scales?.x, spec.scales?.y].some(s => s && s.type !== 'linear' && s.type !== 'time'), foreground: fg, curveSegments, occlusions: options.occlusions, clipToView: spec.clip_to_view !== false });
    let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Georgia,serif" font-size="13" color="${fg}" role="img" aria-label="${escape(spec.title || (spec.layers.length ? 'WolfSymb function plot' : 'WolfSymb graphics'))}"><metadata>${escape(JSON.stringify({ schema: spec.schema, renderer: spec.schema === 'wolfsymb.visual/4' ? 'wolfviz-svg/0.4' : spec.schema === 'wolfsymb.visual/2' ? 'wolfviz-svg/0.2' : 'wolfviz-svg/0.1', quality: spec.plots?.length ? 'sampled-or-supplied-data' : spec.layers.length ? 'sampled' : 'user_geometry', precision_bits: 53, sampling_algorithm: spec.layers.length ? 'adaptive1d-v1' : null, sampling_budget: spec.layers.length ? (preview ? 1800 : 8192) : 0, evaluations: data.map(s => s.evaluations), unresolved_intervals: data.map(s => s.unresolved), exclusions: data.map(s => s.exclusions), figure_size_px: [W, H], theme: spec.theme, hidden_layers: state.hidden, parameters: state.parameters, domain, yrange, aspect: state.aspect ?? spec.aspect ?? 'auto', scene: spec.source_scene ?? spec.scene ?? [], scientific: spec.scientific_diagnostics, plots: spec.plots?.map(packedSummary), scales: spec.scales, data_context: spec.data_context, interaction:state.interaction, interaction_config:spec.interaction, overlay_sources: spec.overlay_sources, sources: spec.layers.map(l => l.source), rasterized_layers: spec.complex_analysis?state.complex?.riemann?.enabled?[]:[...flattenScene(spec.source_scene??spec.scene??[]).filter(n=>n.kind==='image').map(n=>n.id),...spec.complex_analysis.function.kind==='native'&&!state.complex?.riemann?.enabled?['complex:domain-colour']:[]]:scene.rasterized, label_layout: { algorithm: 'candidates-grid-v2', placements: scene.labelLayout }, math_fonts: 'MathJax TeX SVG paths', warnings: data.map(s => s.warnings) }))}</metadata><rect width="${W}" height="${H}" fill="${bg}"/><defs><clipPath id="wolfviz-plot"><rect x="${m.left}" y="${m.top}" width="${pw}" height="${ph}"/></clipPath></defs>`;
    svg += mathLabel(spec.title || spec.layers[0]?.label || '\\text{Graphics}', W / 2, options.compact ? 22 : 29, options.compact ? 16 : spec.theme === 'talk' ? 23 : 20, 'middle', fg, W - 50);
    if (spec.layers.length && !options.compact && options.legend !== 'none' && (spec.layers.length > 1 || options.legend === 'all')) {
        const cell = pw / spec.layers.length;
        spec.layers.forEach((l, i) => {
            const x = m.left + i * cell;
            svg += `<g data-layer-legend="${escape(l.id)}" role="button" tabindex="0" aria-label="${escape('Toggle ' + l.label)}" aria-pressed="${!state.hidden.includes(l.id)}" opacity="${state.hidden.includes(l.id) ? .35 : 1}"><rect x="${x}" y="37" width="${cell}" height="30" fill="${bg}"/><path d="M${x},53h18" stroke="${l.color ?? colors[i]}" stroke-width="2"/>` + mathLabel(l.label, x + 24, 53, 15, 'start', fg, Math.max(12, cell - 30)) + '</g>';
        });
    }
    if (spec.axes !== false) {
        for (const t of axisTicks(domain, spec.scales?.x, spec.ticks?.x)) {
            svg += `<path d="M${X(t)},${m.top}V${H - m.bottom}" stroke="${grid}"/><text x="${X(t)}" y="${H - m.bottom + (options.compact ? 17 : 24)}" fill="${fg}" text-anchor="middle"${options.compact ? ' font-size="10"' : ''}>${escape(spec.ticks?.x?.find(v => v[0] === t)?.[1] ?? axisLabel(t, spec.scales?.x, domain))}</text>`;
        }
        for (const t of axisTicks(yrange, spec.scales?.y, spec.ticks?.y)) {
            svg += `<path d="M${m.left},${Y(t)}H${W - m.right}" stroke="${grid}"/><text x="${m.left - 12}" y="${Y(t) + 4}" fill="${fg}" text-anchor="end"${options.compact ? ' font-size="10"' : ''}>${escape(spec.ticks?.y?.find(v => v[0] === t)?.[1] ?? axisLabel(t, spec.scales?.y, yrange))}</text>`;
        }
        svg += `<rect x="${m.left}" y="${m.top}" width="${pw}" height="${ph}" fill="none" stroke="${fg}" stroke-width="1"/>`;
        svg += mathLabel(spec.xlabel, W / 2, H - 15, options.compact ? 14 : 18, 'middle', fg);
        svg += `<g transform="translate(${options.compact ? 12 : 22} ${m.top + ph / 2}) rotate(-90)">${mathLabel(spec.ylabel, 0, 0, options.compact ? 12 : 18, 'middle', fg)}</g>`;
    }
    svg += '<g clip-path="url(#wolfviz-plot)">';
    data.forEach((s, i) => {
        const layer = spec.layers[i];
        if (state.hidden.includes(layer.id))
            return;
        const color = layer.color ?? colors[i];
        for (const x of s.exclusions) {
            svg += `<path d="M${X(x)},${m.top}V${H - m.bottom}" stroke="${fg}" opacity="0.32" stroke-dasharray="4 5"/>`;
        }
        for (const [a, b] of s.unresolved.slice(0, 256)) {
            svg += `<rect x="${X(a)}" y="${m.top}" width="${Math.max(.5, X(b) - X(a))}" height="${ph}" fill="#d4a349" opacity="0.15"/>`;
        }
        for (const segment of s.segments) {
            const d = segment.map((p, j) => `${j ? 'L' : 'M'}${X(p[0]).toFixed(3)},${Math.max(-1e7, Math.min(1e7, Y(p[1]))).toFixed(3)}`).join(' ');
            svg += `<path data-layer="${escape(layer.id)}" d="${d}" fill="none" stroke="${color}" stroke-width="2.1" stroke-linejoin="round"/>`;
        }
        for (const x of s.exclusions) {
            const eps = (hi - lo) * 1e-6, vl = evaluate(layer.program, { ...state.parameters, [spec.inputs[0].id]: x - eps })[layer.output], vr = evaluate(layer.program, { ...state.parameters, [spec.inputs[0].id]: x + eps })[layer.output];
            if (Number.isFinite(vl) && Number.isFinite(vr) && Math.abs(vl - vr) < 1e-3 * (1 + Math.abs(vl)))
                svg += `<circle cx="${X(x)}" cy="${Y((vl + vr) / 2)}" r="4.5" fill="${bg}" stroke="${color}" stroke-width="2"><title>Excluded point; finite limit estimated from samples</title></circle>`;
        }
    });
    svg += '</g>' + scene.svg + '</svg>';
    return { svg, data, yrange, domain, rasterized: scene.rasterized, labelLayout: scene.labelLayout, labelObstacles: scene.labelObstacles };
}

export type RenderResult=ReturnType<typeof renderCore>&{three?:ThreeResult;algebra?:ReturnType<typeof algebraOverlay>['report'];complex?:ReturnType<typeof complexOverlay>['report'];riemann?:ReturnType<typeof complexOverlay>['riemann']};
export function render(spec:Spec,state:ViewState,preview=spec.quality==='preview',options:RenderOptions={}):RenderResult{if(spec.three)return render3D(spec,state,preview,options);const result:RenderResult=renderCore(spec.complex_analysis?{...spec,scene:[],source_scene:spec.scene,...state.complex?.riemann?.enabled?{axes:false}:{}}:spec,state,preview,options);if(spec.algebra){const diagram=algebraOverlay(spec,state,result.domain,result.yrange,plotMargin(spec,options));result.svg=result.svg.slice(0,-6)+diagram.svg+'</svg>';result.algebra=diagram.report;}if(spec.complex_analysis){const lab=complexOverlay(spec,state,result.domain,result.yrange,plotMargin(spec,options),preview,options.liveRiemann);result.svg=result.svg.slice(0,-6)+lab.svg+'</svg>';result.complex=lab.report;result.riemann=lab.riemann;result.rasterized.push(...lab.rasterized);result.labelLayout.push(...lab.annotations.labelLayout);result.labelObstacles.push(...lab.annotations.labelObstacles);}const end=result.svg.lastIndexOf('</svg>');result.svg=result.svg.slice(0,end)+interactionOverlay(spec,state,result,options)+result.svg.slice(end);return result;}
