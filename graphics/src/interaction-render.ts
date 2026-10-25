import type { Spec, ViewState } from './engine';
import type { RenderResult, RenderOptions } from './render';
import { plotMargin, numberLabel } from './render';
import { fraction } from './scales';
import { escape } from './math';
import { sampleValue, component } from './scientific';
import { evaluate } from './engine';
export function probeValues(spec: Spec, state: ViewState, x: number, y: number) {
    const values: Record<string, unknown> = { x, y, quality: 'sampled_float64' };
    for (const p of spec.plots ?? []) {
        if (state.hidden.includes(p.id) || !p.program)
            continue;
        const r = sampleValue(p, state.parameters, x, y);
        values[p.id] = r ? { outputs: r.outputs, component: component(r.outputs[0], p.component) } : { status: 'undefined_or_masked' };
    }
    for (const l of spec.layers) {
        if (state.hidden.includes(l.id))
            continue;
        try {
            const all = evaluate(l.program, { ...state.parameters, [spec.inputs[0].id]: x });
            const valid = l.guards.every(g => g.kind === 'nonzero' ? all[g.node] !== 0 : g.kind === 'positive' ? all[g.node] > 0 : all[g.node] >= 0);
            values[l.id] = valid && Number.isFinite(all[l.output]) ? all[l.output] : { status: 'undefined_or_masked' };
        }
        catch {
            values[l.id] = { status: 'undefined_or_masked' };
        }
    }
    return values;
}
export function interactionOverlay(spec: Spec, state: ViewState, result: RenderResult, options?: RenderOptions) {
    const m = plotMargin(spec, options), pw = spec.width - m.left - m.right, ph = spec.height - m.top - m.bottom;
    const X = (x: number) => m.left + fraction(x, result.domain, spec.scales?.x) * pw, Y = (y: number) => spec.height - m.bottom - fraction(y, result.yrange, spec.scales?.y) * ph;
    const inside = (x: number, y: number) => Number.isFinite(X(x)) && Number.isFinite(Y(y)) && X(x) >= m.left && X(x) <= m.left + pw && Y(y) >= m.top && Y(y) <= m.top + ph;
    let svg = '<g data-interaction-overlay="true">';
    const selection = state.interaction?.selection;
    if (selection && selection.group === (spec.interaction?.selection_group ?? 'local'))
        for (const h of result.scientific?.hits ?? []) {
            const p = spec.plots?.find(p => p.id === h.layer);
            if (p?.kind === 'series' && selection.ids.includes(h.id) && !state.hidden.includes(h.layer) && inside(h.x, h.y))
                svg += `<circle data-selected-id="${escape(h.id)}" cx="${X(h.x)}" cy="${Y(h.y)}" r="7" fill="none" stroke="#ce6a00" stroke-width="2.5"/>`;
        }
    for (const p of state.interaction?.probes ?? [])
        if (inside(p.x, p.y))
            svg += `<g data-probe-id="${escape(p.id)}" role="button" tabindex="0" aria-label="${escape(p.id)}"><path d="M${X(p.x) - 9},${Y(p.y)}h18M${X(p.x)},${Y(p.y) - 9}v18" stroke="#8354ac" stroke-width="1.5"/><circle cx="${X(p.x)}" cy="${Y(p.y)}" r="5" fill="white" stroke="#8354ac"/><title>${escape(p.id + ': x=' + numberLabel(p.x) + ', y=' + numberLabel(p.y))}</title></g>`;
    for (const l of spec.interaction?.locators ?? []) {
        const x = state.parameters[l.x], y = state.parameters[l.y];
        if (inside(x, y))
            svg += `<g data-locator-id="${escape(l.id)}" role="slider" tabindex="0" aria-label="${escape(l.label)}" aria-valuetext="${escape('x=' + numberLabel(x) + ', y=' + numberLabel(y))}" style="cursor:move"><circle cx="${X(x)}" cy="${Y(y)}" r="9" fill="white" stroke="#168574" stroke-width="2"/><path d="M${X(x) - 5},${Y(y)}h10M${X(x)},${Y(y) - 5}v10" stroke="#168574"/></g>`;
    }
    return svg + '</g>';
}
