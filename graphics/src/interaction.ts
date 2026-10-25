import {validateAlgebraState} from './algebra-model';
import {flatten3,validateThreeView} from './three-model';
import {validateComplexState} from './complex-model';
/** Bounded, portable interaction state. It never executes user source. */
import type { Spec, ViewState } from './engine';
export type Probe = {
    id: string;
    x: number;
    y: number;
};
export type Selection = {
    group: string;
    ids: string[];
} | null;
export type InteractionState = {
    selection: Selection;
    probes: Probe[];
};
export type Interaction = {
    selection_group?: string;
    locators?: {
        id: string;
        label: string;
        x: string;
        y: string;
    }[];
    probes?: Probe[];
    animation?: {
        input: string;
        seconds: number;
        loop: boolean;
    };
};
export type Journal<T> = {
    version: 1;
    cursor: number;
    entries: {
        label: string;
        state: T;
    }[];
};
const clone = <T>(v: T): T => JSON.parse(JSON.stringify(v));
const finite = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v) && Math.abs(v) <= 1e100;
const text = (v: unknown, n = 128): v is string => typeof v === 'string' && v.length > 0 && v.length <= n;
function fail(): never { throw Error('Malformed interaction state or history'); }
export function validateInteractionState(v: any) {
    if (JSON.stringify(v).length > 4096)
        fail();
    if (!v || !Array.isArray(v.probes) || v.probes.length > 16 || new Set(v.probes.map((p: any) => p?.id)).size !== v.probes.length)
        fail();
    for (const p of v.probes)
        if (!p || !text(p.id) || !finite(p.x) || !finite(p.y))
            fail();
    if (v.selection !== null && (!v.selection || !text(v.selection.group) || !Array.isArray(v.selection.ids) || v.selection.ids.length > 256 || new Set(v.selection.ids).size !== v.selection.ids.length || !v.selection.ids.every((id: any) => text(id, 256))))
        fail();
}
export function validateView(spec: Spec, v: any) {
    if(spec.algebra)validateAlgebraState(spec.algebra,v?.algebra);
    if(spec.complex_analysis)validateComplexState(spec.complex_analysis,v?.complex);
    if(!v||!Number.isInteger(v.revision)||v.revision<0)fail();
    if (!v || !Array.isArray(v.domain) || v.domain.length !== 2 || !v.domain.every(finite) || v.domain[1] - v.domain[0] < Math.max(1, Math.abs(v.domain[0]), Math.abs(v.domain[1])) * 1e-14 || v.yrange !== null && (!Array.isArray(v.yrange) || v.yrange.length !== 2 || !v.yrange.every(finite) || v.yrange[1] - v.yrange[0] < Math.max(1, Math.abs(v.yrange[0]), Math.abs(v.yrange[1])) * 1e-14))
        fail();
    for (const [axis, r] of [['x', v.domain], ['y', v.yrange]] as const)
        if (r && spec.scales?.[axis]?.type === 'log' && r[0] <= 0)
            fail();
    if (!['auto', 'equal', undefined].includes(v.aspect) || !v.parameters || Object.keys(v.parameters).length !== spec.inputs.length - Number(!!spec.inputs.length))
        fail();
    for (const p of spec.inputs.slice(1)) {
        const n = v.parameters[p.id];
        if (!finite(n) || n < p.min! || n > p.max! || p.fixed && n !== p.value || p.step != null && Math.abs((n - p.min!) / p.step - Math.round((n - p.min!) / p.step)) > 1e-8 || p.choices && !p.choices.some(c => c.value === n))
            fail();
    }
    const ids = new Set([...spec.layers, ...spec.plots ?? [],...spec.three?flatten3(spec.three.nodes):[]].map(p => p.id));
    if(spec.three)validateThreeView(spec,v);
    if (!Array.isArray(v.hidden) || v.hidden.length > (spec.three?128:64) || new Set(v.hidden).size !== v.hidden.length || v.hidden.some((id: string) => !ids.has(id)))
        fail();
    if (v.interaction)
        validateInteractionState(v.interaction);
}
export function validateInteractions(s: Spec) {
    const c = s.interaction;
    if (s.interaction !== undefined) {
        if (!c || typeof c !== 'object' || Array.isArray(c))
            fail();
        if (c.selection_group !== undefined && !text(c.selection_group))
            fail();
        const inputs = new Map(s.inputs.slice(1).filter(p => !p.fixed).map(p => [p.id, p]));
        if (c.locators !== undefined) {
            if (!Array.isArray(c.locators) || c.locators.length > 8 || new Set(c.locators.map(l => l.id)).size !== c.locators.length)
                fail();
            for (const l of c.locators)
                if (!l || !text(l.id) || !text(l.label, 4096) || !inputs.has(l.x) || !inputs.has(l.y) || l.x === l.y)
                    fail();
        }
        if (c.probes)
            validateInteractionState({ probes: c.probes, selection: null });
        if (c.animation && (!inputs.has(c.animation.input) || !finite(c.animation.seconds) || c.animation.seconds < .1 || c.animation.seconds > 3600 || typeof c.animation.loop !== 'boolean'))
            fail();
    }
    if (s.interaction_state !== undefined)
        validateInteractionState(s.interaction_state);
    if (s.interaction_history !== undefined)
        validateJournal(s.interaction_history, v => validateView(s, v));
}
export function validateJournal<T>(j: any, check: (v: T) => void): asserts j is Journal<T> {
    if (!j || j.version !== 1 || !Array.isArray(j.entries) || j.entries.length < 1 || j.entries.length > 64 || !Number.isInteger(j.cursor) || j.cursor < 0 || j.cursor >= j.entries.length || JSON.stringify(j).length > 131072)
        fail();
    j.entries.forEach((e: any) => { if (!e || !text(e.label))
        fail(); check(e.state); });
}
export function interactionState(s: Spec): InteractionState { return clone(s.interaction_state ?? { selection: null, probes: s.interaction?.probes ?? [] }); }
export function viewValue(s: ViewState) { const v = clone(s); v.revision = 0; return v; }
export function boundedValue(p: {
    min?: number;
    max?: number;
    step?: number | null;
    choices?: {
        value: number;
        label: string;
    }[];
}, value: number) {
    if(!finite(value))throw Error('Expected a finite control value');
    let n = Math.max(p.min!, Math.min(p.max!, value));
    if (p.choices)
        n = p.choices.reduce((a, b) => Math.abs(b.value - n) < Math.abs(a.value - n) ? b : a).value;
    else if (p.step)
        n = p.min! + Math.round((n - p.min!) / p.step) * p.step;
    return Math.max(p.min!, Math.min(p.max!, n));
}
export class History<T> {
    journal: Journal<T>;
    private time = 0;
    constructor(initial: T, saved?: Journal<T>) { if (JSON.stringify(initial).length > 120000)
        throw Error('Interaction state exceeds replay budget'); this.journal = clone(saved ?? { version: 1, cursor: 0, entries: [{ label: 'Initial', state: initial }] }); }
    record(label: string, value: T, coalesce = false) {
        const j = this.journal, v = clone(value), now = Date.now();
        if (JSON.stringify(v).length > 120000)
            throw Error('Interaction state exceeds replay budget');
        if (JSON.stringify(j.entries[j.cursor].state) === JSON.stringify(v))
            return;
        j.entries.splice(j.cursor + 1);
        if (coalesce && j.cursor > 0 && now - this.time < 500 && j.entries[j.cursor].label === label)
            j.entries[j.cursor] = { label, state: v };
        else {
            j.entries.push({ label, state: v });
            j.cursor++;
        }
        this.time = now;
        while (j.entries.length > 1 && (j.entries.length > 64 || JSON.stringify(j).length > 131072)) {
            j.entries.shift();
            j.cursor--;
        }
    }
    step(delta: number): T { this.journal.cursor = Math.max(0, Math.min(this.journal.entries.length - 1, this.journal.cursor + delta)); this.time = 0; return clone(this.journal.entries[this.journal.cursor].state); }
    at(index: number): T { this.journal.cursor = Math.max(0, Math.min(this.journal.entries.length - 1, index)); return clone(this.journal.entries[this.journal.cursor].state); }
    snapshot() { return clone(this.journal); }
}
