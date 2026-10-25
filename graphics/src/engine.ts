import {specBudget} from './packed';
import {validateAlgebra,type AlgebraConfig,type AlgebraState} from './algebra-model';
import { initialFields3, type Plane3,type FieldControl3 } from './three-fields-model';
import {validateComplex,type ComplexConfig,type ComplexState} from './complex-model';
import {DEFAULT_LIGHTS,type Light3,validateThree,type ThreeSpec,type Camera3,type Bounds3} from './three-model';
import {validateInteractions,interactionState,type Interaction,type InteractionState,type Journal} from './interaction';
import { validateScene } from './scene';
import type { SceneNode } from './scene';
import {validateScientific,type Plot} from './scientific-model';
import type {Scale} from './scales';
/** Restricted, deterministic numeric runtime shared by browser and export. */
export type Instruction = {
    op: string;
    args?: number[];
    value?: number;
    id?: string;
    exact?: string;
};
export type Guard = {
    kind: 'nonzero' | 'positive' | 'nonnegative';
    node: number;
    root: number | null;
};
export type Input = {
    id: string;
    name: string;
    latex: string;
    min?: number;
    max?: number;
    value?: number;
    step?: number | null;
    fixed?: boolean;
    choices?:{value:number;label:string}[];
};
export type Layer = {
    id: string;
    color?: string;
    label: string;
    program: Instruction[];
    output: number;
    guards: Guard[];
    exclusions: number[];
    source: {
        expression: string;
        latex: string;
        expression_hash: string;
        context_hash: string;
    };
};
export type Spec = {
    algebra?:AlgebraConfig;
    complex_analysis?:ComplexConfig;
    three?:ThreeSpec;
    selection3d?:string|null;
    schema: string;
    interaction?:Interaction;
    interaction_state?:InteractionState;
    interaction_history?:Journal<ViewState>;
    overlay_sources?: unknown[];
    scene?: SceneNode[];
    axes?: boolean;
    aspect?: 'auto' | 'equal';
    clip_to_view?: boolean;
    title: string;
    xlabel: string;
    ylabel: string;
    width: number;
    height: number;
    domain: [
        number,
        number
    ];
    yrange: [
        number,
        number
    ] | null;
    inputs: Input[];
    layers: Layer[];
    hidden_layers?: string[];
    theme: string;
    quality: string;
    plots?:Plot[];
    scales?:{x:Scale;y:Scale};
    ticks?:{x?:[number,string][];y?:[number,string][]};
    units?:{x?:string;y?:string};
    data_context?:Record<string,unknown>;
    scientific_diagnostics?:unknown;
    source_scene?:SceneNode[];
};
export type Point = [
    number,
    number
];
export type Sample = {
    segments: Point[][];
    evaluations: number;
    unresolved: [
        number,
        number
    ][];
    exclusions: number[];
    warnings: string[];
};
export type ViewState = {
    algebra?:AlgebraState;
    complex?:ComplexState;
    planes3d?:Plane3[];fields3d?:Record<string,FieldControl3>;
    lights3d?:Light3[];
    camera3d?:Camera3;
    bounds3d?:Bounds3;
    selection3d?:string|null;
    interaction?:InteractionState;
    aspect?: 'auto' | 'equal';
    domain: [
        number,
        number
    ];
    yrange: [
        number,
        number
    ] | null;
    parameters: Record<string, number>;
    hidden: string[];
    revision: number;
};
const unary: Record<string, (x: number) => number> = Object.fromEntries(['sin', 'cos', 'tan', 'exp', 'log', 'abs', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh'].map(k => [k, (Math as any)[k]]));
const allowed = new Set(['number', 'input', 'add', 'mul', 'pow', ...Object.keys(unary)]);
const fail = (): never => { throw Error('Malformed or unsupported VisualSpec v1'); };
const finite = (x: unknown): x is number => typeof x === 'number' && Number.isFinite(x) && Math.abs(x) <= 1e100;
const text = (x: unknown, n = 4096): x is string => typeof x === 'string' && x.length <= n;
export function validRange(r: any): r is [
    number,
    number
] { return Array.isArray(r) && r.length === 2 && r.every(finite) && r[1] > r[0] && (r[1] - r[0]) >= Math.max(1, Math.abs(r[0]), Math.abs(r[1])) * 1e-14; }
export function validate(s: any): asserts s is Spec {
    if(s?.algebra!==undefined)validateAlgebra(s);
    if(s?.complex_analysis!==undefined){validateComplex(s);validateInteractions(s);}
    if(s?.three!==undefined&&s.schema!=='wolfsymb.visual/5')throw Error('3D nodes require VisualSpec v5');
    if(s?.schema==='wolfsymb.visual/5'){
        validateThree(s);const base={...s,schema:'wolfsymb.visual/2',hidden_layers:[],interaction_history:undefined,three:undefined,scene:[{kind:'point',id:'validation',name:'validation',coordinates:'data',transform:[1,0,0,1,0,0],clip:null,metadata:{},style:{opacity:0},position:[0,0]}]};validate(base);validateInteractions(s);return;
    }
    if(s?.schema==='wolfsymb.visual/4') {
        validateScientific(s);
        const base={...s,complex_analysis:undefined,schema:'wolfsymb.visual/2',hidden_layers:(s.hidden_layers??[]).filter((id:string)=>s.layers.some((l:any)=>l.id===id))};
        if(!base.scene?.length&&!base.layers.length)base.scene=[{kind:'point',id:'validation',name:'validation',coordinates:'data',transform:[1,0,0,1,0,0],clip:null,metadata:{},style:{opacity:0},position:[0,0]}];
        validate(base);return;
    }
    if (!s || JSON.stringify(s).length > specBudget(s) || !['wolfsymb.visual/1', 'wolfsymb.visual/2'].includes(s.schema))
        fail();
    if (!['title', 'xlabel', 'ylabel'].every(k => text(s[k])) || !['paper', 'explore', 'dark', 'talk'].includes(s.theme) || !['preview', 'adaptive'].includes(s.quality))
        fail();
    if (!['width', 'height'].every(k => Number.isInteger(s[k]) && s[k] >= 240 && s[k] <= 2400) || !validRange(s.domain) || (s.yrange !== null && !validRange(s.yrange)))
        fail();
    validateInteractions(s);
    const v2 = s.schema === 'wolfsymb.visual/2';
    if (!v2 && 'scene' in s)
        fail();
    if (v2) {
        validateScene(s.scene);
        if (typeof s.axes !== 'boolean' || typeof s.clip_to_view !== 'boolean' || !['auto', 'equal'].includes(s.aspect))
            fail();
    }
    if (!Array.isArray(s.inputs) || s.inputs.length < (v2 && Array.isArray(s.layers) && !s.layers.length ? 0 : 1) || s.inputs.length > 17 || !Array.isArray(s.layers) || s.layers.length < (v2 ? 0 : 1) || s.layers.length > 8)
        fail();
    if (!s.layers.length && !s.scene?.length)
        fail();
    const ids = new Set<string>();
    s.inputs.forEach((v: any, i: number) => {
        if (!v || !text(v.id, 128) || !text(v.name) || !text(v.latex) || ids.has(v.id))
            fail();
        ids.add(v.id);
        if(v.choices&&(!i||!Array.isArray(v.choices)||v.choices.length<2||v.choices.length>64||new Set(v.choices.map((c:any)=>c.value)).size!==v.choices.length||!v.choices.some((c:any)=>c.value===v.value)||v.choices.some((c:any)=>!finite(c.value)||c.value<v.min||c.value>v.max||!text(c.label,256))))fail();
        if (i && (!['min', 'max', 'value'].every(k => finite(v[k])) || v.min >= v.max || v.value < v.min || v.value > v.max || (v.step !== null && (!finite(v.step) || v.step <= 0))))
            fail();
    });
    const layerIds = new Set<string>();
    for (const l of s.layers) {
        if (l?.color !== undefined && (typeof l.color !== 'string' || !/^(?:#[0-9a-fA-F]{3}|#[0-9a-fA-F]{4}|#[0-9a-fA-F]{6}|#[0-9a-fA-F]{8}|[a-zA-Z]{1,24})$/.test(l.color)))
            fail();
        if (!l || !text(l.id, 128) || layerIds.has(l.id) || !text(l.label) || !l.source || !['expression', 'latex', 'expression_hash', 'context_hash'].every(k => text(l.source[k])))
            fail();
        layerIds.add(l.id);
        if (!Array.isArray(l.program) || l.program.length < 1 || l.program.length > 512)
            fail();
        const depths: number[] = [];
        l.program.forEach((n: any, i: number) => {
            if (!n || !allowed.has(n.op))
                fail();
            const args = n.args ?? [];
            if (!Array.isArray(args) || args.length > 64 || args.some((j: any) => !Number.isInteger(j) || j < 0 || j >= i))
                fail();
            if (n.op === 'number') {
                if (!finite(n.value) || args.length)
                    fail();
            }
            else if (n.op === 'input') {
                if (!ids.has(n.id) || args.length)
                    fail();
            }
            else if (n.op === 'add' || n.op === 'mul') {
                if (!args.length)
                    fail();
            }
            else if (args.length !== (n.op === 'pow' ? 2 : 1))
                fail();
            depths.push(1 + Math.max(0, ...args.map((j: number) => depths[j])));
            if (depths[i] > 64)
                fail();
        });
        if (!Number.isInteger(l.output) || l.output < 0 || l.output >= l.program.length || !Array.isArray(l.guards) || l.guards.length > 64 || !Array.isArray(l.exclusions) || l.exclusions.length > 128 || !l.exclusions.every(finite))
            fail();
        for (const g of l.guards) {
            if (!g || !['nonzero', 'positive', 'nonnegative'].includes(g.kind) || !Number.isInteger(g.node) || g.node < 0 || g.node >= l.program.length)
                fail();
            if (g.root !== null && (!Number.isInteger(g.root) || g.root < 0 || g.root >= l.program.length))
                fail();
        }
    }
    if (s.hidden_layers !== undefined && (!Array.isArray(s.hidden_layers) || new Set(s.hidden_layers).size !== s.hidden_layers.length || s.hidden_layers.some((id: any) => !layerIds.has(id))))
        fail();
}
export function initialState(spec: Spec): ViewState { return { ...(spec.algebra?{algebra:JSON.parse(JSON.stringify(spec.algebra.initial))}:{}), ...(spec.complex_analysis?{complex:JSON.parse(JSON.stringify(spec.complex_analysis.initial))}:{}), ...(spec.three?{planes3d:JSON.parse(JSON.stringify(spec.three.clipping??[])),fields3d:initialFields3(spec),lights3d:JSON.parse(JSON.stringify(spec.three.lights??DEFAULT_LIGHTS)),camera3d:JSON.parse(JSON.stringify(spec.three.camera)),bounds3d:JSON.parse(JSON.stringify(spec.three.bounds)),selection3d:spec.selection3d??null}:{}), interaction:interactionState(spec), aspect: spec.aspect ?? 'auto', domain: [...spec.domain], yrange: spec.yrange && [...spec.yrange], parameters: Object.fromEntries(spec.inputs.slice(1).map(v => [v.id, v.value!])), hidden: [...(spec.hidden_layers ?? [])], revision: 0 }; }
export function evaluate(program: Instruction[], values: Record<string, number>): number[] {
    const v: number[] = [];
    for (const n of program) {
        const a = n.args ?? [];
        let r: number;
        switch (n.op) {
            case 'number':
                r = n.value!;
                break;
            case 'input':
                r = values[n.id!];
                break;
            case 'add':
                r = a.reduce((s, j) => s + v[j], 0);
                break;
            case 'mul':
                r = a.reduce((s, j) => s * v[j], 1);
                break;
            case 'pow':
                r = Math.pow(v[a[0]], v[a[1]]);
                break;
            default: r = unary[n.op](v[a[0]]);
        }
        v.push(r);
    }
    return v;
}
export function sample(layer: Layer, input: string, domain: [
    number,
    number
], parameters: Record<string, number>, preview = false): Sample {
    const [lo, hi] = domain, span = hi - lo, cache = new Map<number, {
        y: number;
        g: number[];
    }>();
    const budget = preview ? 1800 : 8192, maxDepth = preview ? 5 : 10, unresolved: [
        number,
        number
    ][] = [];
    let evaluations = 0, invalid = 0;
    function at(x: number) {
        const prior = cache.get(x);
        if (prior)
            return prior;
        if (evaluations >= budget)
            return { y: NaN, g: [] };
        evaluations++;
        const v = evaluate(layer.program, { ...parameters, [input]: x });
        const g = layer.guards.map(t => v[t.node]);
        const safe = layer.guards.every((t, i) => Number.isFinite(g[i]) && (t.kind === 'nonzero' ? g[i] !== 0 : t.kind === 'positive' ? g[i] > 0 : g[i] >= 0));
        const output = v[layer.output];
        if (!Number.isFinite(output) || Math.abs(output) > 1e100)
            invalid++;
        const y = safe && Number.isFinite(output) && Math.abs(output) <= 1e100 ? output : NaN;
        const p = { y, g };
        cache.set(x, p);
        return p;
    }
    const roots = evaluate(layer.program, { ...parameters, [input]: 0 });
    const exclusions = [...layer.exclusions, ...layer.guards.filter(g => g.root !== null).map(g => roots[g.root!])].filter(x => Number.isFinite(x) && x >= lo && x <= hi);
    // Sign changes of non-affine guard predicates locate additional numerical
    // candidates (e.g. tan); this is explicitly incomplete for multiple roots.
    for (const g of layer.guards.filter(g => g.root === null)) {
        const gi = layer.guards.indexOf(g);
        let prev = lo, p = at(prev).g[gi];
        for (let k = 1; k <= 64; k++) {
            const x = lo + span * k / 64, q = at(x).g[gi];
            if (Number.isFinite(p) && Number.isFinite(q) && p * q < 0) {
                let a = prev, b = x, fa = p;
                for (let n = 0; n < 40; n++) {
                    const m = (a + b) / 2, f = at(m).g[gi];
                    if (!Number.isFinite(f))
                        break;
                    if (fa * f <= 0)
                        b = m;
                    else {
                        a = m;
                        fa = f;
                    }
                }
                exclusions.push((a + b) / 2);
            }
            prev = x;
            p = q;
        }
    }
    const cuts = [lo, ...exclusions.filter(x => x > lo && x < hi), hi].sort((a, b) => a - b).filter((x, i, a) => i === 0 || x - a[i - 1] > span * 1e-12);
    const segments: Point[][] = [];
    let current: Point[] = [];
    const flush = () => {
        if (current.length > 1)
            segments.push(current);
        current = [];
    };
    const push = (x: number, y: number) => {
        if (Number.isFinite(y)) {
            if (!current.length || current[current.length - 1][0] !== x)
                current.push([x, y]);
        }
        else
            flush();
    };
    const refine = (a: number, b: number, ya: number, yb: number, depth: number) => {
        const m = (a + b) / 2, q1 = (a + m) / 2, q3 = (m + b) / 2, ym = at(m).y, y1 = at(q1).y, y3 = at(q3).y;
        const all = [ya, y1, ym, y3, yb], finiteCount = all.filter(Number.isFinite).length;
        if (!finiteCount) {
            flush();
            return;
        }
        const scale = 1 + Math.min(100, Math.max(...all.filter(Number.isFinite).map(Math.abs)));
        const error = Math.max(Math.abs(ym - (ya + yb) / 2), Math.abs(y1 - (3 * ya + yb) / 4), Math.abs(y3 - (ya + 3 * yb) / 4)) / scale;
        const bad = finiteCount < 5 || error > (preview ? 0.012 : 0.0015);
        if (bad && depth < maxDepth && evaluations < budget - 8) {
            refine(a, m, ya, ym, depth + 1);
            refine(m, b, ym, yb, depth + 1);
        }
        else if (bad) {
            unresolved.push([a, b]);
            flush();
        }
        else {
            push(a, ya);
            push(q1, y1);
            push(m, ym);
            push(q3, y3);
            push(b, yb);
        }
    };
    for (let c = 1; c < cuts.length; c++) {
        let a = cuts[c - 1], b = cuts[c];
        const epsilon = Math.min(span * 1e-8, (b - a) * 1e-5);
        if (exclusions.some(x => Math.abs(a - x) < span * 1e-12))
            a += epsilon;
        if (exclusions.some(x => Math.abs(b - x) < span * 1e-12))
            b -= epsilon;
        const n = Math.max(4, Math.ceil(48 * (b - a) / span));
        for (let k = 0; k < n; k++) {
            const l = a + (b - a) * k / n, r = a + (b - a) * (k + 1) / n;
            refine(l, r, at(l).y, at(r).y, 0);
        }
        flush();
    }
    const warnings = ['Heuristic float64 samples; no enclosure or global completeness guarantee.'];
    if (invalid)
        warnings.push(`${invalid} evaluations were nonfinite or outside the supported drawing range |y| <= 1e100.`);
    if (unresolved.length || evaluations >= budget)
        warnings.push('Underresolved intervals: gaps are intentional; zoom or refine to inspect.');
    if (layer.guards.some(g => g.root === null))
        warnings.push('Some domain boundaries are located numerically; additional exclusions may be unresolved.');
    return { segments, evaluations, unresolved, exclusions: [...new Set(exclusions)].sort((a, b) => a - b), warnings };
}
export function autoRange(samples: Sample[]): [
    number,
    number
] {
    const ys = samples.flatMap(s => s.segments.flatMap(p => p.map(q => q[1]))).filter(Number.isFinite).sort((a, b) => a - b);
    if (!ys.length)
        return [-1, 1];
    let lo = ys[Math.floor(ys.length * .02)], hi = ys[Math.min(ys.length - 1, Math.floor(ys.length * .98))];
    if (hi - lo < 1e-12 * Math.max(1, Math.abs(lo))) {
        const delta = Math.max(1, Math.abs(lo) * .1);
        lo -= delta;
        hi += delta;
    }
    const pad = (hi - lo) * .1;
    return [Math.max(-1e100, lo - pad), Math.min(1e100, hi + pad)];
}
