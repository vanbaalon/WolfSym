import {wasmExecute} from './wasm-numeric';
/** Restricted lazy real/complex program interpreter; no source evaluation. */
export type Complex = [
    number,
    number
];
export type NumericProgram = {
    backend?:'javascript'|'wasm';
    function_semantics?: Record<string, unknown>[];
    dtype: 'real' | 'complex';
    instructions: {
        op: string;
        args?: number[];
        id?: string;
        value?: Complex;
        exact?: string;
    }[];
    outputs: number[];
    variables: {
        id: string;
        name: string;
        latex: string;
    }[];
    guards: {
        node: number;
        owner?: number;
        kind: 'nonzero' | 'positive' | 'nonnegative';
    }[];
    sources: {
        expression: string;
        latex: string;
        expression_hash: string;
        context_hash: string;
    }[];
    branch: string;
};
export const unary = new Set(['exp', 'log', 'sin', 'cos', 'tan', 'sinh', 'cosh', 'tanh', 'asin', 'acos', 'atan', 'asinh', 'acosh', 'atanh', 're', 'im', 'conjugate', 'abs', 'arg', 'not', 'floor', 'ceil', 'sign']);
const binary = new Set(['pow', 'lt', 'le', 'gt', 'ge', 'eq', 'ne', 'atan2']), variadic = new Set(['add', 'mul', 'and', 'or', 'min', 'max']);
const bad = (): never => { throw Error('Malformed numeric plot program'); };
export function validateProgram(p: any, parameters: string[]): asserts p is NumericProgram {
    if (!p || !['real', 'complex'].includes(p.dtype) || !Array.isArray(p.variables) || p.variables.length < 1 || p.variables.length > 3 || !Array.isArray(p.instructions) || p.instructions.length < 1 || p.instructions.length > 512)
        bad();
    if(p.backend!==undefined&&!['javascript','wasm'].includes(p.backend))bad();
    const ids = new Set(parameters), depth: number[] = [];
    for (const v of p.variables) {
        if (!v || !['id', 'name', 'latex'].every(k => typeof v[k] === 'string' && v[k].length <= (k === 'id' ? 128 : 4096)) || ids.has(v.id))
            bad();
        ids.add(v.id);
    }
    p.instructions.forEach((n: any, i: number) => {
        if (!n)
            bad();
        const a = n.args ?? [];
        if (!Array.isArray(a) || a.length > 64 || a.some((j: any) => !Number.isInteger(j) || j < 0 || j >= i))
            bad();
        if (n.op === 'number') {
            if (!Array.isArray(n.value) || n.value.length !== 2 || !n.value.every((v: any) => typeof v === 'number' && Number.isFinite(v) && Math.abs(v) <= 1e100) || a.length || (p.dtype === 'real' && n.value[1] !== 0))
                bad();
        }
        else if (n.op === 'input') {
            if (!ids.has(n.id) || a.length)
                bad();
        }
        else if (variadic.has(n.op)) {
            if (!a.length)
                bad();
        }
        else if (a.length !== (unary.has(n.op) ? 1 : binary.has(n.op) ? 2 : n.op === 'select' ? 3 : -1))
            bad();
        depth.push(1 + Math.max(0, ...a.map((j: number) => depth[j])));
        if (depth[i] > 64)
            bad();
    });
    const ref = (i: any) => Number.isInteger(i) && i >= 0 && i < p.instructions.length;
    if (!Array.isArray(p.outputs) || !p.outputs.length || p.outputs.length > 8 || !p.outputs.every(ref) || !Array.isArray(p.sources) || !p.sources.length || p.sources.length > 8 || typeof p.branch !== 'string' || p.branch.length > 4096 || !Array.isArray(p.guards) || p.guards.length > 64)
        bad();
    for (const s of p.sources)
        if (!s || !['expression', 'latex', 'expression_hash', 'context_hash'].every(k => typeof s[k] === 'string' && s[k].length <= 4096))
            bad();
    for (const g of p.guards)
        if (!g || !ref(g.node) || g.owner !== undefined && !ref(g.owner) || !['nonzero', 'positive', 'nonnegative'].includes(g.kind))
            bad();
}
export const add = (a: Complex, b: Complex): Complex => [a[0] + b[0], a[1] + b[1]];
export const mul = (a: Complex, b: Complex): Complex => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
export function div(a: Complex, b: Complex): Complex { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; }
const neg = (a: Complex): Complex => [-a[0], -a[1]], I: Complex = [0, 1], one: Complex = [1, 0];
const log = (a: Complex): Complex => [Math.log(Math.hypot(...a)), Math.atan2(a[1] === 0 ? 0 : a[1], a[0])];
const exp = (a: Complex): Complex => [Math.exp(a[0]) * Math.cos(a[1]), Math.exp(a[0]) * Math.sin(a[1])];
function pow(a: Complex, b: Complex): Complex {
    if (b[1] === 0 && Number.isInteger(b[0]) && Math.abs(b[0]) <= 1024) {
        let r: Complex = [1, 0], base = a, n = Math.abs(b[0]);
        while (n) {
            if (n % 2)
                r = mul(r, base);
            base = mul(base, base);
            n = Math.floor(n / 2);
        }
        return b[0] < 0 ? div(one, r) : r;
    }
    if (a[0] === 0 && a[1] === 0 && b[1] === 0 && b[0] > 0)
        return [0, 0];
    return exp(mul(b, log(a)));
}
function call(op: string, a: Complex, b?: Complex): Complex {
    const [x, y] = a;
    switch (op) {
        case 'exp': return exp(a);
        case 'log': return log(a);
        case 'pow': return pow(a, b!);
        case 'sin': return [Math.sin(x) * Math.cosh(y), Math.cos(x) * Math.sinh(y)];
        case 'cos': return [Math.cos(x) * Math.cosh(y), -Math.sin(x) * Math.sinh(y)];
        case 'tan': return div(call('sin', a), call('cos', a));
        case 'sinh': return [Math.sinh(x) * Math.cos(y), Math.cosh(x) * Math.sin(y)];
        case 'cosh': return [Math.cosh(x) * Math.cos(y), Math.sinh(x) * Math.sin(y)];
        case 'tanh': return div(call('sinh', a), call('cosh', a));
        case 'asin': return mul([0, -1], log(add(mul(I, a), pow(add(one, neg(mul(a, a))), [.5, 0]))));
        case 'acos': return add([Math.PI / 2, 0], neg(call('asin', a)));
        case 'atan': return mul([0, .5], add(log(add(one, neg(mul(I, a)))), neg(log(add(one, mul(I, a))))));
        case 'asinh': return log(add(a, pow(add(mul(a, a), one), [.5, 0])));
        case 'acosh': return log(add(a, mul(pow(add(a, one), [.5, 0]), pow(add(a, [-1, 0]), [.5, 0]))));
        case 'atanh': return mul([.5, 0], add(log(add(one, a)), neg(log(add(one, neg(a))))));
        case 're': return [x, 0];
        case 'im': return [y, 0];
        case 'conjugate': return [x, -y];
        case 'abs': return [Math.hypot(x, y), 0];
        case 'arg': return x || y ? [Math.atan2(y === 0 ? 0 : y, x), 0] : [NaN, 0];
        case 'not': return y ? [NaN, 0] : [x === 0 ? 1 : 0, 0];
        case 'eq': return [x === b![0] && y === b![1] ? 1 : 0, 0];
        case 'ne': return [x !== b![0] || y !== b![1] ? 1 : 0, 0];
        case 'floor':
        case 'ceil':
        case 'sign': return y ? [NaN, 0] : [(Math as any)[op](x), 0];
        case 'atan2': return y || b![1] || !x && !b![0] ? [NaN, 0] : [Math.atan2(x === 0 ? 0 : x, b![0]), 0];
    }
    if (y || b?.[1])
        return [NaN, 0];
    const v = b![0];
    return [{ lt: x < v, le: x <= v, gt: x > v, ge: x >= v, eq: x === v, ne: x !== v }[op as 'lt'] ? 1 : 0, 0];
}
export function execute(p: NumericProgram, values: Record<string, number | Complex>, overrides = new Map<number, Complex>()): {
    outputs: Complex[];
    choices?: string[];
    guards: Complex[];
    branches: Complex[];
} | null {
    if(!overrides.size){const fast=wasmExecute(p,values);if(fast)return {outputs:fast,guards:[],branches:[],choices:[]};}
    const cache = new Map<number, Complex>(), choices = new Map<number, number>();
    function at(i: number): Complex {
        const old = overrides.get(i) ?? cache.get(i);
        if (old)
            return old;
        const n = p.instructions[i], a = n.args ?? [];
        let v: Complex;
        if (n.op === 'number')
            v = n.value!;
        else if (n.op === 'input') {
            const x = values[n.id!];
            v = typeof x === 'number' ? [x, 0] : x ?? [NaN, 0];
        }
        else if (n.op === 'and' || n.op === 'or') {
            let unknown = false, value = n.op === 'and' ? 1 : 0;
            for (const j of a) {
                let truth: boolean;
                try {
                    const z = at(j);
                    if (z[1])
                        throw Error('nonreal Boolean');
                    truth = z[0] !== 0;
                }
                catch {
                    unknown = true;
                    continue;
                }
                if (n.op === 'and' && !truth || n.op === 'or' && truth) {
                    value = truth ? 1 : 0;
                    unknown = false;
                    break;
                }
            }
            if (unknown)
                throw Error('undecided Boolean');
            v = [value, 0];
        }
        else if (n.op === 'select') {
            const c = at(a[0]);
            if (c[1])
                throw Error('nonreal Boolean');
            const branch = c[0] !== 0 ? 1 : 2;
            choices.set(i, branch);
            v = at(a[branch]);
        }
        else if (n.op === 'add')
            v = a.reduce((r, j) => add(r, at(j)), [0, 0] as Complex);
        else if (n.op === 'mul')
            v = a.reduce((r, j) => mul(r, at(j)), [1, 0] as Complex);
        else if (n.op === 'min' || n.op === 'max') {
            const vs = a.map(at);
            v = vs.some(v => v[1] !== 0) ? [NaN, 0] : [(Math as any)[n.op](...vs.map(v => v[0])), 0];
        }
        else if (p.dtype === 'real' && n.op === 'pow') {
            const x = at(a[0]), e = at(a[1]);
            v = [Math.pow(x[0], e[0]), 0];
        }
        else
            v = call(n.op, at(a[0]), a.length > 1 ? at(a[1]) : undefined);
        if (!v.every(x => Number.isFinite(x) && Math.abs(x) <= 1e100) || (p.dtype === 'real' && Math.abs(v[1]) > 1e-12))
            throw Error('invalid numerical value');
        if (['floor', 'ceil', 'sign'].includes(n.op))
            choices.set(i, v[0]);
        cache.set(i, v);
        return v;
    }
    try {
        const outputs = p.outputs.map(at), guards = p.guards.map(g => (g.owner === undefined || cache.has(g.owner) ? cache.get(g.node) : undefined) ?? [1, 0] as Complex);
        if (p.guards.some((g, i) => g.kind === 'nonzero' ? Math.hypot(...guards[i]) === 0 : guards[i][1] !== 0 || (g.kind === 'positive' ? guards[i][0] <= 0 : guards[i][0] < 0)))
            return null;
        const branches: Complex[] = p.instructions.flatMap((n, i): Complex[] => {
            if (!cache.has(i) || !n.args?.length || !['log', 'pow', 'asin', 'acos', 'atanh', 'atan', 'asinh', 'acosh'].includes(n.op))
                return [];
            const a = at(n.args[0]);
            if (n.op === 'log' || n.op === 'pow' && (!p.instructions[n.args[1]].value || !Number.isInteger(p.instructions[n.args[1]].value![0]) || p.instructions[n.args[1]].value![1] !== 0))
                return [a];
            if (['asin', 'acos'].includes(n.op))
                return [add(one, neg(mul(a, a)))];
            if (n.op === 'atanh')
                return [add(one, a), add(one, neg(a))];
            if (n.op === 'atan')
                return [add(one, mul(I, a)), add(one, neg(mul(I, a)))];
            if (n.op === 'asinh')
                return [add(one, mul(a, a))];
            if (n.op === 'acosh')
                return [add(a, one), add(a, [-1, 0])];
            return [];
        });
        return { outputs, guards, branches, choices: [...choices].filter(([i]) => cache.has(i)).sort((a, b) => a[0] - b[0]).map(([i, b]) => i + ':' + b) };
    }
    catch {
        return null;
    }
}
