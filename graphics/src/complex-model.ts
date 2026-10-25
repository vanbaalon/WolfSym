import {validateProgram, type NumericProgram, type Complex} from './numeric';
import type {Spec} from './engine';
import {validateCamera3,type Camera3} from './three-model';

export type RiemannOptions={enabled:boolean;component:'re'|'im'|'abs';sheets:number;camera:Camera3};
export function defaultRiemann():RiemannOptions{return {enabled:true,component:'im',sheets:3,camera:{projection:'perspective',position:[3.2,-4.5,3],target:[0,0,0],up:[0,0,1],zoom:1.35,fov:42}};}

export type ComplexState = {path: Complex[]; closed: boolean; sheets: number[];
    cut_angle: number; cursor: number; scan: boolean;riemann?:RiemannOptions};
export type ComplexFunction = {kind: 'native'; program: NumericProgram; label: string; branches?: {node:number;latex:string;expression_hash:string}[]} | {
    kind: 'gpl'; letters: Complex[]; base: Complex; initial: Complex[]; factor: number;
    label: string; source: Record<string, string>;
    seed: {backend: string; digits: number; branch: string; rounding: string};
};
export type ComplexConfig = {version: 1; function: ComplexFunction; initial: ComplexState;
    resolution: number; scan_resolution: number; clearance: number; tolerance: number; max_steps: number};
const fail = (): never => {throw Error('Malformed or unsupported complex laboratory');};
const finite = (n: any) => typeof n === 'number' && Number.isFinite(n) && Math.abs(n) <= 1e100;
const pair = (z: any) => Array.isArray(z) && z.length === 2 && z.every((n: any) => finite(n) && Math.abs(n) <= 1e6);
const text = (s: any) => typeof s === 'string' && s.length <= 4096;
const integer = (n: any, lo: number, hi: number) => Number.isInteger(n) && n >= lo && n <= hi;
export function branchNodes(p: NumericProgram) {
    return p.instructions.flatMap((n, i) => n.op === 'log' || n.op === 'pow' && !(
        p.instructions[n.args![1]].op === 'number' && p.instructions[n.args![1]].value![1] === 0 &&
        Number.isInteger(p.instructions[n.args![1]].value![0])) ? [i] : []);
}
export function validateComplexState(c: ComplexConfig, s: any): asserts s is ComplexState {
    if (!s || Object.keys(s).filter(k=>k!=='riemann').sort().join(',') !== 'closed,cursor,cut_angle,path,scan,sheets' ||
        !Array.isArray(s.path) || s.path.length < 2 || s.path.length > 32 || !s.path.every(pair) ||
        typeof s.closed !== 'boolean' || typeof s.scan !== 'boolean' || !finite(s.cursor) || s.cursor < 0 || s.cursor > 1 ||
        !finite(s.cut_angle) || Math.abs(s.cut_angle) > Math.PI || !Array.isArray(s.sheets) ||
        s.sheets.length !== (c.function.kind === 'native' ? branchNodes(c.function.program).length : 0) ||
        s.sheets.some((n: any) => !integer(n, -16, 16))) fail();
    if(s.riemann!==undefined){const r=s.riemann;if(!r||Object.keys(r).sort().join(',')!=='camera,component,enabled,sheets'||typeof r.enabled!=='boolean'||!['re','im','abs'].includes(r.component)||!integer(r.sheets,1,5))fail();validateCamera3(r.camera);}
    if (c.function.kind === 'gpl' && (s.scan || s.cut_angle!==-Math.PI || JSON.stringify(s.path[0]) !== JSON.stringify(c.function.base))) fail();
}
export function validateComplex(s: Spec) {
    const c = s.complex_analysis!;
    if (s.schema !== 'wolfsymb.visual/4' || !c || c.version !== 1 || JSON.stringify(s).length > 1e6 ||
        !integer(c.resolution, 32, 128) || !integer(c.scan_resolution, 6, 24) || !integer(c.max_steps, 128, 4096) ||
        !finite(c.clearance) || c.clearance < 1e-8 || c.clearance > 1e-2 || !finite(c.tolerance) || c.tolerance < 1e-10 || c.tolerance > 1e-3 ||
        !c.function || !text(c.function.label)) fail();
    if(s.width<760||s.height<600||s.scales?.x.type!=='linear'||s.scales?.y.type!=='linear')fail();
    const f = c.function;
    if (f.kind === 'native') {
        validateProgram(f.program, s.inputs.slice(1).map(p => p.id));
        if(!Array.isArray(f.branches)||JSON.stringify(f.branches.map(b=>b.node))!==JSON.stringify(branchNodes(f.program))||f.branches.some(b=>!text(b.latex)||!text(b.expression_hash)))fail();
        const ops = new Set(['number','input','add','mul','pow','log','exp','sin','cos','tan','sinh','cosh','tanh']);
        if (f.program.dtype !== 'complex' || f.program.variables.length !== 1 || f.program.outputs.length !== 1 ||
            f.program.instructions.length > 128 || f.program.instructions.some(n => !ops.has(n.op)) || branchNodes(f.program).length > 16) fail();
    } else if (f.kind === 'gpl') {
        if (!Array.isArray(f.letters) || f.letters.length < 1 || f.letters.length > 6 || !f.letters.every(pair) ||
            !pair(f.base) || !Array.isArray(f.initial) || f.initial.length !== f.letters.length || !f.initial.every(pair) ||
            ![-1,1].includes(f.factor) || f.letters.some(a => Math.hypot(a[0]-f.base[0],a[1]-f.base[1]) < c.clearance) ||
            !f.source || !['expression','expression_hash','context_hash'].every(k => text(f.source[k])) ||
            !f.seed || !['backend','branch','rounding'].every(k => text((f.seed as any)[k])) || !integer(f.seed.digits,16,100)) fail();
    } else fail();
    validateComplexState(c, c.initial);
}
