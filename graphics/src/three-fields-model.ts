/** Bounded advanced-3D scene and portable interaction contract. */
import { validateProgram } from './numeric';
import { validateStyle } from './scene';
import { vec3, range3, flatten3, type Vec3, type Node3 } from './three-model';
import type { Spec, ViewState } from './engine';
export type Plane3 = {
    normal: Vec3;
    offset: number;
    enabled: boolean;
    clip: boolean;
    section: boolean;
    color: string;
};
export type FieldControl3 = {
    level?: number;
    plane?: Plane3;
    mode?: 'mip' | 'iso';
};
export type Field3 = FieldControl3;
export const fieldKinds = new Set(['implicit', 'slice', 'vector', 'stream', 'volume']);
const finite = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v) && Math.abs(v) <= 1e100;
const fail = (): never => { throw Error('Malformed or oversized advanced 3D field'); };
export function validatePlanes3(planes: any): asserts planes is Plane3[] {
    if (!Array.isArray(planes) || planes.length > 4)
        fail();
    for (const p of planes) {
        if (!p || !vec3(p.normal) || Math.abs(p.normal.reduce((a: number, b: number) => a + b * b, 0) - 1) > 1e-8 || !finite(p.offset) || !['enabled', 'clip', 'section'].every(k => typeof p[k] === 'boolean'))
            fail();
        validateStyle({ stroke: p.color });
    }
}
export function validateField3(n: Node3, parameters: string[]): number {
    if (n.color_by !== undefined && !['scalar', 'uniform'].includes(n.color_by) || n.show_colorbar !== undefined && typeof n.show_colorbar !== 'boolean')
        fail();
    const limits: Record<string, number> = { implicit: 24, slice: 64, vector: 10, stream: 10, volume: 31 };
    if (!n.ranges || n.ranges.length !== 3 || !n.ranges.every(range3) || !Number.isInteger(n.resolution) || n.resolution! < 2 || n.resolution! > limits[n.kind] || JSON.stringify(n.transform) !== '[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]')
        fail();
    const scale = n.color_scale;
    if (!scale || !range3(scale.domain) || !Array.isArray(scale.colors) || scale.colors.length < 2 || scale.colors.length > 16 || typeof scale.label !== 'string' || scale.label.length > 4096 || !Array.isArray(scale.panels))
        fail();
    for (const c of scale!.colors)
        validateStyle({ stroke: c });
    if (n.program) {
        validateProgram(n.program, parameters);
        if (n.program.variables.length !== 3 || n.program.outputs.length !== (['vector', 'stream'].includes(n.kind) ? 3 : 1))
            fail();
    }
    else {
        if (['vector', 'stream'].includes(n.kind) || !n.grid_size || n.grid_size.length !== 3 || n.grid_size.some(v => !Number.isInteger(v) || v < 2 || v > 32) || !Array.isArray(n.values) || n.values.length !== n.grid_size.reduce((a, b) => a * b, 1) || n.values.length > 32768 || n.values.some(v => v !== null && !finite(v)))
            fail();
    }
    if (['implicit', 'volume'].includes(n.kind) && !finite(n.level))
        fail();
    if (n.kind === 'slice')
        validatePlanes3([n.plane]);
    if (n.kind === 'volume' && !['mip', 'iso'].includes(n.mode!))
        fail();
    if (n.kind === 'vector' && (!finite(n.vector_scale) || n.vector_scale <= 0 || n.vector_scale > 2))
        fail();
    if (n.kind === 'stream' && (!n.seeds || n.seeds.length < 1 || n.seeds.length > 32 || !n.seeds.every(vec3) || !Number.isInteger(n.steps) || n.steps! < 8 || n.steps! > 512 || !finite(n.step_size) || n.step_size < 1e-5 || n.step_size > 1))
        fail();
    return ['implicit', 'volume'].includes(n.kind) ? n.grid_size?.reduce((a, b) => a * b, 1) ?? (n.resolution! + 1) ** 3 : n.kind === 'slice' ? (n.resolution! + 1) ** 2 : n.kind === 'stream' ? n.seeds!.length * (n.steps! + 1) : (n.resolution! + 1) ** 3 * 5;
}
export function initialFields3(spec: Spec): Record<string, FieldControl3> { return Object.fromEntries(flatten3(spec.three!.nodes).filter(n => fieldKinds.has(n.kind)).map(n => [n.id, JSON.parse(JSON.stringify({ ...(n.level !== undefined ? { level: n.level } : {}), ...(n.plane ? { plane: n.plane } : {}), ...(n.mode ? { mode: n.mode } : {}) }))])); }
export function validateFieldView3(spec: Spec, v: Partial<ViewState>) {
    if (v.planes3d !== undefined)
        validatePlanes3(v.planes3d);
    if (v.fields3d === undefined)
        return;
    if (!v.fields3d || typeof v.fields3d !== 'object' || Array.isArray(v.fields3d))
        fail();
    const nodes = new Map(flatten3(spec.three!.nodes).filter(n => fieldKinds.has(n.kind)).map(n => [n.id, n]));
    for (const [id, c] of Object.entries(v.fields3d!)) {
        const n = nodes.get(id);
        if (!n || !c || typeof c !== 'object' || Object.keys(c).some(k => !['level', 'plane', 'mode'].includes(k)))
            fail();
        if (c.level !== undefined && (!['implicit', 'volume'].includes(n!.kind) || !finite(c.level)))
            fail();
        if (c.plane !== undefined) {
            if (n!.kind !== 'slice')
                fail();
            validatePlanes3([c.plane]);
        }
        if (c.mode !== undefined && (n!.kind !== 'volume' || !['mip', 'iso'].includes(c.mode)))
            fail();
    }
}
export function fieldSnapshot3(spec: Spec, state: ViewState): Node3[] { const nodes = JSON.parse(JSON.stringify(spec.three!.nodes)) as Node3[]; for (const n of flatten3(nodes)) {
    const c = state.fields3d?.[n.id];
    if (c)
        Object.assign(n, JSON.parse(JSON.stringify(c)));
} return nodes; }
