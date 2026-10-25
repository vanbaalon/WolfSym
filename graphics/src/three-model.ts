/** Core 3D data contract. No scripts, URLs, shaders or executable source in specs. */
import { validateProgram, type NumericProgram } from './numeric';
import { validateStyle } from './scene';
import { validateField3, validatePlanes3, validateFieldView3, type Plane3, type Field3, type FieldControl3 } from './three-fields-model';
import type { Spec, ViewState } from './engine';
export type Vec3 = [
    number,
    number,
    number
];
export type Bounds3 = [
    [
        number,
        number
    ],
    [
        number,
        number
    ],
    [
        number,
        number
    ]
];
export type Camera3 = {
    projection: 'perspective' | 'orthographic';
    position: Vec3;
    target: Vec3;
    up: Vec3;
    zoom: number;
    fov: number;
};
export type Node3 = {
    field?: Field3;
    id: string;
    kind: string;
    name: string;
    label: string;
    style: {
        color: string;
        opacity: number;
        wireframe: boolean;
        size: number;
        width: number;
    };
    transform: number[];
    metadata: Record<string, unknown>;
    color_by?: 'scalar' | 'uniform';
    show_colorbar?: boolean;
    color_scale?: {
        domain: [
            number,
            number
        ];
        colors: string[];
        label: string;
        panels: string[];
    };
    level?: number;
    plane?: Plane3;
    seeds?: Vec3[];
    steps?: number;
    step_size?: number;
    vector_scale?: number;
    mode?: 'mip' | 'iso';
    values?: (number | null)[];
    grid_size?: Vec3;
    data_source?: boolean;
    children?: Node3[];
    program?: NumericProgram;
    ranges?: [
        number,
        number
    ][];
    resolution?: number;
    points?: Vec3[];
    vertices?: Vec3[];
    faces?: [
        number,
        number,
        number
    ][];
    ids?: string[];
    center?: Vec3;
    radius?: number;
    lower?: Vec3;
    upper?: Vec3;
    position?: Vec3;
    text?: string;
    math?: boolean;
    font_size?: number;
    occlude?: boolean;
};
export type Light3 = {
    kind: 'ambient' | 'directional' | 'point';
    color: string;
    intensity: number;
    position: Vec3;
};
export const DEFAULT_LIGHTS: Light3[] = [
    { kind: 'ambient', color: '#ffffff', intensity: .32, position: [0, 0, 0] },
    { kind: 'directional', color: '#ffe0b2', intensity: 2, position: [3, -4, 6] },
    { kind: 'directional', color: '#91b9ff', intensity: 1.15, position: [-4, -1, 2] },
    { kind: 'directional', color: '#ffc5d6', intensity: 1.1, position: [1, 4, 3] },
];
export function validateLights3(lights: unknown): asserts lights is Light3[] {
    if (!Array.isArray(lights) || lights.length > 8)
        bad();
    for (const l of lights as any[]) {
        if (!l || !['ambient', 'directional', 'point'].includes(l.kind) || !finite(l.intensity) || l.intensity < 0 || l.intensity > 10 || !vec3(l.position) || l.position.some((v: number) => Math.abs(v) > 1e4) || l.kind === 'directional' && l.position.reduce((a: number, b: number) => a + b * b, 0) < 1e-10)
            bad();
        validateStyle({ stroke: l.color, opacity: 1 });
    }
}
export type ThreeSpec = {
    clipping?: Plane3[];
    lights?: Light3[];
    nodes: Node3[];
    bounds: Bounds3;
    camera: Camera3;
    zlabel: string;
};
export const nodeKinds = new Set(['implicit', 'slice', 'vector', 'stream', 'volume', 'surface', 'parametric_surface', 'curve', 'mesh', 'points', 'line', 'sphere', 'box', 'cylinder', 'cone', 'arrow', 'polygon', 'text', 'group']);
const finite = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v) && Math.abs(v) <= 1e100;
const text = (v: unknown, n = 4096): v is string => typeof v === 'string' && v.length <= n;
const bad = (): never => { throw Error('Malformed or oversized 3D VisualSpec'); };
export function vec3(v: any): v is Vec3 { return Array.isArray(v) && v.length === 3 && v.every(finite); }
export function range3(r: any) { return Array.isArray(r) && r.length === 2 && r.every(finite) && r[1] - r[0] >= Math.max(1, Math.abs(r[0]), Math.abs(r[1])) * 1e-14; }
export function validateBounds3(v: any): asserts v is Bounds3 {
    if (!Array.isArray(v) || v.length !== 3 || !v.every(range3))
        bad();
}
export function validateCamera3(c: any): asserts c is Camera3 {
    if (!c || !['perspective', 'orthographic'].includes(c.projection) || !['position', 'target', 'up'].every(k => vec3(c[k]) && c[k].every((v: number) => Math.abs(v) <= 1e4)) || !finite(c.zoom) || c.zoom < .05 || c.zoom > 100 || !finite(c.fov) || c.fov < 10 || c.fov > 100)
        bad();
    const d = c.position.map((v: number, i: number) => v - c.target[i]), u = c.up, dist = d.reduce((a: number, b: number) => a + b * b, 0), cross = [d[1] * u[2] - d[2] * u[1], d[2] * u[0] - d[0] * u[2], d[0] * u[1] - d[1] * u[0]];
    if (dist < 1e-8 || dist > 1e8 || cross.reduce((a, b) => a + b * b, 0) < 1e-10)
        bad();
}
export function flatten3(nodes: Node3[]): Node3[] { return nodes.flatMap(n => [n, ...n.children ? flatten3(n.children) : []]); }
export function validateThree(s: any) {
    const t = s.three;
    if (!t || !Array.isArray(t.nodes) || s.layers?.length || s.plots?.length || s.scene?.length || !text(t.zlabel))
        bad();
    validatePlanes3(t.clipping ?? []);
    validateBounds3(t.bounds);
    validateCamera3(t.camera);
    if (t.lights !== undefined)
        validateLights3(t.lights);
    const ids = new Set<string>(), params = s.inputs.slice(1).map((p: any) => p.id);
    let nodes = 0, vertices = 0, triangles = 0, labels = 0;
    function visit(list: any, depth = 0) {
        if (!Array.isArray(list) || depth > 8)
            bad();
        for (const n of list) {
            if (!n || !nodeKinds.has(n.kind) || ++nodes > 128 || !text(n.id, 128) || !n.id || ids.has(n.id) || !text(n.name) || !text(n.label))
                bad();
            ids.add(n.id);
            if (!Array.isArray(n.transform) || n.transform.length !== 16 || !n.transform.every(finite) || JSON.stringify(n.transform.slice(12)) !== '[0,0,0,1]')
                bad();
            const st = n.style;
            if (!st || typeof st.wireframe !== 'boolean' || !finite(st.size) || st.size < 1 || st.size > 50 || !finite(st.width) || st.width < .5 || st.width > 12)
                bad();
            validateStyle({ stroke: st.color, opacity: st.opacity });
            if (!n.metadata || typeof n.metadata !== 'object' || Array.isArray(n.metadata) || JSON.stringify(n.metadata).length > 8192)
                bad();
            if (n.data_source !== undefined && typeof n.data_source !== 'boolean')
                bad();
            const pts = (p: any) => {
                if (!Array.isArray(p) || !p.every(vec3))
                    bad();
                vertices += p.length;
            };
            if (['implicit', 'slice', 'vector', 'stream', 'volume'].includes(n.kind))
                vertices += validateField3(n, params);
            else if (n.kind === 'group') {
                if (JSON.stringify(n.transform) !== '[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]' && flatten3(n.children).some(c => ['implicit', 'slice', 'vector', 'stream', 'volume'].includes(c.kind)))
                    bad();
                visit(n.children, depth + 1);
            }
            else if (['surface', 'parametric_surface', 'curve'].includes(n.kind)) {
                validateProgram(n.program, params);
                const dims = n.kind === 'curve' ? 1 : 2;
                if (n.program.outputs.length !== 3 || n.program.variables.length !== dims || !['real', 'complex'].includes(n.program.dtype) || !Array.isArray(n.ranges) || n.ranges.length !== dims || !n.ranges.every(range3) || !Number.isInteger(n.resolution) || (dims === 1 ? n.resolution < 8 || n.resolution > 2048 : n.resolution < 4 || n.resolution > 96))
                    bad();
                vertices += (n.resolution + 1) ** dims;
                triangles += dims === 2 ? n.resolution ** 2 * 2 : 0;
            }
            else if (n.kind === 'mesh') {
                pts(n.vertices);
                if (!Array.isArray(n.faces) || !n.faces.length || n.faces.some((f: any) => !Array.isArray(f) || f.length !== 3 || new Set(f).size !== 3 || f.some((i: any) => !Number.isInteger(i) || i < 0 || i >= n.vertices.length)))
                    bad();
                triangles += n.faces.length;
            }
            else if (n.kind === 'sphere') {
                pts([n.center]);
                if (!finite(n.radius) || n.radius <= 0)
                    bad();
                vertices += 325;
                triangles += 576;
            }
            else if (n.kind === 'box') {
                pts([n.lower, n.upper]);
                if (n.lower.some((v: number, i: number) => v >= n.upper[i]))
                    bad();
                vertices += 24;
                triangles += 12;
            }
            else if (n.kind === 'text') {
                pts([n.position]);
                if (n.font_size !== undefined && (!finite(n.font_size) || n.font_size < 8 || n.font_size > 64))
                    bad();
                if (!text(n.text) || typeof n.math !== 'boolean' || typeof n.occlude !== 'boolean' || ++labels > 32)
                    bad();
            }
            else {
                pts(n.points);
                const min = n.kind === 'points' ? 1 : n.kind === 'polygon' ? 3 : 2;
                if (n.points.length < min || ['cylinder', 'cone', 'arrow'].includes(n.kind) && (n.points.length !== 2 || n.points[0].every((v: number, i: number) => v === n.points[1][i])))
                    bad();
                if (['cylinder', 'cone'].includes(n.kind)) {
                    if (!finite(n.radius) || n.radius <= 0)
                        bad();
                    vertices += 160;
                    triangles += 96;
                }
                else if (n.kind === 'arrow') {
                    vertices += 100;
                    triangles += 48;
                }
                else if (n.kind === 'polygon')
                    triangles += n.points.length - 2;
            }
            if (n.ids) {
                const count = n.kind === 'mesh' ? n.faces.length : n.points.length;
                if (!Array.isArray(n.ids) || n.ids.length !== count || new Set(n.ids).size !== count || n.ids.some((id: any) => !text(id, 256)))
                    bad();
            }
            if (vertices > 32768 || triangles > 65536)
                bad();
        }
    }
    visit(t.nodes);
    const flat = flatten3(t.nodes);
    if (flat.filter(n => n.kind === 'volume').length > 2 || new Set(flat.filter(n => n.color_scale && n.show_colorbar !== false).map(n => JSON.stringify(n.color_scale))).size > 2)
        bad();
    if (!nodes || s.hidden_layers && (new Set(s.hidden_layers).size !== s.hidden_layers.length || s.hidden_layers.some((id: string) => !ids.has(id))) || s.selection3d !== undefined && s.selection3d !== null && !ids.has(s.selection3d))
        bad();
    if (s.interaction?.locators?.length || s.interaction?.probes?.length || s.interaction?.selection_group)
        throw Error('3D uses ray picking; 2D probes/locators need a 2D panel');
}
export function validateThreeView(spec: Spec, v: Partial<ViewState>) {
    validateFieldView3(spec, v);
    if (v.lights3d !== undefined)
        validateLights3(v.lights3d);
    if (v.camera3d !== undefined)
        validateCamera3(v.camera3d);
    if (v.bounds3d !== undefined)
        validateBounds3(v.bounds3d);
    if (v.selection3d !== undefined && v.selection3d !== null && !flatten3(spec.three!.nodes).some(n => n.id === v.selection3d))
        bad();
}
export function threeLegend(spec: Spec) { return spec.three ? flatten3(spec.three.nodes).filter(n => n.kind !== 'group' && n.kind !== 'text' && n.label).map(n => ({ id: n.id, label: n.label, color: n.style.color, source: n.program?.sources[n.kind === 'surface' ? 2 : 0] ?? { expression: '', latex: n.label, expression_hash: n.id, context_hash: 'user_geometry' } })) : []; }
