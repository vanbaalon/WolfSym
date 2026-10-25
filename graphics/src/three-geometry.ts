import {numericBackend} from './wasm-numeric';
import { buildField3,type ScalarGrid3,type Volume3 } from './three-fields';
import { fieldKinds } from './three-fields-model';
/** Bounded float64 sampling; Three.js supplies primitive tessellation and triangulation. */
import { Matrix4, Vector3, Quaternion, SphereGeometry, BoxGeometry, CylinderGeometry, ConeGeometry, ShapeUtils, Vector2 } from 'three';
import type { BufferGeometry } from 'three';
import { execute } from './numeric';
import type { Spec, ViewState } from './engine';
import type { Vec3, Node3, Bounds3 } from './three-model';
export type Geometry3 = {
    field_grid?:ScalarGrid3;field_program?:import('./numeric').NumericProgram;
    face_colors?:string[];segment_colors?:string[];line_pairs?:boolean;unlit?:boolean;volume_preview?:boolean;
    id: string;
    kind: 'mesh' | 'line' | 'points';
    name: string;
    label: string;
    style: Node3['style'];
    positions: number[];
    indices: number[];
    element_ids: string[];
    metadata: Record<string, unknown>;
    quality: string;
    sources?: unknown[];
};
export type Label3 = {
    id: string;
    text: string;
    position: Vec3;
    math: boolean;
    occlude: boolean;
    color: string;
    size?:number;opacity?:number;
};
export type Data3 = {
    volumes?:Volume3[];
    objects: Geometry3[];
    labels: Label3[];
    bounds: Bounds3;
    diagnostics: {
        evaluations: number;
        invalid_samples: number;
        skipped_cells: number;
        vertices: number;
        triangles: number;
        degenerate_triangles: number;
        warnings: string[];
    };
};
const cache = new Map<string, {
    data: Data3;
    bytes: number;
}>();
let cacheBytes = 0;
export function sample3D(spec: Spec, state: ViewState, preview = false): Data3 {
    const key = JSON.stringify([spec.three!.nodes, state.parameters, state.hidden,state.fields3d, preview]), prior = cache.get(key);
    if (prior) {
        cache.delete(key);
        cache.set(key, prior);
        return prior.data;
    }
    const data: Data3 = {volumes:[], objects: [], labels: [], bounds: [[-1, 1], [-1, 1], [-1, 1]], diagnostics: { evaluations: 0, invalid_samples: 0, skipped_cells: 0, vertices: 0, triangles: 0, degenerate_triangles: 0, warnings: ['Float64 sampled geometry or supplied data; no global completeness or topology certificate.'] } };
    const actual = [[], [], []] as number[][];
    const valid = (p: number[]) => p.every(v => Number.isFinite(v) && Math.abs(v) <= 1e100);
    function visit(node: Node3, parent: Matrix4, opacity=1) {
        if (state.hidden.includes(node.id)||node.style.opacity*opacity===0)
            return;
        const effectiveStyle={...node.style,opacity:node.style.opacity*opacity};
        const matrix = parent.clone().multiply(new Matrix4().fromArray(node.transform).transpose());
        const transform = (p: Vec3): Vec3 => new Vector3(...p).applyMatrix4(matrix).toArray() as Vec3;
        const emit = (kind: Geometry3['kind'], points: Vec3[], indices: number[] = [], ids: string[] = []) => {
            points = points.map(transform);
            if (!points.every(valid)) {
                data.diagnostics.warnings.push('Transformed coordinates exceeded the finite geometry range: ' + node.id);
                return;
            }
            let kept: number[] = [], keptIds: string[] = [];
            if (kind === 'mesh')
                for (let i = 0; i < indices.length; i += 3) {
                    const a = points[indices[i]], b = points[indices[i + 1]], c = points[indices[i + 2]], span = Math.max(...a.map((v, j) => Math.abs(b[j] - v)), ...a.map((v, j) => Math.abs(c[j] - v)), 1e-100);
                    const cross = new Vector3(...b.map((v, j) => (v - a[j]) / span) as Vec3).cross(new Vector3(...c.map((v, j) => (v - a[j]) / span) as Vec3));
                    if (cross.lengthSq() < 1e-24) {
                        data.diagnostics.degenerate_triangles++;
                        continue;
                    }
                    kept.push(...indices.slice(i, i + 3));
                    keptIds.push(ids[i / 3] ?? String(i / 3));
                }
            else {
                kept = indices;
                keptIds = ids;
            }
            data.objects.push({ id: node.id, kind, name: node.name, label: node.label, style: effectiveStyle, positions: points.flat(), indices: kept, element_ids: keptIds, metadata: {...node.metadata,numeric_backend:numericBackend(node.program)}, quality: node.program ? 'sampled' : node.kind === 'mesh' || node.data_source ? 'supplied_data' : 'user_geometry', sources: node.program?.sources });
            points.forEach(p => p.forEach((v, i) => actual[i].push(v)));
            data.diagnostics.vertices += points.length;
            data.diagnostics.triangles += kind === 'mesh' ? kept.length / 3 : 0;
        };
        const primitive = (geometry: BufferGeometry, local = new Matrix4()) => { const a = geometry.getAttribute('position'), points: Vec3[] = []; for (let i = 0; i < a.count; i++)
            points.push(new Vector3().fromBufferAttribute(a, i).applyMatrix4(local).toArray() as Vec3); emit('mesh', points, geometry.index ? Array.from(geometry.index.array) : Array.from({ length: a.count }, (_, i) => i)); geometry.dispose(); };
        if (node.kind === 'group') {
            node.children!.forEach(n => visit(n, matrix,effectiveStyle.opacity));
            return;
        }
        if (node.kind === 'text') {
            data.labels.push({ id: node.id, text: node.text!, position: transform(node.position!), math: node.math!, occlude: node.occlude!, color: node.style.color,size:node.font_size??15,opacity:effectiveStyle.opacity });
            return;
        }
        if(fieldKinds.has(node.kind)){
            const field=buildField3(node,state,preview,data.diagnostics,opacity);
            data.objects.push(...field.objects);data.volumes!.push(...field.volumes);
            for(const o of field.objects)for(let i=0;i<o.positions.length;i++)actual[i%3].push(o.positions[i]);
            return;
        }
        if (node.program) {
            const p = node.program, ranges = node.ranges!, n = Math.min(node.resolution!, preview ? (node.kind === 'curve' ? 128 : 16) : node.resolution!);
            type Value = {
                p: Vec3;
                r: NonNullable<ReturnType<typeof execute>>;
            };
            const at = (i: number, j = 0): Value | null => { data.diagnostics.evaluations++; const vars = Object.fromEntries(p.variables.map((v, k) => [v.id, ranges[k][0] + (ranges[k][1] - ranges[k][0]) * (k ? j : i) / n])); const r = execute(p, { ...state.parameters, ...vars }); if (!r || r.outputs.some(v => Math.abs(v[1]) > 1e-12)) {
                data.diagnostics.invalid_samples++;
                return null;
            } return { p: r.outputs.map(v => v[0]) as Vec3, r }; };
            const connected = (a: Value | null, b: Value | null) => { if (!a || !b || JSON.stringify(a.r.choices) !== JSON.stringify(b.r.choices))
                return false; return p.guards.every((g, i) => g.kind !== 'nonzero' || a.r.guards[i][0] * b.r.guards[i][0] >= 0); };
            if (node.kind === 'curve') {
                let segment: Vec3[] = [], ids: string[] = [];
                const flush = () => { if (segment.length > 1)
                    emit('line', segment, [], ids); segment = []; ids = []; };
                let old: Value | null = null;
                for (let i = 0; i <= n; i++) {
                    const v = at(i);
                    if (!connected(old, v))
                        flush();
                    if (v) {
                        segment.push(v.p);
                        ids.push('sample:' + n + ':' + i);
                    }
                    old = v;
                }
                flush();
            }
            else {
                const values: Array<Value | null> = [];
                for (let j = 0; j <= n; j++)
                    for (let i = 0; i <= n; i++)
                        values.push(at(i, j));
                const points: Vec3[] = [], mapping = values.map(v => { if (!v)
                    return -1; points.push(v.p); return points.length - 1; }), faces: number[] = [], ids: string[] = [];
                for (let j = 0; j < n; j++)
                    for (let i = 0; i < n; i++) {
                        const a = j * (n + 1) + i, b = a + 1, c = a + n + 1, d = c + 1, indices = [a, b, d, c], corners = indices.map(k => values[k]);
                        if (!corners.every((v, k) => connected(v, corners[(k + 1) % 4]))) {
                            data.diagnostics.skipped_cells++;
                            continue;
                        }
                        faces.push(mapping[a], mapping[b], mapping[d], mapping[a], mapping[d], mapping[c]);
                        ids.push(`cell:${n}:${i}:${j}:0`, `cell:${n}:${i}:${j}:1`);
                    }
                emit('mesh', points, faces, ids);
            }
        }
        else if (node.kind === 'mesh')
            emit('mesh', node.vertices!, node.faces!.flat(), node.ids);
        else if (node.kind === 'points' || node.kind === 'line')
            emit(node.kind, node.points!, [], node.ids ?? node.points!.map((_, i) => String(i)));
        else if (node.kind === 'sphere')
            primitive(new SphereGeometry(1, 24, 12), new Matrix4().compose(new Vector3(...node.center!), new Quaternion(), new Vector3(node.radius!, node.radius!, node.radius!)));
        else if (node.kind === 'box') {
            const lo = node.lower!, hi = node.upper!;
            primitive(new BoxGeometry(1, 1, 1), new Matrix4().makeScale(...hi.map((v, i) => v - lo[i]) as Vec3).setPosition(...hi.map((v, i) => (v + lo[i]) / 2) as Vec3));
        }
        else if (node.kind === 'polygon') {
            const pts = node.points!, a = new Vector3(...pts[0]), normal = new Vector3();
            for (let i = 1; i < pts.length - 1; i++) {
                normal.crossVectors(new Vector3(...pts[i]).sub(a), new Vector3(...pts[i + 1]).sub(a));
                if (normal.lengthSq() > 1e-20)
                    break;
            }
            normal.normalize();
            const axis = Math.abs(normal.z) > .7 ? 'z' : Math.abs(normal.x) > .7 ? 'x' : 'y';
            const contour = pts.map(p => new Vector2(...(axis === 'z' ? [p[0], p[1]] : axis === 'x' ? [p[1], p[2]] : [p[0], p[2]]) as [
                number,
                number
            ]));
            emit('mesh', pts, ShapeUtils.triangulateShape(contour, []).flat());
        }
        else {
            const [a, b] = node.points!, start = new Vector3(...a), end = new Vector3(...b), direction = end.clone().sub(start), length = direction.length();
            const rod = (geometry: BufferGeometry, center: Vector3, scale: Vec3) => { const unit = direction.clone().normalize(), up = new Vector3(0, 1, 0); const rotation = new Matrix4().makeRotationAxis(new Vector3().crossVectors(up, unit).normalize(), Math.acos(Math.max(-1, Math.min(1, up.dot(unit))))); if (Math.abs(up.dot(unit) + 1) < 1e-10)
                rotation.makeRotationX(Math.PI); if (Math.abs(up.dot(unit) - 1) < 1e-10)
                rotation.identity(); primitive(geometry, new Matrix4().makeTranslation(...center.toArray() as Vec3).multiply(rotation).scale(new Vector3(...scale))); };
            if (node.kind === 'arrow') {
                emit('line', [a, b]);
                const head = length * .16;
                rod(new ConeGeometry(1, 1, 16), end.clone().addScaledVector(direction, -.08), [head * .32, head, head * .32]);
            }
            else
                rod(node.kind === 'cone' ? new ConeGeometry(1, 1, 24) : new CylinderGeometry(1, 1, 1, 24), start.clone().add(end).multiplyScalar(.5), [node.radius!, length, node.radius!]);
        }
    }
    spec.three!.nodes.forEach(n => visit(n, new Matrix4()));
    data.bounds = actual.map(values => { let lo = Infinity, hi = -Infinity; for (const v of values) {
        lo = Math.min(lo, v);
        hi = Math.max(hi, v);
    } if (!Number.isFinite(lo))
        return [-1, 1]; const pad = hi - lo > Math.max(1, Math.abs(lo), Math.abs(hi)) * 1e-12 ? (hi - lo) * .05 : Math.max(1, Math.abs(lo) * .05); return [lo - pad, hi + pad]; }) as Bounds3;
    const bytes = JSON.stringify(data).length * 2;
    if (bytes < 8 * 1024 * 1024) {
        while (cache.size >= 3 || cacheBytes + bytes > 16 * 1024 * 1024) {
            const [k, v] = cache.entries().next().value!;
            cache.delete(k);
            cacheBytes -= v.bytes;
        }
        cache.set(key, { data, bytes });
        cacheBytes += bytes;
    }
    return data;
}
