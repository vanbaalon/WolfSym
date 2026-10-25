import { clipHalfspaces3, type Halfspace3 } from './three-clipping';
/** Float64 fixed-grid fields, marching tetrahedra, planar sampling and RK4 trajectories. */
import { Color, Vector3 } from 'three';
import { execute } from './numeric';
import type { Node3, Vec3, Bounds3 } from './three-model';
import type { Spec, ViewState } from './engine';
import type { Geometry3, Data3 } from './three-geometry';
export type ScalarGrid3 = {
    size: Vec3;
    ranges: Bounds3;
    values: (number | null)[];
    signatures: string[];
    guards: number[][];
};
export type Volume3 = {
    id: string;
    name: string;
    grid: ScalarGrid3;
    scale: NonNullable<Node3['color_scale']>;
    level: number;
    mode: 'mip' | 'iso';
    opacity: number;
};
const grids = new Map<string, {
    grid: ScalarGrid3;
    bytes: number;
}>();
let cacheBytes = 0;
const mix = (a: Vec3, b: Vec3, t: number) => a.map((v, i) => v + (b[i] - v) * t) as Vec3;
const add = (a: Vec3, b: Vec3, t = 1) => a.map((v, i) => v + b[i] * t) as Vec3;
export function fieldColor3(value: number, scale: NonNullable<Node3['color_scale']>): string {
    const t = Math.max(0, Math.min(1, (value - scale.domain[0]) / (scale.domain[1] - scale.domain[0]))) * (scale.colors.length - 1), i = Math.min(scale.colors.length - 2, Math.floor(t)), f = t - i;
    const a = new Color(scale.colors[i]).getHex(), b = new Color(scale.colors[i + 1]).getHex();
    let rgb = 0;
    for (const shift of [16, 8, 0])
        rgb |= Math.round(((a >> shift) & 255) * (1 - f) + ((b >> shift) & 255) * f) << shift;
    return '#' + rgb.toString(16).padStart(6, '0');
}
export function fieldGrid3(n: Node3, state: ViewState, preview: boolean, d: Data3['diagnostics']): ScalarGrid3 {
    const count = Math.min(n.resolution!, preview ? 12 : n.resolution!), size = n.grid_size ?? [count + 1, count + 1, count + 1] as Vec3, key = JSON.stringify([n.program, n.values, n.ranges, size, state.parameters]);
    const old = grids.get(key);
    if (old) {
        grids.delete(key);
        grids.set(key, old);
        return old.grid;
    }
    const grid: ScalarGrid3 = { size, ranges: n.ranges! as Bounds3, values: [], signatures: [], guards: [] };
    if (n.values) {
        grid.values = [...n.values];
        grid.signatures = grid.values.map(() => '');
        grid.guards = grid.values.map(() => []);
    }
    else
        for (let k = 0; k < size[2]; k++)
            for (let j = 0; j < size[1]; j++)
                for (let i = 0; i < size[0]; i++) {
                    const p = [i, j, k].map((v, a) => grid.ranges[a][0] + (grid.ranges[a][1] - grid.ranges[a][0]) * v / (size[a] - 1)) as Vec3;
                    d.evaluations++;
                    const result = execute(n.program!, { ...state.parameters, ...Object.fromEntries(n.program!.variables.map((v, a) => [v.id, p[a]])) });
                    const value = result?.outputs[0];
                    const valid = value && Number.isFinite(value[0]) && Math.abs(value[0]) <= 1e100 && Math.abs(value[1]) < 1e-12;
                    grid.values.push(valid ? value![0] : null);
                    grid.signatures.push(JSON.stringify(result?.choices ?? []));
                    grid.guards.push(n.program!.guards.filter(g => g.kind === 'nonzero').map(g => result?.guards[n.program!.guards.indexOf(g)]?.[0] ?? 0));
                    if (!valid)
                        d.invalid_samples++;
                }
    const bytes = JSON.stringify(grid).length * 2;
    if (bytes < 8 * 1024 * 1024) {
        while (grids.size >= 3 || cacheBytes + bytes > 8 * 1024 * 1024) {
            const [k, v] = grids.entries().next().value!;
            grids.delete(k);
            cacheBytes -= v.bytes;
        }
        grids.set(key, { grid, bytes });
        cacheBytes += bytes;
    }
    return grid;
}
export function gridValue3(g: ScalarGrid3, p: Vec3): number | null {
    const q = p.map((v, a) => (v - g.ranges[a][0]) / (g.ranges[a][1] - g.ranges[a][0]) * (g.size[a] - 1));
    if (q.some((v, a) => v < -1e-10 || v > g.size[a] - 1 + 1e-10))
        return null;
    const base = q.map((v, a) => Math.max(0, Math.min(g.size[a] - 2, Math.floor(v)))), f = q.map((v, a) => Math.max(0, Math.min(1, v - base[a])));
    let value = 0;
    const baseIndex = base[0] + g.size[0] * (base[1] + g.size[1] * base[2]);
    for (let k = 0; k < 2; k++)
        for (let j = 0; j < 2; j++)
            for (let i = 0; i < 2; i++) {
                const index = (base[0] + i) + g.size[0] * ((base[1] + j) + g.size[1] * (base[2] + k)), v = g.values[index];
                if (g.signatures[index] !== g.signatures[baseIndex] || g.guards[index].some((v, a) => v * g.guards[baseIndex][a] < 0))
                    return null;
                if (v === null)
                    return null;
                value += v * (i ? f[0] : 1 - f[0]) * (j ? f[1] : 1 - f[1]) * (k ? f[2] : 1 - f[2]);
            }
    return value;
}
export function buildField3(n: Node3, state: ViewState, preview: boolean, d: Data3['diagnostics'], opacity: number): {
    objects: Geometry3[];
    volumes: Volume3[];
} {
    const objects: Geometry3[] = [], volumes: Volume3[] = [], scale = n.color_scale!, control = state.fields3d?.[n.id] ?? {}, ranges = n.ranges! as Bounds3;
    const emit = (kind: Geometry3['kind'], points: Vec3[], indices: number[] = [], ids: string[] = [], colors?: string[], extra: Partial<Geometry3> = {}) => {
        if (!points.length)
            return;
        if (d.vertices + points.length > 32768 || d.triangles + indices.length / 3 > 65536)
            throw Error('Generated 3D geometry budget exceeded; lower field resolution or seed count.');
        objects.push({ id: n.id, name: n.name, label: n.label, kind, positions: points.flat(), indices, element_ids: ids, style: { ...n.style, opacity: n.style.opacity * opacity }, quality: n.program ? 'sampled' : 'interpolated_supplied_data', sources: n.program?.sources, metadata: { ...n.metadata, field_kind: n.kind }, face_colors: kind === 'mesh' ? colors : undefined, segment_colors: kind === 'line' ? colors : undefined, ...extra });
        d.vertices += points.length;
        d.triangles += indices.length / 3;
    };
    const evaluate = (p: Vec3) => { d.evaluations++; const r = execute(n.program!, { ...state.parameters, ...Object.fromEntries(n.program!.variables.map((v, a) => [v.id, p[a]])) }); if (!r || r.outputs.some(v => !Number.isFinite(v[0]) || Math.abs(v[0]) > 1e100 || Math.abs(v[1]) > 1e-12)) {
        d.invalid_samples++;
        return null;
    } return r; };
    const inside = (p: Vec3) => p.every((v, a) => v >= ranges[a][0] && v <= ranges[a][1]);
    if (n.kind === 'implicit') {
        const g = fieldGrid3(n, state, preview, d), level = control.level ?? n.level!, points: Vec3[] = [], ids: string[] = [], faces: number[] = [];
        const [sx, sy, sz] = g.size, intersections = new Map<string, Vec3>(), pointIndices = new Map<Vec3, number>();
        const tet = [[0, 1, 3, 7], [0, 3, 2, 7], [0, 2, 6, 7], [0, 6, 4, 7], [0, 4, 5, 7], [0, 5, 1, 7]], corners = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]];
        const triangle = (a: Vec3, b: Vec3, c: Vec3, id: string) => { const cross = new Vector3(...b).sub(new Vector3(...a)).cross(new Vector3(...c).sub(new Vector3(...a))); if (cross.lengthSq() < 1e-24) {
            d.degenerate_triangles++;
            return;
        } const indices = [a, b, c].map(p => { let i = pointIndices.get(p); if (i === undefined) {
            i = points.length;
            pointIndices.set(p, i);
            points.push(p);
        } return i; }); faces.push(...indices); ids.push(id); };
        for (let k = 0; k < sz - 1; k++)
            for (let j = 0; j < sy - 1; j++)
                for (let i = 0; i < sx - 1; i++) {
                    const ix = corners.map(([a, b, c]) => i + a + sx * (j + b + sy * (k + c))), values = ix.map(v => g.values[v]);
                    if (values.some(v => v === null) || ix.some(v => g.signatures[v] !== g.signatures[ix[0]]) || ix.some(v => g.guards[v].some((x, a) => x * g.guards[ix[0]][a] < 0))) {
                        d.skipped_cells++;
                        continue;
                    }
                    const p = corners.map(c => c.map((v, a) => ranges[a][0] + (ranges[a][1] - ranges[a][0]) * ([i, j, k][a] + v) / (g.size[a] - 1)) as Vec3);
                    tet.forEach((t, ti) => {
                        const yes = t.filter(v => values[v]! >= level), no = t.filter(v => values[v]! < level);
                        if (!yes.length || !no.length)
                            return;
                        const edge = (a: number, b: number) => { const key = Math.min(ix[a], ix[b]) + ':' + Math.max(ix[a], ix[b]); let point = intersections.get(key); if (!point) {
                            point = mix(p[a], p[b], (level - values[a]!) / (values[b]! - values[a]!));
                            intersections.set(key, point);
                        } return point; };
                        const id = `cell:${g.size.join('x')}:${i}:${j}:${k}:${ti}`;
                        if (yes.length === 1 || no.length === 1) {
                            const single = yes.length === 1 ? yes[0] : no[0], other = yes.length === 1 ? no : yes;
                            triangle(edge(single, other[0]), edge(single, other[1]), edge(single, other[2]), id);
                        }
                        else {
                            const a = edge(yes[0], no[0]), b = edge(yes[0], no[1]), c = edge(yes[1], no[0]), e = edge(yes[1], no[1]);
                            triangle(a, b, c, id + ':0');
                            triangle(b, e, c, id + ':1');
                        }
                    });
                }
        emit('mesh', points, faces, ids, (n.color_by ?? 'scalar') === 'scalar' ? ids.map(() => fieldColor3(level, scale)) : undefined);
    }
    else if (n.kind === 'slice' || n.kind === 'volume') {
        const grid = n.values || n.kind === 'volume' ? fieldGrid3(n, state, preview, d) : undefined;
        if (n.kind === 'volume') {
            d.warnings.push('Volume GPU rendering uses 8-bit scalar textures; projected-vector export shows three orthogonal slice previews.');
        }
        if (n.kind === 'volume')
            volumes.push({ id: n.id, name: n.name, grid: grid!, scale, level: n.level!, mode: n.mode!, opacity: n.style.opacity * opacity });
        const planes = n.kind === 'slice' ? [control.plane ?? n.plane!] : [0, 1, 2].map(axis => ({ normal: [0, 0, 0].map((_, a) => a === axis ? 1 : 0) as Vec3, offset: (ranges[axis][0] + ranges[axis][1]) / 2 }));
        for (const plane of planes) {
            const normal = new Vector3(...plane.normal), up = Math.abs(normal.z) < .9 ? new Vector3(0, 0, 1) : new Vector3(0, 1, 0), u = up.cross(normal).normalize(), v = normal.clone().cross(u).normalize(), center = new Vector3(...ranges.map(r => (r[0] + r[1]) / 2) as Vec3);
            center.addScaledVector(normal, plane.offset - center.dot(normal));
            const corners: Vector3[] = [];
            for (const x of ranges[0])
                for (const y of ranges[1])
                    for (const z of ranges[2])
                        corners.push(new Vector3(x, y, z).sub(center));
            const us = corners.map(p => p.dot(u)), vs = corners.map(p => p.dot(v)), umin = Math.min(...us), umax = Math.max(...us), vmin = Math.min(...vs), vmax = Math.max(...vs), count = Math.min(n.resolution!, preview ? 12 : n.resolution!);
            const halfspaces: Halfspace3[] = [];
            for (let axis = 0; axis < 3; axis++)
                for (const side of [1, -1])
                    halfspaces.push({ normal: new Vector3().setComponent(axis, side), offset: side * ranges[axis][side === 1 ? 0 : 1] });
            const positions: Vec3[] = [], faces: number[] = [], ids: string[] = [], colors: string[] = [], samples = new Map<string, {
                index: number;
                value: number | null;
                signature: string;
                guards: number[];
            }>();
            const sample = (p: Vector3) => { const point = p.toArray() as Vec3, key = point.map(v => v.toPrecision(14)).join(','); let old = samples.get(key); if (old)
                return old; const r = grid ? null : evaluate(point), value = grid ? gridValue3(grid, point) : r?.outputs[0][0] ?? null, index = positions.length; positions.push(point); old = { index, value, signature: JSON.stringify(r?.choices ?? []), guards: n.program?.guards.map((g, i) => g.kind === 'nonzero' ? r?.guards[i][0] ?? 0 : 0) ?? [] }; samples.set(key, old); return old; };
            const at = (i: number, j: number) => center.clone().addScaledVector(u, umin + (umax - umin) * i / count).addScaledVector(v, vmin + (vmax - vmin) * j / count);
            for (let j = 0; j < count; j++)
                for (let i = 0; i < count; i++) {
                    const quad = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)], polygon = clipHalfspaces3(quad, halfspaces);
                    if (polygon.length < 3)
                        continue;
                    const values = polygon.map(sample);
                    if (values.some(p => p.value === null) || values.some(p => p.signature !== values[0].signature || p.guards.some((g, a) => g * values[0].guards[a] < 0))) {
                        d.skipped_cells++;
                        continue;
                    }
                    for (let k = 1; k < values.length - 1; k++) {
                        const a = values[0], b = values[k], c = values[k + 1];
                        faces.push(a.index, b.index, c.index);
                        colors.push(fieldColor3((a.value! + b.value! + c.value!) / 3, scale));
                        ids.push(`slice:${count}:${i}:${j}:${k}`);
                    }
                }
            emit('mesh', positions, faces, ids, colors, { unlit: true, volume_preview: n.kind === 'volume', field_grid: grid, field_program: n.program });
        }
    }
    else if (n.kind === 'vector') {
        const count = Math.min(n.resolution!, preview ? 5 : n.resolution!), shafts: Vec3[] = [], heads: Vec3[] = [], headIndices: number[] = [], lineColors: string[] = [], headColors: string[] = [], ids: string[] = [], headIds: string[] = [];
        let index = 0;
        for (let k = 0; k <= count; k++)
            for (let j = 0; j <= count; j++)
                for (let i = 0; i <= count; i++) {
                    const p = [i, j, k].map((v, a) => ranges[a][0] + (ranges[a][1] - ranges[a][0]) * v / count) as Vec3, r = evaluate(p);
                    if (!r)
                        continue;
                    const field = r.outputs.map(v => v[0]) as Vec3, magnitude = Math.hypot(...field);
                    if (magnitude < 1e-12)
                        continue;
                    const length = Math.min(...ranges.map(r => (r[1] - r[0]) / count)) * n.vector_scale!, direction = new Vector3(...field).normalize(), end = add(p, direction.toArray() as Vec3, length), side = new Vector3(...(Math.abs(direction.z) < .9 ? [0, 0, 1] : [0, 1, 0]) as Vec3).cross(direction).normalize(), other = direction.clone().cross(side), base = new Vector3(...end).addScaledVector(direction, -length * .27), color = fieldColor3(magnitude, scale), id = `vector:${count}:${index++}`;
                    shafts.push(p, end);
                    ids.push(id);
                    lineColors.push(color);
                    const corners = [side, other, side.clone().negate(), other.clone().negate()].map(v => base.clone().addScaledVector(v, length * .10).toArray() as Vec3);
                    for (let a = 0; a < 4; a++) {
                        const b = heads.length;
                        heads.push(end, corners[a], corners[(a + 1) % 4]);
                        headIndices.push(b, b + 1, b + 2);
                        headColors.push(color);
                        headIds.push(id);
                    }
                }
        emit('line', shafts, [], ids, lineColors, { line_pairs: true });
        emit('mesh', heads, headIndices, headIds, headColors);
    }
    else if (n.kind === 'stream') {
        const dt = n.step_size!, count = preview ? Math.min(64, n.steps!) : n.steps!;
        for (let seed = 0; seed < n.seeds!.length; seed++) {
            let p = [...n.seeds![seed]] as Vec3;
            const points: Vec3[] = [p], ids: string[] = [], first = evaluate(p);
            let termination = 'step_budget', time = 0;
            for (let i = 0; i < count && inside(p); i++) {
                const r = evaluate(p);
                if (!r) {
                    termination = 'undefined';
                    break;
                }
                const a = r.outputs.map(v => v[0]) as Vec3;
                if (Math.hypot(...a) < 1e-10) {
                    termination = 'stagnation';
                    break;
                }
                const rb = evaluate(add(p, a, dt / 2)), b = rb?.outputs.map(v => v[0]) as Vec3 | undefined, rc = b && evaluate(add(p, b, dt / 2)), c = rc?.outputs.map(v => v[0]) as Vec3 | undefined, rd = c && evaluate(add(p, c, dt)), e = rd?.outputs.map(v => v[0]) as Vec3 | undefined;
                if (!b || !c || !e || [rb, rc, rd].some(v => JSON.stringify(v?.choices) !== JSON.stringify(r.choices) || n.program!.guards.some((g, j) => g.kind === 'nonzero' && (v?.guards[j][0] ?? 0) * r.guards[j][0] < 0))) {
                    termination = 'undefined_or_branch_change';
                    break;
                }
                const next = p.map((v, k) => v + dt * (a[k] + 2 * b[k] + 2 * c[k] + e[k]) / 6) as Vec3;
                if (next.some(v => !Number.isFinite(v))) {
                    termination = 'nonfinite';
                    break;
                }
                points.push(next);
                ids.push(`stream:${seed}:${i}`);
                p = next;
                time += dt;
                if (!inside(p)) {
                    termination = 'boundary';
                    break;
                }
            }
            if (points.length > 1)
                emit('line', points, [], ids, undefined, { style: { ...n.style, color: fieldColor3(Math.hypot(...first?.outputs.map(v => v[0]) ?? [0]), scale), opacity: n.style.opacity * opacity }, metadata: { ...n.metadata, field_kind: n.kind, seed, termination, time, step_size: dt, integrator: 'fixed RK4' } });
        }
    }
    return { objects, volumes };
}
