import { execute } from './numeric';
import { gridValue3 } from './three-fields';
import { halfspaces3, clipHalfspaces3, clipLinePlanes3, sectionPolygon3 } from './three-clipping';
import { volumeObjects3 } from './three-volume';
/** Shared Three.js scene semantics for WebGL, vector export and CPU ray picking. */
import * as T from 'three';
import { LineSegments2 } from 'three/examples/jsm/lines/LineSegments2.js';
import { LineSegmentsGeometry } from 'three/examples/jsm/lines/LineSegmentsGeometry.js';
import { LineMaterial } from 'three/examples/jsm/lines/LineMaterial.js';
import type { Spec, ViewState } from './engine';
import type { Data3, Geometry3 } from './three-geometry';
import { DEFAULT_LIGHTS, type Light3, type Bounds3, type Camera3, type Vec3, flatten3, threeLegend } from './three-model';
import { mathLabel, mathDimensions, escape } from './math';
import { placeLabels, type LabelRequest, type Segment } from './label-layout';
export type Scene3 = ReturnType<typeof makeScene3>;
export function viewport3(width: number, height: number, compact = false, scalar = false) { const top = compact ? 32 : 52, bottom = scalar ? 108 : compact ? 22 : 40; return { x: 16, y: top, width: Math.max(16, width - 32), height: Math.max(16, height - top - bottom) }; }
export function normalization3(bounds: Bounds3) { const center = bounds.map(r => (r[0] + r[1]) / 2) as Vec3, scale = Math.max(...bounds.map(r => r[1] - r[0])) / 2; return { center, scale, to: (p: Vec3) => new T.Vector3(...p.map((v, i) => (v - center[i]) / scale) as Vec3), from: (p: T.Vector3) => p.toArray().map((v, i) => v * scale + center[i]) as Vec3 }; }
export function camera3(c: Camera3, aspect: number) {
    let camera: T.PerspectiveCamera | T.OrthographicCamera;
    if (c.projection === 'perspective')
        camera = new T.PerspectiveCamera(c.fov, aspect, .005, 1000);
    else
        camera = new T.OrthographicCamera(-2 * aspect, 2 * aspect, 2, -2, .005, 1000);
    camera.position.set(...c.position);
    camera.up.set(...c.up);
    camera.zoom = c.zoom;
    camera.lookAt(new T.Vector3(...c.target));
    camera.updateProjectionMatrix();
    camera.updateMatrixWorld(true);
    return camera;
}
export function cameraValue3(camera: T.PerspectiveCamera | T.OrthographicCamera, target: T.Vector3, base: Camera3): Camera3 { return { ...base, projection: camera instanceof T.PerspectiveCamera ? 'perspective' : 'orthographic', position: camera.position.toArray() as Vec3, target: target.toArray() as Vec3, up: camera.up.toArray() as Vec3, zoom: camera.zoom }; }
type Vertex = T.Vector3;
function clipPolygon(points: Vertex[], lo: Vec3, hi: Vec3) {
    let list = points;
    for (let axis = 0; axis < 3; axis++)
        for (const lower of [true, false]) {
            const value = lower ? lo[axis] : hi[axis], inside = (p: Vertex) => lower ? p.getComponent(axis) >= value - 1e-12 : p.getComponent(axis) <= value + 1e-12, result: Vertex[] = [];
            for (let i = 0; i < list.length; i++) {
                const a = list[i], b = list[(i + 1) % list.length], ai = inside(a), bi = inside(b);
                if (ai)
                    result.push(a);
                if (ai !== bi) {
                    const t = (value - a.getComponent(axis)) / (b.getComponent(axis) - a.getComponent(axis));
                    result.push(a.clone().lerp(b, t));
                }
            }
            list = result;
            if (!list.length)
                return list;
        }
    return list;
}
function clipLine(a: Vertex, b: Vertex, lo: Vec3, hi: Vec3): Vertex[] | null {
    let t0 = 0, t1 = 1;
    for (let k = 0; k < 3; k++) {
        const start = a.getComponent(k), d = b.getComponent(k) - start;
        if (Math.abs(d) < 1e-100) {
            if (start < lo[k] || start > hi[k])
                return null;
            continue;
        }
        let u = (lo[k] - start) / d, v = (hi[k] - start) / d;
        if (u > v)
            [u, v] = [v, u];
        t0 = Math.max(t0, u);
        t1 = Math.min(t1, v);
        if (t0 > t1)
            return null;
    }
    return [a.clone().lerp(b, t0), a.clone().lerp(b, t1)];
}
export function makeScene3(spec: Spec, state: ViewState, data: Data3) {
    const scene = new T.Scene(), bounds = state.bounds3d ?? spec.three!.bounds, norm = normalization3(bounds), lo = norm.to(bounds.map(r => r[0]) as Vec3).toArray() as Vec3, hi = norm.to(bounds.map(r => r[1]) as Vec3).toArray() as Vec3;
    const planes = state.planes3d ?? spec.three!.clipping ?? [], halfspaces = halfspaces3(planes, norm.center, norm.scale), sectionPlanes = planes.filter(p => p.enabled && p.section).map(p => ({ normal: new T.Vector3(...p.normal), offset: (p.offset - p.normal.reduce((s, v, i) => s + v * norm.center[i], 0)) / norm.scale }));
    const group = new T.Group();
    scene.add(group);
    const lights = new T.Group();
    scene.add(lights);
    setSceneLights3(lights, state.lights3d ?? spec.three!.lights ?? DEFAULT_LIGHTS);
    const picks: T.Object3D[] = [], opaque: T.Object3D[] = [], objects: T.Object3D[] = [], lineObstacles: Segment[] = [], clipped = { triangles: 0, lines: 0 };
    const make = (source: Geometry3, vertices: T.Vector3[], kind: Geometry3['kind'], ids: string[], colors: string[] = []) => {
        if (!vertices.length || source.style.opacity <= 0)
            return;
        const geometry = new T.BufferGeometry().setAttribute('position', new T.Float32BufferAttribute(vertices.flatMap(p => p.toArray()), 3));
        let object: T.Object3D;
        const selected = state.selection3d === source.id, color = selected ? '#de7700' : source.style.color;
        if (kind === 'mesh') {
            if (colors.length)
                geometry.setAttribute('color', new T.Float32BufferAttribute(colors.flatMap(c => { const a = new T.Color(c).toArray(); return [...a, ...a, ...a]; }), 3));
            geometry.computeVertexNormals();
            object = new T.Mesh(geometry, source.unlit ? new T.MeshBasicMaterial({ color: colors.length ? '#ffffff' : color, vertexColors: !!colors.length, opacity: source.style.opacity, transparent: source.style.opacity < 1, side: T.DoubleSide }) : new T.MeshPhongMaterial({ color: colors.length ? '#ffffff' : color, vertexColors: !!colors.length, opacity: source.style.opacity, transparent: source.style.opacity < 1, depthWrite: source.style.opacity >= 1, side: T.DoubleSide, flatShading: true, polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1, wireframe: source.style.wireframe, shininess: 28 }));
        }
        else if (kind === 'points')
            object = new T.Points(geometry, new T.PointsMaterial({ color, size: source.style.size * 2, sizeAttenuation: false, opacity: source.style.opacity, transparent: source.style.opacity < 1 }));
        else {
            const lineGeometry = new LineSegmentsGeometry().setPositions(vertices.flatMap(p => p.toArray()));
            const material = new LineMaterial({ color: new T.Color(color).getHex(), linewidth: source.style.width, opacity: source.style.opacity, transparent: source.style.opacity < 1, worldUnits: false, polygonOffset: true, polygonOffsetFactor: -1, polygonOffsetUnits: -1 });
            material.resolution.set(spec.width - 32, spec.height - 92);
            if (colors.length) {
                lineGeometry.setColors(colors.flatMap(c => { const a = new T.Color(c).toArray(); return [...a, ...a]; }));
                material.vertexColors = true;
                material.color.set('#ffffff');
            }
            object = new LineSegments2(lineGeometry, material);
            object.renderOrder = 1;
            geometry.dispose();
        }
        object.userData = { id: source.id, source, element_ids: ids, ...(source.volume_preview ? { volumePreview: source.id } : {}), ...(kind === 'line' ? { lineColors: colors, lineVertices: vertices.flatMap(p => p.toArray()) } : {}) };
        group.add(object);
        picks.push(object);
        objects.push(object);
        if (kind === 'mesh' && source.style.opacity >= .98 && !source.style.wireframe)
            opaque.push(object);
    };
    for (const source of data.objects) {
        const p: Vertex[] = [];
        for (let i = 0; i < source.positions.length; i += 3)
            p.push(norm.to(source.positions.slice(i, i + 3) as Vec3));
        if (source.kind === 'mesh') {
            const out: Vertex[] = [], ids: string[] = [], colors: string[] = [], sections = sectionPlanes.map(() => ({ points: [] as Vertex[], ids: [] as string[] }));
            for (let i = 0; i < source.indices.length; i += 3) {
                const tri = source.indices.slice(i, i + 3).map(k => p[k]), boxPoly = clipPolygon(tri, lo, hi), poly = clipHalfspaces3(boxPoly, halfspaces);
                sectionPlanes.forEach((plane, j) => { const cut = sectionPolygon3(boxPoly, plane), segment = cut && clipLinePlanes3(...cut, halfspaces); if (segment) {
                    sections[j].points.push(...segment);
                    sections[j].ids.push(source.element_ids[i / 3] ?? String(i / 3));
                } });
                if (poly.length !== 3 || poly.some((v, k) => !v.equals(tri[k])))
                    clipped.triangles++;
                for (let j = 1; j < poly.length - 1; j++) {
                    out.push(poly[0], poly[j], poly[j + 1]);
                    ids.push(source.element_ids[i / 3] ?? String(i / 3));
                    if (source.face_colors)
                        colors.push(source.face_colors[i / 3]);
                }
            }
            make(source, out, 'mesh', ids, colors);
            sections.forEach((section, i) => { if (section.points.length)
                make({ ...source, kind: 'line', unlit: true, style: { ...source.style, color: planes.filter(p => p.enabled && p.section)[i].color, width: 3 }, metadata: { ...source.metadata, derived: 'sampled_mesh_section', plane: planes.filter(p => p.enabled && p.section)[i] } }, section.points, 'line', section.ids); });
        }
        else if (source.kind === 'line') {
            const out: Vertex[] = [], ids: string[] = [], colors: string[] = [];
            for (let i = 0; i < p.length - 1; i += source.line_pairs ? 2 : 1) {
                const boxSegment = clipLine(p[i], p[i + 1], lo, hi), segment = boxSegment && clipLinePlanes3(boxSegment[0], boxSegment[1], halfspaces);
                if (segment) {
                    out.push(...segment);
                    const k = source.line_pairs ? i / 2 : i;
                    ids.push(source.element_ids[k] ?? String(k));
                    if (source.segment_colors)
                        colors.push(source.segment_colors[k]);
                }
                else
                    clipped.lines++;
            }
            make(source, out, 'line', ids, colors);
        }
        else {
            const out: Vertex[] = [], ids: string[] = [];
            p.forEach((v, i) => {
                if (v.toArray().every((n, k) => n >= lo[k] && n <= hi[k]) && halfspaces.every(p => p.normal.dot(v) >= p.offset - 1e-10)) {
                    out.push(v);
                    ids.push(source.element_ids[i] ?? String(i));
                }
            });
            make(source, out, 'points', ids);
        }
    }
    if (spec.axes) {
        const points: T.Vector3[] = [];
        for (let axis = 0; axis < 3; axis++)
            for (let a = 0; a < 2; a++)
                for (let b = 0; b < 2; b++) {
                    const p = [...lo] as Vec3, q = [...lo] as Vec3;
                    const i = (axis + 1) % 3, j = (axis + 2) % 3;
                    p[i] = q[i] = a ? hi[i] : lo[i];
                    p[j] = q[j] = b ? hi[j] : lo[j];
                    q[axis] = hi[axis];
                    points.push(new T.Vector3(...p), new T.Vector3(...q));
                }
        for (let axis = 0; axis < 2; axis++)
            for (let k = 1; k < 5; k++) {
                const p = [...lo] as Vec3, q = [...lo] as Vec3;
                p[axis] = q[axis] = lo[axis] + (hi[axis] - lo[axis]) * k / 5;
                q[1 - axis] = hi[1 - axis];
                points.push(new T.Vector3(...p), new T.Vector3(...q));
            }
        const geometry = new T.BufferGeometry().setFromPoints(points), line = new T.LineSegments(geometry, new T.LineBasicMaterial({ color: spec.theme === 'dark' ? '#71839e' : '#acb9ca', transparent: true, opacity: .55 }));
        scene.add(line);
        objects.push(line);
    }
    const volume = volumeObjects3(data.volumes ?? [], norm, bounds, planes, state.fields3d ?? {});
    volume.objects.forEach(o => scene.add(o));
    scene.updateMatrixWorld(true);
    return { parameters: state.parameters, volume, scene, group, lights, picks, opaque, objects, norm, bounds, clipped };
}
export function setSceneLights3(group: T.Group, lights: Light3[]) { group.clear(); for (const l of lights) {
    const light = l.kind === 'ambient' ? new T.AmbientLight(l.color, l.intensity) : l.kind === 'point' ? new T.PointLight(l.color, l.intensity, 0, 2) : new T.DirectionalLight(l.color, l.intensity);
    light.position.set(...l.position);
    group.add(light);
} }
export function setVolumeBackend3(model: Scene3, gpu: boolean) { model.volume.objects.forEach(o => o.visible = gpu); model.objects.filter(o => o.userData.volumePreview).forEach(o => o.visible = !gpu); }
export function disposeScene3(model: Scene3) {
    model.volume.textures.forEach(t => t.dispose());
    model.scene.traverse(o => {
        const mesh = o as T.Mesh;
        if (mesh.geometry)
            mesh.geometry.dispose();
        const m = mesh.material;
        if (m)
            for (const v of Array.isArray(m) ? m : [m])
                v.dispose();
    });
    model.scene.clear();
}
export function project3(p: Vec3, camera: T.Camera, norm: Scene3['norm'], viewport: ReturnType<typeof viewport3>) { const v = norm.to(p).project(camera); return { visible: [v.x, v.y, v.z].every(Number.isFinite), x: viewport.x + (v.x + 1) * viewport.width / 2, y: viewport.y + (1 - v.y) * viewport.height / 2, z: v.z, nx: v.x, ny: v.y }; }
export function labels3(spec: Spec, state: ViewState, data: Data3, model: Scene3, camera: T.Camera, viewport: ReturnType<typeof viewport3>, legend = true, fast = false) {
    const fg = spec.theme === 'dark' ? '#e3e8f0' : '#172236', requests: LabelRequest[] = [], info = new Map<string, {
        text: string;
        math: boolean;
        color: string;
        anchor: [
            number,
            number
        ];
        size: number;
        align: 'start' | 'middle' | 'end';
        opacity?: number;
    }>(), ray = new T.Raycaster(), segments: Segment[] = [];
    const project = (p: Vec3) => project3(p, camera, model.norm, viewport);
    // Project a bounded set of visible geometry edges for label/leader avoidance.
    for (const o of fast ? [] : model.objects.filter(o => o.visible)) {
        const g = (o as T.Mesh).geometry;
        if (!g)
            continue;
        const positions = o.userData.lineVertices ? new T.Float32BufferAttribute(o.userData.lineVertices, 3) : g.getAttribute('position'), stride = o.userData.lineVertices ? 2 : (o as T.Mesh).isMesh ? 3 : 2, step = Math.max(stride, Math.ceil(positions.count / 180 / stride) * stride);
        for (let i = 0; i + stride - 1 < positions.count; i += step) {
            const pairs = stride === 3 ? [[0, 1], [1, 2], [2, 0]] : [[0, 1]];
            for (const [a, b] of pairs) {
                const p = new T.Vector3().fromBufferAttribute(positions, i + a).project(camera), q = new T.Vector3().fromBufferAttribute(positions, i + b).project(camera);
                if (Math.abs(p.z) > 1 || Math.abs(q.z) > 1)
                    continue;
                segments.push({ a: [viewport.x + (p.x + 1) * viewport.width / 2, viewport.y + (1 - p.y) * viewport.height / 2], b: [viewport.x + (q.x + 1) * viewport.width / 2, viewport.y + (1 - q.y) * viewport.height / 2], padding: 1 });
            }
        }
    }
    let svg = '';
    if (spec.title)
        svg += mathLabel(spec.title, spec.width / 2, 24, viewport.y < 40 ? 15 : 20, 'middle', fg, spec.width - 40);
    const items: Array<import('./three-geometry').Label3 & {
        size?: number;
        tick?: boolean;
        axis?: boolean;
        offset?: [
            number,
            number
        ];
        align?: 'start' | 'middle' | 'end';
    }> = [...data.labels];
    if (spec.axes) {
        const b = model.bounds, center = project(b.map(r => (r[0] + r[1]) / 2) as Vec3);
        for (let axis = 0; axis < 3; axis++) {
            const other = [0, 1, 2].filter(i => i !== axis);
            let chosen: {
                a: Vec3;
                b: Vec3;
                normal: [
                    number,
                    number
                ];
                tangent: [
                    number,
                    number
                ];
                score: number;
            } | undefined;
            for (const i of [0, 1])
                for (const j of [0, 1]) {
                    const a = b.map(r => r[0]) as Vec3, z = [...a] as Vec3;
                    a[other[0]] = z[other[0]] = b[other[0]][i];
                    a[other[1]] = z[other[1]] = b[other[1]][j];
                    z[axis] = b[axis][1];
                    if (axis < 2 && a[2] !== b[2][0])
                        continue;
                    const p = project(a), q = project(z);
                    if (!p.visible || !q.visible || Math.abs(p.z) > 1 || Math.abs(q.z) > 1)
                        continue;
                    const dx = q.x - p.x, dy = q.y - p.y, length = Math.hypot(dx, dy);
                    if (length < 16)
                        continue;
                    const tx = dx / length, ty = dy / length, mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2;
                    let nx = -ty, ny = tx;
                    if ((mx - center.x) * nx + (my - center.y) * ny < 0) {
                        nx = -nx;
                        ny = -ny;
                    }
                    const score = Math.abs((mx - center.x) * nx + (my - center.y) * ny) + (axis === 2 ? (center.x - mx) * .12 : 0);
                    if (!chosen || score > chosen.score)
                        chosen = { a, b: z, normal: [nx, ny], tangent: [tx, ty], score };
                }
            if (!chosen)
                continue;
            const { a, b: end, normal: n, tangent: d } = chosen;
            const p = project(a), q = project(end);
            svg += `<path data-axis3d="${axis}" d="M${p.x},${p.y}L${q.x},${q.y}" fill="none" stroke="${fg}" stroke-width="1" opacity=".4"/>`;
            items.push({ id: 'axis:' + axis, text: [spec.xlabel, spec.ylabel, spec.three!.zlabel][axis], position: end, math: true, occlude: false, color: fg, axis: true, align: 'middle', offset: [n[0] * 28 + d[0] * 14, n[1] * 28 + d[1] * 14] });
            for (const t of [0, .5, 1]) {
                const value = b[axis][0] * (1 - t) + b[axis][1] * t, at = [...a] as Vec3;
                at[axis] = value;
                items.push({ id: 'tick:' + axis + ':' + t, text: String(Number(value.toPrecision(4))), position: at, math: false, occlude: false, color: fg, size: 10, tick: true, align: 'middle', offset: [n[0] * 16, n[1] * 16] });
            }
        }
    }
    for (const item of items) {
        const p = project(item.position);
        if (halfspaces3(state.planes3d ?? spec.three!.clipping ?? [], model.norm.center, model.norm.scale).some(plane => plane.normal.dot(model.norm.to(item.position)) < plane.offset - 1e-10))
            continue;
        if (!p.visible || Math.abs(p.z) > 1 || Math.abs(p.nx) > 1 || Math.abs(p.ny) > 1)
            continue;
        if (item.occlude && !fast) {
            ray.setFromCamera(new T.Vector2(p.nx, p.ny), camera);
            const distance = ray.ray.origin.distanceTo(model.norm.to(item.position)), hit = ray.intersectObjects(model.opaque.filter(o => o.visible), false)[0];
            if (hit && hit.distance < distance - .006)
                continue;
        }
        const size = item.size ?? 15, d = item.math ? mathDimensions(item.text, size, 180) : { width: Math.min(220, item.text.length * size * .6), height: size * 1.3 };
        const align = item.align ?? 'start';
        requests.push({ id: item.id, preferred: [p.x + (item.offset?.[0] ?? 15), p.y + (item.offset?.[1] ?? -14)], width: d.width, height: d.height, anchor: align, placement: 'auto', bounds: item.tick ? { x: Math.max(8, p.x - 40), y: Math.max(viewport.y - 4, p.y - 35), width: 85, height: 70 } : { x: 8, y: viewport.y - 4, width: spec.width - 16, height: viewport.height + 14 }, ...(!item.tick && !item.axis && !fast ? { leader: { target: [p.x, p.y] as [
                        number,
                        number
                    ], headSize: 0, gap: 3, padding: 2 } } : {}) });
        info.set(item.id, { ...item, size, align, anchor: [p.x, p.y] });
    }
    const layout = placeLabels(requests, segments, { x: 0, y: 0, width: spec.width, height: spec.height }, legend ? [{ x: 0, y: spec.height - 32, width: spec.width, height: 32 }] : []);
    for (const p of layout) {
        const item = info.get(p.id)!;
        svg += `<g data-label3d="${escape(p.id)}" data-label-conflicts="${p.conflicts}" opacity="${item.opacity ?? 1}" aria-label="${escape(item.text)}">`;
        if (p.leader)
            svg += `<path d="M${p.leader.points[0].join(',')}L${p.leader.points[1].join(',')}" fill="none" stroke="${escape(item.color)}" opacity=".55" stroke-width="1"/>`;
        svg += item.math ? mathLabel(item.text, p.x, p.y, item.size, item.align, item.color, 180) : `<text x="${p.x}" y="${p.y + 5}" text-anchor="${item.align}" font-size="${item.size}" font-family="system-ui" fill="${escape(item.color)}">${escape(item.text)}</text>`;
        svg += '</g>';
    }
    const scales = [...new Map(flatten3(spec.three!.nodes).filter(n => n.color_scale && n.show_colorbar !== false).map(n => [JSON.stringify(n.color_scale), n.color_scale!])).values()].slice(0, 2);
    scales.forEach((scale, i) => { const left = 40 + i * (spec.width - 80) / scales.length, width = (spec.width - 80) / scales.length - 20, y = spec.height - 72, id = 'scalar3-' + i; svg += `<defs><linearGradient id="${id}">${scale.colors.map((c, j) => `<stop offset="${j / (scale.colors.length - 1)}" stop-color="${escape(c)}"/>`).join('')}</linearGradient></defs><g data-colorbar3d="${i}" aria-label="${escape(scale.label)}"><rect x="${left}" y="${y}" width="${width}" height="10" fill="url(#${id})"/>`; for (let j = 0; j <= 4; j++) {
        const x = left + width * j / 4;
        svg += `<text x="${x}" y="${y + 24}" text-anchor="middle" fill="${fg}" font-family="system-ui" font-size="10">${Number((scale.domain[0] + (scale.domain[1] - scale.domain[0]) * j / 4).toPrecision(4))}</text>`;
    } svg += mathLabel(scale.label, left + width / 2, y - 10, 13, 'middle', fg, width) + '</g>'; });
    if (legend) {
        let x = 22;
        for (const l of threeLegend(spec).slice(0, 4)) {
            const width = Math.min(230, (spec.width - 44) / Math.min(4, threeLegend(spec).length)), hidden = state.hidden.includes(l.id);
            svg += `<g data-layer-legend="${escape(l.id)}" role="button" tabindex="0" aria-label="${escape('Toggle ' + l.label)}" aria-pressed="${!hidden}" style="pointer-events:all;cursor:pointer" opacity="${hidden ? .35 : 1}"><rect x="${x}" y="${spec.height - 29}" width="${width}" height="24" fill="${spec.theme === 'dark' ? '#151e2c' : 'white'}"/><path d="M${x + 2},${spec.height - 17}h15" stroke="${escape(l.color)}" stroke-width="2"/>${mathLabel(l.label, x + 23, spec.height - 17, 13, 'start', fg, width - 28)}</g>`;
            x += width;
        }
    }
    return { svg, layout, segments };
}
export function pick3(model: Scene3, camera: T.Camera, nx: number, ny: number) {
    const ray = new T.Raycaster();
    ray.params.Line.threshold = .025;
    ray.params.Points.threshold = .035;
    ray.near = (camera as T.PerspectiveCamera).near ?? 0;
    ray.far = (camera as T.PerspectiveCamera).far ?? Infinity;
    ray.setFromCamera(new T.Vector2(nx, ny), camera);
    const hit = ray.intersectObjects(model.picks.filter(o => o.visible), false)[0];
    if (!hit)
        return null;
    const source = hit.object.userData.source as Geometry3, ids = hit.object.userData.element_ids as string[], index = hit.faceIndex ?? ((hit.object as T.Line).isLine ? Math.floor((hit.index ?? 0) / 2) : hit.index ?? 0), element = ids[index] ?? String(index);
    let point = model.norm.from((hit as T.Intersection & {
        pointOnLine?: T.Vector3;
    }).pointOnLine ?? hit.point);
    if (source.kind === 'points') {
        const original = source.element_ids.indexOf(element);
        if (original >= 0)
            point = source.positions.slice(original * 3, original * 3 + 3) as Vec3;
    }
    const fieldValue = source.field_grid ? gridValue3(source.field_grid, point) : source.field_program ? execute(source.field_program, { ...model.parameters, ...Object.fromEntries(source.field_program.variables.map((v, i) => [v.id, point[i]])) })?.outputs.map(v => Math.abs(v[1]) < 1e-12 ? v[0] : null) : undefined;
    return { ...(fieldValue !== undefined ? { field_value: fieldValue, field_value_method: source.field_grid ? 'trilinear supplied grid' : 'local numeric program' } : {}), object: hit.object.userData.id as string, name: source.name, element, point, quality: source.quality, sources: source.sources, metadata: source.metadata };
}
