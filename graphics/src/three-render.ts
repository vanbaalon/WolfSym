import * as T from 'three';
/** Deterministic projected-vector export with Three.js SVGRenderer. No GPU required. */
import { SVGRenderer } from 'three/examples/jsm/renderers/SVGRenderer.js';
import { DOMImplementation, XMLSerializer } from '@xmldom/xmldom';
import type { Spec, ViewState } from './engine';
import type { RenderOptions } from './render';
import { sample3D, type Data3 } from './three-geometry';
import { setVolumeBackend3, makeScene3, disposeScene3, camera3, viewport3, labels3, type Scene3 } from './three-scene';
import { escape } from './math';
import { DEFAULT_LIGHTS, flatten3 } from './three-model';
export type ThreeResult = {
    data: Data3;
    metadata: Record<string, unknown>;
};
function document3() {
    if (typeof document !== 'undefined')
        return;
    const doc = new DOMImplementation().createDocument(null, 'root', null), create = doc.createElementNS.bind(doc);
    doc.createElementNS = ((ns: string, name: string) => { const el = create(ns, name) as any; el.style = {}; return el; }) as any;
    (globalThis as any).document = doc;
}
export function metadata3(spec: Spec, state: ViewState, data: Data3, rasterized: string[] = []) { return { clipping: state.planes3d ?? spec.three!.clipping ?? [], fields: state.fields3d ?? {}, volumes: (data.volumes ?? []).map(v => ({ id: v.id, size: v.grid.size, mode: state.fields3d?.[v.id]?.mode ?? v.mode, level: state.fields3d?.[v.id]?.level ?? v.level, gpu: 'Three.js VolumeRenderShader1', scalar_texture_bits: 8, vector_representation: 'three orthogonal sampled slices; not the volume projection' })), lights: state.lights3d ?? spec.three!.lights ?? DEFAULT_LIGHTS, schema: spec.schema, renderer: rasterized.length ? 'three-webgl/0.186.1' : 'three-svg/0.186.1', quality: 'sampled_or_supplied_or_user_geometry', precision_bits: 53, render_geometry_precision_bits: 32, coordinate_normalization: 'uniform centered scene units', backend: rasterized.length ? 'webgl2-raster' : 'projected-vector', rasterized_layers: rasterized, vector_limitations: rasterized.length ? [] : ['Painter triangle depth sorting; intersections and transparency may differ from depth-buffered WebGL. No textures, shadows or advanced shading.'], bounds: state.bounds3d ?? spec.three!.bounds, camera: state.camera3d ?? spec.three!.camera, parameters: state.parameters, hidden_layers: state.hidden, selection3d: state.selection3d ?? null, geometry: data.diagnostics, scene3d: spec.three!.nodes, figure_size_px: [spec.width, spec.height], math_fonts: 'MathJax TeX SVG paths' }; }
export function svg3(spec: Spec, body: string, overlay: string, metadata: unknown) { const bg = spec.theme === 'dark' ? '#151e2c' : '#ffffff'; return `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${spec.width}" height="${spec.height}" viewBox="0 0 ${spec.width} ${spec.height}" role="img" aria-label="${escape(spec.title || 'WolfSymb 3D figure')}"><metadata>${escape(JSON.stringify(metadata))}</metadata><rect width="${spec.width}" height="${spec.height}" fill="${bg}"/>${body}${overlay}</svg>`; }
export function vectorBody3(model: Scene3, camera: ReturnType<typeof camera3>, v: ReturnType<typeof viewport3>) {
    document3();
    // Adapt SVGRenderer's world-sized point sprites to screen-sized GPU glyphs.
    const volumeVisibility = model.volume.objects.map(o => o.visible), previewVisibility = model.objects.filter(o => o.userData.volumePreview).map(o => o.visible);
    setVolumeBackend3(model, false);
    const temporary = new T.Group(), hidden: T.Object3D[] = [];
    for (const object of model.objects) {
        if (object.userData.lineVertices) {
            hidden.push(object);
            object.visible = false;
            const source = object.userData.source, material = new T.LineBasicMaterial({ color: (object as T.Mesh<T.BufferGeometry, T.Material & {
                    color: T.Color;
                }>).material.color, linewidth: source.style.width, opacity: source.style.opacity, transparent: source.style.opacity < 1 }), line = new T.LineSegments(new T.BufferGeometry().setAttribute('position', new T.Float32BufferAttribute(object.userData.lineVertices, 3)), material);
            if (object.userData.lineColors?.length) {
                line.geometry.dispose();
                line.material.dispose();
                const positions = object.userData.lineVertices as number[], colors = object.userData.lineColors as string[];
                colors.forEach((c, i) => temporary.add(new T.LineSegments(new T.BufferGeometry().setAttribute('position', new T.Float32BufferAttribute(positions.slice(i * 6, i * 6 + 6), 3)), new T.LineBasicMaterial({ color: c, linewidth: source.style.width, opacity: source.style.opacity, transparent: source.style.opacity < 1 }))));
            }
            else
                temporary.add(line);
            continue;
        }
        if (!(object as T.Points).isPoints)
            continue;
        const points = object as T.Points<T.BufferGeometry, T.PointsMaterial>;
        if (points.material.sizeAttenuation)
            continue;
        const a = points.geometry.getAttribute('position');
        hidden.push(points);
        points.visible = false;
        for (let i = 0; i < a.count; i++) {
            const p = new T.Vector3().fromBufferAttribute(a, i).applyMatrix4(points.matrixWorld), clip = new T.Vector4(p.x, p.y, p.z, 1).applyMatrix4(camera.matrixWorldInverse).applyMatrix4(camera.projectionMatrix);
            if (Math.abs(clip.w) < 1e-12 || Math.abs(clip.z / clip.w) > 1)
                continue;
            const size = points.material.size * 2 * Math.abs(clip.w) / (Math.abs(camera.projectionMatrix.elements[0]) * v.width), geometry = new T.BufferGeometry().setFromPoints([p]), material = points.material.clone();
            material.size = size;
            temporary.add(new T.Points(geometry, material));
        }
    }
    model.scene.add(temporary);
    const renderer = new SVGRenderer();
    renderer.setSize(v.width, v.height);
    renderer.setPrecision(3);
    renderer.overdraw = .25;
    try {
        renderer.render(model.scene, camera);
    }
    finally {
        model.scene.remove(temporary);
        hidden.forEach(o => o.visible = true);
        model.volume.objects.forEach((o, i) => o.visible = volumeVisibility[i]);
        model.objects.filter(o => o.userData.volumePreview).forEach((o, i) => o.visible = previewVisibility[i]);
        temporary.traverse(o => { const p = o as T.Points<T.BufferGeometry, T.PointsMaterial>; p.geometry?.dispose(); p.material?.dispose(); });
    }
    const node = renderer.domElement;
    node.setAttribute('x', String(v.x));
    node.setAttribute('y', String(v.y));
    node.setAttribute('data-three-vector', 'true');
    const result = typeof node.outerHTML === 'string' ? node.outerHTML : new XMLSerializer().serializeToString(node as any);
    return result + (model.volume.objects.length ? `<text x="${v.x + 8}" y="${v.y + 14}" font-family="system-ui" font-size="11" fill="#62758b" data-volume-preview-label="true">Volume preview: three orthogonal slices</text>` : '');
}
export function render3D(spec: Spec, state: ViewState, preview = false, options: RenderOptions = {}) {
    document3();
    const data = sample3D(spec, state, preview), model = makeScene3(spec, state, data), v = viewport3(spec.width, spec.height, options.compact, flatten3(spec.three!.nodes).some(n => !!n.color_scale && n.show_colorbar !== false)), camera = camera3(state.camera3d ?? spec.three!.camera, v.width / v.height), body = vectorBody3(model, camera, v), overlay = labels3(spec, state, data, model, camera, v, options.legend !== 'none'), metadata = metadata3(spec, state, data);
    disposeScene3(model);
    return { scientific: undefined, svg: svg3(spec, body, overlay.svg, { ...metadata, label_layout: overlay.layout }), data: [], domain: [...state.domain] as [
            number,
            number
        ], yrange: [...(state.yrange ?? spec.yrange ?? [-1, 1])] as [
            number,
            number
        ], rasterized: [] as string[], labelLayout: overlay.layout, labelObstacles: overlay.segments, three: { data, metadata } as ThreeResult };
}
