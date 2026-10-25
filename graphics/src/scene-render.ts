import { placeLabels, clipSegment, type Box, type Segment, type LabelRequest } from './label-layout';
import { SceneNode, SceneStyle, Matrix, Pair, identity, multiply, transform, flattenScene } from './scene';
import { escape, mathLabel, mathDimensions } from './math';
export type Projection = {
    width: number;
    height: number;
    left: number;
    top: number;
    plotWidth: number;
    plotHeight: number;
    domain: Pair;
    yrange: Pair;
    foreground: string;
    clipToView: boolean;
    curveSegments?: Segment[];
    occlusions?: Box[];
    project?: (point: Pair) => Pair;
    nonlinear?: boolean;
};
/** Project vector geometry, preserving screen-pixel stroke widths and labels. */
export function renderScene(nodes: SceneNode[], view: Projection) {
    let counter = 0;
    const defaults: Required<SceneStyle> = { stroke: view.foreground, fill: 'none', width: 1.7, opacity: 1, dash: [], linecap: 'round', linejoin: 'round', size: 4, font_size: 19 };
    function map(frame: string, matrix: Matrix, p: Pair): Pair {
        const [x, y] = transform(matrix, p);
        const bounded = (p: Pair): Pair => p.map(v => Number.isFinite(v) ? Math.max(-1e7, Math.min(1e7, v)) : NaN) as Pair;
        if (frame === 'pixel')
            return bounded([x, y]);
        if (frame === 'panel')
            return bounded([view.left + x * view.plotWidth, view.top + (1 - y) * view.plotHeight]);
        if (view.project)
            return bounded(view.project([x, y]));
        return bounded([view.left + (x - view.domain[0]) / (view.domain[1] - view.domain[0]) * view.plotWidth, view.top + view.plotHeight - (y - view.yrange[0]) / (view.yrange[1] - view.yrange[0]) * view.plotHeight]);
    }
    const segments: Segment[] = [...(view.curveSegments ?? [])], requests: LabelRequest[] = [];
    const canvas: Box = { x: 0, y: 0, width: view.width, height: view.height };
    const area: Box = view.clipToView ? { x: view.left + 3, y: view.top + 3, width: view.plotWidth - 6, height: view.plotHeight - 6 } : canvas;
    function collect(n: SceneNode, parent: Matrix, frame: string, inherited: Required<SceneStyle>, parentClips: Pair[][]) {
        const matrix = multiply(parent, n.transform), currentFrame = n.coordinates === 'inherit' ? frame : n.coordinates, s = { ...inherited, ...n.style };
        s.opacity = inherited.opacity * (n.style.opacity ?? 1);
        if (s.opacity === 0)
            return;
        const P = (p: Pair) => map(currentFrame, matrix, p), clips = [...parentClips];
        if (n.clip) {
            const [a, b, c, d] = n.clip;
            clips.push([[a, b], [c, b], [c, d], [a, d]].map(p => P(p as Pair)));
        }
        function polyline(points: Pair[], closed = false, padding = s.width / 2) {
            for (let i = 1; i < points.length + (closed ? 1 : 0); i++) {
                if (![...points[i - 1], ...points[i % points.length]].every(Number.isFinite))
                    continue;
                let line: [
                    Pair,
                    Pair
                ] | null = [points[i - 1], points[i % points.length]];
                for (const polygon of clips) {
                    const xs = polygon.map(p => p[0]), ys = polygon.map(p => p[1]), left = Math.min(...xs), top = Math.min(...ys);
                    line = line && clipSegment(line[0], line[1], { x: left, y: top, width: Math.max(...xs) - left, height: Math.max(...ys) - top });
                }
                if (line)
                    segments.push({ a: line[0], b: line[1], padding });
            }
        }
        const stroke = s.stroke !== 'none' && s.stroke !== 'transparent' && s.width > 0;
        switch (n.kind) {
            case 'group':
                n.children.forEach(c => collect(c, matrix, currentFrame, s, clips));
                break;
            case 'text': {
                const p = P(n.position), metrics = n.math ? mathDimensions(n.text, s.font_size) : { width: [...n.text].reduce((sum, c) => sum + (/[ilI.,:;! ]/.test(c) ? .3 : /[MW@]/.test(c) ? .9 : c.charCodeAt(0) > 0x2e80 ? 1 : .6), 0) * s.font_size, height: s.font_size * 1.3 };
                if (!p.every(Number.isFinite))
                    break;
                requests.push({ id: n.id, preferred: [p[0] + n.offset[0], p[1] + n.offset[1]], width: metrics.width, height: metrics.height, anchor: n.anchor, placement: n.placement ?? (currentFrame === 'data' ? 'auto' : 'fixed'), bounds: area, clips,
                    ...(n.leader ? { leader: { target: P(n.leader.target), headSize: n.leader.head_size, gap: n.leader.target_gap, padding: s.width / 2 } } : {}) });
                break;
            }
            case 'point': {
                const p = P(n.position);
                polyline([[p[0] - s.size, p[1]], [p[0] + s.size, p[1]]], false, s.size);
                break;
            }
            case 'line':
            case 'polygon':
            case 'arrow':
                if (stroke)
                    polyline(n.points.map(P), n.kind === 'polygon', n.kind === 'arrow' ? Math.max(s.width / 2, n.head_size! * .4) : s.width / 2);
                break;
            case 'rectangle':
            case 'image': {
                if (stroke || n.kind === 'image') {
                    const [a, b, c, d] = n.bounds;
                    polyline([[a, b], [c, b], [c, d], [a, d]].map(p => P(p as Pair)), true);
                }
                break;
            }
            case 'circle':
            case 'ellipse':
            case 'disk': {
                if (stroke) {
                    const points: Pair[] = [];
                    for (let i = 0; i < 96; i++) {
                        const t = 2 * Math.PI * i / 96;
                        points.push(P([n.center[0] + n.radii[0] * Math.cos(t), n.center[1] + n.radii[1] * Math.sin(t)]));
                    }
                    polyline(points, true);
                }
                break;
            }
            case 'path': {
                if (!stroke)
                    break;
                let current: Pair = [0, 0], start: Pair = [0, 0];
                for (const command of n.commands) {
                    if (command[0] === 'M') {
                        current = [command[1], command[2]];
                        start = current;
                    }
                    else if (command[0] === 'Z') {
                        polyline([P(current), P(start)]);
                        current = start;
                    }
                    else if (command[0] === 'L') {
                        const end: Pair = [command[1], command[2]];
                        polyline([P(current), P(end)]);
                        current = end;
                    }
                    else {
                        const points: Pair[] = [P(current)], end: Pair = command[0] === 'Q' ? [command[3], command[4]] : [command[5], command[6]];
                        for (let i = 1; i <= 24; i++) {
                            const t = i / 24, u = 1 - t;
                            const p: Pair = command[0] === 'Q' ? [u * u * current[0] + 2 * u * t * command[1] + t * t * end[0], u * u * current[1] + 2 * u * t * command[2] + t * t * end[1]] : [u * u * u * current[0] + 3 * u * u * t * command[1] + 3 * u * t * t * command[3] + t * t * t * end[0], u * u * u * current[1] + 3 * u * u * t * command[2] + 3 * u * t * t * command[4] + t * t * t * end[1]];
                            points.push(P(p));
                        }
                        polyline(points);
                        current = end;
                    }
                }
                break;
            }
        }
    }
    nodes.forEach(n => collect(n, identity, 'data', defaults, []));
    const labelLayout = placeLabels(requests, segments, canvas, view.occlusions), placements = new Map(labelLayout.map(p => [p.id, p]));
    for (const p of labelLayout)
        if (p.leader)
            segments.push({ a: p.leader.points[0], b: p.leader.points[1], padding: Math.max(p.leader.padding, p.leader.headSize * .4) });
    function draw(n: SceneNode, parent: Matrix, frame: string, inherited: Required<SceneStyle>): string {
        const matrix = multiply(parent, n.transform), currentFrame = n.coordinates === 'inherit' ? frame : n.coordinates;
        const s = { ...inherited, ...n.style };
        // Group opacity multiplies descendants; other style properties inherit normally.
        s.opacity = inherited.opacity * (n.style.opacity ?? 1);
        const P = (p: Pair) => map(currentFrame, matrix, p), point = (p: Pair) => P(p).join(',');
        const path = (pts: Pair[], close = false) => {
            let d = '', open = false, allValid = true;
            const expanded: Pair[] = [];
            for (let i = 0; i < pts.length; i++) {
                if (view.nonlinear && currentFrame === 'data' && i) {
                    const a = pts[i - 1], b = pts[i];
                    for (let k = 1; k < 16; k++)
                        expanded.push([a[0] + (b[0] - a[0]) * k / 16, a[1] + (b[1] - a[1]) * k / 16]);
                }
                expanded.push(pts[i]);
            }
            for (const p of expanded) {
                const v = P(p);
                if (!v.every(Number.isFinite)) {
                    open = false;
                    allValid = false;
                    continue;
                }
                d += (open ? 'L' : 'M') + v.join(',');
                open = true;
            }
            return d + (close && allValid ? ' Z' : '');
        };
        let shape = '', clip = '';
        const attrs = `stroke="${escape(s.stroke)}" fill="${escape(s.fill)}" stroke-width="${s.width}" stroke-linecap="${s.linecap}" stroke-linejoin="${s.linejoin}"${s.dash.length ? ` stroke-dasharray="${s.dash.join(' ')}"` : ''}`;
        if (n.clip) {
            const [a, b, c, d] = n.clip, id = 'wolfviz-scene-clip-' + counter++;
            clip = `<defs><clipPath id="${id}" clipPathUnits="userSpaceOnUse"><path d="${path([[a, b], [c, b], [c, d], [a, d]], true)}"/></clipPath></defs><g clip-path="url(#${id})">`;
        }
        switch (n.kind) {
            case 'point': {
                const [x, y] = P(n.position);
                if (!Number.isFinite(x) || !Number.isFinite(y))
                    break;
                shape = `<circle cx="${x}" cy="${y}" r="${s.size}" ${attrs} fill="${escape(s.fill === 'none' ? s.stroke : s.fill)}"/>`.replace(`fill="${escape(s.fill)}" `, '');
                break;
            }
            case 'line':
            case 'polygon':
                shape = `<path d="${path(n.points, n.kind === 'polygon')}" ${attrs}${n.kind === 'line' ? ' fill="none"' : ''}/>`;
                if (n.kind === 'line')
                    shape = shape.replace(`fill="${escape(s.fill)}" `, '');
                break;
            case 'arrow': {
                const [a, b] = n.points.map(P), angle = Math.atan2(b[1] - a[1], b[0] - a[0]), size = n.head_size!, c: Pair = [b[0] - size * Math.cos(angle - .4), b[1] - size * Math.sin(angle - .4)], d: Pair = [b[0] - size * Math.cos(angle + .4), b[1] - size * Math.sin(angle + .4)];
                if (![...a, ...b].every(Number.isFinite))
                    break;
                shape = `<path d="M${a}L${b}" ${attrs}/><path d="M${c}L${b}L${d}Z" fill="${escape(s.stroke)}" stroke="none"/>`;
                break;
            }
            case 'rectangle': {
                const [a, b, c, d] = n.bounds;
                shape = `<path d="${path([[a, b], [c, b], [c, d], [a, d]], true)}" ${attrs}/>`;
                break;
            }
            case 'circle':
            case 'ellipse':
            case 'disk': {
                if (view.nonlinear && currentFrame === 'data') {
                    const points: Pair[] = Array.from({ length: 129 }, (_, i) => [n.center[0] + n.radii[0] * Math.cos(i * Math.PI / 64), n.center[1] + n.radii[1] * Math.sin(i * Math.PI / 64)]);
                    shape = `<path d="${path(points, true)}" ${attrs}/>`;
                    break;
                }
                // Singular-value decomposition turns any affine ellipse into an
                // unscaled native SVG ellipse, retaining pixel-width strokes.
                const center = P(n.center), px = P([n.center[0] + n.radii[0], n.center[1]]), py = P([n.center[0], n.center[1] + n.radii[1]]);
                const a = px[0] - center[0], b = px[1] - center[1], c = py[0] - center[0], d = py[1] - center[1];
                const xx = a * a + c * c, yy = b * b + d * d, xy = a * b + c * d;
                const rx = Math.sqrt(Math.max(0, (xx + yy + Math.hypot(xx - yy, 2 * xy)) / 2));
                const ry = rx === 0 ? 0 : Math.abs(a * d - b * c) / rx, angle = .5 * Math.atan2(2 * xy, xx - yy) * 180 / Math.PI;
                if (![...center, rx, ry, angle].every(Number.isFinite))
                    break;
                const fill = n.kind === 'disk' && s.fill === 'none' ? s.stroke : s.fill;
                shape = `<ellipse cx="${center[0]}" cy="${center[1]}" rx="${rx}" ry="${ry}" transform="rotate(${angle} ${center[0]} ${center[1]})" ${attrs.replace(`fill="${escape(s.fill)}"`, `fill="${escape(fill)}"`)}/>`;
                break;
            }
            case 'path': {
                if (view.nonlinear && currentFrame === 'data') {
                    let cursor: Pair = [0, 0], start: Pair = [0, 0], points: Pair[] = [], d = '';
                    const flush = (closed = false) => { d += path(points, closed); points = []; };
                    for (const c of n.commands) {
                        if (c[0] === 'M') {
                            flush();
                            cursor = [c[1], c[2]] as Pair;
                            start = cursor;
                            points.push(cursor);
                        }
                        else if (c[0] === 'L') {
                            cursor = [c[1], c[2]] as Pair;
                            points.push(cursor);
                        }
                        else if (c[0] === 'Z') {
                            points.push(start);
                            flush(true);
                            cursor = start;
                        }
                        else {
                            const a = cursor;
                            for (let k = 1; k <= 32; k++) {
                                const t = k / 32, u = 1 - t;
                                if (c[0] === 'Q')
                                    points.push([u * u * a[0] + 2 * u * t * (c[1] as number) + t * t * (c[3] as number), u * u * a[1] + 2 * u * t * (c[2] as number) + t * t * (c[4] as number)]);
                                else
                                    points.push([u ** 3 * a[0] + 3 * u * u * t * (c[1] as number) + 3 * u * t * t * (c[3] as number) + t ** 3 * (c[5] as number), u ** 3 * a[1] + 3 * u * u * t * (c[2] as number) + 3 * u * t * t * (c[4] as number) + t ** 3 * (c[6] as number)]);
                            }
                            cursor = points.at(-1)!;
                        }
                    }
                    flush();
                    shape = `<path d="${d}" ${attrs} fill-rule="evenodd"/>`;
                    break;
                }
                let d = '';
                for (const c of n.commands) {
                    d += c[0];
                    for (let i = 1; i < c.length; i += 2)
                        d += point([c[i] as number, c[i + 1] as number]) + ' ';
                }
                shape = `<path d="${d}" ${attrs} fill-rule="evenodd"/>`;
                break;
            }
            case 'text': {
                const p = P(n.position), placed = placements.get(n.id), x = placed?.x ?? p[0] + n.offset[0], y = placed?.y ?? p[1] + n.offset[1], color = s.fill === 'none' ? s.stroke : s.fill;
                if (!Number.isFinite(x) || !Number.isFinite(y))
                    break;
                shape = n.math ? mathLabel(n.text, x, y, s.font_size, n.anchor, color) : `<text x="${x}" y="${y}" text-anchor="${n.anchor}" dominant-baseline="central" fill="${escape(color)}" font-family="system-ui,sans-serif" font-size="${s.font_size}">${escape(n.text)}</text>`;
                if (placed?.leader) {
                    const { points: [a, b], headSize: size } = placed.leader, angle = Math.atan2(b[1] - a[1], b[0] - a[0]);
                    const c: Pair = [b[0] - size * Math.cos(angle - .4), b[1] - size * Math.sin(angle - .4)], d: Pair = [b[0] - size * Math.cos(angle + .4), b[1] - size * Math.sin(angle + .4)];
                    shape = `<path data-annotation-leader="true" d="M${a}L${b}" ${attrs.replace(/fill="[^"]*"/, 'fill="none"')}/><path data-annotation-head="true" d="M${c}L${b}L${d}Z" fill="${escape(s.stroke)}" stroke="none"/>` + shape;
                }
                if (placed)
                    shape = `<g data-label-box="${[placed.box.x, placed.box.y, placed.box.width, placed.box.height].join(' ')}" data-label-moved="${placed.moved}" data-label-conflicts="${placed.conflicts}"${placed.leaderConflicts !== undefined ? ` data-leader-conflicts="${placed.leaderConflicts}"` : ''}>${shape}</g>`;
                break;
            }
            case 'image': {
                const [x0, y0, x1, y1] = n.bounds;
                const a = P([x0, currentFrame === 'pixel' ? y0 : y1]), b = P([x1, currentFrame === 'pixel' ? y0 : y1]), c = P([x0, currentFrame === 'pixel' ? y1 : y0]);
                if (![...a, ...b, ...c].every(Number.isFinite))
                    break;
                shape = `<image href="${escape(n.data)}" x="0" y="0" width="1" height="1" preserveAspectRatio="none" style="image-rendering:${(n as any).image_rendering === 'pixelated' ? 'pixelated' : 'auto'}" transform="matrix(${b[0] - a[0]} ${b[1] - a[1]} ${c[0] - a[0]} ${c[1] - a[1]} ${a[0]} ${a[1]})"/>`;
                break;
            }
            case 'group':
                shape = n.children.map(child => draw(child, matrix, currentFrame, s)).join('');
                break;
        }
        // Opacity is carried only on leaves; nested groups would multiply it twice.
        return `<g data-scene-id="${escape(n.id)}" data-kind="${n.kind}" aria-label="${escape(n.name)}"${n.kind !== 'group' ? ` opacity="${s.opacity}"` : ''}>${clip}${shape}${n.clip ? '</g>' : ''}</g>`;
    }
    const markup = nodes.map(n => draw(n, identity, 'data', defaults)).join('');
    return { svg: view.clipToView ? `<g clip-path="url(#wolfviz-plot)">${markup}</g>` : markup,
        labelLayout, labelObstacles: segments,
        rasterized: flattenScene(nodes).filter(n => n.kind === 'image').map(n => n.id) };
}
