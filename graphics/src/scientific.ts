import {numericBackend} from './wasm-numeric';
import {xyView,gridView,packedMetrics} from './packed';
import type { Spec, ViewState } from './engine';
import type { SceneNode, Pair } from './scene';
import type { Plot, ColorScale } from './scientific-model';
import { execute, Complex } from './numeric';
import { fraction, fromFraction, forward } from './scales';
import { pngRGBA } from './png';
export type Hit = {
    x: number;
    y: number;
    layer: string;
    id: string;
    values: Record<string, unknown>;
};
export type ScientificResult = {
    scene: SceneNode[];
    hits: Hit[];
    diagnostics: Record<string, any>[];
    bounds: {
        x: Pair;
        y: Pair;
    };
    colorbars: Plot[];
};
type Vertex = [
    number,
    number,
    number
];
const valid = (p: number[]) => p.every(v => Number.isFinite(v) && Math.abs(v) <= 1e100);
const rgb = (color: string) => [1, 3, 5].map(i => parseInt(color.slice(i, i + 2), 16));
function normalized(v: number, s: ColorScale) {
    const f = (x: number) => s.norm === 'log' ? (x > 0 ? Math.log(x) : NaN) : s.norm === 'symlog' ? Math.sign(x) * Math.log1p(Math.abs(x) / s.threshold) : x;
    const t = (f(v) - f(s.domain[0])) / (f(s.domain[1]) - f(s.domain[0]));
    return s.norm === 'cyclic' ? ((t % 1) + 1) % 1 : Math.max(0, Math.min(1, t));
}
export function colorValue(v: number, s: ColorScale): number[] {
    if (s.norm === 'categorical') {
        const i = Math.round(v);
        return i >= 0 && i < s.colors.length ? [...rgb(s.colors[i]), 255] : [0, 0, 0, 0];
    }
    const t = normalized(v, s) * (s.colors.length - 1);
    if (!Number.isFinite(t))
        return [0, 0, 0, 0];
    const i = Math.min(s.colors.length - 2, Math.floor(t)), f = t - i, a = rgb(s.colors[i]), b = rgb(s.colors[i + 1]);
    return [...a.map((n, j) => Math.round(n + (b[j] - n) * f)), 255];
}
const hex = (bytes: number[]) => '#' + bytes.slice(0, 3).map(v => v.toString(16).padStart(2, '0')).join('');
export function component(z: Complex, which = 're') {
    switch (which) {
        case 'im': return z[1];
        case 'abs': return Math.hypot(...z);
        case 'logabs': return Math.log(Math.hypot(...z));
        case 'arg': return z[0] || z[1] ? Math.atan2(z[1], z[0]) : NaN;
        default: return z[0];
    }
}
function clippedPolygon(input: Vertex[], level: number, above: boolean) {
    const output: Vertex[] = [];
    for (let i = 0; i < input.length; i++) {
        const a = input[i], b = input[(i + 1) % input.length], ia = above ? a[2] >= level : a[2] <= level, ib = above ? b[2] >= level : b[2] <= level;
        if (ia)
            output.push(a);
        if (ia !== ib) {
            const t = (level - a[2]) / (b[2] - a[2]);
            output.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, level]);
        }
    }
    return output;
}
export function triangleContour(vertices: Vertex[], level: number): Pair[] {
    const points: Pair[] = [];
    for (let i = 0; i < 3; i++) {
        const a = vertices[i], b = vertices[(i + 1) % 3];
        if ((a[2] <= level && b[2] > level) || (b[2] <= level && a[2] > level)) {
            const t = (level - a[2]) / (b[2] - a[2]);
            points.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]);
        }
    }
    return points;
}
export function sampleValue(p: Plot, parameters: Record<string, number>, x: number, y: number) {
    if (p.program) {
        const vars = p.program.variables, values: Record<string, number | Complex> = { ...parameters, [vars[0].id]: p.complex_input ? [x, y] : x };
        if (vars[1])
            values[vars[1].id] = y;
        if (p.mask && !execute(p.mask, values)?.outputs[0][0])
            return null;
        return execute(p.program, values);
    }
    const [a, b, c, d] = p.grid_domain!;
    if (x < a || x > b || y < c || y > d)
        return null;
    function interpolate(g: (number | null)[][]) {
        const nx = g[0].length, ny = g.length;
        function coordinate(value: number, axis: number, n: number, lo: number, hi: number) {
            const coordinates = p.grid_axes?.[axis];
            if (!coordinates)
                return (value - lo) / (hi - lo) * (n - 1);
            let i = 0;
            while (i < coordinates.length - 2 && value >= coordinates[i + 1])
                i++;
            return p.interpolation === 'nearest' ? Math.min(n - 1, i) : i + (value - coordinates[i]) / (coordinates[i + 1] - coordinates[i]);
        }
        const u = coordinate(x, 0, nx, a, b), v = coordinate(y, 1, ny, c, d), i = Math.max(0, Math.min(nx - 1, Math.floor(u))), j = Math.max(0, Math.min(ny - 1, Math.floor(v)));
        if (p.interpolation === 'nearest')
            return g[j][i];
        const i1 = Math.min(nx - 1, i + 1), j1 = Math.min(ny - 1, j + 1), data = [g[j][i], g[j][i1], g[j1][i], g[j1][i1]];
        if (data.some(v => v === null))
            return null;
        const tx = u - i, ty = v - j;
        return (data[0]! * (1 - tx) + data[1]! * tx) * (1 - ty) + (data[2]! * (1 - tx) + data[3]! * tx) * ty;
    }
    const real = interpolate(p.grid!);
    if (real === null)
        return null;
    const imag = p.imag_grid ? interpolate(p.imag_grid) : 0, vector = p.vector_grid ? interpolate(p.vector_grid) : undefined;
    if (imag === null || vector === null)
        return null;
    return { outputs: vector !== undefined ? [[real, 0], [vector, 0]] as Complex[] : [[real, imag]] as Complex[], guards: [], branches: [] };
}
export function buildPlots(spec: Spec, state: ViewState, domain: Pair, yrange: Pair, preview: boolean, margin: {
    left: number;
    right: number;
    top: number;
    bottom: number;
}): ScientificResult {
    const scene: SceneNode[] = [], hits: Hit[] = [], diagnostics: Record<string, any>[] = [], all: Pair[] = [], colorbars: Plot[] = [];
    const width = spec.width - margin.left - margin.right, height = spec.height - margin.top - margin.bottom;
    const X = (x: number) => margin.left + fraction(x, domain, spec.scales?.x) * width, Y = (y: number) => margin.top + (1 - fraction(y, yrange, spec.scales?.y)) * height;
    const U = (x: number) => fromFraction((x - margin.left) / width, domain, spec.scales?.x), V = (y: number) => fromFraction(1 - (y - margin.top) / height, yrange, spec.scales?.y);
    let nodes = 0, vertices = 0, totalEvaluations = 0;
    for (const sourcePlot of spec.plots ?? []) {
        let p=sourcePlot;
        const report: Record<string, any> = { id: p.id, kind: p.kind, mode: p.mode, quality: p.program ? 'sampled' : 'supplied_data', precision_bits: 53, evaluations: 0, invalid_samples: 0, unresolved_cells: [], warnings: [], sources: p.program?.sources ?? [], function_semantics: p.program?.function_semantics, branch: p.program?.branch, vertices: 0, termination: [] };
        diagnostics.push(report);
        if (state.hidden.includes(p.id)) {
            report.hidden = true;
            continue;
        }
        let packedRows:ReturnType<typeof xyView>|undefined;
        if(p.packed){
            report.source_buffer={sha256:p.packed.sha256,shape:p.packed.shape,encoding:p.packed.encoding,bytes:p.packed.bytes};
            report.cache=packedMetrics();
            if(p.packed.kind==='xy'){
                packedRows=xyView(p.packed,p.mode,domain,yrange,width,height,X,Y);
                report.representation=packedRows.aggregated?(p.mode==='line'?'pixel-minmax-envelope':'screen-cell-counts'):'original-rows';
                report.source_rows=p.packed.shape[0];report.visible_rows=packedRows.visible;report.display_rows=packedRows.rows.length||packedRows.bins.length;report.aggregate_bins=packedRows.bins;
                report.individual_identity=!packedRows.aggregated;
                p={...p,data:packedRows.rows,ids:packedRows.indices.map(i=>'row:'+i)};
            }else{
                const g=gridView(p.packed,p.grid_domain!,domain,yrange);report.representation=g.aggregated?'visible-cell-means':'source-cells';report.source_window=g.source_window;report.tile_counts=g.counts;report.tile_ranges=g.ranges;report.individual_identity=false;
                if(!g.grid.length||!g.grid[0].length)continue;
                p={...p,grid:g.grid,grid_axes:g.axes,grid_domain:g.domain as [number,number,number,number],interpolation:'nearest'};
            }
        }
        if (p.show_colorbar && p.color_scale && colorbars.length < 2)
            colorbars.push(p);
        const paths = new Map<string, any[]>(), labeled = new Set<number>();
        function node(kind: string, geometry: any, style: any = {}, coordinates = 'data') {
            style = Object.fromEntries(Object.entries(style).filter(([, v]) => v !== undefined));
            if (nodes++ > 25000) {
                report.warnings.push('Generated node budget exhausted');
                return;
            }
            scene.push({ kind, id: `generated:${p.id}:${nodes}`, name: p.label, coordinates, transform: [1, 0, 0, 1, 0, 0], clip: null, metadata: { plot: p.id, quality: report.quality }, style: { stroke: p.color, fill: 'none', width: p.width, ...style }, ...geometry } as SceneNode);
        }
        function path(points: Pair[], stroke = p.color, fill = 'none', closed = false) {
            if (!points.length || vertices + points.length > 100000) {
                if (points.length)
                    report.warnings.push('Geometry budget exhausted');
                return;
            }
            const safe = points.filter(a => valid(a) && Number.isFinite(X(a[0])) && Number.isFinite(Y(a[1])));
            if (safe.length !== points.length)
                return;
            vertices += points.length;
            report.vertices += points.length;
            all.push(...points);
            const key = stroke + '|' + fill, commands = paths.get(key) ?? [];
            commands.push(...points.map((a, i) => [i ? 'L' : 'M', ...a]));
            if (closed)
                commands.push(['Z']);
            paths.set(key, commands);
        }
        function point(a: Pair, id: string, values: Record<string, unknown>, radius = p.marker_size ?? 3, color = p.color) {
            if (!valid(a) || !Number.isFinite(X(a[0])) || !Number.isFinite(Y(a[1])))
                return;
            all.push(a);
            if(!packedRows?.aggregated)hits.push({ x: a[0], y: a[1], layer: p.id, id, values: {...values,...packedRows?{source_row:packedRows.indices[Number((values as any).row)]}: {}} });
            if (p.kind === 'series' && ['scatter', 'stem', 'lollipop', 'bubble'].includes(p.mode) || p.markers)
                node('point', { position: [X(a[0]), Y(a[1])] }, { size: Math.min(50, radius), stroke: color, fill: color }, 'pixel');
        }
        function evaluate(x: number, y: number = 0) {
            if (totalEvaluations++ >= 100000) {
                if (!report.budget_exhausted)
                    report.warnings.push('Evaluation budget exhausted');
                report.budget_exhausted = true;
                return null;
            }
            report.evaluations++;
            const value = sampleValue(p, state.parameters, x, y);
            if (!value)
                report.invalid_samples++;
            return value;
        }
        if(packedRows?.bins.length)for(const b of packedRows.bins){node('point',{position:[X(b.x),Y(b.y)]},{size:Math.min(9,2+Math.log2(b.count)),fill:p.color,stroke:p.color,opacity:.72},'pixel');all.push([b.x,b.y]);}
        if (p.kind === 'series') {
            let current: Pair[] = [];
            const flush = () => {
                if (['line', 'step', 'band', 'area'].includes(p.mode)) {
                    if (p.mode === 'area' && current.length)
                        path([[current[0][0], p.baseline!], ...current, [current.at(-1)![0], p.baseline!]], p.color, p.fill, true);
                    else if (p.mode !== 'band')
                        path(current);
                }
                current = [];
            };
            p.data!.forEach((row, i) => {
                if (!row || row[0] === null || row[1] === null || !Number.isFinite(X(row[0])) || !Number.isFinite(Y(row[1]))) {
                    report.invalid_samples++;
                    flush();
                    return;
                }
                const a: Pair = [row[0], row[1]], previous = current.at(-1);
                if (p.mode === 'step' && previous)
                    current.push([a[0], previous[1]]);
                current.push(a);
                const radius = p.mode === 'bubble' ? Math.sqrt(Math.max(0, row[2] ?? 0)) * p.marker_size! : p.marker_size;
                point(a, p.ids![i], { row: i, data: row }, radius);
                if (['stem', 'lollipop'].includes(p.mode))
                    path([[a[0], p.baseline!], a]);
                for (const axis of ['x', 'y'] as const) {
                    const e = p.errors?.[axis]?.[i];
                    if (e) {
                        const lo: Pair = [a[0] - (axis === 'x' ? e[0] : 0), a[1] - (axis === 'y' ? e[0] : 0)], hi: Pair = [a[0] + (axis === 'x' ? e[1] : 0), a[1] + (axis === 'y' ? e[1] : 0)];
                        path([lo, hi]);
                        for (const b of [lo, hi])
                            path(axis === 'x' ? [[b[0], V(Y(b[1]) - 3)], [b[0], V(Y(b[1]) + 3)]] : [[U(X(b[0]) - 3), b[1]], [U(X(b[0]) + 3), b[1]]]);
                    }
                }
            });
            flush();
            if (p.mode === 'band') {
                let lower: Pair[] = [], upper: Pair[] = [];
                const flushBand = () => {
                    if (lower.length)
                        path([...lower, ...upper.reverse()], p.color, p.fill, true);
                    lower = [];
                    upper = [];
                };
                for (const r of p.data!) {
                    if (!r || r.slice(0, 3).some(v => v === null) || r.length < 3) {
                        flushBand();
                        continue;
                    }
                    lower.push([r[0]!, r[1]!]);
                    upper.push([r[0]!, r[2]!]);
                }
                flushBand();
            }
        }
        else if (p.kind === 'parametric') {
            const program = p.program!, n = preview ? 96 : Math.min(1024, p.resolution! * 2);
            if (p.mode === 'fill-between') {
                let lower: Pair[] = [], upper: Pair[] = [];
                const flush = () => {
                    if (lower.length > 1)
                        path([...lower, ...upper.reverse()], p.color, p.fill, true);
                    lower = [];
                    upper = [];
                };
                let previous: ReturnType<typeof execute> = null;
                for (let i = 0; i <= n; i++) {
                    const t = fromFraction(i / n, domain, spec.scales?.x);
                    report.evaluations++;
                    const v = execute(program, { ...state.parameters, [program.variables[0].id]: t });
                    if (!v || previous && v.guards.some((g, k) => g[0] * (previous!.guards[k]?.[0] ?? g[0]) < 0)) {
                        flush();
                        previous = v;
                        continue;
                    }
                    lower.push([t, v.outputs[0][0]]);
                    upper.push([t, v.outputs[1][0]]);
                    point([t, v.outputs[0][0]], String(i), { t, upper: v.outputs[0][0], lower: v.outputs[1][0] });
                    previous = v;
                }
                flush();
            }
            function trace(values: (t: number) => {
                value: ReturnType<typeof execute>;
                point: Pair;
            } | null, range: Pair, tag: string) {
                let current: Pair[] = [], previous: ReturnType<typeof execute> = null, previousArg: number | undefined;
                const flush = () => {
                    if (!p.path_color)
                        path(current);
                    current = [];
                };
                for (let i = 0; i <= n; i++) {
                    const t = p.viewport_parameter ? fromFraction(i / n, range, spec.scales?.x) : range[0] + (range[1] - range[0]) * i / n, result = values(t);
                    let cut = !!(result && previous && JSON.stringify(result.value!.choices) !== JSON.stringify(previous.choices));
                    if (result && previous)
                        cut = cut || program.guards.some((g, k) => g.kind === 'nonzero' && result.value!.guards[k][0] * previous!.guards[k][0] < 0 && result.value!.guards[k][1] * previous!.guards[k][1] <= 0);
                    if (result && previous && program.dtype === 'complex')
                        cut = cut || result.value!.branches.some((b, j) => previous!.branches[j] && Math.abs(Math.atan2(b[1], b[0]) - Math.atan2(previous!.branches[j][1], previous!.branches[j][0])) > Math.PI);
                    if (result && p.mode === 'component' && p.component === 'arg' && previousArg !== undefined && Math.abs(result.point[1] - previousArg) > Math.PI)
                        cut = true;
                    if (!result || !valid(result.point) || !Number.isFinite(X(result.point[0])) || !Number.isFinite(Y(result.point[1]))) {
                        flush();
                        previous = null;
                        continue;
                    }
                    if (cut) {
                        flush();
                        report.branch_breaks = (report.branch_breaks ?? 0) + 1;
                    }
                    const last = current.at(-1);
                    if (last && p.path_color)
                        path([last, result.point], hex(colorValue(result.value!.outputs.at(-1)![0], p.color_scale!)));
                    if (last && p.orientation && i % Math.max(1, Math.floor(n / 8)) === 0 && Math.hypot(X(last[0]) - X(result.point[0]), Y(last[1]) - Y(result.point[1])) > 0)
                        node('arrow', { points: [last, result.point], head_size: 6 }, { stroke: p.color });
                    current.push(result.point);
                    point(result.point, tag + ':' + i, { t, real: result.value!.outputs[0][0], imag: result.value!.outputs[0][1] });
                    previous = result.value;
                    previousArg = result.point[1];
                }
                flush();
            }
            if (p.mode === 'complex-grid') {
                const [a, b, c, d] = p.input_domain!;
                for (let line = 0; line < p.grid_lines!; line++)
                    for (const axis of [0, 1])
                        trace(t => {
                            const z: Complex = axis ? [a + (b - a) * line / (p.grid_lines! - 1), c + (d - c) * t] : [a + (b - a) * t, c + (d - c) * line / (p.grid_lines! - 1)];
                            report.evaluations++;
                            const value = execute(program, { ...state.parameters, [program.variables[0].id]: z });
                            return value ? { value, point: value.outputs[0] } : null;
                        }, [0, 1], 'grid:' + axis + ':' + line);
            }
            else if (p.mode !== 'fill-between')
                trace(t => {
                    report.evaluations++;
                    const value = execute(program, { ...state.parameters, [program.variables[0].id]: t });
                    if (!value) {
                        report.invalid_samples++;
                        return null;
                    }
                    if (p.mode === 'curve' && value.outputs.slice(0, 2).some(z => Math.abs(z[1]) > 1e-12)) {
                        report.invalid_samples++;
                        return null;
                    }
                    const z = value.outputs[0], point: Pair = p.mode === 'polar' ? [z[0] * Math.cos(t), z[0] * Math.sin(t)] : p.mode === 'complex' ? z : p.mode === 'component' ? [t, component(z, p.component)] : [z[0], value.outputs[1][0]];
                    return { value, point };
                }, p.mode === 'component' || p.viewport_parameter ? domain : p.parameter_domain!, 't');
        }
        else if (p.kind === 'triangles') {
            for (const tri of p.triangles!) {
                const vs = tri.map(i => p.points![i]);
                if (p.mode === 'tripcolor')
                    path(vs.map(v => [v[0], v[1]]), hex(colorValue(vs.reduce((a, v) => a + v[2], 0) / 3, p.color_scale!)), hex(colorValue(vs.reduce((a, v) => a + v[2], 0) / 3, p.color_scale!)), true);
                else if (p.mode === 'tricontour')
                    for (const level of p.levels!)
                        path(triangleContour(vs, level), hex(colorValue(level, p.color_scale!)));
                else
                    fillTriangle(vs);
            }
            p.points!.forEach((a, i) => hits.push({ x: a[0], y: a[1], layer: p.id, id: String(i), values: { value: a[2], vertex: i } }));
        }
        else {
            const n = Math.min(p.resolution!, preview ? 28 : 128), grid: (ReturnType<typeof execute>)[][] = [], positions: Pair[][] = [];
            for (let j = 0; j <= n; j++) {
                grid[j] = [];
                positions[j] = [];
                for (let i = 0; i <= n; i++) {
                    const x = fromFraction(i / n, domain, spec.scales?.x), y = fromFraction(j / n, yrange, spec.scales?.y);
                    positions[j][i] = [x, y];
                    grid[j][i] = evaluate(x, y);
                }
            }
            const scalar = (v: ReturnType<typeof execute>) => v ? (p.kind === 'vector' ? Math.hypot(v.outputs[0][0], v.outputs[1][0]) : component(v.outputs[0], p.component)) : NaN;
            const cut = (values: NonNullable<ReturnType<typeof execute>>[]) => {
                if (['contour', 'contourf', 'implicit'].includes(p.mode) && new Set(values.map(v => JSON.stringify(v.choices))).size > 1)
                    return true;
                if (p.program?.guards.some((g, k) => g.kind === 'nonzero' && Math.min(...values.map(v => v.guards[k]?.[0] ?? 1)) < 0 && Math.max(...values.map(v => v.guards[k]?.[0] ?? 1)) > 0 && Math.min(...values.map(v => v.guards[k]?.[1] ?? 0)) <= 0 && Math.max(...values.map(v => v.guards[k]?.[1] ?? 0)) >= 0))
                    return true;
                if (p.program?.dtype === 'complex' && values.some(v => v.branches.some((b, k) => values.some(w => w.branches[k] && Math.abs(Math.atan2(...[b[1], b[0]] as [
                    number,
                    number
                ]) - Math.atan2(w.branches[k][1], w.branches[k][0])) > Math.PI))))
                    return true;
                return p.component === 'arg' && Math.max(...values.map(scalar)) - Math.min(...values.map(scalar)) > Math.PI;
            };
            if (p.mode === 'stream-density') {
                const pixels: number[] = [];
                for (let j = n - 1; j >= 0; j--)
                    for (let i = 0; i < n; i++)
                        pixels.push(...colorValue(scalar(grid[j][i]), p.color_scale!));
                node('image', { bounds: [margin.left, margin.top, margin.left + width, margin.top + height], data: pngRGBA(n, n, pixels), image_rendering: p.interpolation === 'nearest' ? 'pixelated' : 'auto' }, { stroke: 'none' }, 'pixel');
                report.raster = true;
                report.raster_resolution = [n, n];
            }
            if (p.kind === 'field') {
                if (['density', 'region', 'domain-color'].includes(p.mode)) {
                    const pixels: number[] = [];
                    for (let j = n - 1; j >= 0; j--)
                        for (let i = 0; i < n; i++) {
                            const corners = [grid[j][i], grid[j][i + 1], grid[j + 1][i + 1], grid[j + 1][i]], x = fromFraction((i + .5) / n, domain, spec.scales?.x), y = fromFraction((j + .5) / n, yrange, spec.scales?.y), v = evaluate(x, y);
                            if (!v || p.interpolation !== 'nearest' && (corners.some(v => !v) || cut(corners as any))) {
                                pixels.push(0, 0, 0, 0);
                                report.invalid_samples++;
                                continue;
                            }
                            if (p.mode === 'region') {
                                pixels.push(...(v.outputs[0][0] !== 0 ? [...rgb(p.color), p.hatch ? ((i + j) % 6 < 2 ? 170 : 25) : 100] : [0, 0, 0, 0]));
                                continue;
                            }
                            if (p.mode === 'domain-color') {
                                const z = v.outputs[0], mag = Math.hypot(...z);
                                if (!mag) {
                                    pixels.push(0, 0, 0, 0);
                                    report.undefined_phase = (report.undefined_phase ?? 0) + 1;
                                    continue;
                                }
                                const c = colorValue(Math.atan2(z[1], z[0]), p.color_scale!), brightness = .64 + .25 * Math.tanh(Math.log(mag)) + .10 * Math.cos(Math.log(mag) * 2 * Math.PI / Math.LN2);
                                pixels.push(...c.slice(0, 3).map(v => Math.max(0, Math.min(255, Math.round(v * brightness)))), 255);
                            }
                            else
                                pixels.push(...colorValue(scalar(v), p.color_scale!));
                        }
                    node('image', { bounds: [margin.left, margin.top, margin.left + width, margin.top + height], data: pngRGBA(n, n, pixels), image_rendering: p.interpolation === 'nearest' ? 'pixelated' : 'auto' }, { stroke: 'none' }, 'pixel');
                    report.raster = true;
                    report.raster_resolution = [n, n];
                }
                else
                    for (let j = 0; j < n; j++)
                        for (let i = 0; i < n; i++) {
                            const values = [grid[j][i], grid[j][i + 1], grid[j + 1][i + 1], grid[j + 1][i]], coords = [positions[j][i], positions[j][i + 1], positions[j + 1][i + 1], positions[j + 1][i]];
                            if (values.some(v => !v) || cut(values as any)) {
                                if (report.unresolved_cells.length < 256) {
                                    report.unresolved_cells.push([coords[0][0], coords[0][1], coords[2][0], coords[2][1]]);
                                    if (!p.mask)
                                        node('rectangle', { bounds: [coords[0][0], coords[0][1], coords[2][0], coords[2][1]] }, { stroke: 'none', fill: '#d4a349', opacity: .12 });
                                }
                                continue;
                            }
                            const center: Pair = [(coords[0][0] + coords[2][0]) / 2, (coords[0][1] + coords[2][1]) / 2], v = evaluate(...center);
                            if (!v)
                                continue;
                            for (let k = 0; k < 4; k++) {
                                const vs: Vertex[] = [[...coords[k], scalar(values[k])], [...coords[(k + 1) % 4], scalar(values[(k + 1) % 4])], [...center, scalar(v)]];
                                if (!vs.every(v => valid(v)))
                                    continue;
                                if (p.mode === 'contourf')
                                    fillTriangle(vs);
                                else
                                    for (const level of p.levels!) {
                                        const points = triangleContour(vs, level);
                                        path(points, p.mode === 'implicit' ? p.color : hex(colorValue(level, p.color_scale!)));
                                        if (p.contour_labels && points.length === 2 && !labeled.has(level) && Math.abs(fraction(points[0][0], domain, spec.scales?.x) - .5) < .3) {
                                            labeled.add(level);
                                            node('text', { position: points[0], text: Number(level.toPrecision(3)).toString(), math: true, anchor: 'middle', offset: [0, -8], placement: 'auto', leader: { target: points[0], head_size: 1, target_gap: 2 } }, { fill: p.color, font_size: 12 });
                                        }
                                    }
                            }
                        }
            }
            else {
                function velocity(x: number, y: number): Pair | null {
                    const v = evaluate(x, y);
                    if (!v)
                        return null;
                    const u: Pair = [v.outputs[0][0], v.outputs[1][0]];
                    return valid(u) ? u : null;
                }
                const seeds = p.seeds!.length ? p.seeds! : Array.from({ length: 9 }, (_, i): Pair => [fromFraction((i % 3 + .5) / 3, domain, spec.scales?.x), fromFraction((Math.floor(i / 3) + .5) / 3, yrange, spec.scales?.y)]);
                if (p.mode === 'vector') {
                    const skip = Math.max(1, Math.floor(n / 16));
                    let max = 0;
                    for (const row of grid)
                        for (const v of row)
                            if (v)
                                max = Math.max(max, Math.hypot(v.outputs[0][0], v.outputs[1][0]));
                    for (let j = 0; j <= n; j += skip)
                        for (let i = 0; i <= n; i += skip) {
                            const v = grid[j][i];
                            if (!v)
                                continue;
                            const [x, y] = positions[j][i], u = v.outputs[0][0], w = v.outputs[1][0], mag = Math.hypot(u, w);
                            if (!mag)
                                continue;
                            const eps = 1e-5, dx = (X(x + u * eps) - X(x)) / eps, dy = (Y(y + w * eps) - Y(y)) / eps, length = Math.hypot(dx, dy);
                            if (!length)
                                continue;
                            const size = Math.min(width, height) / 16 * .72 * (p.normalize ? 1 : mag / (max || 1)), end: Pair = [U(X(x) + dx / length * size), V(Y(y) + dy / length * size)];
                            node('arrow', { points: [[x, y], end], head_size: 6 }, { stroke: hex(colorValue(mag, p.color_scale!)), width: 1.3 });
                            point([x, y], i + ':' + j, { u, v: w, magnitude: mag });
                        }
                }
                else if (p.mode === 'lic') {
                    const noise = (x: number, y: number) => { let v = (x * 73856093) ^ (y * 19349663) ^ (p.seed ?? 17); v = Math.imul(v ^ (v >>> 13), 1274126177); return (v >>> 0) % 256; };
                    const pixels: number[] = [];
                    for (let j = n - 1; j >= 0; j--)
                        for (let i = 0; i < n; i++) {
                            let sum = noise(i, j), count = 1;
                            for (const sign of [-1, 1]) {
                                let a = i, b = j;
                                for (let step = 0; step < 12; step++) {
                                    const v = grid[Math.max(0, Math.min(n, Math.round(b)))]?.[Math.max(0, Math.min(n, Math.round(a)))];
                                    if (!v)
                                        break;
                                    const u = v.outputs[0][0] / (domain[1] - domain[0]), w = v.outputs[1][0] / (yrange[1] - yrange[0]), length = Math.hypot(u, w);
                                    if (!length)
                                        break;
                                    a += sign * u / length;
                                    b += sign * w / length;
                                    if (a < 0 || a >= n || b < 0 || b >= n)
                                        break;
                                    sum += noise(Math.round(a), Math.round(b));
                                    count++;
                                }
                            }
                            const c = Math.round(sum / count);
                            pixels.push(c, c, c, grid[j][i] ? 255 : 0);
                        }
                    node('image', { bounds: [margin.left, margin.top, margin.left + width, margin.top + height], data: pngRGBA(n, n, pixels), image_rendering: p.interpolation === 'nearest' ? 'pixelated' : 'auto' }, { stroke: 'none' }, 'pixel');
                    report.raster = true;
                    report.algorithm = 'deterministic LIC, 24-step kernel';
                }
                else {
                    const physical = p.mode === 'phase-portrait', baseStep = physical ? p.duration! / p.steps! : Math.hypot(domain[1] - domain[0], yrange[1] - yrange[0]) / 100;
                    function field(a: Pair): Pair | null {
                        const v = velocity(...a);
                        if (!v)
                            return null;
                        const length = Math.hypot(...v);
                        return physical ? v : length ? [v[0] / length, v[1] / length] : [0, 0];
                    }
                    function rk(a: Pair, dt: number): Pair | null {
                        const k1 = field(a);
                        if (!k1)
                            return null;
                        const k2 = field([a[0] + k1[0] * dt / 2, a[1] + k1[1] * dt / 2]);
                        if (!k2)
                            return null;
                        const k3 = field([a[0] + k2[0] * dt / 2, a[1] + k2[1] * dt / 2]);
                        if (!k3)
                            return null;
                        const k4 = field([a[0] + k3[0] * dt, a[1] + k3[1] * dt]);
                        if (!k4)
                            return null;
                        return [a[0] + dt * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6, a[1] + dt * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6];
                    }
                    for (let seed = 0; seed < seeds.length; seed++)
                        for (const sign of physical ? [1] : [-1, 1]) {
                            let a = seeds[seed], points: Pair[] = [a], reason = 'step budget', time = 0, dt = baseStep * sign;
                            const tolerance = Math.hypot(domain[1] - domain[0], yrange[1] - yrange[0]) * 1e-4;
                            for (let step = 0; step < p.steps!; step++) {
                                if (physical && time >= p.duration!) {
                                    reason = 'duration';
                                    break;
                                }
                                if (physical)
                                    dt = Math.min(dt, p.duration! - time);
                                const full = rk(a, dt), half = rk(a, dt / 2), next = half ? rk(half, dt / 2) : null;
                                if (!full || !next || !valid(next)) {
                                    reason = 'invalid field';
                                    break;
                                }
                                const error = Math.hypot(next[0] - full[0], next[1] - full[1]);
                                if (error > tolerance && Math.abs(dt) > Math.abs(baseStep) / 1000) {
                                    dt /= 2;
                                    continue;
                                }
                                if (Math.hypot(next[0] - a[0], next[1] - a[1]) < 1e-10) {
                                    reason = 'stagnation';
                                    break;
                                }
                                a = next;
                                time += Math.abs(dt);
                                points.push(a);
                                if (!physical && (a[0] < domain[0] || a[0] > domain[1] || a[1] < yrange[0] || a[1] > yrange[1])) {
                                    reason = 'viewport boundary';
                                    break;
                                }
                                if (error < tolerance / 32)
                                    dt = Math.sign(dt) * Math.min(Math.abs(baseStep) * 2, Math.abs(dt) * 1.5);
                            }
                            if (p.flow_color) {
                                for (let k = 1; k < points.length; k++) {
                                    const v = velocity(...points[k]);
                                    if (v)
                                        path([points[k - 1], points[k]], hex(colorValue(Math.hypot(...v), p.color_scale!)));
                                }
                            }
                            else
                                path(points);
                            if (p.flow_arrows)
                                for (let k = Math.max(1, Math.floor(points.length / 4)); k < points.length; k += Math.max(1, Math.floor(points.length / 4))) {
                                    if (Math.hypot(X(points[k][0]) - X(points[k - 1][0]), Y(points[k][1]) - Y(points[k - 1][1])) > .1)
                                        node('arrow', { points: [points[k - 1], points[k]], head_size: 6 }, { stroke: p.color });
                                }
                            if (physical) {
                                node('point', { position: seeds[seed] }, { fill: p.color, stroke: 'white', size: 4 });
                                point(seeds[seed], 'seed:' + seed, { seed, initial_condition: seeds[seed] });
                            }
                            report.termination.push({ seed, direction: sign, reason, steps: points.length - 1, time });
                        }
                    report.algorithm = 'adaptive RK4 step doubling';
                    report.tolerance = '1e-4 times viewport diagonal';
                }
            }
            if (p.mode === 'region' && p.boundaries?.length) {
                for (const boundary of p.boundaries) {
                    const segments: Pair[][] = [];
                    const val = (a: Pair) => {
                        if (totalEvaluations++ >= 100000)
                            return NaN;
                        report.evaluations++;
                        const vars = boundary.program.variables;
                        return execute(boundary.program, { ...state.parameters, [vars[0].id]: a[0], [vars[1].id]: a[1] })?.outputs[0][0] ?? NaN;
                    };
                    const field = positions.map(row => row.map(val));
                    for (let j = 0; j < n; j++)
                        for (let i = 0; i < n; i++)
                            for (const t of [[0, 1, 2], [0, 2, 3]]) {
                                const ps = [positions[j][i], positions[j][i + 1], positions[j + 1][i + 1], positions[j + 1][i]], vs = [field[j][i], field[j][i + 1], field[j + 1][i + 1], field[j + 1][i]], line = triangleContour(t.map(k => [...ps[k], vs[k]] as Vertex), 0);
                                if (line.length !== 2)
                                    continue;
                                const a: Pair = [(line[0][0] + line[1][0]) / 2, (line[0][1] + line[1][1]) / 2], eps = Math.max(domain[1] - domain[0], yrange[1] - yrange[0]) * .2 / n;
                                const vars = p.program!.variables, values = { ...state.parameters, [vars[0].id]: a[0], [vars[1].id]: a[1] }, yes = execute(p.program!, values, new Map([[boundary.predicate, [1, 0] as Complex]])), no = execute(p.program!, values, new Map([[boundary.predicate, [0, 0] as Complex]]));
                                if (yes && no && yes.outputs[0][0] !== no.outputs[0][0])
                                    segments.push(line);
                            }
                    const commands = segments.flatMap(line => line.map((a, i) => [i ? 'L' : 'M', ...a]));
                    if (commands.length)
                        node('path', { commands }, { stroke: p.color, fill: 'none', dash: boundary.closed ? undefined : [4, 3] });
                }
                report.boundary_semantics = 'solid inclusive/equality; dashed strict';
            }
        }
        function fillTriangle(vs: Vertex[]) {
            const levels = [-Infinity, ...p.levels!, Infinity];
            for (let k = 1; k < levels.length; k++) {
                const polygon = clippedPolygon(clippedPolygon(vs, levels[k - 1], true), levels[k], false);
                if (polygon.length >= 3) {
                    const v = Number.isFinite(levels[k - 1]) ? Number.isFinite(levels[k]) ? (levels[k - 1] + levels[k]) / 2 : levels[k - 1] : levels[k], c = hex(colorValue(v, p.color_scale!));
                    path(polygon.map(v => [v[0], v[1]]), c, c, true);
                }
            }
        }
        for (const [key, commands] of paths) {
            const [stroke, fill] = key.split('|');
            node('path', { commands }, { stroke, fill });
        }
        if (p.program)
            report.warnings.push('Float64 sampled geometry; no global completeness or topology certificate.');
        report.warnings = [...new Set(report.warnings)];
    }
    const bounds = (i: number): Pair => {
        let a = Infinity, b = -Infinity;
        for (const p of all)
            if (Number.isFinite(p[i]) && (i === 0 || p[0] >= domain[0] && p[0] <= domain[1])) {
                a = Math.min(a, p[i]);
                b = Math.max(b, p[i]);
            }
        if (a === Infinity)
            return i ? yrange : domain;
        if ((i ? spec.scales?.y : spec.scales?.x)?.type === 'log' && a > 0) {
            const pad = b - a <= Math.max(1, Math.abs(a), Math.abs(b)) * 1e-12 ? .2 : Math.log(b / a) * .05;
            return [a * Math.exp(-pad), b * Math.exp(pad)];
        }
        const pad = b - a <= Math.max(1, Math.abs(a), Math.abs(b)) * 1e-12 ? Math.max(1, Math.abs(a) * .1) : (b - a) * .05;
        return [a - pad, b + pad];
    };
    diagnostics.forEach((d,i)=>d.numeric_backend=numericBackend(spec.plots?.[i].program));
    return { scene, hits, diagnostics, bounds: { x: bounds(0), y: bounds(1) }, colorbars };
}
