import {validatePacked,type Packed} from './packed';
import { NumericProgram, validateProgram } from './numeric';
import { Scale, scaleRange } from './scales';
export type ColorScale = {
    domain: [
        number,
        number
    ];
    colors: string[];
    norm: 'linear' | 'log' | 'symlog' | 'cyclic' | 'categorical';
    labels?: string[];
    threshold: number;
};
export type Plot = {
    packed?:Packed;
    id: string;
    kind: 'series' | 'parametric' | 'field' | 'vector' | 'triangles';
    mode: string;
    label: string;
    color: string;
    width: number;
    data?: ((number | null)[] | null)[];
    ids?: string[];
    marker_size?: number;
    baseline?: number;
    fill?: string;
    errors?: {
        x?: [
            number,
            number
        ][];
        y?: [
            number,
            number
        ][];
    };
    program?: NumericProgram;
    parameter_domain?: [
        number,
        number
    ];
    component?: 're' | 'im' | 'abs' | 'arg' | 'logabs';
    complex_input?: boolean;
    resolution?: number;
    color_scale?: ColorScale;
    levels?: number[];
    show_colorbar?: boolean;
    grid?: (number | null)[][];
    grid_domain?: [
        number,
        number,
        number,
        number
    ];
    points?: [
        number,
        number,
        number
    ][];
    triangles?: [
        number,
        number,
        number
    ][];
    seeds?: [
        number,
        number
    ][];
    steps?: number;
    duration?: number;
    normalize?: boolean;
    seed?: number;
    input_domain?: [
        number,
        number,
        number,
        number
    ];
    grid_lines?: number;
    flow_color?: boolean;
    flow_arrows?: boolean;
    viewport_parameter?: boolean;
    hatch?: boolean;
    mask?: NumericProgram;
    orientation?: boolean;
    path_color?: boolean;
    contour_labels?: boolean;
    vector_grid?: (number | null)[][];
    imag_grid?: (number | null)[][];
    grid_axes?: [
        number[],
        number[]
    ];
    interpolation?: 'linear' | 'nearest';
    markers?: boolean;
    boundaries?: {
        program: NumericProgram;
        closed: boolean;
        equality: boolean;
        predicate: number;
    }[];
};
const bad = (): never => { throw Error('Malformed or oversized scientific plot'); };
const finite = (v: any) => typeof v === 'number' && Number.isFinite(v) && Math.abs(v) <= 1e100;
const color = (v: any) => typeof v === 'string' && /^#[\da-fA-F]{6}$/.test(v);
const pair = (v: any) => Array.isArray(v) && v.length === 2 && v.every(finite);
const range = (v: any) => pair(v) && v[1] - v[0] >= Math.max(1, Math.abs(v[0]), Math.abs(v[1])) * 1e-14;
const modes: Record<string, string[]> = { series: ['line', 'scatter', 'step', 'stem', 'lollipop', 'area', 'band', 'bubble'], parametric: ['curve', 'polar', 'complex', 'component', 'complex-grid', 'fill-between'], field: ['density', 'contour', 'contourf', 'implicit', 'region', 'domain-color'], vector: ['vector', 'stream', 'phase-portrait', 'stream-density', 'lic'], triangles: ['tripcolor', 'tricontour', 'tricontourf'] };
export function validateScientific(s: any) {
    if (!Array.isArray(s.plots) || !s.plots.length || s.plots.length > 32 || !s.scales)
        bad();
    for (const axis of ['x', 'y']) {
        const sc = s.scales[axis], r = axis === 'x' ? s.domain : s.yrange;
        if (!sc || !['linear', 'log', 'symlog', 'time'].includes(sc.type) || sc.type === 'symlog' && (!finite(sc.threshold) || sc.threshold <= 0) || r !== null && !scaleRange(r, sc) || ['log', 'symlog'].includes(sc.type) && s.aspect === 'equal')
            bad();
        if (sc.type === 'time') {
            if (typeof sc.timezone !== 'string' || sc.timezone.length > 128)
                bad();
            new Intl.DateTimeFormat('en', { timeZone: sc.timezone });
        }
    }
    if (!s.ticks || typeof s.ticks !== 'object' || Array.isArray(s.ticks) || !s.units || typeof s.units !== 'object' || Array.isArray(s.units))
        bad();
    for (const [axis, ticks] of Object.entries(s.ticks) as [
        string,
        any
    ][])
        if (!['x', 'y'].includes(axis) || !Array.isArray(ticks) || ticks.length > 64 || ticks.some((t: any) => !Array.isArray(t) || t.length !== 2 || !finite(t[0]) || typeof t[1] !== 'string' || t[1].length > 4096))
            bad();
    for (const [axis, unit] of Object.entries(s.units))
        if (!['x', 'y'].includes(axis) || typeof unit !== 'string' || unit.length > 128)
            bad();
    const ids = new Set(s.layers.map((l: any) => l.id));
    let vertices = 0,packedBytes=0;
    for (const p of s.plots) {
        if (!p || typeof p.id !== 'string' || p.id.length > 128 || ids.has(p.id) || typeof p.label !== 'string' || p.label.length > 4096 || !modes[p.kind]?.includes(p.mode) || !color(p.color) || !finite(p.width) || p.width <= 0 || p.width > 20)
            bad();
        ids.add(p.id);
        if(p.packed){packedBytes+=validatePacked(p);if(packedBytes>8*1024*1024)bad();}
        for (const key of ['hatch', 'flow_color', 'flow_arrows', 'orientation', 'path_color', 'contour_labels', 'markers', 'complex_input', 'viewport_parameter'])
            if (p[key] !== undefined && typeof p[key] !== 'boolean')
                bad();
        if (p.mask)
            validateProgram(p.mask, s.inputs.slice(1).map((v: any) => v.id));
        if (p.program)
            validateProgram(p.program, s.inputs.slice(1).map((v: any) => v.id));
        if (p.boundaries !== undefined) {
            if (!Array.isArray(p.boundaries) || p.boundaries.length > 16)
                bad();
            for (const b of p.boundaries) {
                validateProgram(b.program, s.inputs.slice(1).map((v: any) => v.id));
                if (!Number.isInteger(b.predicate) || b.predicate < 0 || b.predicate >= p.program.instructions.length)
                    bad();
                if (typeof b.closed !== 'boolean' || typeof b.equality !== 'boolean')
                    bad();
            }
        }
        if (p.component !== undefined && !['re', 'im', 'abs', 'arg', 'logabs'].includes(p.component))
            bad();
        if (p.kind === 'series') {
            if (!Array.isArray(p.data) || p.data.length > 20000 || !Array.isArray(p.ids) || p.ids.length !== p.data.length || new Set(p.ids).size !== p.ids.length || p.ids.some((id: any) => typeof id !== 'string' || id.length > 128) || !color(p.fill) || !finite(p.marker_size) || p.marker_size <= 0 || p.marker_size > 50 || !finite(p.baseline) || !p.errors)
                bad();
            for (const row of p.data)
                if (row !== null && (!Array.isArray(row) || row.length < 2 || row.length > 8 || row.some((v: any) => v !== null && !finite(v))))
                    bad();
            for (const [axis, errors] of Object.entries(p.errors) as [
                string,
                any
            ][])
                if (!['x', 'y'].includes(axis) || !Array.isArray(errors) || errors.length !== p.data.length || errors.some((e: any) => !pair(e) || e.some((v: number) => v < 0)))
                    bad();
            vertices += p.data.length;
        }
        if (p.resolution !== undefined && (!Number.isInteger(p.resolution) || p.resolution < 16 || p.resolution > 256))
            bad();
        if (p.kind === 'field' || p.kind === 'vector') {
            if (!Number.isInteger(p.resolution) || p.resolution > 128 || !p.program && !p.grid)
                bad();
        }
        if (p.grid !== undefined) {
            const g = p.grid;
            if (!Array.isArray(g) || !g.length || g.length > 128 || !Array.isArray(g[0]) || !g[0].length || g[0].length > 128 || g.some((r: any) => !Array.isArray(r) || r.length !== g[0].length || r.some((v: any) => v !== null && !finite(v))) || !Array.isArray(p.grid_domain) || p.grid_domain.length !== 4 || !range(p.grid_domain.slice(0, 2)) || !range(p.grid_domain.slice(2)))
                bad();
            vertices += g.length * g[0].length;
        }
        if (p.grid_axes !== undefined) {
            if (!Array.isArray(p.grid_axes) || p.grid_axes.length !== 2 || !['nearest', 'linear'].includes(p.interpolation))
                bad();
            for (let axis = 0; axis < 2; axis++) {
                const a = p.grid_axes[axis], n = axis ? p.grid.length : p.grid[0].length;
                if (!Array.isArray(a) || a.length !== (p.interpolation === 'nearest' ? n + 1 : Math.max(2, n)) || a.some((v: any, i: number) => !finite(v) || i > 0 && v <= a[i - 1]))
                    bad();
            }
        }
        for (const key of ['imag_grid', 'vector_grid'])
            if (p[key] !== undefined) {
                const g = p[key];
                if (!p.grid || !Array.isArray(g) || g.length !== p.grid.length || g.some((r: any, j: number) => !Array.isArray(r) || r.length !== p.grid[j].length || r.some((v: any) => v !== null && !finite(v))))
                    bad();
            }
        if (p.color_scale !== undefined) {
            const c = p.color_scale;
            if (c?.labels && (!Array.isArray(c.labels) || c.labels.length > c.colors.length || c.labels.some((l: any) => typeof l !== 'string' || l.length > 128)))
                bad();
            if (!c || !range(c.domain) || !Array.isArray(c.colors) || c.colors.length < 2 || c.colors.length > 32 || !c.colors.every(color) || !['linear', 'log', 'symlog', 'cyclic', 'categorical'].includes(c.norm) || c.norm === 'log' && c.domain[0] <= 0 || !finite(c.threshold) || c.threshold <= 0 || typeof p.show_colorbar !== 'boolean')
                bad();
        }
        if (p.levels !== undefined && (!Array.isArray(p.levels) || p.levels.length > 32 || p.levels.some((v: any, i: number) => !finite(v) || i > 0 && v <= p.levels[i - 1])))
            bad();
        if (p.kind === 'parametric' && (!p.program || !range(p.parameter_domain) || p.mode === 'complex-grid' && (!Array.isArray(p.input_domain) || p.input_domain.length !== 4 || !range(p.input_domain.slice(0, 2)) || !range(p.input_domain.slice(2)) || !Number.isInteger(p.grid_lines) || p.grid_lines < 2 || p.grid_lines > 16)))
            bad();
        if (p.kind === 'vector' && ((p.program ? (p.program.outputs.length !== 2 || p.program.variables.length !== 2 || p.program.dtype !== 'real') : !p.vector_grid) || !Number.isInteger(p.steps) || p.steps < 8 || p.steps > 1000 || !finite(p.duration) || p.duration <= 0 || p.duration > 1000 || !Array.isArray(p.seeds) || p.seeds.length > 32 || !p.seeds.every(pair) || typeof p.normalize !== 'boolean'))
            bad();
        if (p.kind === 'triangles') {
            if (!Array.isArray(p.points) || p.points.length > 5000 || p.points.some((r: any) => !Array.isArray(r) || r.length !== 3 || !r.every(finite)) || !Array.isArray(p.triangles) || p.triangles.length > 10000 || p.triangles.some((t: any) => !Array.isArray(t) || t.length !== 3 || new Set(t).size !== 3 || t.some((i: any) => !Number.isInteger(i) || i < 0 || i >= p.points.length)))
                bad();
            vertices += p.points.length;
        }
    }
    if (vertices > 50000 || s.hidden_layers?.some((id: string) => !ids.has(id)) || s.hidden_layers && new Set(s.hidden_layers).size !== s.hidden_layers.length)
        bad();
}
