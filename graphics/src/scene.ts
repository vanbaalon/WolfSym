/** Declarative scene schema. Numeric geometry and inert raster data only. */
export type Pair = [
    number,
    number
];
export type Matrix = [
    number,
    number,
    number,
    number,
    number,
    number
];
export type SceneStyle = {
    stroke?: string;
    fill?: string;
    width?: number;
    opacity?: number;
    dash?: number[];
    linecap?: string;
    linejoin?: string;
    size?: number;
    font_size?: number;
};
type Common = {
    id: string;
    name: string;
    coordinates: 'inherit' | 'data' | 'panel' | 'pixel';
    style: SceneStyle;
    transform: Matrix;
    clip: [
        number,
        number,
        number,
        number
    ] | null;
    metadata: Record<string, unknown>;
};
export type SceneNode = Common & ({
    kind: 'point';
    position: Pair;
} | {
    kind: 'line' | 'polygon' | 'arrow';
    points: Pair[];
    head_size?: number;
} | {
    kind: 'rectangle';
    bounds: [
        number,
        number,
        number,
        number
    ];
} | {
    kind: 'circle' | 'ellipse' | 'disk';
    center: Pair;
    radii: Pair;
} | {
    kind: 'path';
    commands: [
        string,
        ...number[]
    ][];
} | {
    kind: 'text';
    position: Pair;
    text: string;
    math: boolean;
    offset: Pair;
    anchor: 'start' | 'middle' | 'end';
    placement?: 'auto' | 'fixed';
    leader?: {
        target: Pair;
        head_size: number;
        target_gap: number;
    };
} | {
    kind: 'image';
    bounds: [
        number,
        number,
        number,
        number
    ];
    data: string;
} | {
    kind: 'group';
    children: SceneNode[];
});
const kinds = new Set(['point', 'line', 'arrow', 'polygon', 'rectangle', 'circle', 'ellipse', 'disk', 'path', 'text', 'image', 'group']);
function invalid(): never { throw Error('Malformed or oversized scene'); }
function numeric(x: any, max = 1e6) {
    if (typeof x !== 'number' || !Number.isFinite(x) || Math.abs(x) > max)
        invalid();
}
function pair(x: any) {
    if (!Array.isArray(x) || x.length !== 2)
        invalid();
    x.forEach((v: any) => numeric(v,1e100));
}
function box(x: any) {
    if (!Array.isArray(x) || x.length !== 4)
        invalid();
    x.forEach((v: any) => numeric(v,1e100));
    if (x[0] >= x[2] || x[1] >= x[3])
        invalid();
}
export function validateStyle(s: any) {
    if (!s || typeof s !== 'object' || Array.isArray(s))
        invalid();
    for (const [k, v] of Object.entries(s)) {
        if (k === 'stroke' || k === 'fill') {
            if (typeof v !== 'string' || !/^(?:#[0-9a-fA-F]{3}|#[0-9a-fA-F]{4}|#[0-9a-fA-F]{6}|#[0-9a-fA-F]{8}|[a-zA-Z]{1,24})$/.test(v))
                invalid();
        }
        else if (k === 'dash') {
            if (!Array.isArray(v) || v.length < 1 || v.length > 16)
                invalid();
            for (const x of v) {
                numeric(x, 100);
                if (x < 0)
                    invalid();
            }
            if (!v.some(x => x > 0))
                invalid();
        }
        else if (k === 'linecap') {
            if (!['butt', 'round', 'square'].includes(v as string))
                invalid();
        }
        else if (k === 'linejoin') {
            if (!['round', 'miter', 'bevel'].includes(v as string))
                invalid();
        }
        else if (['width', 'opacity', 'size', 'font_size'].includes(k)) {
            numeric(v, k === 'font_size' ? 160 : 100);
            if ((v as number) < 0 || ((k === 'size' || k === 'font_size') && v === 0) || (k === 'opacity' && (v as number) > 1))
                invalid();
        }
        else
            invalid();
    }
}
export function validateScene(nodes: any): asserts nodes is SceneNode[] {
    if (!Array.isArray(nodes) || nodes.length > 512)
        invalid();
    let count = 0, coordinates = 0, imagePixels = 0;
    const ids = new Set<string>();
    function visit(n: any, depth: number) {
        if (++count > 512 || depth > 16 || !n || !kinds.has(n.kind))
            invalid();
        if (typeof n.id !== 'string' || !n.id || n.id.length > 128 || ids.has(n.id) || typeof n.name !== 'string' || n.name.length > 4096)
            invalid();
        ids.add(n.id);
        if (!['inherit', 'data', 'panel', 'pixel'].includes(n.coordinates) || (depth && n.coordinates !== 'inherit'))
            invalid();
        validateStyle(n.style);
        if (!Array.isArray(n.transform) || n.transform.length !== 6)
            invalid();
        n.transform.forEach((v: any) => numeric(v));
        if (n.clip !== null)
            box(n.clip);
        if (!n.metadata || typeof n.metadata !== 'object' || Array.isArray(n.metadata) || JSON.stringify(n.metadata).length > 8192)
            invalid();
        if (['point', 'text'].includes(n.kind)) {
            pair(n.position);
            coordinates += 2;
        }
        if (['line', 'polygon', 'arrow'].includes(n.kind)) {
            if (!Array.isArray(n.points) || n.points.length < (n.kind === 'polygon' ? 3 : 2) || (n.kind === 'arrow' && n.points.length !== 2))
                invalid();
            n.points.forEach(pair);
            coordinates += 2 * n.points.length;
            if (n.kind === 'arrow') {
                numeric(n.head_size, 100);
                if (n.head_size < 1 || (n.points[0][0] === n.points[1][0] && n.points[0][1] === n.points[1][1]))
                    invalid();
            }
        }
        if (['rectangle', 'image'].includes(n.kind)) {
            box(n.bounds);
            coordinates += 4;
        }
        if (['circle', 'ellipse', 'disk'].includes(n.kind)) {
            pair(n.center);
            pair(n.radii);
            coordinates += 4;
            if (Math.min(...n.radii) <= 0 || (n.kind !== 'ellipse' && n.radii[0] !== n.radii[1]))
                invalid();
        }
        if (n.kind === 'text') {
            if (n.placement !== undefined && !['auto', 'fixed'].includes(n.placement))
                invalid();
            pair(n.offset);
            if (typeof n.text !== 'string' || n.text.length > 4096 || typeof n.math !== 'boolean' || !['start', 'middle', 'end'].includes(n.anchor))
                invalid();
            if (n.leader !== undefined) {
                const leader = n.leader;
                if (!leader || typeof leader !== 'object' || Array.isArray(leader) || Object.keys(leader).sort().join(',') !== 'head_size,target,target_gap')
                    invalid();
                pair(leader.target);
                coordinates += 2;
                numeric(leader.head_size, 100);
                numeric(leader.target_gap, 100);
                if (leader.head_size < 1 || leader.target_gap < 0)
                    invalid();
            }
        }
        if (n.kind === 'path') {
            if (!Array.isArray(n.commands) || !n.commands.length || n.commands.length > 4096 || n.commands[0]?.[0] !== 'M')
                invalid();
            for (const c of n.commands) {
                if (!Array.isArray(c) || !Object.hasOwn({ M: 2, L: 2, Q: 4, C: 6, Z: 0 }, c[0]) || c.length !== 1 + ({ M: 2, L: 2, Q: 4, C: 6, Z: 0 } as any)[c[0]])
                    invalid();
                c.slice(1).forEach((v: any) => numeric(v,1e100));
                coordinates += c.length - 1;
            }
        }
        if (n.kind === 'image') {
            if (typeof n.data !== 'string' || n.data.length > 334000)
                invalid();
            const m = /^data:(image\/(?:png|jpeg|webp));base64,([A-Za-z0-9+/]*={0,2})$/.exec(n.data);
            if (!m)
                invalid();
            let raw = '';
            try {
                raw = atob(m![2]);
            }
            catch {
                invalid();
            }
            if (!raw.length || raw.length > 250000)
                invalid();
            const mime = raw.startsWith('\x89PNG\r\n\x1a\n') ? 'image/png' : raw.startsWith('\xff\xd8\xff') ? 'image/jpeg' : raw.startsWith('RIFF') && raw.slice(8, 12) === 'WEBP' ? 'image/webp' : '';
            if (mime !== m![1])
                invalid();
            const [width, height] = imageDimensions(raw, mime);
            imagePixels += width * height;
            if (imagePixels > 16777216)
                invalid();
        }
        if (n.kind === 'group') {
            if (!Array.isArray(n.children))
                invalid();
            n.children.forEach((c: any) => visit(c, depth + 1));
        }
        if (coordinates > 16384)
            invalid();
    }
    nodes.forEach((n: any) => visit(n, 0));
}
export const identity: Matrix = [1, 0, 0, 1, 0, 0];
export function multiply(a: Matrix, b: Matrix): Matrix { return [a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1], a[0] * b[2] + a[2] * b[3], a[1] * b[2] + a[3] * b[3], a[0] * b[4] + a[2] * b[5] + a[4], a[1] * b[4] + a[3] * b[5] + a[5]]; }
export function transform(m: Matrix, p: Pair): Pair { return [m[0] * p[0] + m[2] * p[1] + m[4], m[1] * p[0] + m[3] * p[1] + m[5]]; }
export function findNode(nodes: SceneNode[], id: string): SceneNode | undefined {
    for (const n of nodes) {
        if (n.id === id)
            return n;
        if (n.kind === 'group') {
            const found = findNode(n.children, id);
            if (found)
                return found;
        }
    }
}
export function flattenScene(nodes: SceneNode[]): SceneNode[] { return nodes.flatMap(n => n.kind === 'group' ? [n, ...flattenScene(n.children)] : [n]); }
function imageDimensions(raw: string, mime: string): Pair {
    const byte = (i: number) => raw.charCodeAt(i), be = (i: number, n: number) => {
        let v = 0;
        for (let j = 0; j < n; j++)
            v = v * 256 + byte(i + j);
        return v;
    }, le = (i: number, n: number) => {
        let v = 0;
        for (let j = n - 1; j >= 0; j--)
            v = v * 256 + byte(i + j);
        return v;
    };
    let width = 0, height = 0;
    if (mime === 'image/png' && raw.length >= 33 && raw.slice(12, 16) === 'IHDR') {
        width = be(16, 4);
        height = be(20, 4);
    }
    if (mime === 'image/jpeg') {
        let i = 2;
        while (i + 4 <= raw.length) {
            if (byte(i) !== 255)
                break;
            while (i < raw.length && byte(i) === 255)
                i++;
            if (i >= raw.length)
                break;
            const marker = byte(i++);
            if (marker === 0xd8 || marker === 0xd9 || (marker >= 0xd0 && marker <= 0xd7))
                continue;
            const length = be(i, 2);
            if (length < 2 || i + length > raw.length)
                break;
            if ([0xc0, 0xc1, 0xc2, 0xc3, 0xc5, 0xc6, 0xc7, 0xc9, 0xca, 0xcb, 0xcd, 0xce, 0xcf].includes(marker) && length >= 8) {
                height = be(i + 3, 2);
                width = be(i + 5, 2);
                break;
            }
            i += length;
        }
    }
    if (mime === 'image/webp' && raw.length >= 30) {
        const chunk = raw.slice(12, 16);
        if (chunk === 'VP8X') {
            width = le(24, 3) + 1;
            height = le(27, 3) + 1;
        }
        else if (chunk === 'VP8L' && byte(20) === 47) {
            const bits = le(21, 4);
            width = (bits & 0x3fff) + 1;
            height = ((bits >>> 14) & 0x3fff) + 1;
        }
        else if (chunk === 'VP8 ' && raw.slice(23, 26) === '\x9d\x01\x2a') {
            width = le(26, 2) & 0x3fff;
            height = le(28, 2) & 0x3fff;
        }
    }
    if (!Number.isFinite(width) || !Number.isFinite(height) || width < 1 || height < 1 || width > 4096 || height > 4096 || width * height > 4194304)
        invalid();
    return [width, height];
}
