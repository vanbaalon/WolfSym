/** Deterministic screen-space candidate placement, shared by web and export. */
import type { Pair } from './scene';
export type Box = {
    x: number;
    y: number;
    width: number;
    height: number;
};
export type Segment = {
    a: Pair;
    b: Pair;
    padding?: number;
};
export type LabelRequest = {
    id: string;
    preferred: Pair;
    width: number;
    height: number;
    anchor: 'start' | 'middle' | 'end';
    placement: 'auto' | 'fixed';
    bounds: Box;
    clips?: Pair[][];
    leader?: {
        target: Pair;
        headSize: number;
        gap: number;
        padding: number;
    };
};
export type LabelPlacement = {
    id: string;
    x: number;
    y: number;
    box: Box;
    preferred: Pair;
    placement: 'auto' | 'fixed';
    moved: boolean;
    conflicts: number;
    outside: boolean;
    leader?: {
        points: [
            Pair,
            Pair
        ];
        target: Pair;
        headSize: number;
        gap: number;
        padding: number;
    };
    leaderConflicts?: number;
};
export function labelBox(p: Pair, width: number, height: number, anchor: string): Box { return { x: p[0] - (anchor === 'middle' ? width / 2 : anchor === 'end' ? width : 0), y: p[1] - height / 2, width, height }; }
export function overlaps(a: Box, b: Box, padding = 0) { return a.x < b.x + b.width + padding && a.x + a.width > b.x - padding && a.y < b.y + b.height + padding && a.y + a.height > b.y - padding; }
function expand(b: Box, p: number): Box { return { x: b.x - p, y: b.y - p, width: b.width + 2 * p, height: b.height + 2 * p }; }
export function clipSegment(a: Pair, b: Pair, box: Box): [
    Pair,
    Pair
] | null {
    let lo = 0, hi = 1;
    const dx = b[0] - a[0], dy = b[1] - a[1];
    for (const [p, q] of [[-dx, a[0] - box.x], [dx, box.x + box.width - a[0]], [-dy, a[1] - box.y], [dy, box.y + box.height - a[1]]]) {
        if (p === 0) {
            if (q < 0)
                return null;
            continue;
        }
        const r = q / p;
        if (p < 0)
            lo = Math.max(lo, r);
        else
            hi = Math.min(hi, r);
        if (lo > hi)
            return null;
    }
    const point = (t: number): Pair => [Math.max(box.x, Math.min(box.x + box.width, a[0] + t * dx)), Math.max(box.y, Math.min(box.y + box.height, a[1] + t * dy))];
    return [point(lo), point(hi)];
}
function inside(p: Pair, polygon: Pair[]) {
    let sign = 0;
    for (let i = 0; i < polygon.length; i++) {
        const a = polygon[i], b = polygon[(i + 1) % polygon.length], cross = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
        if (Math.abs(cross) < 1e-7)
            continue;
        const s = Math.sign(cross);
        if (sign && sign !== s)
            return false;
        sign = s;
    }
    return sign !== 0;
}
function within(box: Box, bounds: Box, clips: Pair[][] = []) {
    const corners: Pair[] = [[box.x, box.y], [box.x + box.width, box.y], [box.x + box.width, box.y + box.height], [box.x, box.y + box.height]];
    return box.x >= bounds.x && box.y >= bounds.y && box.x + box.width <= bounds.x + bounds.width && box.y + box.height <= bounds.y + bounds.height && clips.every(p => corners.every(c => inside(c, p)));
}
export class SegmentIndex {
    private cells = new Map<string, number[]>();
    private segments: Segment[] = [];
    private bounds: Box;
    constructor(segments: Segment[], bounds: Box) {
        this.bounds = expand(bounds, 110);
        segments.forEach(s => this.add(s));
    }
    add(s: Segment) {
        const pair = clipSegment(s.a, s.b, this.bounds);
        if (!pair)
            return;
        const segment = { ...s, a: pair[0], b: pair[1] }, index = this.segments.length;
        this.segments.push(segment);
        const dx = segment.b[0] - segment.a[0], dy = segment.b[1] - segment.a[1], steps = Math.max(1, Math.ceil(Math.max(Math.abs(dx), Math.abs(dy)) / 24)), keys = new Set<string>(), radius = 1 + Math.ceil((s.padding ?? 2) / 48);
        for (let t = 0; t <= steps; t++) {
            const x = Math.floor((segment.a[0] + dx * t / steps) / 48), y = Math.floor((segment.a[1] + dy * t / steps) / 48);
            for (let i = -radius; i <= radius; i++)
                for (let j = -radius; j <= radius; j++)
                    keys.add((x + i) + ',' + (y + j));
        }
        for (const key of keys) {
            const list = this.cells.get(key);
            if (list)
                list.push(index);
            else
                this.cells.set(key, [index]);
        }
    }
    /** Test the whole arrow corridor, allowing contact only near its target. */
    lineHits(a: Pair, b: Pair, padding: number, target?: Pair, contactRadius = 0) {
        const clipped = clipSegment(a, b, this.bounds);
        if (!clipped)
            return 0;
        [a, b] = clipped;
        const steps = Math.max(1, Math.ceil(Math.hypot(b[0] - a[0], b[1] - a[1]) / 24)), ids = new Set<number>(), radius = 1 + Math.ceil(padding / 48);
        for (let i = 0; i <= steps; i++) {
            const x = Math.floor((a[0] + (b[0] - a[0]) * i / steps) / 48), y = Math.floor((a[1] + (b[1] - a[1]) * i / steps) / 48);
            for (let dx = -radius; dx <= radius; dx++)
                for (let dy = -radius; dy <= radius; dy++)
                    for (const id of this.cells.get((x + dx) + ',' + (y + dy)) ?? [])
                        ids.add(id);
        }
        let hits = 0;
        for (const id of ids) {
            const s = this.segments[id], parts = target ? outsideCircle(s.a, s.b, target, contactRadius) : [[s.a, s.b] as [
                    Pair,
                    Pair
                ]];
            if (parts.some(([c, d]) => segmentDistance(a, b, c, d) < padding + (s.padding ?? 2)))
                hits++;
        }
        return hits;
    }
    hits(box: Box) {
        const padded = expand(box, 5), left = Math.max(padded.x, this.bounds.x), top = Math.max(padded.y, this.bounds.y), right = Math.min(padded.x + padded.width, this.bounds.x + this.bounds.width), bottom = Math.min(padded.y + padded.height, this.bounds.y + this.bounds.height);
        if (right < left || bottom < top)
            return 0;
        const target = { x: left, y: top, width: right - left, height: bottom - top }, ids = new Set<number>();
        for (let x = Math.floor(target.x / 48); x <= Math.floor((target.x + target.width) / 48); x++)
            for (let y = Math.floor(target.y / 48); y <= Math.floor((target.y + target.height) / 48); y++)
                for (const id of this.cells.get(x + ',' + y) ?? [])
                    ids.add(id);
        let hits = 0;
        for (const id of ids) {
            const s = this.segments[id];
            if (clipSegment(s.a, s.b, expand(target, s.padding ?? 2)))
                hits++;
        }
        return hits;
    }
}
function pointDistance(p: Pair, a: Pair, b: Pair) {
    const dx = b[0] - a[0], dy = b[1] - a[1], length = dx * dx + dy * dy;
    const t = length ? Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length)) : 0;
    return Math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy);
}
function segmentDistance(a: Pair, b: Pair, c: Pair, d: Pair) {
    const ux = b[0] - a[0], uy = b[1] - a[1], vx = d[0] - c[0], vy = d[1] - c[1], det = ux * vy - uy * vx;
    if (Math.abs(det) > 1e-12) {
        const t = ((c[0] - a[0]) * vy - (c[1] - a[1]) * vx) / det, s = ((c[0] - a[0]) * uy - (c[1] - a[1]) * ux) / det;
        if (t >= 0 && t <= 1 && s >= 0 && s <= 1)
            return 0;
    }
    return Math.min(pointDistance(a, c, d), pointDistance(b, c, d), pointDistance(c, a, b), pointDistance(d, a, b));
}
function outsideCircle(a: Pair, b: Pair, center: Pair, radius: number): [
    Pair,
    Pair
][] {
    const dx = b[0] - a[0], dy = b[1] - a[1], x = a[0] - center[0], y = a[1] - center[1], A = dx * dx + dy * dy;
    if (!A)
        return Math.hypot(x, y) > radius ? [[a, b]] : [];
    const B = 2 * (x * dx + y * dy), C = x * x + y * y - radius * radius, disc = B * B - 4 * A * C;
    if (disc <= 0)
        return [[a, b]];
    const lo = Math.max(0, (-B - Math.sqrt(disc)) / (2 * A)), hi = Math.min(1, (-B + Math.sqrt(disc)) / (2 * A));
    if (lo >= hi)
        return [[a, b]];
    const at = (t: number): Pair => [a[0] + t * dx, a[1] + t * dy], parts: [
        Pair,
        Pair
    ][] = [];
    if (lo > 0)
        parts.push([a, at(lo)]);
    if (hi < 1)
        parts.push([at(hi), b]);
    return parts;
}
function leaderFor(box: Box, r: LabelRequest): LabelPlacement['leader'] {
    if (!r.leader)
        return;
    const { target, headSize, gap, padding } = r.leader, center: Pair = [box.x + box.width / 2, box.y + box.height / 2], dx = target[0] - center[0], dy = target[1] - center[1], distance = Math.hypot(dx, dy);
    const boundary = Math.min(dx ? (box.width / 2 + 6) / Math.abs(dx) : Infinity, dy ? (box.height / 2 + 6) / Math.abs(dy) : Infinity) * distance;
    // Leave a small, constant gap at the label and enough room for the arrowhead.
    if (!Number.isFinite(boundary) || distance <= boundary + gap + headSize)
        return;
    const start: Pair = [center[0] + dx * boundary / distance, center[1] + dy * boundary / distance], end: Pair = [target[0] - dx * gap / distance, target[1] - dy * gap / distance];
    return { points: [start, end], target, headSize, gap, padding };
}
export function placeLabels(requests: LabelRequest[], segments: Segment[], canvas: Box, occlusions: Box[] = []): LabelPlacement[] {
    const index = new SegmentIndex(segments, canvas), placed: Box[] = [], results = new Map<string, LabelPlacement>();
    function evaluate(r: LabelRequest, p: Pair): LabelPlacement {
        const box = labelBox(p, r.width, r.height, r.anchor), leader = leaderFor(box, r);
        const leaderConflicts = r.leader ? (leader ? index.lineHits(...leader.points, Math.max(leader.padding, leader.headSize * .4) + 2, leader.target, leader.gap + 2) + [...placed, ...occlusions].filter(b => clipSegment(...leader.points, expand(b, Math.max(3, leader.headSize * .4)))).length : 1) : 0;
        const conflicts = placed.filter(b => overlaps(box, b, 6)).length + occlusions.filter(b => overlaps(box, b, 6)).length + index.hits(box) + leaderConflicts;
        return { id: r.id, x: p[0], y: p[1], preferred: r.preferred, box, placement: r.placement, moved: p[0] !== r.preferred[0] || p[1] !== r.preferred[1], conflicts, outside: !within(box, r.bounds, r.clips), ...(r.leader ? { leader, leaderConflicts } : {}) };
    }
    function reserve(p: LabelPlacement) {
        placed.push(p.box);
        if (p.leader)
            index.add({ a: p.leader.points[0], b: p.leader.points[1], padding: Math.max(p.leader.padding, p.leader.headSize * .4) });
        results.set(p.id, p);
    }
    // Explicitly positioned labels reserve space before automatic labels.
    for (const r of requests.filter(r => r.placement === 'fixed')) {
        reserve(evaluate(r, r.preferred));
    }
    for (const r of requests.filter(r => r.placement !== 'fixed')) {
        const original = labelBox(r.preferred, r.width, r.height, r.anchor);
        // Offscreen anchors remain offscreen instead of pulling their labels into view.
        const candidates: Pair[] = [[0, 0]];
        if (overlaps(original, r.bounds))
            for (const distance of [12, 24, 40, 64, 96])
                for (const [dx, dy] of [[0, -1], [0, 1], [-1, 0], [1, 0], [-.707, -.707], [.707, -.707], [-.707, .707], [.707, .707]])
                    candidates.push([dx * distance, dy * distance]);
        // A callout may switch sides of its target when the preferred arrow
        // crosses a curve. These candidates also keep it useful after zooming
        // moves the preferred label offscreen while its target is still visible.
        if (r.leader && within({ x: r.leader.target[0], y: r.leader.target[1], width: 0, height: 0 }, r.bounds, r.clips)) {
            for (const radius of [48, 80, 120])
                for (let i = 0; i < 16; i++) {
                    const angle = i * Math.PI / 8, center: Pair = [r.leader.target[0] + Math.cos(angle) * (radius + r.width / 2), r.leader.target[1] + Math.sin(angle) * (radius + r.height / 2)];
                    const anchorShift = r.anchor === 'start' ? -r.width / 2 : r.anchor === 'end' ? r.width / 2 : 0;
                    candidates.push([center[0] + anchorShift - r.preferred[0], center[1] - r.preferred[1]]);
                }
        }
        let best: LabelPlacement | undefined, bestScore = Infinity;
        for (const [dx, dy] of candidates) {
            const p: Pair = [r.preferred[0] + dx, r.preferred[1] + dy], candidate = evaluate(r, p);
            const labelHits = placed.filter(b => overlaps(candidate.box, b, 6)).length, geometryHits = candidate.conflicts - labelHits;
            const leaderLength = candidate.leader ? Math.hypot(candidate.leader.points[0][0] - candidate.leader.points[1][0], candidate.leader.points[0][1] - candidate.leader.points[1][1]) : 0;
            const score = (candidate.outside ? 1e10 : 0) + labelHits * 1e8 + (geometryHits ? 1e6 + geometryHits * 100 : 0) + Math.min(dx * dx + dy * dy, 1e5) + Math.min(leaderLength * leaderLength * .04, 1e4);
            if (score < bestScore) {
                bestScore = score;
                best = candidate;
            }
            if (score === 0)
                break;
        }
        reserve(best!);
    }
    return requests.map(r => results.get(r.id)!);
}
