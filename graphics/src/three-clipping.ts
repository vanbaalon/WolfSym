/** The same CPU half-space geometry feeds WebGL, ray picking and vector exports. */
import { Vector3 } from 'three';
import type { Plane3 } from './three-fields-model';
import type { Vec3 } from './three-model';
export type Halfspace3 = {
    normal: Vector3;
    offset: number;
};
export function halfspaces3(planes: Plane3[], center: Vec3, scale: number): Halfspace3[] { return planes.filter(p => p.enabled && p.clip).map(p => ({ normal: new Vector3(...p.normal), offset: (p.offset - p.normal.reduce((s, v, i) => s + v * center[i], 0)) / scale })); }
export function clipHalfspaces3(points: Vector3[], planes: Halfspace3[]): Vector3[] { let result = points; for (const plane of planes) {
    const out: Vector3[] = [];
    for (let i = 0; i < result.length; i++) {
        const a = result[i], b = result[(i + 1) % result.length], da = plane.normal.dot(a) - plane.offset, db = plane.normal.dot(b) - plane.offset;
        if (da >= -1e-10)
            out.push(a);
        if ((da >= 0) !== (db >= 0))
            out.push(a.clone().lerp(b, da / (da - db)));
    }
    result = out;
    if (!result.length)
        break;
} return result; }
export function clipLinePlanes3(a: Vector3, b: Vector3, planes: Halfspace3[]): [
    Vector3,
    Vector3
] | null { let lo = 0, hi = 1; for (const plane of planes) {
    const da = plane.normal.dot(a) - plane.offset, db = plane.normal.dot(b) - plane.offset;
    if (da < -1e-10 && db < -1e-10)
        return null;
    if ((da >= 0) !== (db >= 0)) {
        const t = da / (da - db);
        if (da < 0)
            lo = Math.max(lo, t);
        else
            hi = Math.min(hi, t);
    }
    if (lo > hi)
        return null;
} return [a.clone().lerp(b, lo), a.clone().lerp(b, hi)]; }
export function sectionPolygon3(points: Vector3[], plane: Halfspace3): [
    Vector3,
    Vector3
] | null { const hits: Vector3[] = []; const add = (p: Vector3) => { if (!hits.some(q => q.distanceToSquared(p) < 1e-18))
    hits.push(p); }; for (let i = 0; i < points.length; i++) {
    const a = points[i], b = points[(i + 1) % points.length], da = plane.normal.dot(a) - plane.offset, db = plane.normal.dot(b) - plane.offset;
    if (Math.abs(da) < 1e-10)
        add(a);
    if (da * db < 0)
        add(a.clone().lerp(b, da / (da - db)));
} return hits.length === 2 && hits[0].distanceToSquared(hits[1]) > 1e-20 ? [hits[0], hits[1]] : null; }
