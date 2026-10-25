export type Scale = {
    type: 'linear' | 'log' | 'symlog' | 'time';
    threshold?: number;
    timezone?: string;
};
export const linear: Scale = { type: 'linear' };
export function forward(x: number, s: Scale = linear) { return s.type === 'log' ? (x > 0 ? Math.log10(x) : NaN) : s.type === 'symlog' ? Math.sign(x) * Math.log1p(Math.abs(x) / (s.threshold ?? 1)) : x; }
export function inverse(x: number, s: Scale = linear) { return s.type === 'log' ? 10 ** x : s.type === 'symlog' ? Math.sign(x) * Math.expm1(Math.abs(x)) * (s.threshold ?? 1) : x; }
export function fraction(x: number, r: [
    number,
    number
], s: Scale = linear) { return (forward(x, s) - forward(r[0], s)) / (forward(r[1], s) - forward(r[0], s)); }
export function fromFraction(f: number, r: [
    number,
    number
], s: Scale = linear) { return inverse(forward(r[0], s) + f * (forward(r[1], s) - forward(r[0], s)), s); }
export function scaleRange(r: [
    number,
    number
], s: Scale = linear) { return Number.isFinite(forward(r[0], s)) && Number.isFinite(forward(r[1], s)); }
export function zoomRange(r: [
    number,
    number
], factor: number, center: number, s: Scale = linear): [
    number,
    number
] { const a = forward(r[0], s), b = forward(r[1], s), c = a + (b - a) * center; return [inverse(c + (a - c) * factor, s), inverse(c + (b - c) * factor, s)]; }
export function panRange(r: [
    number,
    number
], delta: number, s: Scale = linear): [
    number,
    number
] { const a = forward(r[0], s), b = forward(r[1], s), d = (b - a) * delta; return [inverse(a + d, s), inverse(b + d, s)]; }
