/** Deterministic portable RGBA PNG, using bounded uncompressed DEFLATE blocks. */
function crc(bytes: number[]) { let c = 0xffffffff; for (const b of bytes) {
    c ^= b;
    for (let i = 0; i < 8; i++)
        c = (c >>> 1) ^ ((c & 1) ? 0xedb88320 : 0);
} return (c ^ 0xffffffff) >>> 0; }
const u32 = (x: number) => [(x >>> 24) & 255, (x >>> 16) & 255, (x >>> 8) & 255, x & 255];
function chunk(name: string, data: number[]) { const bytes = [...name].map(c => c.charCodeAt(0)).concat(data); return [...u32(data.length), ...bytes, ...u32(crc(bytes))]; }
export function pngRGBA(width: number, height: number, rgba: number[]) {
    if (width < 1 || height < 1 || width > 256 || height > 256 || rgba.length !== width * height * 4)
        throw Error('Raster budget');
    const raw: number[] = [];
    for (let y = 0; y < height; y++) {
        raw.push(0);
        for (let x = 0; x < width * 4; x++)
            raw.push(rgba[y * width * 4 + x]);
    }
    const deflate = [0x78, 0x01];
    for (let i = 0; i < raw.length; i += 32000) {
        const n = Math.min(32000, raw.length - i);
        deflate.push(i + n === raw.length ? 1 : 0, n & 255, n >>> 8, (~n) & 255, ((~n) >>> 8) & 255, ...raw.slice(i, i + n));
    }
    let a = 1, b = 0;
    for (const v of raw) {
        a = (a + v) % 65521;
        b = (b + a) % 65521;
    }
    deflate.push(...u32((b << 16) | a));
    const bytes = [137, 80, 78, 71, 13, 10, 26, 10, ...chunk('IHDR', [...u32(width), ...u32(height), 8, 6, 0, 0, 0]), ...chunk('IDAT', deflate), ...chunk('IEND', [])];
    let binary = '';
    for (let i = 0; i < bytes.length; i += 8000)
        binary += String.fromCharCode(...bytes.slice(i, i + 8000));
    return 'data:image/png;base64,' + btoa(binary);
}
