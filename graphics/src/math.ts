import { mathjax } from 'mathjax-full/js/mathjax.js';
import { TeX } from 'mathjax-full/js/input/tex.js';
import { SVG } from 'mathjax-full/js/output/svg.js';
import { liteAdaptor } from 'mathjax-full/js/adaptors/liteAdaptor.js';
import { RegisterHTMLHandler } from 'mathjax-full/js/handlers/html.js';
import 'mathjax-full/js/input/tex/ams/AmsConfiguration.js';
import 'mathjax-full/js/input/tex/boldsymbol/BoldsymbolConfiguration.js';
const adaptor = liteAdaptor();
RegisterHTMLHandler(adaptor);
const document = mathjax.document('', { InputJax: new TeX({ packages: ['base', 'ams', 'boldsymbol'], maxMacros: 1000, maxBuffer: 4096 }), OutputJax: new SVG({ fontCache: 'none' }) });
const cache = new Map<string, string>();
export function escape(s: unknown): string { return String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&apos;' }[c]!)); }
function sizedMath(tex: string, size: number, maxWidth: number) {
    if (tex.length > 4096)
        throw Error('Math label exceeds budget');
    let raw = cache.get(tex);
    if (!raw) {
        raw = adaptor.innerHTML(document.convert(tex.replace(/^\$|\$$/g, ''), { display: false }));
        if (!raw.startsWith('<svg') || raw.includes('data-mjx-error'))
            throw Error('Unsupported or invalid TeX label');
        if (cache.size >= 128)
            cache.clear();
        cache.set(tex, raw);
    }
    const vb = raw.match(/viewBox="([^"]+)"/);
    if (!vb)
        throw Error('Invalid math SVG');
    const dims = vb[1].split(/\s+/).map(Number);
    let height = size * Math.max(.8, dims[3] / 1000), width = dims[3] > 0 ? height * dims[2] / dims[3] : 0;
    if (width > maxWidth) {
        height *= maxWidth / width;
        width = maxWidth;
    }
    if (!Number.isFinite(width) || !Number.isFinite(height) || width < 0 || height <= 0 || width > 1e6 || height > 1e6)
        throw Error('Math label dimensions exceed budget');
    const svg = raw.replace(/width="[^"]*"/, 'width="' + width + '"').replace(/height="[^"]*"/, 'height="' + height + '"').replace(/style="[^"]*"/, '');
    return { width, height, svg };
}
export function mathDimensions(tex: string, size = 19, maxWidth = Infinity) { const { width, height } = sizedMath(tex, size, maxWidth); return { width, height }; }
export function inlineMathSVG(tex: string, size = 16, color = 'currentColor', maxWidth = 276) { return sizedMath(tex, size, maxWidth).svg.replace('<svg ', '<svg color="' + escape(color) + '" '); }
export function mathLabel(tex: string, x: number, y: number, size = 19, anchor = 'middle', color = '#172236', maxWidth = Infinity): string {
    const { width, height, svg } = sizedMath(tex, size, maxWidth), dx = anchor === 'middle' ? -width / 2 : anchor === 'end' ? -width : 0;
    return `<g transform="translate(${x + dx} ${y - height / 2})" color="${color}" aria-label="${escape(tex)}">${svg}</g>`;
}
