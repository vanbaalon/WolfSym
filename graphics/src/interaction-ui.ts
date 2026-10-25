/** One compact menu; controls remain keyboard accessible and local. */
import { History, type Journal } from './interaction';
export type Mode = 'pan' | 'select' | 'probe';
export type AnimationControl = {
    id: string;
    name: string;
    min: number;
    max: number;
    value: number;
    seconds: number;
    loop: boolean;
};
export function interactionUI<T>(bar: HTMLElement, shell: HTMLElement, api: {
    capture: () => T;
    restore: (v: T) => void;
    saved?: Journal<T>;
    mode: (m: Mode) => void;
    modes?:Mode[];modeNames?:Partial<Record<Mode,string>>;
    clear: () => void;
    probes: () => unknown[];
    animation: () => AnimationControl | undefined;
    parameter: (id: string, n: number) => void;
    busy: () => boolean;
}) {
    const el = <K extends keyof HTMLElementTagNameMap>(t: K, text = '') => { const e = document.createElement(t); e.textContent = text; return e; };
    const menu = el('details');
    menu.className = 'menu interact-menu';
    const summary = el('summary', 'Interact'), popup = el('div');
    popup.className = 'popup interaction-popup';
    menu.append(summary, popup);
    bar.append(menu);
    const label = el('label', 'Pointer '), mode = el('select');
    mode.setAttribute('aria-label', 'Pointer mode');
    for (const [value, text] of [['pan', 'Pan / inspect'], ['select', 'Select data'], ['probe', 'Pin probe']]) {
        if(api.modes&&!api.modes.includes(value as Mode))continue;
        const o = el('option', api.modeNames?.[value as Mode]??text);
        o.value = value;
        mode.append(o);
    }
    label.append(mode);
    popup.append(label);
    mode.onchange = () => api.mode(mode.value as Mode);
    const actions = el('div');
    actions.className = 'range-actions';
    popup.append(actions);
    function button(text: string, f: () => void, parent = actions) { const b = el('button', text); b.type = 'button'; b.onclick = f; parent.append(b); return b; }
    let history = new History(api.capture(), api.saved), restoring = false, playing = false, replaying = false, timer = 0, lastTime = 0, position = 0;
    function stop() { playing = false; replaying = false; clearTimeout(timer); play.textContent = 'Play'; replay.textContent = 'Replay'; }
    function restore(value: T) { restoring = true; api.restore(value); restoring = false; update(); }
    const undo = button('Undo', () => { stop(); restore(history.step(-1)); }), redo = button('Redo', () => { stop(); restore(history.step(1)); });
    const replay = button('Replay', () => { if (replaying) {
        stop();
        return;
    } stop(); replaying = true; replay.textContent = 'Stop replay'; let i = 0; const tick = () => { restore(history.at(i++)); if (i < history.journal.entries.length && replaying)
        timer = window.setTimeout(tick, 450);
    else
        stop(); }; tick(); });
    button('Clear marks', () => { api.clear(); });
    const count = el('div');
    count.className = 'interaction-status';
    count.setAttribute('role', 'status');
    popup.append(count);
    const animation = el('div');
    animation.className = 'animation-controls';
    const animationName = el('span'), play = button('Play', () => { if (playing) {
        stop();
        return;
    } stop(); playing = true; play.textContent = 'Pause'; lastTime = performance.now(); const tick = () => { if (!playing)
        return; const a = api.animation(); if (!a) {
        stop();
        return;
    } const now = performance.now(), dt = (now - lastTime) / 1000; lastTime = now; position += dt / a.seconds; if (position >= 1) {
        if (a.loop)
            position %= 1;
        else {
            position = 1;
            playing = false;
        }
    } if (!api.busy() || !playing)
        api.parameter(a.id, a.min + position * (a.max - a.min)); if (playing)
        timer = window.setTimeout(tick, 60);
    else
        stop(); }; tick(); }, animation);
    const scrub = el('input');
    scrub.type = 'range';
    scrub.min = '0';
    scrub.max = '1';
    scrub.step = '.001';
    scrub.value = '0';
    scrub.setAttribute('aria-label', 'Animation position');
    scrub.oninput = () => { stop(); position = Number(scrub.value); const a = api.animation(); if (a)
        api.parameter(a.id, a.min + position * (a.max - a.min)); };
    animation.prepend(animationName);
    animation.append(scrub);
    popup.append(animation);
    const probes = el('div');
    probes.className = 'probe-readout';
    probes.setAttribute('aria-label', 'Pinned probe values');
    popup.append(probes);
    function update() { const j = history.journal; undo.disabled = j.cursor === 0; redo.disabled = j.cursor === j.entries.length - 1; replay.disabled = j.entries.length < 2; count.textContent = `${j.cursor + 1} / ${j.entries.length} history states`; const a = api.animation(); animation.hidden = !a; if (!a)
        animation.remove(); if (a) {
        if (!animation.parentElement)
            popup.insertBefore(animation, probes);
        animationName.textContent = a.name;
        if (!playing)
            position = (a.value - a.min) / (a.max - a.min);
        scrub.value = String(position);
    } const p = api.probes(); probes.hidden = !p.length; probes.textContent = p.map((item: any) => { const number = (n: number) => Number(n.toPrecision(6)).toString(); const values = Object.entries(item).filter(([k]) => !['id', 'panel', 'x', 'y', 'quality'].includes(k)).map(([_, v], i) => { let value: string; if (typeof v === 'number')
        value = number(v);
    else if (v && typeof v === 'object' && 'outputs' in v) {
        const a = (v as any).outputs[0];
        value = number(a[0]) + (a[1] ? ' + (' + number(a[1]) + ')i' : '');
    }
    else
        value = 'undefined / masked'; return (i ? 'f' + (i + 1) : 'f') + ' = ' + value; }).join(' · '); return (item.panel ? item.panel + ' · ' : '') + item.id + '\nx = ' + number(item.x) + ' · y = ' + number(item.y) + (values ? '\n' + values : ''); }).join('\n\n') + (p.length ? '\n\nSampled values · float64' : ''); }
    shell.addEventListener('keydown', e => { const target = e.target as HTMLElement; if (['INPUT', 'SELECT', 'TEXTAREA'].includes(target.tagName))
        return; if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') {
        e.preventDefault();
        stop();
        restore(history.step(e.shiftKey ? 1 : -1));
    } if (e.key === 'Escape') {
        menu.open = false;
        stop();
    } });
    menu.ontoggle = () => { if (menu.open) {
        for (const other of Array.from(bar.querySelectorAll<HTMLDetailsElement>('details')))
            if (other !== menu)
                other.open = false;
        update();
    } };
    shell.addEventListener('pointerdown', e => { if (!menu.contains(e.target as Node))
        menu.open = false; });
    update();
    return { changed: (label = 'View', coalesce = true) => { if (!restoring && !replaying)
            history.record(label, api.capture(), coalesce); update(); }, snapshot: () => history.snapshot(), update, undo: () => { stop(); restore(history.step(-1)); }, redo: () => { stop(); restore(history.step(1)); }, destroy: stop };
}
export const interactionCSS = `.control select{width:100%;min-height:30px;padding:4px 8px;border:1px solid #cbd6e3;border-radius:6px;background:white;color:#273d58;font:13px system-ui}.dark .control select{background:#202e42;color:#e3e8f0;border-color:#3b4d65}.interaction-popup{width:310px}.interaction-popup select{max-width:180px;padding:5px;border:1px solid #cbd6e3;border-radius:4px}.interaction-popup .range-actions{flex-wrap:wrap}.interaction-popup button{font-size:11px;padding:5px 8px}.interaction-status{font-size:11px;color:#64758a;margin:10px 0}.animation-controls{display:flex;gap:10px;align-items:center;flex-wrap:wrap;font-size:12px}.animation-controls[hidden]{display:none}.animation-controls input{flex:1;min-width:100px}.probe-readout{white-space:pre-wrap;overflow:auto;max-height:170px;font-size:11px}.brush{fill:#3067c91a;stroke:#3067c9;stroke-dasharray:4 3;pointer-events:none}button:disabled{opacity:.4;cursor:default}select:focus-visible{outline:3px solid #3067c9}`;
