/** Hard cancellation plus revision fencing. Both queues and cached geometry are bounded. */
import type { Spec, ViewState } from './engine';
import type { RenderOptions, render } from './render';
declare const __WOLFVIZ_WORKER_SOURCE__: string;
type Result = ReturnType<typeof render>;
export class RenderJobs {
    private worker?: Worker;
    private url?: string;
    private serial = 0;
    private hasSpec = false;
    private ready = false;
    private inFlight = false;
    private pending?: {
        id: number;
        key: string;
        message: unknown;
        resolve: (r: Result | null) => void;
        reject: (e: Error) => void;
    };
    private cache = new Map<string, {
        value: Result;
        bytes: number;
    }>();
    private bytes = 0;
    metrics = { started: 0, cancelled: 0, completed: 0, cache_hits: 0, cache_bytes: 0, backend: 'worker' };
    get busy() { return !!this.pending; }
    constructor(private spec: Spec, private options?: RenderOptions, private viewport?: [
        number,
        number
    ]) { }
    cancel() { this.serial++; if (this.pending) {
        this.metrics.cancelled++;
        this.pending.resolve(null);
        this.pending = undefined;
        if (this.inFlight) {
            this.worker?.terminate();
            this.worker = undefined;
            this.ready = false;
            this.hasSpec = false;
            this.inFlight = false;
        }
    } }
    private send() { if (this.ready && this.pending && !this.inFlight) {
        this.inFlight = true;
        const message=this.pending.message as any;
        this.worker!.postMessage({...message,...this.hasSpec?{spec:undefined}:{}});this.hasSpec=true;
    } }
    async run(state: ViewState, preview: boolean): Promise<Result | null> {
        this.cancel();
        const id = this.serial, key = JSON.stringify({ ...state, revision: 0, interaction: undefined }) + String(preview);
        const cached = this.cache.get(key);
        if (cached) {
            this.cache.delete(key);
            this.cache.set(key, cached);
            this.metrics.cache_hits++;
            return cached.value;
        }
        this.metrics.started++;
        if (typeof Worker === 'undefined')
            throw Error('Web Workers are unavailable; static SVG export is still available.');
        if (!this.url)
            this.url = URL.createObjectURL(new Blob([__WOLFVIZ_WORKER_SOURCE__], { type: 'text/javascript' }));
        if (!this.worker) {
            this.worker = new Worker(this.url);
            this.ready = false;
            this.hasSpec = false;
            const worker=this.worker;
            this.worker.onmessage = e => {
                if(this.worker!==worker)return;
                if (e.data.ready) {
                    this.ready = true;
                    this.send();
                    return;
                }
                const p = this.pending;
                if (!p || e.data.id !== this.serial || e.data.id !== p.id)
                    return;
                this.inFlight = false;
                this.pending = undefined;
                if (e.data.error) {
                    p.reject(Error(e.data.error));
                    return;
                }
                this.metrics.completed++;
                const value = e.data.result as Result, bytes = JSON.stringify(value).length * 2;
                if (bytes <= 8 * 1024 * 1024) {
                    while (this.cache.size >= 8 || this.bytes + bytes > 16 * 1024 * 1024) {
                        const [k, v] = this.cache.entries().next().value!;
                        this.cache.delete(k);
                        this.bytes -= v.bytes;
                    }
                    this.cache.set(p.key, { value, bytes });
                    this.bytes += bytes;
                    this.metrics.cache_bytes = this.bytes;
                }
                p.resolve(value);
            };
            this.worker.onerror = e => { if(this.worker!==worker)return;const p = this.pending; this.pending = undefined; this.worker?.terminate(); this.worker = undefined; this.ready = false; this.inFlight = false; p?.reject(Error(e.message || 'Rendering worker failed')); };
        }
        return new Promise((resolve, reject) => { this.pending = { id, key, resolve, reject, message: { id, spec: this.spec, state, preview, options: this.options, viewport: this.viewport } }; this.send(); });
    }
    destroy() { this.cancel(); this.worker?.terminate(); if (this.url)
        URL.revokeObjectURL(this.url); this.cache.clear(); this.bytes = 0;this.metrics.cache_bytes=0; }
}
