import { render } from './render';
import { validate } from './engine';
let spec: any;
self.onmessage = (e: MessageEvent) => { const { id, state, preview, options } = e.data; try {
    if (e.data.spec) {
        validate(e.data.spec);
        spec = e.data.spec;
    }
    if (e.data.viewport) {
        if (!e.data.viewport.every((n: number) => Number.isInteger(n) && n >= 140 && n <= 2400))
            throw Error('Invalid worker viewport');
        [spec.width, spec.height] = e.data.viewport;
    }
    const result = render(spec, state, preview, options);
    self.postMessage({ id, result });
}
catch (error) {
    self.postMessage({ id, error: String(error) });
} };
self.postMessage({ ready: true });
