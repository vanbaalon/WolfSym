import { flattenScene } from './scene';
import { readFileSync } from 'node:fs';
import { validate, initialState } from './engine';
import { render } from './render';
import { validateDocument, renderDocument } from './document';
try {
    const text = readFileSync(0, 'utf8');
    if (text.length > 12*1024*1024)
        throw Error('Spec exceeds budget');
    const spec = JSON.parse(text);
    if (spec.schema === 'wolfsymb.visual/3') {
        validateDocument(spec);
        const result = renderDocument(spec);
        process.stdout.write(JSON.stringify(process.argv.includes('--diagnostics') ? result.metadata : result.svg));
    }
    else {
        validate(spec);
        const result = render(spec, initialState(spec));
        process.stdout.write(JSON.stringify(process.argv.includes('--diagnostics') ? { algebra:result.algebra,complex:result.complex,three:result.three?.metadata,scientific: result.scientific?.diagnostics, quality: spec.three?'sampled_or_supplied_or_user_geometry':spec.plots?.length ? 'sampled-or-supplied-data' : spec.layers.length ? 'sampled' : 'user_geometry', precision_bits: 53, sampling_algorithm: spec.layers.length ? 'adaptive1d-v1' : null, evaluations: result.data.map(s => s.evaluations), layers: result.data.map(s => ({ exclusions: s.exclusions, unresolved: s.unresolved, warnings: s.warnings })), yrange: result.yrange, domain: result.domain, rasterized_layers: result.rasterized, label_layout: result.labelLayout, scene_objects: flattenScene(spec.scene ?? []).length } : result.svg));
    }
}
catch (e) {
    process.stderr.write(e instanceof Error ? e.stack ?? e.message : String(e));
    process.exitCode = 1;
}
