"""Joint endpoint/work labels over a pinned, already checked graph snapshot.

Reuse feature artifacts. Preserve panel/ancestry identity, unknown masks and
the actual witness. Horizon copies are correlated labels, not new seed families.
"""
import gzip
import json
from pathlib import Path
import time

import numpy as np

from ..serialization import digest_json
from . import controller_data as D
from .checkpoint import atomic, sha, write_tensors, read_tensors
from .graph_views import horizon_targets
from .search_diagnostics import GraphArchive
from .scheduler import MAX_HORIZON, features

VERSION = 'joint-witness-data/1'
HORIZONS = tuple(range(1, MAX_HORIZON + 1))


def labels(case, graph, panel_size):
    if (case['split'] != graph['split'] or case['component'] != graph['provenance']['component']
            or case['root'] not in graph['costs'] or len(case['actions']) > panel_size):
        raise ValueError('scheduler graph ancestry/source mismatch')
    values = horizon_targets(case['root'], graph['edges'], graph['costs'], horizons=HORIZONS)
    y = np.zeros((MAX_HORIZON, panel_size, 2), np.float32)
    mask = np.zeros((MAX_HORIZON, panel_size), np.float32)
    witnesses = []
    for hi, horizon in enumerate(HORIZONS):
        selected = {}
        for i, action in enumerate(case['actions']):
            value = values[horizon].get(action['id'])
            if value is None:continue
            if (len(value['witness_actions']) != value['steps'] or not 1 <= value['steps'] <= horizon
                    or value['witness_actions'][0] != action['id']):
                raise ValueError('scheduler witness accounting')
            ratio = value['terminal_cost'] / graph['costs'][case['root']]
            if not np.isclose(value['q'], ratio + .01 * value['steps'], atol=1e-10, rtol=1e-10):
                raise ValueError('scheduler witness objective')
            y[hi, i] = (ratio, value['steps'] / MAX_HORIZON);mask[hi, i] = 1
            selected[action['id']] = value
        witnesses.append({'horizon': horizon, 'actions': selected})
    return {'y': y, 'mask': mask}, witnesses


def prepare(dataset, output, *, seconds=3500):
    if not 0 < seconds <= 3600:raise ValueError('scheduler data job bound')
    started = time.monotonic();dataset = Path(dataset);output = Path(output)
    _, base = D.load(dataset)
    if base['identity']['budget']['catalogue'] != 'v3':raise ValueError('scheduler requires v3 features')
    output.mkdir(parents=True, exist_ok=True)
    cases = [r for r in base['cases'] if 'tensors' in r]
    families = sorted({r['family'] for r in cases})
    with GraphArchive(base['garden_directory']) as archive:
        # A single read snapshot; appends by the garden writer cannot mix graphs.
        archive.db.execute('BEGIN')
        graphs = {family: archive.graph(family) for family in families}
        snapshots = {f: digest_json({'edges': sorted(e['id'] for e in g['edges']), 'costs': g['costs']})
                     for f, g in graphs.items()}
        identity = {'schema': VERSION, 'source_dataset': base['id'], 'horizons': list(HORIZONS),
                    'work_penalty': .01, 'snapshot': digest_json(snapshots),
                    'source_sha256': sha(Path(__file__)),
                    'target_sha256': sha(Path(__file__).with_name('graph_views.py'))}
        pin = output / 'identity.json'
        if pin.exists() and json.loads(pin.read_text()) != identity:
            raise ValueError('scheduler dataset snapshot/source changed; use a fresh output')
        atomic(pin, (json.dumps(identity) + '\n').encode())
        for name in ('scheduler_data.py', 'graph_views.py'):
            source = Path(__file__).with_name(name)
            atomic(output / 'sources' / (sha(source) + '.py'), source.read_bytes())
        if (output / 'dataset.json').exists():return load(output)[1]
        verified = set();records = []
        for index, case in enumerate(cases):
            if time.monotonic() - started >= seconds:
                return {'status': 'checkpointed', 'completed': len(records), 'total': len(cases)}
            graph = graphs[case['family']]
            if case['family'] not in verified:
                # Admission metadata alone is insufficient: verify immutable node
                # identities and their independently checked endpoint evidence.
                for node in graph['costs']:archive.node(node)
                verified.add(case['family'])
            path = output / 'cases' / (case['id'] + '.json')
            if path.exists():
                record = json.loads(path.read_text())
                if record['graph_snapshot'] != snapshots[case['family']]:raise ValueError('scheduler graph changed')
                tensor = path.with_suffix('.safetensors');witness = path.with_suffix('.jsonl.gz')
                if sha(tensor) != record['tensors']['sha256'] or sha(witness) != record['witness_sha256']:
                    raise ValueError('scheduler resume artifact checksum')
            else:
                arrays, witnesses = labels(case, graph, base['identity']['panel_size'])
                tensor = path.with_suffix('.safetensors');write_tensors(tensor, arrays)
                witness = path.with_suffix('.jsonl.gz')
                atomic(witness, gzip.compress(('\n'.join(json.dumps(w, sort_keys=True) for w in witnesses) + '\n').encode(), mtime=0))
                record = {k: case[k] for k in ('id', 'family', 'root', 'split', 'component')}
                record.update({'graph_snapshot': snapshots[case['family']], 'witness_sha256': sha(witness),
                               'tensors': {'sha256': sha(tensor), 'shapes': {k: list(v.shape) for k, v in arrays.items()}}})
                atomic(path, (json.dumps(record) + '\n').encode())
            records.append(record)
            if index % 100 == 0:print(json.dumps({'scheduler_panels': index + 1, 'total': len(cases)}), flush=True)
    manifest = {'schema': VERSION, 'identity': identity, 'cases': records,
                'source_directory': str(dataset.resolve()), 'scope': 'observed_graph_only',
                'frozen_test_access': False, 'external_expression_used': False, 'seconds': time.monotonic() - started}
    manifest['id'] = digest_json(manifest)
    atomic(output / 'dataset.json', (json.dumps(manifest, indent=2) + '\n').encode())
    return load(output)[1]


def load(directory):
    directory = Path(directory);manifest = D._manifest(directory / 'dataset.json')
    body = dict(manifest);ident = body.pop('id')
    if (digest_json(body) != ident or body['schema'] != VERSION or body['scope'] != 'observed_graph_only'
            or body['identity']['horizons'] != list(HORIZONS)):
        raise ValueError('scheduler data identity')
    data, source = D.load(manifest['source_directory'])
    if source['id'] != manifest['identity']['source_dataset']:raise ValueError('scheduler source dataset changed')
    cases = [r for r in source['cases'] if 'tensors' in r]
    if len(cases) != len(body['cases']):raise ValueError('scheduler panel count changed')
    parts = {'train': [], 'validation': []};rows = {'train': [], 'validation': []}
    for original, record in zip(cases, body['cases']):
        if any(original[k] != record[k] for k in ('id', 'family', 'root', 'split', 'component')):
            raise ValueError('scheduler case identity/ancestry changed')
        path = directory / 'cases' / (record['id'] + '.safetensors')
        if sha(path) != record['tensors']['sha256']:raise ValueError('scheduler label checksum')
        if sha(path.with_suffix('.jsonl.gz')) != record['witness_sha256']:raise ValueError('scheduler witness checksum')
        arrays = read_tensors(path, record['tensors']['shapes'])
        panel_size = data[record['split']]['x'].shape[1]
        if (set(arrays) != {'y', 'mask'} or arrays['y'].shape != (MAX_HORIZON, panel_size, 2)
                or arrays['mask'].shape != (MAX_HORIZON, panel_size)
                or np.any((arrays['mask'] != 0) & (arrays['mask'] != 1))):
            raise ValueError('scheduler label shape/mask')
        for hi, horizon in enumerate(HORIZONS):
            known = arrays['y'][hi][arrays['mask'][hi] > 0]
            if np.any(known[:, 0] <= 0) or np.any((known[:, 1] * MAX_HORIZON < 1) | (known[:, 1] * MAX_HORIZON > horizon)):
                raise ValueError('scheduler target range')
        parts[record['split']].append(arrays);rows[record['split']].append(record)
    result = {}
    for split, values in parts.items():
        if not values:continue
        n, panel_size, _ = data[split]['x'].shape
        x = np.broadcast_to(data[split]['x'][:, None], (n, MAX_HORIZON, panel_size, 413))
        x = features(x, np.arange(1, MAX_HORIZON + 1)[None, :, None])
        result[split] = {'x': x, **{k: np.stack([v[k] for v in values]) for k in ('y', 'mask')}}
    return result, manifest
