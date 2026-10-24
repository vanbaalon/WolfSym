"""Matched controls as tensor views over one existing guarded expression store."""
from collections import deque, Counter
from dataclasses import asdict
import json
from pathlib import Path
import time
import numpy as np

from .. import kernel
from ..contracts import Action, Budget
from ..errors import ResourceLimit
from ..serialization import digest_json, load_json
from . import controller_data as D
from .checkpoint import atomic, sha, read_tensors, write_tensors
from .features import Shape, encode, batch
from .search_diagnostics import GraphArchive, best_path, signature, replay_known_path, replay_guarded

VERSION = 'matched-control-views/1'


def path_to(root, target, edges, depth):
    pending = deque([root]); paths = {root: ()}; forward = {}
    for edge in sorted(edges, key=lambda e: e['id']):
        forward.setdefault(edge['source'], []).append(edge)
    while pending:
        source = pending.popleft()
        if source == target:
            return paths[source]
        if len(paths[source]) < depth:
            for edge in forward.get(source, ()):
                if edge['target'] not in paths:
                    paths[edge['target']] = (*paths[source], edge)
                    pending.append(edge['target'])
    return None


def inverse_targets(arrays, actions, graph, root, path):
    """Known inverse path plus checked immediate feasible endpoints for siblings.

    No unexecuted alternative is labelled bad. Other executed actions retain
    their first checked endpoint as a censored feasible continuation bound.
    """
    if not path:
        raise ValueError('nonempty inverse path required')
    result = {k: v.copy() for k, v in arrays.items()}
    executed = {}
    for edge in graph['edges']:
        if edge['source'] == root:
            executed[signature(edge['action'])] = graph['costs'][edge['target']]
    before = graph['costs'][root]
    first = signature(path[0]['action'])
    expert = None
    for i, raw in enumerate(actions):
        sig = signature(Action.from_dict(raw))
        if not arrays['mask'][i] or sig not in executed:
            result['mask'][i] = 0
            continue
        leaves, steps = executed[sig], 1
        if sig == first:
            leaves, steps, expert = graph['costs'][path[-1]['target']], len(path), i
        result['benefit'][i] = 1 - leaves / before
        result['steps'][i] = steps
        result['ns2_benefit'][i] = 1 - leaves / before - .01 * steps
    if expert is None:
        raise ValueError('reverse construction path has no admitted root-panel action')
    return result


def _manifest(base, cases, identity):
    result = {**base, 'identity': identity, 'cases': cases, 'source_rows_count': len(cases),
              'base_dataset_id': base['id'], 'promotion_ready': False}
    result.pop('id', None)
    result['id'] = digest_json(result)
    return result


def prepare_inverse(dataset, directory, *, seconds=3500):
    if not 0 < seconds <= 3600:
        raise ValueError('bounded control preparation required')
    started = time.monotonic(); dataset, directory = Path(dataset), Path(directory)
    kernel.ws.set_threads(1)
    _, base = D.load(dataset)
    identity = {'schema': VERSION, 'dataset_id': base['id'], 'source': sha(Path(__file__)), 'kernel': kernel.provenance(), 'flint_threads': 1}
    pin = directory / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('control view identity differs')
    atomic(pin, (json.dumps(identity, indent=2) + '\n').encode())
    if (directory / 'receipt.json').exists():
        D.load(directory / 'garden'); D.load(directory / 'inverse')
        return load_json(directory / 'receipt.json')
    cases, inverse_cases, excluded, qualifications = [], [], [], []
    budget = Budget(seconds=2, catalogue='v2', max_actions=64, max_depth=8, max_candidates=4, max_subsets=4, max_terms=20000)
    with GraphArchive(base['garden_directory']) as archive:
        for row in base['cases']:
            if 'tensors' not in row:
                continue
            if time.monotonic() - started >= seconds - 3:
                return {'status': 'checkpointed', 'examined': len(cases) + len(excluded)}
            cached = directory / 'qualification' / (row['id'] + '.json')
            if cached.exists():
                proof = load_json(cached)
            else:
                graph = archive.graph(row['family']); graph['root'] = row['root']
                path_file = Path(row.get('artifact_directory', dataset)) / 'cases' / (row['id'] + '.safetensors')
                arrays = read_tensors(path_file, row['tensors']['shapes'])
                allowed = {signature(Action.from_dict(a)) for i, a in enumerate(row['actions']) if arrays['mask'][i]}
                panel_edges = [e for e in graph['edges'] if e['source'] != row['root'] or signature(e['action']) in allowed]
                path = best_path(row['root'], panel_edges, graph['costs'], 8)['path']
                reverse = path_to(path[-1]['target'], row['root'], graph['edges'], 8) if path else None
                reason = None
                if not path or reverse is None:
                    reason = 'no_verified_reverse_construction'
                elif archive.node(row['root'])[1] != archive.node(path[-1]['target'])[1]:
                    reason = 'reverse_construction_domain_differs'
                if reason:
                    proof = {'case': row['id'], 'excluded': reason}
                else:
                    forward = replay_known_path(archive, graph, path, budget)
                    back_graph = {**graph, 'root': path[-1]['target']}
                    back = replay_known_path(archive, back_graph, reverse, budget)
                    replay_guarded(forward); replay_guarded(back)
                    if not all(out['all_steps_replayed'] and out['catalogue_compatible'] for out in (forward, back)):
                        proof = {'case': row['id'], 'excluded': 'inconclusive_or_outside_catalogue'}
                    else:
                        try:
                            inverse = inverse_targets(arrays, row['actions'], graph, row['root'], path)
                        except ValueError as error:
                            proof = {'case': row['id'], 'excluded': str(error)}
                        else:
                            destination = directory / 'inverse' / 'cases' / (row['id'] + '.safetensors')
                            write_tensors(destination, inverse)
                            proof = {'case': row['id'], 'forward_edges': [e['id'] for e in path], 'reverse_edges': [e['id'] for e in reverse],
                                'exact_replayed': True, 'independent_points': 8, 'same_guarded_domain': True,
                                'tensors': {'sha256': sha(destination), 'shapes': {k: list(v.shape) for k, v in inverse.items()}}}
                atomic(cached, (json.dumps(proof, indent=2) + '\n').encode())
            if 'excluded' in proof:
                excluded.append(proof); continue
            original = {**row, 'artifact_directory': str(Path(row.get('artifact_directory', dataset)).resolve())}
            cases.append(original)
            # Common garden-derived validation targets select checkpoints for both arms.
            inverse_cases.append({**row, 'artifact_directory': str((directory / 'inverse').resolve()), 'tensors': proof['tensors']}
                                 if row['split'] == 'train' else original)
            qualifications.append(proof)
    counts = Counter(r['split'] for r in cases)
    if not counts['train'] or not counts['validation']:
        raise ValueError('reverse-control partition shortage; eligibility not weakened')
    for name, rows in [('garden', cases), ('inverse', inverse_cases)]:
        manifest = _manifest(base, rows, {**base['identity'], 'control_view': VERSION, 'control': name,
            'source_dataset_id': base['id'], 'eligible_cases': [r['id'] for r in cases],
            'validation_targets': 'common_garden', 'adapter_sha256': identity['source']})
        atomic(directory / name / 'dataset.json', (json.dumps(manifest, indent=2) + '\n').encode())
        D.load(directory / name)
    receipt = {'schema': VERSION, 'identity': identity, 'counts': dict(counts), 'qualifications': qualifications,
        'excluded': excluded, 'same_eligible_seeds': True, 'common_validation_targets': True,
        'alternative_policy': 'executed siblings retain immediate feasible endpoints; unexecuted stay masked',
        'expression_blobs_duplicated': False, 'frozen_test_opened': False, 'production_promoted': False}
    atomic(directory / 'receipt.json', (json.dumps(receipt, indent=2) + '\n').encode())
    return receipt


def prepare_architecture(dataset, directory):
    """Old ns-s and arithmetic controller see identical eligible frames and labels."""
    dataset, directory = Path(dataset), Path(directory)
    kernel.ws.set_threads(1)
    _, base = D.load(dataset)
    shape = Shape(nodes=256, actions=6, variables=8)
    identity = {'schema': VERSION + '/architecture', 'source_dataset': base['id'], 'shape': asdict(shape),
                'source_sha256': sha(Path(__file__)), 'kernel': kernel.provenance()}
    if (directory / 'receipt.json').exists():
        receipt = load_json(directory / 'receipt.json')
        if receipt['identity'] != identity:
            raise ValueError('architecture control identity differs')
        return receipt
    rows, excluded, frames = [], [], {'train': [], 'validation': []}
    with GraphArchive(base['garden_directory']) as archive:
        for row in base['cases']:
            if 'tensors' not in row:
                continue
            expr, conditions, _ = archive.node(row['root'])
            actions = [Action.from_dict(a) for a in row['actions']]
            try:
                feature = encode(expr, actions, shape=shape, budget=Budget(**base['identity']['budget']), conditions=conditions)
            except ResourceLimit as error:
                excluded.append({'case': row['id'], 'split': row['split'], 'reason': str(error)})
                continue
            path = Path(row.get('artifact_directory', dataset)) / 'cases' / (row['id'] + '.safetensors')
            labels = read_tensors(path, row['tensors']['shapes'])
            mask = labels['mask']; logits = np.where(mask > 0, labels['benefit'] / .05, -1e9)
            probability = np.exp(logits - logits.max()) * mask; probability /= max(1., probability.sum())
            feature.update(labels)
            minimum = max(1e-8, min(1., 1 - float(np.max(np.where(mask > 0, labels['benefit'], -1e9)))))
            feature.update(policy_target=probability, policy_mask=mask,
                value_target=np.array(int(np.clip(round((np.log2(minimum) + 4) * 2), 0, 16)), np.int32),
                stop_target=np.array(minimum >= 1, np.float32))
            frames[row['split']].append(feature)
            rows.append({**row, 'artifact_directory': str(Path(row.get('artifact_directory', dataset)).resolve())})
    if not all(frames.values()):
        raise ValueError('architecture control partition shortage')
    cheap = _manifest(base, rows, {**base['identity'], 'control_view': 'architecture_common_cohort', 'source_dataset': base['id'], 'shape': asdict(shape)})
    atomic(directory / 'arithmetic' / 'dataset.json', (json.dumps(cheap, indent=2) + '\n').encode())
    data = {split + '.' + k: v for split, values in frames.items() for k, v in batch(values).items()}
    tensors = directory / 'ns-s' / 'dataset.safetensors'
    write_tensors(tensors, data)
    nss = {'schema': 'neural-teacher-pilot/1', 'identity': {**identity, 'catalogue': 'v2', 'training_objective': 'matched_controller'},
        'dataset_sha256': sha(tensors), 'shapes': {k: list(v.shape) for k, v in data.items()},
        'cases': {s: [r['id'] for r in rows if r['split'] == s] for s in frames},
        'promotion_blockers': ['common bounded-feature engineering cohort; not frozen evaluation', 'no semantic auxiliary in architecture comparison']}
    nss['id'] = digest_json(nss)
    atomic(directory / 'ns-s' / 'dataset.json', (json.dumps(nss, indent=2) + '\n').encode())
    receipt = {'schema': VERSION + '/architecture', 'identity': identity, 'counts': dict(Counter(r['split'] for r in rows)),
        'case_ids': nss['cases'], 'excluded': excluded, 'expression_blobs_duplicated': False,
        'objective': 'same terminal benefit, pairwise, censored cost and stop losses; semantic weight zero',
        'original_ns_s_heads': 'global stop is broadcast across candidates; value head is unused', 'production_promoted': False}
    atomic(directory / 'receipt.json', (json.dumps(receipt, indent=2) + '\n').encode())
    return receipt
