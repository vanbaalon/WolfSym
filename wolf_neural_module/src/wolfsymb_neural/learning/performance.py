"""Qualified loss inventories and TRAIN-only cheap scheduling controls."""
from collections import Counter, defaultdict
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..check import replay
from ..contracts import OPERATIONS_V3
from ..serialization import digest_json, load_json
from . import controller as M
from .checkpoint import atomic, read_tensors, sha


def save(path, value):
    atomic(path, (json.dumps(value, indent=2) + '\n').encode())


def inventory(comparison, directory, *, seconds=3500):
    """Replay selected loss paths; constraints are symptoms, never causal labels."""
    if not 0 < seconds <= 3600:
        raise ValueError('inventory job bound')
    started = time.monotonic()
    comparison, directory = Path(comparison), Path(directory)
    module = Path(__file__).resolve().parents[3]
    report = load_json(comparison)
    if report['identity'].get('resident_protocol') != 'prewarm-each-request/2':
        raise ValueError('qualified resident comparison required')
    if report['kernel'] != kernel.provenance():
        raise ValueError('replay kernel differs')
    identity = {'comparison_sha256': sha(comparison), 'kernel': kernel.provenance(),
                'source_sha256': sha(__file__), 'schema': 'qualified-loss-inventory/1'}
    pin = directory / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('inventory identity changed')
    save(pin, identity)
    by = {(o['seed'], o['case'], o['seconds'], o['method']): o for o in report['observations']}
    losses = [p for p in report['pairs'] if p['delta'] < 0]
    records = []
    for pair in losses:
        if time.monotonic() - started >= seconds:
            return {'status': 'checkpointed', 'completed': len(records), 'total': len(losses)}
        key = digest_json([pair['seed'], pair['case'], pair['seconds']])
        path = directory / 'cases' / (key + '.json')
        record = {'pair': pair, 'methods': {}}
        for method in ('b2', 'neural'):
            observation = by[(pair['seed'], pair['case'], pair['seconds'], method)]
            artifact = (module / observation['path_artifact']).resolve()
            if not artifact.is_relative_to((module / 'local').resolve()) or sha(artifact) != observation['path_sha256']:
                raise ValueError('loss path artifact changed')
            saved = load_json(artifact)
            if saved['observation'] != {k: v for k, v in observation.items() if k not in ('path_artifact', 'path_sha256')}:
                raise ValueError('loss observation differs from artifact')
            document = saved['document']
            with kernel.ws.time_limit(max(.001, seconds - (time.monotonic() - started))):
                if replay(document) != kernel.decode(document['output_cbor']):
                    raise ValueError('loss replay endpoint differs')
            if (document['complexity_before'], document['complexity_after']) != (observation['before'], observation['after']):
                raise ValueError('loss cost differs')
            record['methods'][method] = {
                'path_sha256': observation['path_sha256'], 'replay_passed': True,
                'source_digest': document['source_digest'], 'before': observation['before'],
                'after': observation['after'], 'trace_operations': [s['action']['operation'] for s in document['trace']],
                'stop_reason': document['stop_reason'], 'stats': document['stats'],
                'worker_completed': observation['worker_completed'],
                'telemetry_complete': observation['worker_completed'] is True,
                'elapsed': observation['elapsed'], 'overrun': observation['overrun'],
                'verification_failures': observation['verification_failures'],
            }
        if record['methods']['b2']['source_digest'] != record['methods']['neural']['source_digest']:
            raise ValueError('paired sources differ')
        record['causal_status'] = 'unresolved; recorded limits and selected paths only'
        if path.exists() and load_json(path) != record:
            raise ValueError('resumed inventory differs')
        save(path, record)
        records.append(record)
    summaries = {}
    for budget in sorted({p['seconds'] for p in losses}):
        rows = [r for r in records if r['pair']['seconds'] == budget]
        methods = {}
        for method in ('b2', 'neural'):
            values = [r['methods'][method] for r in rows]
            complete = [v for v in values if v['telemetry_complete']]
            methods[method] = {
                'limits': dict(Counter(v['stats'].get('budget_limit') or 'none' for v in values)),
                'complete_telemetry_runs': len(complete), 'partial_telemetry_runs': len(values) - len(complete),
                'selected_operations': dict(Counter(op for v in values for op in v['trace_operations'])),
                'totals_complete_runs': {key: sum(v['stats'][key] for v in complete) for key in
                    ('actions_attempted', 'identity_results', 'distinct_children', 'duplicate_states',
                     'pending_queued', 'pending_peak', 'controller_calls', 'controller_abstentions',
                     'kernel_seconds', 'checker_seconds', 'orchestration_seconds', 'network_seconds')},
            }
        summaries[str(budget)] = {
            'losses': len(rows), 'unique_inputs': len({r['pair']['case'] for r in rows}),
            'ancestry_components': dict(Counter(r['pair']['component'] for r in rows)),
            'normalized_loss_median_max': [float(np.median([-r['pair']['delta'] for r in rows])),
                                         max(-r['pair']['delta'] for r in rows)],
            'methods': methods,
        }
    result = {'schema': identity['schema'], 'identity': identity, 'status': 'complete',
              'pairs': len(records), 'unique_inputs': len({r['pair']['case'] for r in records}),
              'paths_replayed': 2 * len(records), 'by_budget': summaries,
              'causal_attribution_complete': False, 'validation_used_for_training': False,
              'frozen_test_opened': False, 'production_promoted': False,
              'limitations': ['selected paths and termination constraints do not identify causal scheduling defects',
                              'per-operation timings and unselected frontier trajectories are not in these artifacts']}
    save(directory / 'report.json', result)
    return result


def operation_prior(panels):
    """Equal weight per ancestry, then panel, for each observed operation.

    Input panels are TRAIN-only. Unexecuted benefit labels and censored costs
    are excluded independently; neither becomes a negative observation.
    """
    values, times = defaultdict(lambda: defaultdict(list)), defaultdict(lambda: defaultdict(list))
    counts, timing_counts = Counter(), Counter()
    for component, arrays in panels:
        tags = arrays['x'][:, [*range(384, 394), 412]]
        if not np.all((tags == 0) | (tags == 1)) or not np.all(tags.sum(axis=1)[arrays['mask'] > 0] == 1):
            raise ValueError('operation tags are not one-hot')
        for index, op in enumerate(OPERATIONS_V3):
            known = (tags[:, index] > 0) & (arrays['mask'] > 0)
            timed = (tags[:, index] > 0) & (arrays['cost_mask'] > 0) & (arrays['censored'] == 0)
            if known.any():
                values[op][component].append(float(np.mean(arrays['ns2_benefit'][known])))
                counts[op] += int(known.sum())
            if timed.any():
                times[op][component].append(float(np.mean(arrays['log_seconds'][timed])))
                timing_counts[op] += int(timed.sum())
    if not values or not times:
        raise ValueError('observed TRAIN benefit and uncensored timing required')
    mean = lambda groups: float(np.mean([np.mean(v) for v in groups.values()]))
    fallback = float(np.mean([mean(group) for group in times.values()]))
    p = M.initialize(width=0, conditional=False, catalogue='v3')
    for value in p.values():
        value.fill(0)
    rows = {}
    for index, op in enumerate(OPERATIONS_V3):
        feature = 412 if index == 10 else 384 + index
        benefit = mean(values[op]) if values[op] else 0.
        log_seconds = mean(times[op]) if times[op] else fallback
        p['input.w'][feature, :2] = (benefit, log_seconds)
        rows[op] = {'benefit': benefit, 'log_seconds': log_seconds,
                    'known_actions': counts[op], 'uncensored_timings': timing_counts[op],
                    'benefit_ancestries': len(values[op])}
    return p, {'operations': rows, 'constant_log_seconds': fallback,
               'estimator': 'mean ancestry means of within-panel operation means/1',
               'unobserved_benefits': 'zero; not evidence of impossibility'}


def fit_prior(dataset, directory):
    from .controller_data import _manifest
    dataset, directory = Path(dataset), Path(directory)
    manifest = _manifest(dataset / 'dataset.json')
    body = dict(manifest)
    if body.pop('id') != digest_json(body) or manifest['identity']['budget']['catalogue'] != 'v3':
        raise ValueError('v3 dataset identity differs')
    if (directory / 'report.json').exists():
        prior = load_json(directory / 'report.json')
        if prior['dataset_id'] != manifest['id']:
            raise ValueError('existing prior uses different data; choose a new directory')
        for seed, expected in enumerate(prior['checkpoint_ids']):
            _, checkpoint = M.load(directory / f'seed-{seed}' / 'best')
            if checkpoint['id'] != expected or sha(directory / 'performance-source.py') != checkpoint['training']['source_sha256']:
                raise ValueError('frozen prior checkpoint/source changed')
        return prior
    rows = [r for r in manifest['cases'] if r['split'] == 'train' and 'tensors' in r]
    fingerprints = {}
    def panels():
        for row in rows:
            path = Path(row.get('artifact_directory', dataset)) / 'cases' / (row['id'] + '.safetensors')
            if sha(path) != row['tensors']['sha256']:
                raise ValueError('TRAIN tensor checksum differs')
            fingerprints[row['id']] = row['tensors']['sha256']
            yield row['component'], read_tensors(path, row['tensors']['shapes'])
    parameters, stats = operation_prior(panels())
    training = {'configuration': {'operation_only_prior': True, 'fitting_split': 'train',
                                  'dataset_id': manifest['id'], 'stochastic_training': False},
                'train_tensors_sha256': digest_json(fingerprints), 'source_sha256': sha(__file__), **stats}
    ids = []
    atomic(directory / 'performance-source.py', Path(__file__).read_bytes())
    for seed in (0, 1, 2):
        ids.append(M.save(directory / f'seed-{seed}' / 'best', parameters, width=0, training=training)['id'])
    result = {'schema': 'operation-prior/1', 'dataset_id': manifest['id'], 'train_panels': len(rows),
              'train_ancestries': len({r['component'] for r in rows}), 'checkpoint_ids': ids,
              'repeat_slots_are_identical': True, 'validation_tensors_read': False,
              'frozen_test_opened': False, 'production_promoted': False, **stats}
    save(directory / 'report.json', result)
    return result


def constant_cost(parameters, width, log_seconds):
    """Change only the predicted cost; preserve benefit and stop exactly."""
    if not np.isfinite(log_seconds) or not -30 <= log_seconds <= 30:
        raise ValueError('constant cost outside native range')
    p = {key: value.copy() for key, value in parameters.items()}
    if width:
        p['output.w'][:, 1] = 0
        p['output.b'][1] = log_seconds
    else:
        p['input.w'][:, 1] = 0
        p['input.b'][1] = log_seconds
    return p


def cost_controls(source, prior, directory):
    """Use a TRAIN-only timing estimate for matched frozen-weight controls."""
    source, prior, directory = Path(source), Path(prior), Path(directory)
    summary = load_json(prior / 'report.json')
    if (directory / 'report.json').exists():
        existing = load_json(directory / 'report.json')
        if existing['timing_source_sha256'] != sha(prior / 'report.json'):
            raise ValueError('frozen timing source changed; choose a new directory')
        for variant, rows in existing['variants'].items():
            for row in rows:
                _, checkpoint = M.load(directory / variant / f'seed-{row["seed"]}' / 'best')
                parent = source / f'seed-{row["seed"]}/best/checkpoint.json'
                if (checkpoint['id'] != row['checkpoint_id'] or
                        checkpoint['training']['parent_checkpoint_sha256'] != sha(parent) or
                        checkpoint['training']['source_sha256'] != sha(directory / 'performance-source.py')):
                    raise ValueError('frozen cost checkpoint/parent/source changed')
        return existing
    log_seconds = float(np.clip(summary['constant_log_seconds'], -30, 30))
    result = {'schema': 'frozen-cost-controls/1', 'timing_source_sha256': sha(prior / 'report.json'),
              'timing_fitting_split': 'train', 'variants': {}, 'production_promoted': False}
    for name, value in (('constant-cost', log_seconds), ('floor-cost', -30.)):
        rows = []
        for seed in (0, 1, 2):
            p, parent = M.load(source / f'seed-{seed}' / 'best')
            frozen = constant_cost(p, parent['width'], value)
            training = {'configuration': {'frozen_weight_control': name, 'fitting_split': 'train'},
                        'parent_checkpoint_id': parent['id'], 'parent_checkpoint_sha256': sha(source / f'seed-{seed}/best/checkpoint.json'),
                        'timing_source_sha256': result['timing_source_sha256'], 'constant_log_seconds': value,
                        'source_sha256': sha(__file__)}
            target = directory / name / f'seed-{seed}' / 'best'
            checkpoint = M.save(target, frozen, width=parent['width'], training=training)
            x = np.random.default_rng(seed).normal(size=(32, parent['dimension'])).astype(np.float32)
            np.testing.assert_array_equal(M.forward(p, x)[:, [0, 2]], M.forward(frozen, x)[:, [0, 2]])
            np.testing.assert_allclose(M.forward(frozen, x)[:, 1], value, atol=1e-6)
            rows.append({'seed': seed, 'checkpoint_id': checkpoint['id'], 'benefit_and_stop_unchanged': True})
        result['variants'][name] = rows
    atomic(directory / 'performance-source.py', Path(__file__).read_bytes())
    save(directory / 'report.json', result)
    return result
