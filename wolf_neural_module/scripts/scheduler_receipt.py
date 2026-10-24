"""Freeze checked scheduler evidence; refuse to overwrite a historical receipt."""
from collections import Counter
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path

import numpy as np

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller as P, scheduler as S, scheduler_data as D
from wolfsymb_neural.learning.checkpoint import sha, atomic
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]
LOCAL = MODULE / 'local'


def reference(path):
    return {'path': str(path.relative_to(MODULE)), 'sha256': sha(path)}


def summary(comparisons):
    return {name: {t: {k: v for k, v in value.items() if k != 'pairs'} for t, value in times.items()}
            for name, times in comparisons.items()}


def main():
    destination = MODULE / 'reports/round11_scheduler.json'
    if destination.exists():raise FileExistsError('round-eleven receipt already frozen')
    experiment = LOCAL / 'round11-joint-scheduler-v1';timed = LOCAL / 'round11-scheduler-comparison-v1'
    qualification = LOCAL / 'round11-qualification-v1'
    fit = load_json(experiment / 'models/report.json');comparison = load_json(timed / 'report.json')
    qualified = load_json(qualification / 'report.json');pin = load_json(qualification / 'identity.json')
    config = load_json(MODULE / 'configs/performance_round11.json')
    if (not qualified['passed'] or comparison['status'] != 'complete' or comparison['paths_replayed'] != 1800
            or comparison['identity']['kernel'] != kernel.provenance() or kernel.ws._core.neural.version() != '0.3.3'
            or comparison['identity']['budgets'] != config['evaluation']['budgets']
            or comparison['identity']['blocks'] != config['evaluation']['blocks']):
        raise ValueError('scheduler experiment/qualification incomplete or changed')
    for key in ('python_sources', 'test_sources'):
        for path, checksum in pin[key].items():
            if sha(MODULE / path) != checksum:raise ValueError('qualified source changed')
    for name, checksum in pin['native_source']['module_cpp'].items():
        if sha(MODULE / 'cpp' / name) != checksum:raise ValueError('qualified native source changed')
    for row in qualified['checks'].values():
        if row['returncode'] or sha(qualification / row['log']) != row['sha256']:raise ValueError('qualification log changed')
    data, labels = D.load(experiment / 'data')
    if labels['id'] != fit['dataset_id']:raise ValueError('fit label view changed')
    if fit['configuration_sha256'] != sha(MODULE / 'configs/performance_round11.json'):raise ValueError('fit configuration changed')
    archives = []
    for path in (experiment / 'data/sources').glob('*.py'):
        if sha(path) != path.stem:raise ValueError('label source archive changed')
        archives.append(reference(path))
    for name, checksum in comparison['identity']['source_sha256'].items():
        path = timed / 'sources' / (checksum + '.py')
        if sha(path) != checksum:raise ValueError('timed source archive changed')
        archives.append(reference(path))
    models = []
    for seed, run in enumerate(fit['runs']):
        directory = experiment / 'models' / f'seed-{seed}'
        parent_path = MODULE / config['policy_models'] / f'seed-{seed}' / 'best'
        _, parent = P.load(parent_path)
        p, m = S.load(directory / 'best', parent_policy=parent['id'])
        if (m['id'] != comparison['identity']['schedulers'][seed] or parent['id'] != comparison['identity']['policies'][seed]
                or run['selected_checkpoint'] != m['id'] or not run['numpy_mlx_parity']
                or run['configuration']['parent_policy'] != parent['id']):raise ValueError('timed models/parents differ')
        for checksum in (run['configuration'][k] for k in ('model_sha256', 'training_sha256', 'loader_sha256')):
            path = directory / 'sources' / (checksum + '.py')
            if sha(path) != checksum:raise ValueError('fit source archive changed')
        # Actual selected checkpoint parity, over every development action and
        # every trained horizon, independently of the randomized unit fixture.
        parity = True;maximum = 0.
        for horizon in range(1, 9):
            x = data['validation']['x'][:, horizon - 1]
            expected = S.forward(p, x)
            actual = np.array(kernel.ws._core.neural.scheduler_predict(*[p[k].ravel().tolist()
                for k in ('input.w', 'input.b', 'typed.op', 'typed.inner', 'typed.coeff')],
                x[..., :413].reshape(-1, 413).tolist(), horizon), np.float32).reshape(expected.shape)
            maximum = max(maximum, float(np.max(np.abs(expected - actual))))
            parity &= bool(np.allclose(expected, actual, atol=1e-5, rtol=1e-4))
        if not parity:raise ValueError('selected NumPy/native parity')
        models.append({'seed': seed, 'parent_policy': reference(parent_path / 'checkpoint.json'),
                       'checkpoint': reference(directory / 'best/checkpoint.json'), 'id': m['id'],
                       'parameters': run['parameters'], 'updates': run['executed_steps'], 'selected_epoch': run['selected_epoch'],
                       'initial_validation': run['initial_validation'], 'controls': run['controls'],
                       'selected_validation': run['selected_validation'], 'numpy_mlx_parity': run['numpy_mlx_parity'],
                       'numpy_native_parity': parity, 'maximum_native_absolute_difference': maximum})
    failures = Counter();unavailable = Counter();completed = Counter()
    for row in comparison['observations']:
        path = timed / row['artifact']
        if not row['path_replayed'] or sha(path) != row['sha256']:raise ValueError('timed artifact changed')
        with gzip.open(path, 'rt') as stream:saved = json.load(stream)
        if saved['observation'] != {k: v for k, v in row.items() if k not in ('artifact', 'sha256')}:
            raise ValueError('timed observation differs')
        for failure in saved['envelope']['result']['stats']['failures']:failures[failure['stage']] += 1
        unavailable[row['method']] += not row['worker_observation_available']
        completed[row['method']] += row['worker_completed']
    coverage = {}
    for split, part in data.items():
        y = part['y'][part['mask'] > 0]
        coverage[split] = {'panels': len(part['x']), 'observed_action_horizons': len(y),
                           'ancestry_groups': len({r['component'] for r in labels['cases'] if r['split'] == split}),
                           'terminal_ratio_quantiles': np.quantile(y[:, 0], [.5, .9, .99, 1]).tolist(),
                           'targets_above_runtime_ratio_guard': int((y[:, 0] > 16).sum()),
                           'multi_step_action_horizons': int((y[:, 1] * 8 > 1).sum())}
    runtime = {}
    for arm in comparison['identity']['arms']:
        runtime[arm] = {}
        for allowance in comparison['identity']['budgets']:
            observed = [r for r in comparison['observations'] if r['method'] == arm and r['seconds'] == allowance]
            complete = [r for r in observed if r['worker_completed']]
            runtime[arm][str(allowance)] = {
                'requests': len(observed), 'completed_workers': len(complete),
                'deadline_censored_workers': len(observed) - len(complete),
                'no_worker_observations': sum(not r['worker_observation_available'] for r in observed),
                'mean_request_wall_seconds': float(np.mean([r['elapsed'] for r in observed])),
                'mean_separate_prewarm_seconds': float(np.mean([r['prewarm_seconds'] for r in observed])),
                'maximum_separate_checkpoint_loading_seconds': max(r['loading_seconds'] for r in observed),
                'completed_mean_network_seconds': float(np.mean([r['network_seconds'] for r in complete])) if complete else None,
                'completed_mean_controller_calls': float(np.mean([r['controller_calls'] for r in complete])) if complete else None,
                'completed_mean_actions': float(np.mean([r['actions'] for r in complete])) if complete else None}
    report = {'schema': 'neural-round11-scheduler/1', 'created_utc': datetime.now(timezone.utc).isoformat(),
              'implementation_commits': ['05fe538', '6abb7be'], 'kernel': kernel.provenance(), 'native_version': '0.3.3',
              'configuration': reference(MODULE / 'configs/performance_round11.json'),
              'artifacts': [reference(p) for p in (experiment / 'data/dataset.json', experiment / 'models/report.json',
                            timed / 'identity.json', timed / 'report.json', qualification / 'identity.json', qualification / 'report.json')],
              'source_archives': archives, 'data': coverage, 'models': models, 'qualification': qualified,
              'comparisons': summary(comparison['comparisons']),
              'runtime_observations': runtime,
              'per_seed': {seed: summary(value) for seed, value in comparison['per_seed'].items()},
              'paths_replayed': comparison['paths_replayed'], 'reported_failure_stages': dict(failures),
              'no_worker_observations': dict(unavailable), 'completed_workers': dict(completed),
              'maximum_observed_overrun_seconds': max(r['overrun'] for r in comparison['observations']),
              'reused_development_components': comparison['reused_development_components'],
              'production_promoted': False, 'neural_advantage_established': False, 'public_default_changed': False,
              'frozen_test_access': False, 'moving_parent_qualified': False, 'new_wheels_built': False,
              'reference_decision': 'retain selected round-seven floor-cost reference; optional scoring research only',
              'limitations': ['100 repeatedly inspected development roots in seven ancestry components; no independent confirmation',
                  'horizon variants are correlated observations, not additional seed families',
                  'joint witnesses optimize the local observed-graph work objective; they need not optimize every root-normalized continuation objective',
                  'terminal-ratio tails dominate raw MSE; runtime clipping is a numerical guard, not calibrated uncertainty',
                  'policy order, abstention, eager proposal expansion and proposal-time stale priorities remain unchanged',
                  'selected-action floor cost excludes admission; all actual request overhead is charged in timed controls',
                  'native qualification uses a frozen parent and adapter, not moving HEAD or fresh wheels'],
              'receipt_source_sha256': sha(__file__)}
    save(destination, report)
    with (MODULE / 'reports/history.jsonl').open('a') as stream:
        stream.write(json.dumps({'date': report['created_utc'][:10], 'report': destination.name, 'sha256': sha(destination),
            'implementation_commits': report['implementation_commits'],
            'decision': report['reference_decision']}, separators=(',', ':')) + '\n')
    print(json.dumps({'report': reference(destination), 'comparisons': report['comparisons']}, indent=2))


if __name__ == '__main__':main()
