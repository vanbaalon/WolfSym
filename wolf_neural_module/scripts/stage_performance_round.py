"""Pin the next performance experiment without training or executing queued jobs."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path

MODULE = Path(__file__).resolve().parents[1]
PROJECT = MODULE.parent


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def pinned(reference):
    path = MODULE / reference['path']
    if sha(path) != reference['sha256']:
        raise ValueError(f"evidence changed: {reference['path']}")
    return json.loads(path.read_text())


def stage():
    config_path = MODULE / 'configs/performance_round5.json'
    config = json.loads(config_path.read_text())
    receipt = pinned(config['baseline_receipt'])
    dataset = pinned(config['dataset'])
    comparison = pinned(receipt['comparison']['source'])
    if comparison['identity'].get('resident_protocol') != config['evaluation']['resident_protocol']:
        raise ValueError('qualified resident protocol required')
    if not all(row['resident_worker'] for row in comparison['observations']):
        raise ValueError('mixed cold/resident observations')
    if not all(comparison['numpy_native_parity']):
        raise ValueError('native inference parity required')
    if any(row['verification_failures'] for row in comparison['observations']):
        raise ValueError('unresolved verification failure')
    if {row['split'] for row in dataset['cases']} != {'train', 'validation'}:
        raise ValueError('only existing TRAIN/development-validation panels are eligible')
    runtime = config['runtime']
    interpreter = PROJECT / runtime['python']
    package = PROJECT / runtime['package']
    binaries = list((package / 'wolfsymb').glob('_core*.so'))
    if not interpreter.is_file() or len(binaries) != 1 or sha(binaries[0]) != runtime['binary_sha256']:
        raise ValueError('qualified interpreter/package unavailable or changed')
    for run in receipt['training']:
        pinned(run['checkpoint'])
    by_budget = {}
    for seconds in (config['evaluation']['primary_seconds'], config['evaluation']['secondary_seconds']):
        rows = [row for row in comparison['pairs'] if row['seconds'] == seconds]
        counts = Counter('wins' if row['delta'] > 0 else 'losses' if row['delta'] < 0 else 'ties' for row in rows)
        by_budget[str(seconds)] = {name: counts[name] for name in ('wins', 'ties', 'losses')}
    old_analysis = pinned(receipt['loss_analysis'])
    dependencies = PROJECT / runtime['dependencies']
    if not dependencies.is_dir():
        raise ValueError('qualified dependency shim unavailable')
    environment = {'PYTHONPATH': os.pathsep.join(map(str, (package, MODULE / 'src', dependencies)))}
    return {
        'schema': 'neural-performance-staging/1',
        'config_sha256': sha(config_path), 'script_sha256': sha(__file__),
        'baseline_receipt': config['baseline_receipt'], 'dataset': config['dataset'],
        'dataset_id': dataset['id'],
        'panels': dict(Counter(row['split'] for row in dataset['cases'] if 'tensors' in row)),
        'baseline_by_budget': by_budget,
        'prior_loss_analysis_is_current': old_analysis['comparison_sha256'] == receipt['comparison']['source']['sha256'],
        'losses_requiring_attribution': sum(row['delta'] < 0 for row in comparison['pairs']),
        'interpretation': 'metadata preflight only; individual failures have not been causally attributed',
        'working_directory': str(PROJECT), 'environment': environment,
        'qualified_binary_sha256': sha(binaries[0]),
        'queued_diagnostics': [{
            'stage': 'P0', 'timeout_seconds': config['resources']['job_seconds'],
            'argv': [str(interpreter), 'wolf_neural_module/scripts/performance_campaign.py',
                     'inventory', '--seconds', str(config['resources']['job_seconds'])],
            'limitation': 'recorded limits and selected paths are symptoms; controlled reruns are required for causal attribution'
        }],
        'stages': config['stages'], 'jobs_executed': False,
        'frozen_expression_shards_opened': False, 'production_promoted': False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=MODULE / 'local/round5-performance-v1/staging.json')
    args = parser.parse_args()
    result = stage()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix('.tmp')
    temporary.write_text(json.dumps(result, indent=2) + '\n')
    temporary.replace(args.output)
    print(json.dumps({'output': str(args.output), 'panels': result['panels'],
                      'baseline_by_budget': result['baseline_by_budget'],
                      'prior_loss_analysis_is_current': result['prior_loss_analysis_is_current'],
                      'jobs_executed': False}, indent=2))


if __name__ == '__main__':
    main()
