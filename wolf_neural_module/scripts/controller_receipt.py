"""Assemble the local controller campaign receipt, including real-panel parity."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import numpy as np
from wolfsymb_neural import kernel
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning import controller as M, controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.learning.controller_training import metrics
from wolfsymb_neural.serialization import load_json

ROOT = Path(__file__).resolve().parents[1]


def models(dataset, directory):
    import mlx.core as mx
    data, manifest = D.load(dataset)
    held = [r for r in manifest['cases'] if r['split'] == 'validation' and 'tensors' in r]
    runs = []
    for seed in (0, 1, 2):
        checkpoint = Path(directory) / f'seed-{seed}' / 'best'
        p, model = M.load(checkpoint)
        x = data['validation']['x']
        expected = M.forward(p, x)
        flat = x.reshape(-1, x.shape[-1])
        actual = np.array(kernel.ws._core.neural.controller_predict(
            model['width'], p['input.w'].ravel().tolist(), p['input.b'].tolist(),
            p.get('output.w', np.array([])).ravel().tolist(), p.get('output.b', np.array([])).tolist(), flat.tolist()),
            dtype=np.float32).reshape(expected.shape)
        mlx = np.asarray(M.forward({k: mx.array(v) for k, v in p.items()}, mx.array(x), xp=mx))
        rankings, total = 0, 0
        for i, row in enumerate(held):
            ids = [Action.from_dict(a).id for a in row['actions']]
            n = len(ids)
            for seconds in (.1, 1., 10.):
                def rank(out):
                    if out[:n, 0].max(initial=-1) <= 0:
                        return list(range(n))
                    scores = np.rint((out[:n, 0] - .01 * np.exp2(np.clip(out[:n, 1], -30, 30)) / seconds) / M.QUANTIZATION)
                    return sorted(range(n), key=lambda j: (-scores[j], ids[j]))
                rankings += rank(expected[i]) == rank(actual[i]) == rank(mlx[i])
                total += 1
        parity = bool(np.allclose(expected, actual, atol=1e-5, rtol=1e-4) and np.allclose(expected, mlx, atol=1e-5, rtol=1e-4))
        if not parity or rankings != total:
            raise ValueError('golden controller parity failed')
        validation = metrics(p, data['validation'])
        runs.append({'seed': seed, 'checkpoint_id': model['id'], 'checkpoint_sha256': sha(checkpoint / 'checkpoint.json'),
                     'parameters': sum(v.size for v in p.values()), 'validation': validation,
                     'beats_uniform_ce': validation['policy_ce'] < validation['uniform_ce'],
                     'numpy_mlx_native_parity': parity, 'golden_rankings': rankings, 'golden_panels': total})
    return {'dataset_id': manifest['id'], 'admitted_frames': dict(Counter(r['split'] for r in manifest['cases'] if 'tensors' in r)),
            'validation_components': len({r['component'] for r in held}), 'runs': runs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', type=Path, default=ROOT / 'local/controller-features-v5')
    parser.add_argument('--models', type=Path, default=ROOT / 'local/controller-final-v6/full')
    parser.add_argument('--expert-dataset', type=Path, default=ROOT / 'local/controller-expert-v7')
    parser.add_argument('--expert-models', type=Path, default=ROOT / 'local/controller-expert-models-v7')
    args = parser.parse_args()
    source = {str(p.relative_to(ROOT)): sha(p) for directory in ('cpp/neural', 'src/wolfsymb_neural/learning', 'scripts')
              for p in sorted((ROOT / directory).glob('*')) if p.suffix in ('.py', '.hpp', '.cpp')}
    logs = {}
    for name, path in {'module_on': '/tmp/wolf-controller-release-on.log', 'module_off': '/tmp/wolf-controller-release-off.log',
                       'parent_on': '/tmp/wolf-controller-parent-on-complete.log', 'parent_off': '/tmp/wolf-controller-parent-off-complete.log',
                       'asan_ubsan': '/tmp/wolf-controller-asan.log', 'tsan': '/tmp/wolf-controller-tsan.log'}.items():
        p = Path(path)
        logs[name] = {'sha256': sha(p), 'tail': p.read_text().splitlines()[-5:]}
    reports = {p.name: sha(p) for p in sorted((ROOT / 'reports').glob('controller_*.json')) if p.name != 'controller_implementation.json'}
    expert = load_json(args.expert_dataset / 'dataset.json')
    base = load_json(args.dataset / 'dataset.json')
    old = [r for r in base['cases'] if r['split'] == 'validation']
    new = [r for r in expert['cases'] if r['split'] == 'validation']
    if [(r['id'], r['tensors']) for r in old] != [(r['id'], r['tensors']) for r in new]:
        raise ValueError('expert iteration changed validation')
    report = {'schema': 'controller-implementation/1', 'parent_build_baseline': 'a7af355',
              'module_source_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
              'sources': source, 'kernel': kernel.provenance(), 'capabilities': kernel.ws._core.neural.capabilities(),
              'base': models(args.dataset, args.models), 'expert': models(args.expert_dataset, args.expert_models),
              'expert_validation_unchanged': True, 'garden_audit': load_json(args.expert_dataset / 'verification.json'),
              'verification_logs': logs, 'reports_sha256': reports,
              'native_only_linkage': subprocess.check_output(['otool', '-L', str(ROOT.parent / 'build-neural-controller-isolated/wolf_neural_module/cpp/wolfsymb_neural_tests')], text=True).splitlines(),
              'production_promoted': False, 'neural_benefit_claimed': False, 'frozen_test_expression_shards_opened': False,
              'limitations': ['engineering cohort; three held ancestry components, not the Phase C scale gate',
                  'parent ON/OFF suites have the same three failures; moving parent integration remains open',
                  'timing observations are descriptive, not real-time guarantees',
                  'raw unadmitted source records unchanged; extracted notebooks and copied book expressions excluded',
                  'geometry and recipe pilots do not establish generalization or justify production promotion']}
    atomic(ROOT / 'reports/controller_implementation.json', (json.dumps(report, indent=2) + '\n').encode())
    print(json.dumps({k: report[k] for k in ('schema', 'production_promoted', 'neural_benefit_claimed')}))


if __name__ == '__main__':
    main()
