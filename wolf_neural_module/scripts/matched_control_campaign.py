"""Old ns-s versus arithmetic control on common inputs, panels, labels and loss."""
from collections import Counter
import argparse
import json
from pathlib import Path
import time
import numpy as np

from wolfsymb_neural.learning import controller as C, model as N, controller_data as D
from wolfsymb_neural.learning import training as NT, controller_training as CT
from wolfsymb_neural.learning import checkpoint as K
from wolfsymb_neural.learning.features import trim_batch
from wolfsymb_neural.learning.teacher import load_dataset
from wolfsymb_neural.serialization import load_json

ROOT = Path(__file__).resolve().parents[1]


def interval(rows, key):
    groups = sorted({r['component'] for r in rows})
    values = np.array([np.mean([r[key] for r in rows if r['component'] == g]) for g in groups])
    if not len(values):
        return None
    samples = np.random.default_rng(0).choice(values, (4000, len(values)), replace=True).mean(axis=1)
    return {'mean': float(values.mean()), 'interval': np.quantile(samples, [.025, .975]).tolist(), 'components': len(groups)}


def run(directory, models, inverse, output, seconds):
    started = time.monotonic()
    receipt = load_json(directory / 'receipt.json')
    cheap, description = D.load(directory / 'arithmetic')
    old, old_description = load_dataset(directory / 'ns-s')
    held = [r for r in description['cases'] if r['split'] == 'validation' and 'tensors' in r]
    if old_description['cases']['validation'] != [r['id'] for r in held]:
        raise ValueError('architecture control candidate correspondence differs')
    identity = {'schema': 'matched-architecture-pilot/1', 'data_receipt': K.sha(directory / 'receipt.json'),
        'controller_dataset': description['id'], 'ns_s_dataset': old_description['id'],
        'epochs': 3, 'batch_size': 8, 'seeds': [0, 1, 2], 'sampler': 'uniform',
        'objective': 'terminal benefit + informative pairwise + censored time + stop; no semantic auxiliary',
        'source': {name: K.sha(Path(module.__file__)) for name, module in [('controller', C), ('controller_trainer', CT), ('ns_s', N), ('ns_s_trainer', NT)]},
        'script': K.sha(Path(__file__))}
    pin = models / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('control training source/configuration changed')
    K.atomic(pin, (json.dumps(identity, indent=2) + '\n').encode())
    import mlx.core as mx
    runs, paired = [], []
    for seed in (0, 1, 2):
        remaining = seconds - (time.monotonic() - started)
        if remaining < 15:
            return {'status': 'checkpointed', 'completed_seeds': len(runs)}
        cheap_path = models / 'architecture/arithmetic' / f'seed-{seed}'
        old_path = models / 'architecture/ns-s' / f'seed-{seed}'
        cr = CT.train(directory / 'arithmetic', cheap_path, seed=seed, epochs=3, batch_size=8,
            seconds=min(remaining, 900), semantic_weight=0, sampler='uniform')
        if cr.get('status'):
            return cr
        remaining = seconds - (time.monotonic() - started)
        nr = NT.train(directory / 'ns-s', old_path, seed=seed, epochs=3, batch_size=8,
            seconds=min(remaining, 900), objective='matched_controller')
        if nr.get('status'):
            return nr
        cp, cm = C.load(cheap_path / 'best')
        np_, nm, _ = K.load(old_path / 'best')
        cheap_out = C.forward(cp, cheap['validation']['x'])
        policy = []
        for offset in range(0, len(held), 8):
            raw = trim_batch({k: v[offset:offset + 8] for k, v in old['validation'].items()})
            out = N.forward({k: mx.array(v) for k, v in np_.items()}, {k: mx.array(v) for k, v in raw.items()}, xp=mx,
                max_depth=int(raw['level'].max()))
            policy.extend(np.asarray(out['policy']))
        old_policy = np.asarray(policy)
        for i, row in enumerate(held):
            mask = cheap['validation']['mask'][i] > 0
            if not mask.any():
                continue
            benefit = cheap['validation']['benefit'][i]
            best = benefit[mask].max()
            a = int(np.where(mask, cheap_out[i, :, 0], -1e9).argmax())
            b = int(np.where(mask, old_policy[i], -1e9).argmax())
            paired.append({'seed': seed, 'case': row['id'], 'component': row['component'],
                'arithmetic_regret': float(best - benefit[a]), 'ns_s_regret': float(best - benefit[b]),
                'arithmetic_advantage': float(benefit[a] - benefit[b])})
        runs.append({'seed': seed, 'arithmetic': {'parameters': cr['parameters'], 'history': cr['history'],
            'validation': CT.metrics(cp, cheap['validation']), 'seconds': cr['seconds'], 'peak_allocator_bytes': cr['peak_memory_bytes'],
            'checkpoint': cm['id'], 'numpy_mlx_parity': cr['numpy_mlx_parity']},
            'ns_s': {'parameters': nr['parameters'], 'history': nr['history'],
                'validation': NT.metrics({k: mx.array(v) for k, v in np_.items()}, old['validation'], mx, matched=True),
                'seconds': nr['job_seconds'], 'peak_allocator_bytes': nr['peak_memory_bytes'], 'checkpoint': nm['id'],
                'numpy_mlx_parity': nr['numpy_mlx_parity']},
            'arithmetic_best_checkpoint_updates': cm['training']['step'], 'ns_s_best_checkpoint_updates': nm['training']['step'],
            'arithmetic_updates': C.load(cheap_path)[1]['training']['step'], 'ns_s_updates': K.load(old_path)[1]['training']['step']})
        if runs[-1]['arithmetic_updates'] != runs[-1]['ns_s_updates']:
            raise ValueError('matched control update counts differ')
    # Reverse eligibility is audited separately. No validation shortage is patched
    # with training examples or a weaker reverse-construction criterion.
    source = load_json(ROOT / 'local/controller-features-v5/dataset.json')
    roles = {r['id']: r['split'] for r in source['cases']}
    eligibility = [load_json(p) for p in sorted((inverse / 'qualification').glob('*.json'))]
    counts = Counter((roles[r['case']], 'eligible' if 'excluded' not in r else r['excluded']) for r in eligibility)
    inverse_status = {'status': 'not_run_eligibility_gate', 'eligible': {split: counts[(split, 'eligible')] for split in ('train', 'validation')},
        'reasons': [{'split': split, 'reason': reason, 'count': n} for (split, reason), n in sorted(counts.items())],
        'policy': 'same eligible guarded seeds in both arms; no reverse-path or partition requirement weakened',
        'comparative_training_run': False}
    report = {'schema': identity['schema'], 'identity': identity, 'cohort': receipt, 'runs': runs, 'paired': paired,
        'arithmetic_advantage': interval(paired, 'arithmetic_advantage'), 'inverse_scramble': inverse_status,
        'frozen_test_opened': False, 'production_promoted': False, 'neural_benefit_claimed': False,
        'limitations': ['three-epoch engineering control, not new full-budget model selection or a frozen search comparison',
            'same inputs, actions, targets, loss, shuffled batches and update counts; architecture and original head geometry differ',
            'old ns-s global stop is broadcast to actions and its categorical value head is unused',
            'three source frames exceed the common old-encoder bounds and are excluded from both arms',
            'allocator peaks are cumulative process device allocations, not isolated per-model total RSS',
            'inverse-scramble comparison remains open until validation reverse constructions exist']}
    K.atomic(output, (json.dumps(report, indent=2) + '\n').encode())
    return {k: report[k] for k in ('schema', 'arithmetic_advantage', 'inverse_scramble', 'production_promoted')}


def summarize_existing(output, models):
    report=load_json(output)
    for row in report['runs']:
        cp=models/'architecture/arithmetic'/f'seed-{row["seed"]}'
        np_=models/'architecture/ns-s'/f'seed-{row["seed"]}'
        cm=C.load(cp/'best')[1];nm=K.load(np_/'best')[1]
        if cm['id']!=row['arithmetic']['checkpoint'] or nm['id']!=row['ns_s']['checkpoint']:
            raise ValueError('selected checkpoint identity differs')
        row['arithmetic_best_checkpoint_updates']=cm['training']['step']
        row['ns_s_best_checkpoint_updates']=nm['training']['step']
        row['arithmetic_updates']=C.load(cp)[1]['training']['step']
        row['ns_s_updates']=K.load(np_)[1]['training']['step']
        if row['arithmetic_updates']!=row['ns_s_updates']:
            raise ValueError('actual training budgets differ')
    report['summary_source_sha256']=K.sha(Path(__file__))
    report['update_accounting']='final optimizer updates, separately from validation-selected checkpoint updates'
    K.atomic(output,(json.dumps(report,indent=2)+'\n').encode())
    return {'actual_update_counts':[(r['arithmetic_updates'],r['ns_s_updates']) for r in report['runs']]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory', type=Path, default=ROOT / 'local/matched-architecture-v1')
    p.add_argument('--models', type=Path, default=ROOT / 'local/matched-controls-models-v1')
    p.add_argument('--inverse', type=Path, default=ROOT / 'local/matched-inverse-v2')
    p.add_argument('--output', type=Path, default=ROOT / 'reports/matched_controls.json')
    p.add_argument('--seconds', type=float, default=3500)
    p.add_argument('--summarize-existing',action='store_true')
    a = p.parse_args()
    if not 0 < a.seconds <= 3600:
        raise ValueError('one-hour job required')
    print(json.dumps(summarize_existing(a.output,a.models) if a.summarize_existing else run(a.directory, a.models, a.inverse, a.output, a.seconds), indent=2))


if __name__ == '__main__':
    main()
