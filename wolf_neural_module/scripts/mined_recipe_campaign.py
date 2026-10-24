"""Mine TRAIN strategies, replay examples, then run a gated matched portfolio pilot."""
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import time

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import controller as M, controller_data as D, mined_recipes as R
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.learning.search_diagnostics import GraphArchive, balanced_cases, replay_known_path, replay_guarded
from wolfsymb_neural.serialization import digest_json, load_json

ROOT = Path(__file__).resolve().parents[1]


def save(path, value):
    atomic(path, (json.dumps(value, indent=2) + '\n').encode())


def qualify(library, archive, budget):
    patterns, excluded = [], []
    for pattern in library['patterns']:
        proof = None
        for example in pattern['examples']:
            if example['split'] != 'train':
                raise ValueError('held examples cannot qualify a recipe')
            graph = archive.graph(example['family'])
            graph['root'] = example['source']
            lookup = {e['id']: e for e in graph['edges']}
            path = [lookup[k] for k in example['edges']]
            result = replay_known_path(archive, graph, path, budget)
            replay_guarded(result)
            if result['all_steps_replayed'] and result['catalogue_compatible']:
                proof = {'source': example['source'], 'edges': example['edges'],
                         'before': result['result']['complexity_before'], 'after': result['result']['complexity_after'],
                         'exact_replay': True, 'independent_points': 8, 'seconds': result['result']['stats']['elapsed_seconds']}
                break
        if proof:
            patterns.append({**pattern, 'qualification': proof})
        else:
            excluded.append(pattern['id'])
    if not patterns:
        raise ValueError('no replay-qualified mined recipes')
    result = {k: v for k, v in library.items() if k not in ('id', 'patterns')}
    result.update(patterns=patterns, qualification_excluded=excluded)
    result['id'] = digest_json(result)
    return R.validate_library(result)


def run(dataset, directory, models, output, seconds):
    started = time.monotonic()
    _, manifest = D.load(dataset)
    budget = Budget(seconds=.2, catalogue='v2', max_actions=256, max_depth=8,
                    max_candidates=8, max_subsets=8, max_states=256, max_terms=20000)
    training = balanced_cases(manifest, 'train', 16)
    held = balanced_cases(manifest, 'validation', 12)
    checkpoint = models / 'seed-0' / 'best'
    identity = {'schema': 'mined-strategy-pilot/1', 'dataset_id': manifest['id'],
        'training': [r['id'] for r in training], 'validation': [r['id'] for r in held],
        'budget': asdict(budget), 'kernel': kernel.provenance(), 'source': sha(Path(R.__file__)),
        'script': sha(Path(__file__)), 'region_checkpoint': sha(checkpoint / 'checkpoint.json')}
    directory.mkdir(parents=True, exist_ok=True)
    pin = directory / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('mined experiment identity differs; use a new output directory')
    save(pin, identity)
    library_path = directory / 'qualified_library.json'
    records, observations, fit_rows = [], [], []
    with GraphArchive(manifest['garden_directory']) as archive:
        if library_path.exists():
            library = R.validate_library(load_json(library_path))
        else:
            raw = R.mine(dataset)
            save(directory / 'raw_library.json', raw)
            if raw.get('status'):
                report = {'schema': identity['schema'], 'identity': identity, 'status': raw['status'], 'selector_trained': False}
                save(output, report)
                return report
            library = qualify(raw, archive, replace(budget, seconds=2))
            save(library_path, library)
        for row in training:
            p = directory / 'train' / (row['id'] + '.json')
            expr, conditions, before = archive.node(row['root'])
            if p.exists():
                record = load_json(p)
            else:
                if time.monotonic() - started >= seconds - 3:
                    return {'status': 'checkpointed', 'teacher_cases': len(records)}
                baseline = simplify(expr, budget=budget, backend='native')
                replay(baseline.to_dict())
                recipes = []
                for pattern in library['patterns']:
                    out = R.search(expr, library, budget=budget, names=(pattern['id'],), conditions=conditions)
                    replay_guarded(out)
                    result = out['result']
                    recipes.append({'pattern': pattern['id'], 'split': 'train',
                        'benefit': (before - result['complexity_after']) / before,
                        'after': result['complexity_after'], 'seconds': result['stats']['elapsed_seconds'],
                        'actions': result['stats']['actions_attempted'],
                        'censored': result['stats']['budget_limit'] == 'wall_time',
                        'stop_reason': result['stop_reason'], 'trace_depth': len(result['trace'])})
                record = {'case': row['id'], 'component': row['component'], 'split': 'train', 'before': before,
                    'b2_after': baseline.complexity_after, 'recipes': recipes,
                    'oracle_after': min([before, *[r['after'] for r in recipes]]),
                    'offline_oracle_seconds': sum(r['seconds'] for r in recipes)}
                save(p, record)
            records.append(record)
            fit_rows.extend({**r, 'expression_cbor': kernel.encode(expr)} for r in record['recipes'])
            print(json.dumps({'teacher_cases': len(records), 'oracle_after': record['oracle_after'], 'b2_after': record['b2_after']}), flush=True)
        headroom = sum(r['oracle_after'] < r['b2_after'] for r in records)
        selector = region_policy = None
        selector_manifest = None
        if headroom:
            selector = R.fit(library, fit_rows)
            selector_manifest = selector.save(directory / 'selector', {'experiment': digest_json(identity), 'headroom_cases': headroom})
            region_policy = M.ControllerPolicy(checkpoint)
        for index, row in enumerate(held):
            expr, conditions, before = archive.node(row['root'])
            for allowance in (.1, 1.):
                b = replace(budget, seconds=allowance)
                methods = ['b2', 'mined_deterministic']
                if selector:
                    methods += ['mined_learned']
                shift = index % len(methods)
                for method in methods[shift:] + methods[:shift]:
                    key = digest_json([row['id'], allowance, method])
                    p = directory / 'validation' / (key + '.json')
                    if p.exists():
                        observations.append(load_json(p))
                        continue
                    if time.monotonic() - started >= seconds - 3:
                        return {'status': 'checkpointed', 'evaluations': len(observations)}
                    if method == 'b2':
                        result = simplify(expr, budget=b, backend='native').to_dict()
                        replay(result)
                    else:
                        out = R.search(expr, library, budget=b, conditions=conditions,
                            selector=selector if method == 'mined_learned' else None,
                            region_policy=region_policy if method == 'mined_learned' else None)
                        replay_guarded(out)
                        result = out['result']
                    value = {'case': row['id'], 'component': row['component'], 'seconds': allowance, 'method': method,
                        'before': before, 'after': result['complexity_after'], 'stop_reason': result['stop_reason'],
                        'actions': result['stats']['actions_attempted'], 'trace_depth': len(result['trace']),
                        'elapsed_seconds': result['stats']['elapsed_seconds'], 'overrun_seconds': result['stats']['budget_overrun_seconds'],
                        'network_seconds': result['stats']['network_seconds']}
                    save(p, value)
                    observations.append(value)
    comparisons = {}
    for a, b in [('mined_deterministic', 'b2'), ('mined_learned', 'mined_deterministic')]:
        pairs = []
        for r in observations:
            if r['method'] == a:
                other = next(v for v in observations if v['method'] == b and v['case'] == r['case'] and v['seconds'] == r['seconds'])
                pairs.append(other['after'] - r['after'])
        comparisons[a + '_vs_' + b] = {'wins': sum(d > 0 for d in pairs), 'ties': sum(d == 0 for d in pairs), 'losses': sum(d < 0 for d in pairs)}
    report = {'schema': identity['schema'], 'identity': identity, 'library_id': library['id'], 'patterns': library['patterns'],
        'selector_trained': selector is not None, 'selector_checkpoint': selector_manifest,
        'train_oracle_headroom_cases': headroom, 'teacher_cases': len(records), 'teacher_records': records,
        'offline_teacher_seconds': sum(r['offline_oracle_seconds'] for r in records), 'observations': observations,
        'comparisons': comparisons, 'frozen_test_opened': False, 'production_promoted': False,
        'limitations': ['train-only strategy discovery; single-component patterns need review and broader support',
            'offline oracle tries all patterns; its compute is not deployable inference time',
            'matched recipe controls charge every primitive, enumeration, scoring and checking; ordinary kernel overruns reported',
            'selector is fitted only with positive training oracle headroom; learned region scorer reuses pinned seed 0',
            'recipe library changes the action space; gains over B2 alone are not neural benefit']}
    save(output, report)
    return {k: report[k] for k in ('schema', 'teacher_cases', 'train_oracle_headroom_cases', 'selector_trained', 'comparisons')}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset', type=Path, default=ROOT / 'local/controller-expert-v7')
    p.add_argument('--directory', type=Path, default=ROOT / 'local/mined-strategy-pilot-v1')
    p.add_argument('--models', type=Path, default=ROOT / 'local/controller-final-v6/full')
    p.add_argument('--output', type=Path, default=ROOT / 'reports/mined_strategies.json')
    p.add_argument('--seconds', type=float, default=3500)
    a = p.parse_args()
    if not 0 < a.seconds <= 3600:
        raise ValueError('one-hour job envelope')
    kernel.ws.set_threads(1)
    print(json.dumps(run(a.dataset, a.directory, a.models, a.output, a.seconds), indent=2))


if __name__ == '__main__':
    main()
