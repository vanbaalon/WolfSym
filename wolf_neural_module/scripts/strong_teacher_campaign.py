"""Discover and qualify stronger paths on reserved training seeds only."""
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import time

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.errors import ResourceLimit
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.learning.inference import NeuralPolicy
from wolfsymb_neural.learning.strong_teacher import VERSION, discover, select_train
from wolfsymb_neural.serialization import digest_json, load_json

ROOT = Path(__file__).resolve().parents[1]
LOCAL = ROOT / 'local'


def save(path, value):
    atomic(path, (json.dumps(value, indent=2) + '\n').encode())


def publish(report, directory, output):
    """Keep expression-bearing observations local; publish small hashed receipts."""
    full = directory / 'report.json'
    if not full.exists():
        save(full, report)
    compact = {k: v for k, v in report.items() if k != 'observations'}
    compact['local_full_report'] = {'path': str(full.resolve()), 'sha256': sha(full)}
    compact['observations'] = []
    stats_keys = ('elapsed_seconds', 'budget_overrun_seconds', 'actions_attempted', 'states_expanded',
                  'max_depth_reached', 'max_depth_expanded', 'network_seconds', 'checker_seconds', 'budget_limit')
    for observation in report['observations']:
        row = {k: v for k, v in observation.items() if k not in ('trace', 'qualification', 'stats', 'discovery_budget')}
        row['stats'] = {k: v for k, v in observation.get('stats', {}).items() if k in stats_keys}
        artifact = directory / 'cases' / observation['case'] / (observation['method'] + '.json')
        row['artifact'] = {'path': str(artifact.resolve()), 'sha256': sha(artifact)}
        row['qualification'] = {allowance: {**{k: v for k, v in q.items() if k not in ('result', 'initial_conditions')},
            'after': q['result']['complexity_after'], 'stats': {k: v for k, v in q['result']['stats'].items() if k in stats_keys}}
            for allowance, q in observation.get('qualification', {}).items()}
        compact['observations'].append(row)
    save(output, compact)


def run(args):
    started = time.monotonic()
    kernel.ws.set_threads(1)
    rows = list(D.existing_trajectory_seeds(LOCAL / 'search-seeds-500-v1',
        LOCAL / 'search-seed-teacher-current-v2', LOCAL / 'search-seed-current-teachers-v1', maximum=args.sources))
    # Include held engineering keys in reservation checks without mining their outcomes.
    original_held = list(D.existing_trajectory_seeds(LOCAL / 'search-seeds-500-v1',
        LOCAL / 'search-seed-teacher-current-v2', LOCAL / 'search-seed-current-teachers-v1', split='validation', maximum=12))
    held = list(D.rows_from_view(LOCAL / 'controller-features-v5', split='validation', fallback_rows=original_held))
    eligible, reservations = D.reserve([*rows, *held], corpora=[LOCAL / 'benchmark-candidate-v3', LOCAL / 'benchmark-coverage-v2-r2'])
    cases = select_train([r for r in eligible if r['split'] == 'train'], args.cases, args.minimum_leaves)
    budget = Budget(seconds=args.teacher_seconds, catalogue='v2', max_actions=8192, max_states=512,
                    max_depth=16, max_candidates=4, max_subsets=4, max_terms=20000)
    student = replace(budget, seconds=1., max_actions=512, max_states=64, max_depth=12)
    policy = NeuralPolicy(args.model)
    identity = {'schema': VERSION, 'kernel': kernel.provenance(), 'inputs': digest_json(cases),
        'cases': [r['id'] for r in cases], 'teacher_budget': asdict(budget), 'student_budget': asdict(student),
        'model_id': policy.manifest['id'], 'methods': ['b2', 'b3', 'ns-s'],
        'selection': 'reserved train only; ancestry round robin, larger inputs first; outcome independent',
        'sources': {p.name: sha(p) for p in (Path(__file__), Path(D.__file__),
            Path(D.__file__).with_name('strong_teacher.py'), Path(D.__file__).with_name('search_diagnostics.py'))}}
    args.directory.mkdir(parents=True, exist_ok=True)
    pin = args.directory / 'identity.json'
    if pin.exists() and load_json(pin) != identity:
        raise ValueError('teacher resume identity changed; use a fresh directory')
    save(pin, identity)
    save(args.directory / 'reservations.json', reservations)
    observations = []
    for index, row in enumerate(cases):
        for method in ('b2', 'b3', 'ns-s'):
            p = args.directory / 'cases' / row['id'] / (method + '.json')
            if p.exists():
                observations.append(load_json(p))
                continue
            if time.monotonic() - started > args.seconds - max(15., args.teacher_seconds * 2):
                return {'status': 'checkpointed', 'observations': len(observations)}
            try:
                path, result, observation = discover(row, budget, method=method, policy=policy)
                # The student catalogue, limits and complete checking are charged.
                observation['qualification'] = {str(seconds): path.qualify(replace(student, seconds=seconds))
                    for seconds in (.1, 1.)}
                observation['status'] = 'checked'
            except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded, *kernel.operation_error_types()) as error:
                observation = {'method': method, 'status': 'unresolved', 'reason': str(error)}
            # Verification disagreements deliberately abort; they are never exclusions.
            observation.update(case=row['id'], component=row['component'], split='train',
                               before=kernel.ws.leaf_count(kernel.decode(row['expression_cbor'])))
            save(p, observation)
            observations.append(observation)
            print(json.dumps({'completed': len(observations), 'case': index + 1, 'method': method,
                'status': observation['status'], 'before': observation['before'], 'after': observation.get('after')}), flush=True)
        for allowance in (.1, 1.):
            p = args.directory / 'cases' / row['id'] / f'baseline-{allowance}.json'
            if not p.exists():
                _, _, baseline = discover(row, replace(student, seconds=allowance), method='b2')
                save(p, baseline)
    paired = []
    for row in cases:
        for allowance in (.1, 1.):
            baseline = load_json(args.directory / 'cases' / row['id'] / f'baseline-{allowance}.json')
            candidates = []
            for observation in observations:
                if observation['case'] != row['id'] or observation['status'] != 'checked':
                    continue
                q = observation['qualification'][str(allowance)]
                if q['catalogue_compatible'] and q['all_steps_replayed'] and q['result']['stats']['elapsed_seconds'] <= allowance:
                    candidates.append((q['result']['complexity_after'], observation['method']))
            cost, method = min(candidates, default=(baseline['before'], 'identity'))
            paired.append({'case': row['id'], 'component': row['component'], 'seconds': allowance,
                'before': baseline['before'], 'baseline': baseline['after'], 'offline_replay': cost,
                'teacher': method, 'headroom': cost < baseline['after']})
    report = {'schema': VERSION, 'identity': identity, 'case_count': len(cases), 'observations': observations,
        'paired': paired, 'headroom_at_point_one': sum(r['headroom'] for r in paired if r['seconds'] == .1),
        'headroom_at_one': sum(r['headroom'] for r in paired if r['seconds'] == 1.),
        'unresolved': sum(r['status'] != 'checked' for r in observations),
        'validation_outcomes_used': False, 'frozen_test_expressions_opened': False,
        'production_promoted': False, 'neural_benefit_claimed': False,
        'limitations': ['offline search and path selection excluded from qualification replay; no deployable speed claim',
            'bounded teachers find best-known endpoints, never globally shortest paths or proven optima',
            'wall-limited teacher observations are timing dependent; incomplete alternatives are not negative labels',
            'selected train seeds are correlated within construction ancestry; no generalization claim']}
    save(args.directory / 'report.json', report)
    publish(report, args.directory, args.output)
    return {k: report[k] for k in ('case_count', 'headroom_at_point_one', 'headroom_at_one', 'unresolved')}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory', type=Path, default=LOCAL / 'strong-teacher-v1')
    p.add_argument('--output', type=Path, default=ROOT / 'reports/strong_teacher.json')
    p.add_argument('--model', type=Path, default=LOCAL / 'matched-controls-models-v1/architecture/ns-s/seed-0/best')
    p.add_argument('--sources', type=int, default=144)
    p.add_argument('--cases', type=int, default=24)
    p.add_argument('--minimum-leaves', type=int, default=100)
    p.add_argument('--teacher-seconds', type=float, default=2.)
    p.add_argument('--seconds', type=float, default=3500.)
    p.add_argument('--summarize-existing', action='store_true')
    a = p.parse_args()
    if not 0 < a.seconds <= 3600 or not 0 < a.teacher_seconds <= 60:
        raise ValueError('one-hour resumable job and bounded individual teachers required')
    if a.summarize_existing:
        publish(load_json(a.directory / 'report.json'), a.directory, a.output)
        print(json.dumps({'status': 'summarized', 'output': str(a.output)}))
    else:
        print(json.dumps(run(a), indent=2))
