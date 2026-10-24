"""Equal-time scoring controls with the same frozen policy and checked roots."""
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..check import replay
from ..contracts import Budget
from ..serialization import digest_json
from . import controller as P, controller_data as D, scheduler as S
from .checkpoint import atomic, sha
from .deadline import DeadlineSolver
from .failure_coverage import _pin, read_observation
from .performance import paired_comparisons, save
from .search_diagnostics import GraphArchive

ARMS = ('reference', 'matched_legacy', 'decomposed')


def compare(dataset, policies, schedulers, output, *, seconds=3500, budgets=(.1, 1.), blocks=1):
    if (not 0 < seconds <= 3600 or type(blocks) is not int or not 1 <= blocks <= 4 or not budgets
            or len(set(budgets)) != len(budgets) or any(not np.isfinite(t) or not 0 < t <= 10 for t in budgets)):
        raise ValueError('scheduler comparison resource bounds')
    started = time.monotonic();dataset, policies, schedulers, output = map(Path, (dataset, policies, schedulers, output))
    _, source = D.load(dataset)
    cases = [r for r in source['cases'] if r['split'] == 'validation' and 'tensors' in r]
    if not cases:raise ValueError('scheduler comparison requires validation roots')
    policy_paths = [policies / f'seed-{seed}' / 'best' for seed in (0, 1, 2)]
    scheduler_paths = [schedulers / f'seed-{seed}' / 'best' for seed in (0, 1, 2)]
    parents = [P.load(p)[1] for p in policy_paths]
    children = [S.load(p, parent_policy=parent['id'])[1] for p, parent in zip(scheduler_paths, parents)]
    scripts = [Path(__file__), Path(__file__).with_name('deadline.py'), Path(__file__).with_name('scheduler.py'),
               Path(__file__).with_name('performance.py'), Path(__file__).parents[1] / 'search/native.py',
               Path(__file__).parents[1] / 'search/_admission.py']
    identity = {'schema': 'joint-scheduler-comparison/1', 'dataset': source['id'], 'kernel': kernel.provenance(),
                'native_version': kernel.ws._core.neural.version(), 'policies': [m['id'] for m in parents],
                'schedulers': [m['id'] for m in children], 'budgets': list(budgets), 'blocks': blocks, 'order_seed': 0,
                'arms': list(ARMS), 'source_sha256': {p.name: sha(p) for p in scripts},
                'profile': 'audit-lazy', 'reserve_every': 4, 'max_children': 512, 'reuse_admission': True,
                'resident_protocol': 'prewarm-each-request/2', 'cost': 'frozen-parent-floor',
                'frozen_test_access': False}
    if any(np.any(P.load(p)[0]['input.w'][:, 1]) or P.load(p)[0]['input.b'][1] != -30 for p in policy_paths):
        raise ValueError('scheduler control requires frozen linear floor-cost policies')
    _pin(output / 'identity.json', identity)
    for path in scripts:atomic(output / 'sources' / (sha(path) + '.py'), path.read_bytes())
    observations = [];rng = np.random.default_rng(0)
    with GraphArchive(source['garden_directory']) as archive:
        for seed in (0, 1, 2):
            with ExitStack() as stack:
                solvers = {name: stack.enter_context(DeadlineSolver(policy_paths[seed], profile='audit-lazy',
                    max_children=512, reserve_every=4, reuse_admission=True,
                    scheduler_checkpoint=scheduler_paths[seed] if name != 'reference' else None,
                    score_mode='decomposed' if name == 'decomposed' else 'legacy')) for name in ARMS}
                for block in range(blocks):
                    for case in cases:
                        expr = archive.node(case['root'])[0]
                        for allowance in budgets:
                            for raw_name in rng.permutation(ARMS):
                                name = str(raw_name);key = digest_json([seed, block, case['id'], allowance, name])
                                path = output / 'observations' / (key + '.json.gz')
                                if path.exists():record = read_observation(path)['observation']
                                else:
                                    if time.monotonic() - started + allowance + 2 >= seconds:
                                        result = {'status': 'checkpointed', 'observations': len(observations)}
                                        save(output / 'progress.json', result);return result
                                    budget = Budget(seconds=allowance, catalogue='v3', max_states=128, max_actions=512,
                                                    max_depth=8, max_candidates=8, max_subsets=8, max_terms=20000)
                                    envelope = solvers[name].solve_resident(expr, budget=budget)
                                    document = envelope['result'];stats = document['stats']
                                    if replay(document) != kernel.decode(document['output_cbor']):
                                        save(output / 'QUARANTINED.json', {'case': case['id'], 'reason': 'selected path replay'})
                                        raise ValueError('scheduler selected path replay failed')
                                    record = {'case': case['id'], 'component': case['component'], 'method': name, 'seed': seed,
                                              'block': block, 'seconds': allowance, 'before': document['complexity_before'],
                                              'after': document['complexity_after'], 'elapsed': stats['elapsed_seconds'],
                                              'overrun': stats['budget_overrun_seconds'], 'worker_completed': envelope['worker_completed'],
                                              'worker_observation_available': envelope['worker_observation_available'],
                                              'incumbents': envelope['incumbents'], 'prewarm_seconds': envelope['resident_prewarm_seconds'],
                                              'loading_seconds': envelope['checkpoint_loading_seconds'], 'path_replayed': True,
                                              'actions': stats['actions_attempted'], 'network_seconds': stats['network_seconds'],
                                              'controller_calls': stats['controller_calls'],
                                              'controller_fallback': next((f['reason'] for f in stats['failures'] if f.get('stage') == 'controller_fallback'), None)}
                                    atomic(path, gzip.compress(json.dumps({'observation': record, 'envelope': envelope}, allow_nan=False).encode(), mtime=0))
                                observations.append({**record, 'artifact': str(path.relative_to(output)), 'sha256': sha(path)})
                        if len(observations) % 150 == 0:
                            print(json.dumps({'scheduler_observations': len(observations), 'seed': seed}), flush=True)
    comparisons = paired_comparisons(observations, [('decomposed', 'matched_legacy'), ('matched_legacy', 'reference'),
                                                   ('decomposed', 'reference')], budgets)
    report = {'schema': identity['schema'], 'status': 'complete', 'identity': identity, 'observations': observations,
              'comparisons': comparisons, 'paths_replayed': len(observations), 'training_seeds': 3, 'timing_blocks': blocks,
              'reused_development_components': len({r['component'] for r in cases}),
              'per_seed': {str(seed): paired_comparisons([r for r in observations if r['seed'] == seed],
                  [('decomposed', 'matched_legacy'), ('matched_legacy', 'reference'), ('decomposed', 'reference')], budgets) for seed in (0, 1, 2)},
              'intervals_are_reused_development_diagnostics': True, 'frozen_test_access': False,
              'production_promoted': False, 'neural_benefit_claimed': False}
    save(output / 'report.json', report);return report
