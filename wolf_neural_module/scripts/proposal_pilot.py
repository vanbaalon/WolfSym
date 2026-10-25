"""Resumable TRAIN-only matched proposal schedules; no model fitting."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path
import time

import numpy as np

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import controller as P
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning import deadline as deadline_module
from wolfsymb_neural.learning.decision_pilot import read_checked, write_checked
from wolfsymb_neural.learning.failure_coverage import _pin
from wolfsymb_neural.learning.performance import paired_comparisons, save
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.serialization import digest_json, load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=1800)
    parser.add_argument('--diagnostic', action='store_true')
    parser.add_argument('--round', type=int, choices=(13,14,15,16,17,18), default=13)
    parser.add_argument('--config', type=Path)
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600:raise ValueError('one-hour job bound')
    kernel.ws.set_threads(1);config = load_json(args.config or MODULE / f'configs/performance_round{args.round}.json')
    blocks = config.get('diagnostic_blocks',config.get('blocks',1)) if args.diagnostic else config.get('blocks',1)
    if type(blocks) is not int or not 1<=blocks<=8:raise ValueError('pilot block bound')
    if kernel.ws._core.neural.version() != config['native_version']:raise ValueError('pilot native version differs')
    prepared = MODULE / config['prepared'];base = load_json(prepared / 'prepared.json')
    previous = load_json(MODULE / config['previous_runs'] / 'report.json')
    checkpoint = MODULE / config['checkpoint']
    if P.load(checkpoint)[1]['id'] != base['identity']['checkpoint']:raise ValueError('policy changed')
    if config['budget'] != base['identity']['config']['budget']:raise ValueError('pilot budget changed')
    cases = base['cases']
    selected = config['diagnostic_roots'] if args.diagnostic else config.get('screen_roots')
    if selected:
        cases = [r for r in cases if any(r['id'].startswith(p) for p in selected)]
        if len(cases) != len(selected):raise ValueError('selected root missing or ambiguous')
    if any(r['split'] != 'train' for r in cases):raise ValueError('TRAIN-only input contract')
    identity = {'schema': config['schema'], 'config': config, 'diagnostic': args.diagnostic,
        'kernel': kernel.provenance(), 'policy': base['identity']['checkpoint'],
        'prepared_sha256': sha(prepared / 'prepared.json'), 'previous_sha256': sha(MODULE / config['previous_runs'] / 'report.json'),
        'cases': [r['id'] for r in cases], 'sources': {'script': sha(__file__), 'deadline': sha(deadline_module.__file__)},
        'native_source': load_json(MODULE.parent / config.get('source_manifest',f'.build/round{args.round}-source.json'))}
    _pin(args.output / 'identity.json', identity)
    started = time.monotonic();rows = [];rng = np.random.default_rng(config['order_seed'])
    with GraphArchive(base['garden_directory']) as archive, ExitStack() as stack:
        solvers = {}
        for arm in config['arms']:
            policy = arm.startswith('policy');trace = config['trace']
            options=config.get('arm_options',{}).get(arm,{})
            suffix=arm.split('_',1)[1] if '_' in arm else 'legacy'
            proposal=options.get('proposal_schedule',suffix if suffix in ('typed','staged') else 'legacy')
            kwargs = {'trace_events': trace['events'], 'trace_bytes': trace['bytes'], 'capture_states': trace['capture_states']} if args.diagnostic else {}
            solvers[arm] = stack.enter_context(DeadlineSolver(checkpoint if policy else None, profile=config['profile'],
                max_children=config['max_children'], reserve_every=config['reserve_every'] if policy else 0,
                reuse_admission=config['reuse_admission'], proposal_schedule=proposal,handoff=options.get('handoff'),attempt_limit=options.get('attempt_limit'),proposal_memoization=options.get('proposal_memoization',False), **kwargs))
        for case in cases:
            path = prepared / case['artifact']
            if sha(path) != case['sha256']:raise ValueError('case changed')
            read_checked(path);expr = archive.node(case['root'])[0]
            for block in range(blocks):
                for allowance in config['budgets']:
                    for arm in rng.permutation(config['arms']):
                        arm = str(arm);key = digest_json([case['id'], allowance, arm, block] if block else [case['id'], allowance, arm]);path = args.output / 'observations' / (key + '.json.gz')
                        if path.exists():row = read_checked(path)['observation']
                        else:
                            if time.monotonic() - started + allowance + 2 >= args.seconds:
                                print(json.dumps({'status': 'checkpointed', 'observations': len(rows)}));return
                            envelope = solvers[arm].solve_resident(expr, budget=Budget(seconds=allowance, **config['budget']))
                            document = envelope['result'];stats = document['stats']
                            if replay(document) != kernel.decode(document['output_cbor']):raise ValueError('selected path replay differs')
                            events = (stats.get('decision_trace') or {}).get('events', [])
                            attempts = [e['elapsed_seconds'] for e in events if e['kind'] == 'attempt']
                            proposals = [e['elapsed_seconds'] for e in events if e['kind'] == 'proposal']
                            row = {'case': case['id'], 'component': case['component'], 'seed': 0, 'block': block, 'method': arm,
                                'seconds': allowance, 'before': case['before'], 'after': document['complexity_after'],
                                'worker_completed': envelope['worker_completed'], 'worker_observation_available': envelope['worker_observation_available'],
                                'incumbents': envelope['incumbents'],
                                'path_replayed': True, 'elapsed': envelope['wall_seconds'], 'overrun': envelope['overrun_seconds'],
                                'first_proposal_seconds': proposals[0] if proposals else None, 'first_attempt_seconds': attempts[0] if attempts else None,
                                **{k: stats[k] for k in ('actions_attempted', 'states_expanded', 'identity_results', 'distinct_children', 'network_seconds')}}
                            if args.round>=15:
                                row.update({k:stats[k] for k in ('handoff_status','handoff_actions','handoff_seconds','handoff_scored','handoff_repriced')})
                            if args.round>=16:
                                row.update({k:stats[k] for k in ('handoff_reason','attempt_timeouts','attempt_overrun_seconds')})
                            if args.round>=17:
                                row.update({k:stats[k] for k in ('prepare_timeouts','check_timeouts','retry_deferred','retry_discarded','retry_pending_peak','attempt_retries','retry_successes','retry_improvements')})
                            if args.round>=18:
                                row.update({k:stats[k] for k in ('denominator_calls','denominator_cache_hits')})
                            write_checked(path, {'observation': row, 'envelope': envelope})
                        rows.append({**row, 'artifact': str(path.relative_to(args.output)), 'sha256': sha(path)})
            print(json.dumps({'roots': len(rows) // (len(config['arms'])*len(config['budgets'])*blocks), 'observations': len(rows)}), flush=True)
    pairs = config.get('pairs', [('b2_staged', 'b2'), ('policy_staged', 'policy'), ('policy_staged', 'b2_staged')])
    def compare(selected):
        budgets = [b for b in config['budgets'] if any(r['seconds'] == b for r in selected)]
        return paired_comparisons(selected, pairs, budgets) if budgets else {}
    previous_by = {(r['case'], r['seconds'], r['method']): r for r in previous['observations']}
    saved_wins = {(c['id'], b) for c in cases for b in config['budgets']
        if previous_by[c['id'], b, 'policy']['after'] < previous_by[c['id'], b, 'b2']['after']}
    report = {'schema': config['schema'], 'status': 'complete', 'identity': identity, 'observations': rows,
        'comparisons': compare(rows),
        'large_comparisons': compare([r for r in rows if r['before'] >= 1000]),
        'saved_policy_win_comparisons': compare([r for r in rows if (r['case'], r['seconds']) in saved_wins]),
        'paths_replayed': len(rows), 'tracing_is_diagnostic': args.diagnostic,
        'model_updates': False, 'frozen_test_access': False, 'production_promoted': False}
    save(args.output / 'report.json', report)
    print(json.dumps({'status': 'complete', 'paths_replayed': len(rows)}))


if __name__ == '__main__':main()
