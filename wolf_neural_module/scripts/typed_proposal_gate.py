"""Check the targeted TRAIN catalogue and replay saved legacy successes."""
import argparse
from pathlib import Path
import time

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.search.native import native_limits, from_raw_action
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():raise FileExistsError('gate receipt is immutable')
    kernel.ws.set_threads(1);config = load_json(MODULE / 'configs/performance_round14.json')
    if kernel.ws._core.neural.version() != config['native_version']:raise ValueError('gate native version differs')
    prepared = MODULE / config['prepared'];base = load_json(prepared / 'prepared.json')
    reference = MODULE / config['reference_runs'];previous = load_json(reference / 'report.json')
    cases = [r for r in base['cases'] if any(r['id'].startswith(p) for p in config['screen_roots'])]
    if len(cases) != 16 or any(r['split'] != 'train' for r in cases):raise ValueError('targeted TRAIN contract')
    budget = Budget(seconds=10, **config['budget']);rows = [];paths = 0
    with GraphArchive(base['garden_directory']) as archive:
        for row in cases:
            path = prepared / row['artifact']
            if sha(path) != row['sha256']:raise ValueError('prepared input changed')
            read_checked(path);expr = archive.node(row['root'])[0]
            session = kernel.ws._core.neural.Session();session.search_profile('audit-lazy',512)
            conditions = kernel.conditions(expr,budget)
            def catalogue(stage):
                raw, complete = session.enumerate(expr,native_limits(budget),stage)
                actions = [from_raw_action(a,budget,conditions) for a in raw]
                ids = {a.id for a in actions}
                if len(ids) != len(actions):raise ValueError('duplicate action identity')
                return ids, complete
            tick = time.monotonic()
            with kernel.ws.time_limit(10):cheap, cheap_complete = catalogue('cheap')
            prefix_seconds = time.monotonic()-tick
            with kernel.ws.time_limit(10):deferred, deferred_complete = catalogue('deferred')
            with kernel.ws.time_limit(10):full, complete = catalogue('all')
            if cheap & deferred or cheap | deferred != full or (cheap_complete and deferred_complete) != complete:
                raise ValueError('typed catalogue differs')
            witnessed = []
            for old in previous['observations']:
                if old['case'] != row['id'] or old['method'] not in ('b2','policy'):continue
                path = reference / old['artifact']
                if sha(path) != old['sha256']:raise ValueError('reference observation changed')
                doc = read_checked(path)['envelope']['result']
                with kernel.ws.time_limit(10):
                    if replay(doc) != kernel.decode(doc['output_cbor']):raise ValueError('legacy path no longer replays')
                paths += 1
                action = doc['trace'][0]['action'] if doc['trace'] else None
                witnessed.append({'method': old['method'], 'seconds': old['seconds'], 'after': old['after'],
                    'first_operation': action['operation'] if action else None,
                    'first_action_stage': 'cheap' if action and action['id'] in cheap else 'deferred' if action and action['id'] in deferred else 'none' if action is None else 'unavailable'})
                if action and action['id'] not in full:raise ValueError('saved legacy first action missing')
            rows.append({'case': row['id'], 'component': row['component'], 'before': row['before'],
                'cheap_actions': len(cheap), 'deferred_actions': len(deferred), 'prefix_and_identity_seconds': prefix_seconds,
                'full_actions': len(full), 'catalogue_complete': complete, 'legacy_paths': witnessed})
            print(row['id'][:12], len(rows), flush=True)
    save(args.output, {'schema': 'typed-proposal-catalogue-gate/1', 'passed': True, 'config_sha256': sha(MODULE / 'configs/performance_round14.json'),
        'kernel': kernel.provenance(), 'script_sha256': sha(__file__), 'prepared_sha256': sha(prepared / 'prepared.json'),
        'reference_sha256': sha(reference / 'report.json'), 'cases': rows, 'legacy_paths_replayed': paths,
        'timing_includes_python_identity_conversion': True, 'training_updates': False, 'frozen_test_access': False})


if __name__ == '__main__':main()
