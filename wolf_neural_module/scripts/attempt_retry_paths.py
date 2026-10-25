"""Offline saved-route reachability gate; timings exclude discovery, not a solver comparison."""
import argparse
from dataclasses import replace
from pathlib import Path
import time

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.actions import execute
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Action
from wolfsymb_neural.learning.attempts import install, normalize
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.failure_coverage import _pin
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.search.native import search
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=300)
    args = parser.parse_args()
    if not 0 < args.seconds <= 3600:
        raise ValueError('one-hour job bound')
    config = load_json(MODULE / 'configs/performance_round17.json')
    if kernel.ws._core.neural.version() != config['native_version']:
        raise ValueError('native runtime differs')
    kernel.ws.set_threads(1)
    old = MODULE / 'local/round16-attempt-screen-v1'
    report = load_json(old / 'report.json')
    identity = {'schema': 'retry-path-reachability/1', 'kernel': kernel.provenance(),
        'config_sha256': sha(MODULE / 'configs/performance_round17.json'), 'historical_report_sha256': sha(old / 'report.json'),
        'script_sha256': sha(__file__), 'native_source': load_json(MODULE.parent / '.build/round17-source.json')}
    _pin(args.output / 'identity.json', identity)
    started = time.monotonic()
    rows = []
    for selection in config['retry_path_sources']:
        path = args.output / (selection['prefix'] + '.json')
        if path.exists():
            rows.append(load_json(path))
            continue
        if time.monotonic() - started + 65 >= args.seconds:
            raise TimeoutError('checkpointed before next saved-route gate')
        matches = [r for r in report['observations'] if r['case'].startswith(selection['prefix'])
                   and r['method'] == selection['method'] and r['seconds'] == 1]
        if len(matches) != 1:
            raise ValueError('saved route missing or ambiguous')
        row = matches[0]
        artifact = old / row['artifact']
        if sha(artifact) != row['sha256']:
            raise ValueError('historical artifact changed')
        saved = read_checked(artifact)['envelope']['result']
        source = kernel.decode(saved['source_cbor'])
        budget = replace(Budget(**saved['budget']), seconds=30)
        initial = kernel.conditions(source, budget)
        current = source
        hints = []
        for step in saved['trace']:
            action = Action.from_dict(step['action'])
            nodes = {kernel.digest(n): n for n in kernel.validate(current, budget)}
            args_ = action.arguments
            hints.append({'source': current, 'target': nodes[action.target], 'operation': action.operation,
                'variable': nodes[args_.variable] if args_.variable else None, 'subset': list(args_.subset),
                'inner_op': args_.inner_op, 'coeff_op': args_.coeff_op})
            current = execute(current, action, budget=budget, conditions=initial)
            if kernel.digest(current) != step['after']:
                raise ValueError('saved step replay differs')
        if current != replay(saved):
            raise ValueError('saved route replay differs')
        session = kernel.ws._core.neural.Session()
        session.search_profile('audit-lazy', config['max_children'])
        session.pending_oracle(hints)
        install(session, normalize(config['arm_options']['b2_retry']['attempt_limit']))
        result = search(source, budget=budget, session=session)
        if replay(result.to_dict()) != result.value:
            raise ValueError('new selected path replay differs')
        record = {'case': row['case'], 'reference_after': row['after'], 'after': result.complexity_after,
            'reachable': result.complexity_after <= row['after'], 'path_replayed': True,
            'actions_attempted': result.stats.actions_attempted, 'attempt_retries': result.stats.attempt_retries,
            'retry_successes': result.stats.retry_successes, 'max_depth_reached': result.stats.max_depth_reached,
            'reference_artifact': row['artifact'], 'reference_sha256': row['sha256'],
            'result': result.to_dict()}
        save(path, record)
        rows.append(record)
        print({k: v for k, v in record.items() if k != 'result'}, flush=True)
    save(args.output / 'report.json', {'identity': identity, 'passed': all(r['reachable'] for r in rows),
        'paths': [{k: v for k, v in r.items() if k != 'result'} for r in rows],
        'limits': ['offline path hints; discovery excluded', '30-second reachability only; not timed-budget quality evidence']})


if __name__ == '__main__':
    main()
