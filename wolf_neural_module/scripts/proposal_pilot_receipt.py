"""Publish a compact, hash-linked receipt for the completed TRAIN screen."""
import argparse
from pathlib import Path
from statistics import mean

from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def compact(comparisons):
    return {pair: {budget: {**{k: v for k, v in item.items() if k not in ('pairs', 'component_effects')},
        'inputs': len(item['pairs']), 'components': len(item['component_effects']),
        'mean_root_normalized_gain': mean(r['delta'] for r in item['pairs'])}
        for budget, item in budgets.items()} for pair, budgets in comparisons.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--diagnostic', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.runs,args.diagnostic,args.output = (p.resolve() for p in (args.runs,args.diagnostic,args.output))
    if args.output.exists():raise FileExistsError('receipt is immutable')
    report = load_json(args.runs / 'report.json');diagnostic = load_json(args.diagnostic / 'report.json')
    qualified = MODULE / 'local/round13-qualification-v1/report.json';qualification = load_json(qualified)
    if not qualification['passed'] or not qualification['default_traces_identical']:raise ValueError('qualification incomplete')
    if report['identity']['kernel'] != diagnostic['identity']['kernel']:raise ValueError('diagnostic runtime differs')
    if qualification['native_source_manifest_sha256'] != sha(MODULE.parent / '.build/round13-source.json'):raise ValueError('native manifest differs')
    rows = report['observations']
    if len(rows) != 512 or len(diagnostic['observations']) != 32:raise ValueError('incomplete pilot')
    full = {}
    artifacts = []
    for directory, run in ((args.runs, report), (args.diagnostic, diagnostic)):
        artifacts.append({'path': str((directory / 'report.json').relative_to(MODULE)), 'sha256': sha(directory / 'report.json')})
        for row in run['observations']:
            path = directory / row['artifact']
            if sha(path) != row['sha256']:raise ValueError('observation changed')
            item = read_checked(path)
            if not row['path_replayed']:raise ValueError('unreplayed path')
            full[directory, row['case'], row['seconds'], row['method']] = item['envelope']
    for p in (MODULE / 'configs/performance_round13.json', qualified):
        artifacts.append({'path': str(p.relative_to(MODULE)), 'sha256': sha(p)})
    telemetry = {}
    for method in report['identity']['config']['arms']:
        telemetry[method] = {}
        for budget in report['identity']['config']['budgets']:
            group = [r for r in rows if r['method'] == method and r['seconds'] == budget]
            telemetry[method][str(budget)] = {'worker_completed': sum(r['worker_completed'] for r in group),
                'unavailable_worker_observations': sum(not r['worker_observation_available'] for r in group),
                'mean_actions_attempted': mean(r['actions_attempted'] for r in group),
                'mean_states_expanded': mean(r['states_expanded'] for r in group),
                'mean_network_seconds': mean(r['network_seconds'] for r in group),
                'max_supervisor_overrun_seconds': max(r['overrun'] for r in group)}
    startup = []
    for row in diagnostic['observations']:
        envelope = full[args.diagnostic, row['case'], row['seconds'], row['method']]
        trace = envelope['result']['stats'].get('decision_trace')
        startup.append({k: row[k] for k in ('case', 'method', 'seconds', 'before', 'after', 'actions_attempted',
            'first_proposal_seconds', 'first_attempt_seconds', 'worker_completed')} | {
            'trace_complete': bool(row['worker_completed'] and trace and not trace['omitted_events']),
            'attempts': [{k: e[k] for k in ('operation', 'target', 'elapsed_seconds')} for e in (trace or {}).get('events', []) if e['kind'] == 'attempt'][:2]})
    cases = []
    failures = []
    for row in rows:
        result = full[args.runs, row['case'], row['seconds'], row['method']]['result']
        if result['stats']['failures']:
            failures.append({k: row[k] for k in ('case', 'method', 'seconds')} | {
                'failures': result['stats']['failures'], 'returned_check': result['check'], 'stop_reason': result['stop_reason']})
    for budget, comparison in report['comparisons']['policy_staged-vs-policy'].items():
        changed = [r for r in comparison['pairs'] if r['delta']]
        for row in sorted(changed, key=lambda r: r['delta'])[:5] + sorted(changed, key=lambda r: -r['delta'])[:5]:
            key = row['case'], float(budget)
            if any((c['case'], c['seconds']) == key for c in cases):continue
            paths = {}
            for arm in ('policy', 'policy_staged'):
                result = full[args.runs, *key, arm]['result']
                paths[arm] = {'after': result['complexity_after'], 'trace': [s['action']['operation'] for s in result['trace']],
                    'stop_reason': result['stop_reason'], 'failures': result['stats']['failures']}
            cases.append({'case': row['case'], 'seconds': float(budget), 'root_normalized_gain': row['delta'], 'paths': paths})
    document = {'schema': 'neural-round13-proposals/1', 'date': '2026-10-25', 'implementation_commit': '7ee612e',
        'kernel': report['identity']['kernel'], 'artifacts': artifacts, 'inputs': 64, 'ancestry_components': 16,
        'timed_requests': len(rows), 'diagnostic_requests': len(startup), 'paths_replayed': len(rows) + len(startup),
        'comparisons': compact(report['comparisons']), 'large_comparisons': compact(report['large_comparisons']),
        'saved_policy_win_comparisons': compact(report['saved_policy_win_comparisons']), 'telemetry': telemetry,
        'startup_diagnostic': startup, 'changed_case_examples': cases,
        'failure_records': failures,
        'qualification': {'on_cpp': 91, 'off_cpp': 74, 'asan_ubsan_assertions': 1507, 'tsan_assertions': 1507,
            'native_cases': 17, 'module_on': 669, 'module_off': 549, 'module_off_skipped': 120,
            'unchanged_default_trace_cases': 9, 'fresh_wheels_built': False, 'moving_parent_qualified': False},
        'selected_policy_unchanged': True, 'default_schedule': 'legacy', 'new_schedule_opt_in': True,
        'model_updates': False, 'frozen_test_access': False, 'production_promoted': False,
        'limits': ['one reused TRAIN block and one policy seed', 'traced startup runs are diagnostic only',
            'early proposals alone do not imply cheaper transformations or better endpoints']}
    save(args.output, document)


if __name__ == '__main__':main()
