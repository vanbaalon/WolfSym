"""Freeze TRAIN headroom, startup diagnostics and the separate capacity probe."""
from collections import Counter
import json
from pathlib import Path
import re

from wolfsymb_neural import kernel
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]
LOCAL = MODULE / 'local/round12-decision-pilot-v1'


def reference(path):return {'path': str(path.relative_to(MODULE)), 'sha256': sha(path)}


def main():
    destination = MODULE / 'reports/round12_train_headroom.json'
    if destination.exists():raise FileExistsError('round-twelve receipt already frozen')
    prep = load_json(LOCAL / 'prepared/prepared.json');runs = load_json(LOCAL / 'runs/report.json')
    diagnosis = load_json(LOCAL / 'diagnosis.json');probe = load_json(LOCAL / 'preference-probe.json')
    if (prep['status'] != 'complete' or runs['status'] != 'complete' or runs['paths_replayed'] != 640
            or diagnosis['timed_report_sha256'] != sha(LOCAL / 'runs/report.json')
            or probe['timed_report_sha256'] != sha(LOCAL / 'runs/report.json')
            or kernel.provenance() != prep['identity']['kernel']):raise ValueError('pilot evidence changed')
    roots = []
    for row in prep['cases']:
        path = LOCAL / 'prepared' / row['artifact']
        if sha(path) != row['sha256']:raise ValueError('prepared evidence changed')
        roots.append(read_checked(path)['hint']['root'])
    if len(set(roots)) != 64:raise ValueError('pilot inputs are duplicated')
    startup = {str(t): {'states': Counter(), 'examples': []} for t in prep['identity']['config']['budgets']}
    for row in runs['observations']:
        path = LOCAL / 'runs' / row['artifact']
        if sha(path) != row['sha256'] or not row['path_replayed']:raise ValueError('run artifact changed')
        saved = read_checked(path)
        if row['method'] != 'policy_traced':continue
        document = saved['envelope']['result'];log = document['stats'].get('decision_trace')
        source = document['source_digest'];events = log['events'] if log else []
        expanded = [e for e in events if e['kind'] == 'expand' and e['source'] == source]
        enumerated = [e for e in events if e['kind'] == 'enumerate' and e['source'] == source]
        attempted = [e for e in events if e['kind'] == 'attempt']
        complete = bool(log and log['omitted_events'] == 0 and saved['envelope']['worker_completed'])
        if not row['worker_observation_available']:state = 'no_worker_observation'
        elif complete and expanded and not enumerated:state = 'enumeration_did_not_finish'
        elif attempted:state = 'at_least_one_attempt_observed'
        else:state = 'no_attempt_observed_unknown_tail'
        item = startup[str(row['seconds'])];item['states'][state] += 1
        if state == 'enumeration_did_not_finish':
            item['examples'].append({'case': row['case'], 'before': row['before'],
                'native_stop_seconds': events[-1]['elapsed_seconds'], 'attempts': row['actions_attempted']})
    for item in startup.values():item['states'] = dict(item['states'])
    tests = {}
    for mode in ('on', 'off'):
        path = MODULE / f'local/round12-tests-final-{mode}.log';log = path.read_text()
        match = re.search(r'(\d+) passed(?:, (\d+) skipped)? in ', log)
        if not match or 'FAILED ' in log:raise ValueError('module tests failed/incomplete')
        tests[mode] = {'passed': int(match[1]), 'skipped': int(match[2] or 0), 'log': reference(path)}
    utility_pairs = probe['witnesses']
    types = Counter()
    for pair in utility_pairs:
        a, b = pair['preferred']['action'], pair['other']['action']
        if a['operation'] != b['operation']:types['different_operation'] += 1
        elif a['target'] != b['target']:types['same_operation_different_target'] += 1
        else:types['same_operation_target_different_arguments'] += 1
    if probe['source_sha256'] != sha(MODULE / 'src/wolfsymb_neural/learning/preference_probe.py'):
        raise ValueError('probe source changed')
    references = [MODULE / 'configs/performance_round12.json', MODULE / 'configs/preference_probe_round12.json',
        LOCAL / 'prepared/identity.json', LOCAL / 'prepared/prepared.json', LOCAL / 'runs/identity.json',
        LOCAL / 'runs/report.json', LOCAL / 'diagnosis.json', LOCAL / 'preference-probe.json']
    report = {'schema': 'neural-round12-train-screen/1', 'date': '2026-10-25', 'kernel': kernel.provenance(),
        'implementation_commits': ['8c2c43b', '2651ca5'], 'artifacts': [reference(p) for p in references],
        'sample': {'unique_inputs': 64, 'train_ancestry_components': 16, 'large_inputs_1000_plus': sum(r['before'] >= 1000 for r in prep['cases']),
                   'qualified_teachers': diagnosis['qualified_teachers'], 'qualified_improving_teachers': diagnosis['qualified_improving_teachers']},
        'paths_replayed': 640, 'comparisons': diagnosis['comparisons'], 'summaries': diagnosis['summaries'],
        'startup_diagnosis': startup, 'capacity_probe': {k: v for k, v in probe.items() if k != 'witnesses'},
        'preference_pair_types': dict(types), 'reported_failure_stages': diagnosis['reported_failure_stages'],
        'no_worker_observations': diagnosis['no_worker_observations'], 'maximum_observed_overrun_seconds': diagnosis['maximum_observed_overrun_seconds'],
        'module_tests': tests, 'runtime_model_updated': False, 'production_promoted': False,
        'native_cpp_changed': False, 'fresh_native_builds_sanitizers_wheels': False, 'frozen_test_access': False,
        'decisions': ['retain selected floor-cost policy; global old-graph oracle ordering has no clear advantage',
            'old graph improvements over input are not sufficient teacher targets; require improvement over the current checked policy',
            'existing features pass the small observed-pair memorization gate; no evidence here requiring a larger encoder',
            'proposal startup blocks some short-budget roots before any ranking decision; test incremental proposals separately',
            'inner-TRAIN component transfer, three-seed candidate fitting and preserved-success timing gates remain open'],
        'limitations': ['TRAIN inputs were already eligible for past policy fitting; these are optimistic diagnostic observations',
            'one policy seed and one timing block, no independent confirmation',
            'oracle discovery/qualification are offline; hint decoding and all solver work are charged in timed requests',
            'bounded logs are heavily censored; absence from an incomplete log is unknown',
            'capacity fit is an unconstrained minimum-norm preference probe evaluated on its fitting pairs, not a deployed policy',
            'pooled witnessed utility does not encode wall-time-specific feasibility; budget-conditioned supervision is still required',
            'fixed-parent native package reused; moving-parent and fresh-wheel gates remain open'],
        'receipt_source_sha256': sha(__file__)}
    save(destination, report)
    with (MODULE / 'reports/history.jsonl').open('a') as stream:
        stream.write(json.dumps({'date': '2026-10-25', 'report': destination.name, 'sha256': sha(destination),
            'implementation_commits': report['implementation_commits'],
            'decision': 'Current features pass 25-pair TRAIN memorization; reject stale-teacher global ordering and prioritize fresh relative supervision plus proposal startup.'}, separators=(',', ':')) + '\n')
    print(json.dumps({'report': reference(destination), 'probe_accuracy': probe['fitted_pair_accuracy'], 'startup': startup}, indent=2))


if __name__ == '__main__':main()
