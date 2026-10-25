"""Link censored attempts to successful uncapped actions in post-hoc traces."""
import argparse
from collections import Counter
from pathlib import Path

from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.decision_pilot import read_checked
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import load_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs', type=Path, required=True)
    parser.add_argument('--primary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('receipt is immutable')
    run = load_json(args.runs / 'report.json')
    primary = load_json(args.primary)
    if run['status'] != 'complete' or run['identity']['kernel'] != primary['kernel']:
        raise ValueError('incomplete or incompatible diagnostic')
    config = run['identity']['config']
    expected = len(config['diagnostic_roots']) * len(config['arms']) * len(config['budgets']) * config['diagnostic_blocks']
    rows = run['observations']
    if len(rows) != expected or any(not r['path_replayed'] for r in rows):
        raise ValueError('incomplete replay evidence')
    documents = {}
    summaries = []
    for row in rows:
        path = args.runs / row['artifact']
        if sha(path) != row['sha256']:
            raise ValueError('observation changed')
        document = read_checked(path)['envelope']['result']
        key = row['case'], row['seconds'], row['block'], row['method']
        if key in documents:
            raise ValueError('duplicate observation')
        documents[key] = document
        trace = document['stats'].get('decision_trace') or {}
        timeouts = [e for e in trace.get('events', []) if e['outcome'] == 'attempt_time']
        summaries.append({k: row[k] for k in ('case', 'method', 'seconds', 'block', 'before', 'after', 'attempt_timeouts', 'path_replayed')} | {
            'trace_complete': row['worker_completed'] and bool(trace) and trace['omitted_events'] == 0,
            'observed_timeout_operations': dict(Counter(e['operation'] for e in timeouts)),
            'observed_timeout_phases': dict(Counter(e['kind'] for e in timeouts))})
    matches = []
    for (case, seconds, block, method), document in documents.items():
        if not method.endswith('_capped'):
            continue
        uncapped = documents[case, seconds, block, method.removesuffix('_capped')]
        successful = {e['action_id']: e for e in (uncapped['stats'].get('decision_trace') or {}).get('events', [])
                      if e['kind'] == 'result' and e['outcome'] == 'checked_child'}
        selected = {step['action']['id'] for step in uncapped['trace']}
        for event in (document['stats'].get('decision_trace') or {}).get('events', []):
            success = successful.get(event['action_id'])
            if event['outcome'] != 'attempt_time' or success is None:
                continue
            if event['source'] != success['source'] or event['operation'] != success['operation']:
                raise ValueError('action identity differs')
            matches.append({'case': case, 'seconds': seconds, 'block': block, 'method': method,
                'action_id': event['action_id'], 'source': event['source'], 'operation': event['operation'],
                'censored_phase': event['kind'], 'capped_seconds': event['duration_seconds'],
                'uncapped_seconds': success['duration_seconds'], 'on_uncapped_selected_path': event['action_id'] in selected,
                'capped_after': document['complexity_after'], 'uncapped_after': uncapped['complexity_after']})
    save(args.output, {'schema': 'attempt-failure-diagnosis/1', 'date': '2026-10-25',
        'artifacts': [{'path': str(p), 'sha256': sha(p)} for p in (args.runs / 'report.json', args.primary)],
        'requests': len(rows), 'paths_replayed': len(rows), 'observations': summaries,
        'matched_censored_successes': matches, 'production_promoted': False, 'frozen_test_access': False,
        'limits': ['post-hoc outcome-selected TRAIN diagnosis, no promotion evidence',
                   'event counts and matches are lower bounds when traces truncate',
                   'uncapped timings include full preparation and checking, not a recommended cap']})


if __name__ == '__main__':
    main()
