"""Explain historical successes/failures; no solver runs or model selection."""
import argparse
import json
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import case_analysis as A, controller_data as D
from wolfsymb_neural.learning.checkpoint import sha
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.learning.search_diagnostics import GraphArchive
from wolfsymb_neural.serialization import load_json

MODULE = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--summary', type=Path)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if args.summary:args.summary = args.summary.resolve()
    if args.output.exists():raise FileExistsError('case analysis is immutable; use a new output')
    if args.summary and args.summary.exists():raise FileExistsError('case summary already exists')
    dataset = MODULE / 'local/round7-data-controls-v1/views/failure'
    _, source = D.load(dataset);cases = {}
    with GraphArchive(source['garden_directory']) as archive:
        for row in source['cases']:
            if row['split'] != 'validation' or 'tensors' not in row:continue
            expr, conditions, _ = archive.node(row['root'])
            descriptor = row['provenance'].get('descriptor', {})
            preview = kernel.text(expr)
            cases[row['id']] = {'root': row['root'], 'component': row['component'],
                'family': descriptor.get('family', 'unknown'), 'construction_key': descriptor.get('key'),
                **A.structure(expr, conditions), 'expression_preview': preview[:650], 'preview_truncated': len(preview) > 650}
    specs = (('selected-vs-b2', 'round7-data-comparison-v1', 'failure', 'b2', 'round7_performance.json'),
             ('decomposed-vs-legacy', 'round11-scheduler-comparison-v1', 'decomposed', 'matched_legacy', 'round11_scheduler.json'),
             ('overhead-vs-reference', 'round11-scheduler-comparison-v1', 'matched_legacy', 'reference', 'round11_scheduler.json'))
    results = {};inputs = {};cached = {}
    for name, directory, left, right, receipt_name in specs:
        path = MODULE / 'local' / directory / 'report.json';receipt = load_json(MODULE / 'reports' / receipt_name)
        ref = next(r for r in receipt['artifacts'] if r['path'] == str(path.relative_to(MODULE)))
        if sha(path) != ref['sha256']:raise ValueError('frozen comparison receipt differs')
        report = load_json(path)
        if directory not in cached:cached[directory] = A.load_observations(path.parent, report)
        observations, documents = cached[directory]
        if {r['case'] for r in observations} != set(cases):raise ValueError('historical cohorts differ')
        results[name] = {'historical_identity': report['identity'], 'left': left, 'right': right,
                         'budgets': A.analyze(observations, documents, cases, left, right)}
        inputs[directory] = ref
        print(json.dumps({'analyzed': name, 'roots': len(cases)}), flush=True)
    replays = {}
    for prefix in ('045749b43560', '21a3aaf919fc'):
        for name, directory, left, right, _ in specs[:2]:
            example = next(r for r in results[name]['budgets']['0.1']['cases'] if r['case'].startswith(prefix))
            chosen = example['representative'];observations, documents = cached[directory]
            replays[name + '/' + prefix] = {}
            for side, method in (('left', left), ('right', right)):
                observation = next(r for r in observations if r['case'] == example['case'] and r['method'] == method
                    and r['seed'] == chosen['seed'] and r['block'] == chosen['block'] and r['seconds'] == .1)
                replays[name + '/' + prefix][side] = A.replay_details(documents[observation['artifact_key']]['envelope']['result'])
    train = A.training_heads(MODULE / 'local/round11-joint-scheduler-v1/data', MODULE / 'local/round11-joint-scheduler-v1/models')
    report = {'schema': 'neural-case-analysis/2', 'date': '2026-10-25', 'source_dataset': source['id'],
              'inputs': inputs, 'source_sha256': sha(Path(A.__file__)), 'script_sha256': sha(__file__), 'comparisons': results,
              'selected_trace_details': replays, 'train_head_diagnostics': train,
              'limitations': ['post-hoc reused-development analysis; not independent confirmation or a routing policy',
                  'historical experiments stay separate; runtimes, policies and timing blocks differ',
                  'related recipe families share ancestry; many slices have only three or four roots',
                  'selected paths are not complete attempt logs; counter differences do not establish causation',
                  'incomplete worker telemetry is excluded from complete-pair counter comparisons',
                  'no new expressions, training labels, fits or frozen test access'],
              'production_promoted': False}
    from wolfsymb_neural.learning.checkpoint import atomic
    for path in (Path(__file__), Path(A.__file__)):
        atomic(args.output.parent / 'sources' / (sha(path) + '.py'), path.read_bytes())
    save(args.output, report)
    if args.summary:
        compact = {k: v for k, v in report.items() if k != 'comparisons'}
        compact['full_report'] = {'path': str(args.output.relative_to(MODULE)), 'sha256': sha(args.output)}
        compact['comparisons'] = {}
        for name, comparison in results.items():
            compact['comparisons'][name] = {k: v for k, v in comparison.items() if k != 'budgets'}
            compact['comparisons'][name]['budgets'] = {}
            for allowance, data in comparison['budgets'].items():
                small = {k: v for k, v in data.items() if k != 'cases'}
                ids = set(data['largest_consistent_wins'][:3] + data['largest_consistent_losses'][:3])
                small['examples'] = [{k: r[k] for k in ('case', 'family', 'leaf_count', 'wins', 'ties', 'losses',
                    'mean_left_cost', 'mean_right_cost', 'minimum_gain', 'maximum_gain', 'representative')}
                    for r in data['cases'] if r['case'] in ids]
                compact['comparisons'][name]['budgets'][allowance] = small
        save(args.summary, compact)


if __name__ == '__main__':main()
