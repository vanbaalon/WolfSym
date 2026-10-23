"""Checked baseline table on twelve frozen development inputs; no speed claim."""
import gzip
import hashlib
import json
import statistics
import time
from dataclasses import asdict
from pathlib import Path

from wolfsymb_neural import Budget, Goal, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.data.benchmark_corpus import verify_frozen

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ('cancellation_identities', 'propagator_channels', 'derivative_entries', 'polynomial_representations')


def main():
    if kernel.ws._core.neural.capabilities().get('timing_version') != 'algebra-boundary/1':
        raise RuntimeError('stratum smoke requires native runtime 0.1.2')
    directory = ROOT/'local/benchmark-candidate-v3'
    integrity = verify_frozen(directory)
    manifest = json.loads((directory/'manifest.json').read_text())
    selected = {}
    # Never open the frozen test shard for baseline selection/model development.
    for split in ('train', 'validation'):
        with gzip.open(directory/manifest['shards'][split]['path'], 'rt') as stream:
            for line in stream:
                row = json.loads(line)
                key = (row['relationship_group'], row['size']['stratum'])
                if key[0] in GROUPS and (key not in selected or row['id'] < selected[key]['id']):
                    selected[key] = row
    if len(selected) != len(GROUPS)*3:
        raise ValueError('missing required development category/size cell')
    budget = Budget(seconds=.1, max_actions=100000, max_states=10000, catalogue='v2')
    rows = []
    traces = ROOT/'local/stratum-smoke-v2'
    traces.mkdir(exist_ok=True)
    for key, row in sorted(selected.items()):
        for required in (None, 'common_denominator_factored'):
            for strategy in ('b0', 'b1', 'b2', 'b3', 'b4'):
                expr = kernel.decode(row['expression_cbor'])
                goal = Goal(required_form=required)
                started = time.monotonic()
                result = simplify(expr, budget=budget, goal=goal, strategy=strategy, backend='native')
                wall = time.monotonic()-started
                document = result.to_dict()
                assert replay(document) == result.value
                name = f"{row['id']}-{required or 'leaf_count'}-{strategy}.json"
                (traces/name).write_text(json.dumps(document, separators=(',', ':'))+'\n')
                rows.append({'task_id': row['id'], 'split': row['split'], 'template': row['template'],
                             'group': key[0], 'stratum': key[1], 'strategy': strategy, 'required_form': required,
                             'input_cost': result.complexity_before, 'output_cost': result.complexity_after,
                             'goal_satisfied': result.goal_satisfied, 'checked': result.check.accepted,
                             'replayed': True, 'wall_seconds': wall, 'within_wall_budget': wall <= budget.seconds,
                             'search_complete': result.search_complete, 'optimality': result.optimality,
                             'stats': asdict(result.stats), 'trace_sha256': hashlib.sha256((traces/name).read_bytes()).hexdigest()})
        print(json.dumps({'group': key[0], 'stratum': key[1], 'observations': len(rows)}), flush=True)
    tables = []
    for stratum in range(3):
        for required in (None, 'common_denominator_factored'):
            for strategy in ('b0', 'b1', 'b2', 'b3', 'b4'):
                cell = [r for r in rows if (r['stratum'], r['required_form'], r['strategy']) == (stratum, required, strategy)]
                tables.append({'stratum': stratum, 'required_form': required, 'strategy': strategy, 'tasks': len(cell),
                               'median_output_to_input': statistics.median(r['output_cost']/r['input_cost'] for r in cell),
                               'median_wall_seconds': statistics.median(r['wall_seconds'] for r in cell),
                               'hard_form_attained': sum(r['goal_satisfied'] for r in cell),
                               'within_wall_budget': sum(r['within_wall_budget'] for r in cell),
                               'native_overruns': sum(r['stats']['native_call_overrun_seconds'] > 0 for r in cell)})
    report = {'schema': 'stratum-engineering/1', 'purpose': 'development_engineering_only',
              'corpus_id': integrity['corpus_id'], 'kernel': kernel.provenance(), 'budget': asdict(budget),
              'selection': 'minimum task SHA per declared development category/stratum; 12 inputs; test untouched',
              'cache_scope': 'fresh native solver session per call; reused kernel, uncontrolled OS caches; not cold-process timings',
              'wall_scope': 'full simplify call including endpoint verification, traces and result metadata; excludes input decoding and post-run replay',
              'late_result_policy': 'late checked outcomes reported separately; no gain/speedup claim from them',
              'checked': all(r['checked'] and r['replayed'] for r in rows), 'observations': len(rows),
              'tables': tables, 'rows': rows, 'phase_B_gate_met': False,
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (ROOT/'reports/stratum_engineering.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({'observations': len(rows), 'checked': report['checked'],
                      'within_wall_budget': sum(r['within_wall_budget'] for r in rows)}))


if __name__ == '__main__':
    main()
