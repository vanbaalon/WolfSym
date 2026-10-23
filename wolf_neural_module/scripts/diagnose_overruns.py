"""Attribute wall-time overruns using development inputs only, without inference."""
import argparse
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import time

from wolfsymb_neural import Budget, Goal, kernel
from wolfsymb_neural.check import replay
from wolfsymb_neural.data.benchmark_corpus import verify_frozen
from wolfsymb_neural.search import native

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ('cancellation_identities', 'propagator_channels', 'derivative_entries', 'polynomial_representations')


@contextmanager
def instrument(totals):
    """Count only outer calls, so verification's kernel calls are not doubled."""
    patches, depth = [], [0]
    def wrap(function, name):
        def timed(*args, **kwargs):
            outer = depth[0] == 0
            depth[0] += 1
            started = time.monotonic()
            try:
                return function(*args, **kwargs)
            finally:
                depth[0] -= 1
                if outer:
                    totals[name] += time.monotonic()-started
        return timed
    for owner, name, stage in (
        (native, 'verify', 'endpoint_verification'), (native, 'measure', 'endpoint_measure'),
        (kernel, 'form_satisfied', 'endpoint_form'), (kernel, 'conditions', 'conditions'),
        (native, 'domain_conditions', 'conditions'), (native, 'from_raw_action', 'trace_identity'),
        (kernel, 'encode', 'serialization'), (kernel, 'digest', 'serialization')):
        original = getattr(owner, name)
        patches.append((owner, name, original))
        setattr(owner, name, wrap(original, stage))
    try:
        yield
    finally:
        for owner, name, original in reversed(patches):
            setattr(owner, name, original)


class MeasuredSession:
    def __init__(self, totals):
        self.session = kernel.ws._core.neural.Session()
        self.totals = totals

    def search(self, *args):
        started = time.monotonic()
        try:
            return self.session.search(*args)
        finally:
            self.totals['native_boundary'] += time.monotonic()-started


def select(directory):
    verify_frozen(directory)
    manifest = json.loads((directory/'manifest.json').read_text())
    selected = {}
    for split in ('train', 'validation'):
        with gzip.open(directory/manifest['shards'][split]['path'], 'rt') as stream:
            for line in stream:
                row = json.loads(line)
                key = row['relationship_group'], row['size']['stratum']
                if key[0] in GROUPS and (key not in selected or row['id'] < selected[key]['id']):
                    selected[key] = row
    if len(selected) != len(GROUPS)*3:
        raise ValueError('incomplete development category/size cells')
    return manifest, selected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=.1)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('diagnostic reports are immutable; choose a new output')
    manifest, selected = select(ROOT/'local/benchmark-candidate-v3')
    budget = Budget(seconds=args.seconds, max_actions=100000, max_states=10000, catalogue='v2')
    rows = []
    for key, row in sorted(selected.items()):
        for form in (None, 'common_denominator_factored'):
            for strategy in ('b0', 'b1', 'b2', 'b3', 'b4'):
                expr = kernel.decode(row['expression_cbor'])
                totals = defaultdict(float)
                session = MeasuredSession(totals)
                started = time.monotonic()
                with instrument(totals):
                    result = native.search(expr, goal=Goal(required_form=form), budget=budget, strategy=strategy, session=session)
                wall = time.monotonic()-started
                assert replay(result.to_dict()) == result.value
                totals['other_boundary'] = max(0., wall-sum(totals.values()))
                rows.append({'task_id':row['id'], 'template':row['template'], 'stratum':key[1],
                             'strategy':strategy, 'required_form':form, 'wall_seconds':wall,
                             'late':wall>budget.seconds, 'stages':dict(totals),
                             'cost_before':result.complexity_before, 'cost_after':result.complexity_after,
                             'stop_reason':result.stop_reason, 'stats':asdict(result.stats), 'replayed':True})
        print(json.dumps({'group':key[0], 'stratum':key[1], 'observations':len(rows)}), flush=True)
    late = [row for row in rows if row['late']]
    totals = {stage:sum(row['stages'].get(stage,0.) for row in rows) for stage in {s for row in rows for s in row['stages']}}
    report = {'schema':'overrun-diagnostic/1','purpose':'development_engineering_only',
              'corpus_id':manifest['corpus_id'], 'kernel':kernel.provenance(), 'runtime':kernel.ws._core.neural.version(),
              'source_sha256':hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest(),
              'instrumentation_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'scope':'same twelve development inputs, fresh sessions, reused kernel, profiler overhead included; test not opened',
              'budget':asdict(budget), 'observations':len(rows), 'late':len(late),
              'verification_fallbacks':sum(bool(r['stats']['failures']) for r in rows),
              'stage_totals':totals,'rows':rows,'performance_claim':False}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as stream:
        json.dump(report,stream,indent=2); stream.write('\n')
    print(json.dumps({k:report[k] for k in ('observations','late','verification_fallbacks','stage_totals')},indent=2))


if __name__ == '__main__':
    main()
