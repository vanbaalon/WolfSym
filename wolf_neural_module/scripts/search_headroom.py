"""Reproduce checked path headroom and uncapped, isolated validation diagnostics."""
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import sqlite3
import time
from urllib.parse import quote

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.errors import ResourceLimit
from wolfsymb_neural.learning import controller_data as D
from wolfsymb_neural.learning.checkpoint import atomic, sha
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning.search_diagnostics import (
    VERSION, GraphArchive, best_path, replay_known_path, replay_guarded, balanced_cases, anytime)
from wolfsymb_neural.serialization import digest_json, load_json

ROOT = Path(__file__).resolve().parents[1]


def save(path, value):
    atomic(path, (json.dumps(value, indent=2) + '\n').encode())


def pin(directory, identity):
    directory.mkdir(parents=True, exist_ok=True)
    p = directory / 'identity.json'
    if p.exists() and load_json(p) != identity:
        raise ValueError('diagnostic identity changed; use a fresh directory')
    save(p, identity)


def headroom(dataset, directory, output, seconds=3500):
    started = time.monotonic()
    _, manifest = D.load(dataset)
    cases = [*balanced_cases(manifest, 'train', 24), *balanced_cases(manifest, 'validation', 12)]
    budget = Budget(seconds=.1, catalogue='v2', max_depth=12, max_actions=512,
                    max_candidates=4, max_subsets=4, max_states=64, max_terms=20000)
    identity = {'schema': VERSION, 'dataset_id': manifest['id'], 'cases': [r['id'] for r in cases],
                'budget': asdict(budget), 'kernel': kernel.provenance(), 'script': sha(Path(__file__)),
                'diagnostics': sha(Path(D.__file__).with_name('search_diagnostics.py'))}
    pin(directory, identity)
    rows = []
    with GraphArchive(manifest['garden_directory']) as archive:
        for row in cases:
            p = directory / 'cases' / (row['id'] + '.json')
            if p.exists():
                rows.append(load_json(p))
                continue
            if time.monotonic() - started > seconds - 2:
                return {'status': 'checkpointed', 'completed': len(rows)}
            graph = archive.graph(row['family'])
            graph['root'] = row['root']  # Queries can be descendants of a reused family seed.
            path = best_path(graph['root'], graph['edges'], graph['costs'], budget.max_depth)
            expr, guards, before = archive.node(row['root'])
            qualified = replay_known_path(archive, graph, path['path'], replace(budget, seconds=1))
            replay_guarded(qualified)
            replayed = replay_known_path(archive, graph, path['path'], budget)
            replay_guarded(replayed)
            observations = []
            for cap in (16, 64, 512):
                result = simplify(expr, backend='native', budget=replace(budget, max_actions=cap))
                replay(result.to_dict())
                observations.append({'actions_cap': cap, 'after': result.complexity_after,
                    'wall_seconds': result.stats.elapsed_seconds, 'actions': result.stats.actions_attempted,
                    'states': result.stats.states_expanded, 'depth_reached': result.stats.max_depth_reached,
                    'depth_expanded': result.stats.max_depth_expanded, 'trace_depth': len(result.trace),
                    'stop_reason': result.stop_reason, 'budget_limit': result.stats.budget_limit,
                    'overrun_seconds': result.stats.budget_overrun_seconds})
            value = {'case': row['id'], 'split': row['split'], 'component': row['component'],
                'before': before, 'observed_graph_cost': path['cost'], 'path_steps': len(path['path']),
                'path_edges': [e['id'] for e in path['path']], 'reachable_nodes': path['reachable_nodes'],
                'oracle': replayed, 'path_qualification': qualified, 'b2': observations,
                'graph_quality_headroom_at_512': qualified['catalogue_compatible'] and qualified['all_steps_replayed']
                    and qualified['result']['complexity_after'] < observations[-1]['after'],
                'conditional_headroom_at_512': replayed['catalogue_compatible'] and replayed['all_steps_replayed']
                    and replayed['result']['stats']['elapsed_seconds'] <= budget.seconds
                    and replayed['result']['complexity_after'] < observations[-1]['after'],
                'observed_uphill_path': any(graph['costs'][e['target']] > graph['costs'][e['source']] for e in path['path'])}
            save(p, value)
            rows.append(value)
            print(json.dumps({'completed': len(rows), 'split': row['split'], 'headroom': value['conditional_headroom_at_512']}), flush=True)
    report = {'schema': 'checked-path-headroom/1', 'identity': identity, 'cases': rows,
        'headroom_cases': sum(r['conditional_headroom_at_512'] for r in rows),
        'graph_quality_headroom_cases': sum(r['graph_quality_headroom_at_512'] for r in rows),
        'uphill_paths': sum(r['observed_uphill_path'] for r in rows),
        'catalogue_incompatible': sum(not r['oracle']['catalogue_compatible'] for r in rows),
        'replays_passed': len(rows), 'frozen_test_opened': False, 'production_promoted': False,
        'limitations': ['conditional on the finite observed graph and known selected path; not a global ceiling',
            'oracle discovery/selection is offline and excluded from replay timing; not deployable speed',
            'paths outside the current configured catalogue are explicitly excluded from headroom',
            'this diagnostic does not train on validation paths']}
    save(output, report)
    return {k: report[k] for k in ('schema', 'headroom_cases', 'uphill_paths', 'catalogue_incompatible', 'replays_passed')}


def validation_rows(corpus):
    """Read validation rows only, choose before observing solver outcomes."""
    uri = 'file:' + quote(str((corpus / 'corpus.sqlite').resolve())) + '?mode=ro'
    with sqlite3.connect(uri, uri=True) as db:
        rows = [json.loads(r[0]) for r in db.execute("SELECT row FROM tasks WHERE split='validation' ORDER BY slot")]
    selected = {}
    for row in rows:
        if row['split'] != 'validation':
            raise ValueError('validation reader crossed partition')
        selected.setdefault((row['template'], row['descriptor']['stratum']), row)
    return [selected[k] for k in sorted(selected)]


def sensitivity(corpus, models, directory, output, seconds=3500):
    started = time.monotonic()
    cases = validation_rows(corpus)
    # Explicit engineering pilot: seed 0 fixed in advance; no seed selection or promotion.
    checkpoint = models / 'seed-0' / 'best'
    identity = {'schema': 'isolated-search-sensitivity/1', 'corpus_manifest': sha(corpus / 'manifest.json'),
        'cases': [r['id'] for r in cases], 'model': sha(checkpoint / 'checkpoint.json'),
        'kernel': kernel.provenance(), 'script': sha(Path(__file__)),
        'deadline_source': sha(Path(D.__file__).with_name('deadline.py')),
        'budgets': {'seconds': [.1, 1., 10.], 'actions': 100000, 'states': 4096, 'depth': 12, 'candidates': 4, 'subsets': 4}}
    pin(directory, identity)
    observations = []
    for index, row in enumerate(cases):
        expr = kernel.decode(row['expression_cbor'])
        for allowance in (.1, 1., 10.):
            methods = [('b2', None), ('neural', checkpoint)]
            if index % 2:
                methods.reverse()
            for method, model in methods:
                key = digest_json([row['id'], allowance, method])
                p = directory / 'cases' / (key + '.json')
                if p.exists():
                    observations.append(load_json(p))
                    continue
                if time.monotonic() - started > seconds - 15:
                    return {'status': 'checkpointed', 'completed': len(observations)}
                budget = Budget(seconds=allowance, catalogue='v2', max_actions=100000, max_states=4096,
                    max_depth=12, max_candidates=4, max_subsets=4, max_terms=20000)
                try:
                    with DeadlineSolver(model) as solver:
                        tick = time.monotonic()
                        solver.warm()
                        startup = time.monotonic() - tick
                        out = solver.solve(expr, budget=budget)
                    result = out['result']
                    replay(result)
                    quality = anytime(out['incumbents'], result['complexity_before'], allowance)
                    value = {'case': row['id'], 'template': row['template'], 'component': row['relationship_group'],
                        'stratum': row['descriptor']['stratum'], 'method': method, 'seconds': allowance,
                        'before': result['complexity_before'], 'after': result['complexity_after'],
                        'wall_seconds': out['wall_seconds'], 'overrun_seconds': out['overrun_seconds'],
                        'cold_startup_separately_seconds': startup, 'checkpoint_loading_seconds': out['checkpoint_loading_seconds'],
                        'worker_completed': out['worker_completed'], 'worker_replacements': out['worker_replacements'],
                        'stop_reason': result['stop_reason'], 'stats': result['stats'], 'trace_depth': len(result['trace']),
                        'quality': quality, 'model_digest': result.get('model_digest'), 'fallback_reason': result.get('fallback_reason')}
                except ResourceLimit as error:
                    value = {'case': row['id'], 'template': row['template'], 'component': row['relationship_group'],
                        'stratum': row['descriptor']['stratum'], 'method': method, 'seconds': allowance, 'excluded': str(error)}
                save(p, value)
                observations.append(value)
                print(json.dumps({'completed': len(observations), 'case': row['template'], 'stratum': row['descriptor']['stratum'], 'seconds': allowance, 'method': method}), flush=True)
    # Targets are the best checked admitted cost across all observations of the same input.
    # This is retrospective evaluation metadata, never a training label or input selection rule.
    targets = {}
    for row in observations:
        if 'after' in row:
            targets[row['case']] = min(targets.get(row['case'], row['before']), row['after'])
    for row in observations:
        if 'quality' in row:
            row['quality'] = anytime(row['quality']['incumbents'], row['before'], row['seconds'], targets[row['case']])
    paired = []
    for row in observations:
        if row['method'] != 'neural' or 'after' not in row:
            continue
        base = next(r for r in observations if r['case'] == row['case'] and r['seconds'] == row['seconds'] and r['method'] == 'b2')
        if 'after' in base:
            paired.append({'component': row['component'], 'delta': (base['after'] - row['after']) / row['before'],
                'anytime_delta': base['quality']['normalized_anytime_cost'] - row['quality']['normalized_anytime_cost']})
    report = {'schema': identity['schema'], 'identity': identity, 'observations': observations,
        'wins': sum(r['delta'] > 0 for r in paired), 'ties': sum(r['delta'] == 0 for r in paired), 'losses': sum(r['delta'] < 0 for r in paired),
        'pairs': paired, 'checked_retrospective_targets': targets, 'frozen_test_opened': False,
        'production_promoted': False, 'neural_benefit_claimed': False,
        'limitations': ['one pinned seed; descriptive broader validation, not frozen headline evaluation',
            'case selection is outcome-independent; all shape exclusions reported',
            'wall-limited profiles still have explicit safety action/state/depth caps',
            'anytime clocks are supervisor admission, not unverified native improvement times',
            'target costs are best observed checked endpoints, not proven optima; target times are censored',
            'construction ancestry review across historical corpora remains open']}
    save(output, report)
    return {k: report[k] for k in ('schema', 'wins', 'ties', 'losses')}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('command', choices=('headroom', 'sensitivity'))
    p.add_argument('--dataset', type=Path, default=ROOT / 'local/controller-features-v5')
    p.add_argument('--corpus', type=Path, default=ROOT / 'local/benchmark-coverage-v2-r2')
    p.add_argument('--models', type=Path, default=ROOT / 'local/controller-final-v6/full')
    p.add_argument('--directory', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--seconds', type=float, default=3500)
    a = p.parse_args()
    if not 0 < a.seconds <= 3600:
        raise ValueError('one-hour bounded job required')
    kernel.ws.set_threads(1)
    directory = a.directory or ROOT / 'local' / ('search-' + a.command + '-v1')
    output = a.output or ROOT / 'reports' / ('search_' + a.command + '.json')
    result = headroom(a.dataset, directory, output, a.seconds) if a.command == 'headroom' else sensitivity(a.corpus, a.models, directory, output, a.seconds)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
