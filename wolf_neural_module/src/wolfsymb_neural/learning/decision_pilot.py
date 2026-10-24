"""TRAIN-only search headroom and actual-decision screening before another fit."""
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import asdict, replace
import gzip
import json
from pathlib import Path
import time

import numpy as np

from .. import kernel
from ..check import replay
from ..contracts import Action, Budget
from ..errors import ResourceLimit
from ..serialization import digest_json, load_json
from . import controller as P, controller_data as D
from .checkpoint import atomic, sha
from .deadline import DeadlineSolver
from .failure_coverage import _pin, read_observation
from .oracle import pack
from .performance import paired_comparisons, save
from .search_diagnostics import GraphArchive, best_path, replay_known_path, replay_guarded
from ..search.native import native_limits, from_raw_action

VERSION = 'train-decision-headroom/1'


def read_checked(path):
    payload = read_observation(path)
    body = dict(payload);identity = body.pop('digest', None)
    if identity != digest_json(body):raise ValueError('pilot checkpoint content checksum')
    return payload


def write_checked(path, payload):
    payload = dict(payload);payload['digest'] = digest_json(payload)
    atomic(path, gzip.compress(json.dumps(payload, allow_nan=False).encode(), mtime=0))


def select(cases, costs, per_component=4, *, input_keys=None):
    """Fixed input-only slots; related/intermediate rows cannot inflate coverage."""
    if type(per_component) is not int or per_component != 4:raise ValueError('pilot selection contract')
    groups = defaultdict(list)
    for row in cases:
        if row['split'] != 'train' or 'tensors' not in row:continue
        p = row.get('provenance', {})
        if p.get('source') != 'original_constructor' or p.get('student_segments'):continue
        if row.get('evaluation_only') or p.get('external_expression_used') is not False:
            raise ValueError('pilot accepts owned TRAIN roots only')
        groups[row['component']].append(row)
    result = []
    for component, group in sorted(groups.items()):
        unique = {}
        for row in sorted(group, key=lambda r: r['id']):
            unique.setdefault((input_keys or {}).get(row['root'], row['root']), row)
        group = list(unique.values())
        group.sort(key=lambda r: (costs[r['root']], r['id']))
        if len(group) < per_component:raise ValueError('component has fewer than four eligible roots')
        choices = [group[0], group[-1], group[len(group) // 2]]
        used = {r['id'] for r in choices}
        choices.extend(r for r in sorted(group, key=lambda r: r['id']) if r['id'] not in used)
        result.extend(choices[:per_component])
    if len({r['id'] for r in result}) != len(result):raise ValueError('duplicate pilot roots')
    return result


def hint_from_path(archive, graph, path, result, budget):
    """Only fully replayed, public-domain compatible paths become hints."""
    source = archive.node(graph['root'])[0];actions = []
    if result['all_steps_replayed'] and result['catalogue_compatible']:
        if len(result['result']['trace']) != len(path):raise ValueError('oracle witness length')
        for edge, step in zip(path, result['result']['trace']):
            expr = archive.node(edge['source'])[0]
            typed = Action.from_dict(step['action'])
            by_digest = {kernel.digest(n): n for n in kernel.validate(expr, budget)}
            actions.append({'source': kernel.encode(expr), 'target': kernel.encode(by_digest[typed.target]),
                'variable': kernel.encode(by_digest[typed.arguments.variable]) if typed.arguments.variable else None,
                'operation': typed.operation, 'subset': list(typed.arguments.subset),
                'inner_op': typed.arguments.inner_op, 'coeff_op': typed.arguments.coeff_op})
    return pack(source, budget, actions)


def prepare(dataset, checkpoint, output, config, *, seconds=1800):
    if not 0 < seconds <= 3600:raise ValueError('pilot job cap')
    started = time.monotonic();dataset, checkpoint, output = map(Path, (dataset, checkpoint, output))
    _, base = D.load(dataset);_, policy = P.load(checkpoint)
    if kernel.ws._core.neural.version() != config['native_version']:raise ValueError('pilot native version differs')
    budget = Budget(seconds=config['teacher']['replay_seconds_per_root'], **config['budget'])
    with GraphArchive(base['garden_directory']) as archive:
        archive.db.execute('BEGIN')
        costs = dict(archive.db.execute('SELECT id,cost FROM nodes'))
        eligible = [r for r in base['cases'] if r['split'] == 'train' and r.get('provenance', {}).get('source') == 'original_constructor' and not r['provenance'].get('student_segments')]
        input_keys = {r['root']: kernel.digest(archive.node(r['root'])[0]) for r in eligible}
        roots = select(base['cases'], costs, config['selection']['per_component'], input_keys=input_keys)
        graphs = {r['family']: archive.graph(r['family']) for r in roots}
        snapshots = {f: digest_json({'edges': sorted(e['id'] for e in g['edges']), 'costs': g['costs']}) for f, g in graphs.items()}
        identity = {'schema': VERSION, 'dataset': base['id'], 'checkpoint': policy['id'], 'kernel': kernel.provenance(),
                    'config': config, 'roots': [r['id'] for r in roots], 'graph_snapshot': digest_json(snapshots),
                    'sources': {p.name: sha(p) for p in (Path(__file__), Path(__file__).with_name('oracle.py'),
                        Path(__file__).with_name('search_diagnostics.py'), Path(__file__).with_name('deadline.py'))}}
        _pin(output / 'identity.json', identity)
        for name, checksum in identity['sources'].items():atomic(output / 'sources' / (checksum + '.py'), Path(__file__).with_name(name).read_bytes())
        records = []
        for row in roots:
            path = output / 'cases' / (row['id'] + '.json.gz')
            if path.exists():
                record = read_checked(path)['observation']
                if any(record[k] != row[k] for k in ('id', 'root', 'family', 'component')) or record['graph_snapshot'] != snapshots[row['family']]:
                    raise ValueError('resumed pilot root identity changed')
            else:
                if time.monotonic() - started >= seconds - 12:
                    return {'status': 'checkpointed', 'completed': len(records), 'roots': len(roots)}
                graph = graphs[row['family']]
                if graph['split'] != 'train' or graph['root'] != row['root'] or graph['provenance']['component'] != row['component']:
                    raise ValueError('pilot graph source/ancestry mismatch')
                source, _, before = archive.node(row['root'])
                winner = best_path(row['root'], graph['edges'], graph['costs'], budget.max_depth)
                tick = time.monotonic()
                try:
                    with kernel.ws.time_limit(config['teacher']['replay_seconds_per_root']):
                        qualified = replay_known_path(archive, graph, winner['path'], budget, visible_domain_only=True)
                        if qualified['all_steps_replayed']:
                            replay_guarded(qualified)
                            if replay(qualified['result']) != kernel.decode(qualified['result']['output_cbor']):
                                raise ValueError('public oracle trace replay differs')
                        # Native growth is a DAG-node bound, not a LeafCount bound.
                        origin_size = len(kernel.validate(source, budget))
                        growth_ok = all(len(kernel.validate(archive.node(e['target'])[0], budget)) <= origin_size * budget.growth_factor for e in winner['path'])
                except (kernel.ws.errors.TimeBudgetExceeded, ResourceLimit) as error:
                    qualified = {'all_steps_replayed': False, 'catalogue_compatible': False, 'reason': 'offline_qualification_resource_limit: ' + str(error)}
                    growth_ok = False
                if not growth_ok:qualified['all_steps_replayed'] = False
                hint = hint_from_path(archive, graph, winner['path'], qualified, budget)
                raw, complete = kernel.ws._core.neural.Session().enumerate(source, native_limits(budget))
                catalogue = [from_raw_action(a, budget, kernel.conditions(source, budget)).to_dict() for a in raw]
                record = {'id': row['id'], 'root': row['root'], 'family': row['family'], 'component': row['component'], 'split': 'train',
                    'before': before, 'graph_snapshot': snapshots[row['family']], 'teacher_cost': winner['cost'], 'teacher_steps': len(winner['path']),
                    'teacher_qualified': bool(qualified['all_steps_replayed'] and qualified['catalogue_compatible'] and growth_ok),
                    'teacher_replay_seconds': time.monotonic() - tick, 'graph_scope': 'observed_graph_only',
                    'catalogue_complete': complete, 'root_catalogue_size': len(catalogue), 'hint_id': hint['id'],
                    'teacher_reason': qualified.get('reason', qualified.get('result', {}).get('stop_reason'))}
                write_checked(path, {'observation': record, 'hint': hint, 'qualification': qualified, 'root_catalogue': catalogue})
            records.append({**record, 'artifact': str(path.relative_to(output)), 'sha256': sha(path)})
            if len(records) % 8 == 0:print(json.dumps({'prepared_roots': len(records), 'total': len(roots)}), flush=True)
    report = {'schema': VERSION, 'status': 'complete', 'identity': identity, 'cases': records, 'garden_directory': base['garden_directory'],
              'checkpoint_directory': str(checkpoint.resolve()), 'policy_updates': False, 'frozen_test_access': False,
              'seconds': time.monotonic() - started}
    save(output / 'prepared.json', report);return report


def run(prepared, output, *, seconds=1800):
    if not 0 < seconds <= 3600:raise ValueError('pilot job cap')
    prepared, output = map(Path, (prepared, output));base = load_json(prepared / 'prepared.json')
    config = base['identity']['config'];checkpoint = Path(base['checkpoint_directory'])
    if P.load(checkpoint)[1]['id'] != base['identity']['checkpoint'] or kernel.provenance() != base['identity']['kernel']:
        raise ValueError('pilot runtime/policy changed')
    sources = {p.name: sha(p) for p in (Path(__file__), Path(__file__).with_name('oracle.py'), Path(__file__).with_name('deadline.py'))}
    if any(base['identity']['sources'][k] != v for k, v in sources.items()):raise ValueError('pilot implementation changed after preparation')
    identity = {'schema': VERSION, 'prepared_sha256': sha(prepared / 'prepared.json'), 'kernel': kernel.provenance(),
                'config': config, 'sources': sources, 'resident_protocol': 'prewarm-each-request/2'}
    _pin(output / 'identity.json', identity);started = time.monotonic();observations = [];rng = np.random.default_rng(config['order_seed'])
    with GraphArchive(base['garden_directory']) as archive, ExitStack() as stack:
        solvers = {}
        for name in config['arms']:
            kwargs = config['trace'] if name == 'policy_traced' else {}
            kwargs = {'trace_events': kwargs['events'], 'trace_bytes': kwargs['bytes'], 'capture_states': kwargs['capture_states']} if kwargs else {}
            solvers[name] = stack.enter_context(DeadlineSolver(checkpoint if name != 'b2' else None, profile=config['profile'],
                max_children=512, reserve_every=config['reserve_every'] if name != 'b2' else 0,
                reuse_admission=config['reuse_admission'], oracle_mode='priority' if name == 'oracle' else 'decode_only' if name == 'decode_control' else 'off', **kwargs))
        for row in base['cases']:
            file = prepared / row['artifact']
            if sha(file) != row['sha256']:raise ValueError('prepared pilot case changed')
            case = read_checked(file);expr = archive.node(row['root'])[0]
            for allowance in config['budgets']:
                for name in rng.permutation(config['arms']):
                    name = str(name);key = digest_json([row['id'], allowance, name]);path = output / 'observations' / (key + '.json.gz')
                    if path.exists():record = read_checked(path)['observation']
                    else:
                        if time.monotonic() - started + allowance + 2 >= seconds:
                            return {'status': 'checkpointed', 'observations': len(observations)}
                        budget = Budget(seconds=allowance, **config['budget'])
                        envelope = solvers[name].solve_resident(expr, budget=budget,
                            **({'_oracle_hint': case['hint']} if name in ('oracle', 'decode_control') else {}))
                        document = envelope['result'];stats = document['stats']
                        if replay(document) != kernel.decode(document['output_cbor']):raise ValueError('pilot selected path replay differs')
                        record = {'case': row['id'], 'component': row['component'], 'seed': 0, 'block': 0, 'method': name, 'seconds': allowance,
                            'before': row['before'], 'after': document['complexity_after'], 'worker_completed': envelope['worker_completed'],
                            'worker_observation_available': envelope['worker_observation_available'], 'incumbents': envelope['incumbents'],
                            'elapsed': stats['elapsed_seconds'], 'overrun': envelope['overrun_seconds'], 'path_replayed': True,
                            **{k: stats[k] for k in ('actions_attempted', 'identity_results', 'distinct_children', 'oracle_hits', 'network_seconds')}}
                        write_checked(path, {'observation': record, 'envelope': envelope})
                    observations.append({**record, 'artifact': str(path.relative_to(output)), 'sha256': sha(path)})
            if len(observations) % 80 == 0:print(json.dumps({'pilot_requests': len(observations), 'root': row['id']}), flush=True)
    comparisons = paired_comparisons(observations, [('policy', 'b2'), ('oracle', 'policy'), ('oracle', 'decode_control'),
                                                  ('decode_control', 'policy'), ('policy_traced', 'policy')], config['budgets'])
    report = {'schema': VERSION, 'status': 'complete', 'identity': identity, 'observations': observations, 'comparisons': comparisons,
        'paths_replayed': len(observations), 'trace_effect_is_diagnostic': True, 'offline_oracle_discovery_excluded': True,
        'deployable_speed_claim': False, 'model_updates': False, 'frozen_test_access': False}
    save(output / 'report.json', report);return report


def witness_observation(case, envelope, allowance):
    """Describe observed deferral; never invent negative labels from a log tail."""
    trace = envelope['result']['stats'].get('decision_trace')
    witness = case['qualification'].get('result', {}).get('trace', [])
    if not case['observation']['teacher_qualified'] or not witness:
        return {'status': 'no_qualified_improving_witness', 'steps': []}
    if not trace:return {'status': 'no_decision_log', 'steps': []}
    events = trace['events'];complete = bool(envelope['worker_completed'] and trace['omitted_events'] == 0)
    steps = []
    for index, step in enumerate(witness):
        action = step['action'];ident = action['id']
        related = [e for e in events if e['action_id'] == ident]
        proposals = [e for e in related if e['kind'] == 'proposal']
        attempts = [e for e in related if e['kind'] == 'attempt']
        results = [e for e in related if e['kind'] == 'result']
        expanded = any(e['kind'] == 'expand' and e['source'] == action['source'] for e in events)
        if results:status = results[-1]['outcome']
        elif attempts:status = 'attempt_without_observed_result'
        elif proposals:status = 'proposed_not_attempted' if complete else 'unknown_after_observed_proposal'
        elif expanded:status = 'not_proposed_in_complete_trace' if complete else 'unknown_after_source_expansion'
        else:status = 'witness_source_not_expanded' if complete else 'unknown_source_log_tail'
        steps.append({'step': index, 'action_id': ident, 'operation': action['operation'], 'status': status,
                      'first_proposal_seconds': proposals[0]['elapsed_seconds'] if proposals else None,
                      'first_attempt_seconds': attempts[0]['elapsed_seconds'] if attempts else None})
    first = witness[0]['action'];actual = next((e for e in events if e['kind'] == 'attempt' and e['source'] == first['source']), None)
    different = None
    if actual is not None:
        different = {'operation': actual['operation'] != first['operation'], 'target': actual['target'] != first['target'],
                     'variable': actual['variable'] != first['arguments']['variable'],
                     'subset': actual['subset'] != first['arguments']['subset'],
                     'same_operation_different_target': actual['operation'] == first['operation'] and actual['target'] != first['target']}
    slow = [e for e in events if e['kind'] == 'result' and e['duration_seconds'] >= .25 * allowance]
    return {'status': 'observed', 'log_complete': complete, 'omitted_events': trace['omitted_events'], 'steps': steps,
            'first_witness_in_fresh_root_catalogue': any(a['id'] == first['id'] for a in case['root_catalogue']),
            'first_attempt_difference': different,
            'long_attempt_to_result_events': [{'operation': e['operation'], 'duration_seconds': e['duration_seconds'],
                                               'outcome': e['outcome']} for e in slow]}


def analyze(prepared, runs, output):
    prepared, runs, output = map(Path, (prepared, runs, output))
    if output.exists():raise FileExistsError('pilot diagnosis is immutable')
    base = load_json(prepared / 'prepared.json');timed = load_json(runs / 'report.json')
    if timed['status'] != 'complete' or timed['identity']['prepared_sha256'] != sha(prepared / 'prepared.json'):
        raise ValueError('pilot preparation and observations differ')
    by = {};failures = Counter();missing = Counter()
    for row in timed['observations']:
        path = runs / row['artifact']
        if sha(path) != row['sha256'] or not row['path_replayed']:raise ValueError('pilot observation changed')
        payload = read_checked(path)
        if payload['observation'] != {k: v for k, v in row.items() if k not in ('artifact', 'sha256')}:
            raise ValueError('pilot observation identity changed')
        by[row['case'], row['seconds'], row['method']] = payload
        missing[row['method']] += not row['worker_observation_available']
        for item in payload['envelope']['result']['stats']['failures']:failures[item['stage']] += 1
    cases = [];classifications = {str(t): Counter() for t in base['identity']['config']['budgets']}
    for root in base['cases']:
        path = prepared / root['artifact']
        if sha(path) != root['sha256']:raise ValueError('pilot teacher changed')
        case = read_checked(path);budgets = {}
        for allowance in base['identity']['config']['budgets']:
            methods = {name: by[root['id'], allowance, name] for name in base['identity']['config']['arms']}
            costs = {name: value['observation']['after'] for name, value in methods.items()}
            diagnosis = witness_observation(case, methods['policy_traced']['envelope'], allowance)
            classifications[str(allowance)][diagnosis['status']] += 1
            for step in diagnosis['steps']:classifications[str(allowance)]['witness_step/' + step['status']] += 1
            budgets[str(allowance)] = {'costs': costs, 'teacher_better_than_policy': root['teacher_qualified'] and root['teacher_cost'] < costs['policy'],
                'oracle_better_than_policy': costs['oracle'] < costs['policy'],
                'policy_better_than_b2': costs['policy'] < costs['b2'], 'policy_worse_than_b2': costs['policy'] > costs['b2'],
                'oracle_reached_teacher': root['teacher_qualified'] and root['teacher_cost'] < root['before'] and costs['oracle'] <= root['teacher_cost'], 'diagnosis': diagnosis}
        cases.append({k: root[k] for k in ('id', 'component', 'before', 'teacher_cost', 'teacher_steps', 'teacher_qualified')} | {'budgets': budgets})
    summaries = {}
    for allowance in base['identity']['config']['budgets']:
        values = [r['budgets'][str(allowance)] for r in cases]
        summaries[str(allowance)] = {field: sum(v[field] for v in values) for field in
            ('teacher_better_than_policy', 'oracle_better_than_policy', 'policy_better_than_b2', 'policy_worse_than_b2', 'oracle_reached_teacher')}
        summaries[str(allowance)]['trace_status_counts'] = dict(classifications[str(allowance)])
        summaries[str(allowance)]['complete_trace_roots'] = sum(v['diagnosis'].get('log_complete', False) for v in values)
    comparisons = {name: {t: {k: v for k, v in values.items() if k != 'pairs'} for t, values in times.items()}
                   for name, times in timed['comparisons'].items()}
    report = {'schema': VERSION, 'status': 'diagnosed', 'preparation_sha256': sha(prepared / 'prepared.json'),
        'timed_report_sha256': sha(runs / 'report.json'), 'config': base['identity']['config'], 'roots': len(cases),
        'components': len({r['component'] for r in cases}), 'paths_replayed': timed['paths_replayed'],
        'qualified_teachers': sum(r['teacher_qualified'] for r in cases),
        'qualified_improving_teachers': sum(r['teacher_qualified'] and r['teacher_cost'] < r['before'] for r in cases),
        'summaries': summaries, 'comparisons': comparisons,
        'reported_failure_stages': dict(failures), 'no_worker_observations': dict(missing),
        'maximum_observed_overrun_seconds': max(r['overrun'] for r in timed['observations']), 'cases': cases,
        'source_sha256': sha(__file__), 'offline_oracle_discovery_excluded': True, 'confirmation': False,
        'model_updates': False, 'production_promoted': False, 'frozen_test_access': False}
    save(output, report);return report
