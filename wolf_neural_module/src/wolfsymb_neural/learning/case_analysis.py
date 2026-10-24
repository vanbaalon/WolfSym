"""Post-hoc case diagnostics over immutable timed observations, without refitting.

Repeated requests are paired within their original experiment. Families and
structural slices are descriptive and may overlap; they are not fresh holdouts.
Selected paths do not reveal all attempted actions or the first causal error.
"""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from .checkpoint import sha


def operation(action):
    args = action['arguments'];name = action['operation']
    if args['inner_op']:name += '(' + args['inner_op'] + ')'
    if args['coeff_op']:name += '(' + args['coeff_op'] + ')'
    if args['subset']:name += '[' + str(len(args['subset'])) + ' terms]'
    return name


def outcome(delta):
    return 'win' if delta > 0 else 'loss' if delta < 0 else 'tie'


def consistency(values):
    counts = Counter(outcome(v) for v in values)
    if counts['win'] and counts['loss']:return 'mixed_signs'
    if counts['win']:return 'all_wins' if not counts['tie'] else 'wins_and_ties'
    if counts['loss']:return 'all_losses' if not counts['tie'] else 'losses_and_ties'
    return 'all_ties'


def summarize(pairs):
    if not pairs:raise ValueError('empty diagnostic slice')
    by_case = defaultdict(list)
    for p in pairs:by_case[p['case']].append(p['delta'])
    means = [float(np.mean(v)) for v in by_case.values()]
    counts = Counter(outcome(p['delta']) for p in pairs)
    return {'roots': len(by_case), 'paired_requests': len(pairs),
            'wins': counts['win'], 'ties': counts['tie'], 'losses': counts['loss'],
            'mean_root_normalized_gain': float(np.mean(means)),
            'median_root_normalized_gain': float(np.median(means)),
            'root_consistency': dict(Counter(consistency(v) for v in by_case.values())),
            'left_mean_relative_cost': float(np.mean([p['left_after'] / p['before'] for p in pairs])),
            'right_mean_relative_cost': float(np.mean([p['right_after'] / p['before'] for p in pairs]))}


def paired_rows(observations, left, right):
    def key(r):return (r['case'], r['seed'], r['block'], r['seconds'])
    selected = [r for r in observations if r['method'] in (left, right)]
    by = {(key(r), r['method']): r for r in selected}
    if len(by) != len(selected):raise ValueError('duplicate timed identity')
    results = []
    for a in selected:
        if a['method'] != left:continue
        b = by.get((key(a), right))
        if b is None or (a['before'], a['component']) != (b['before'], b['component']) or a['before'] < 1:
            raise ValueError('unmatched timed identity/source')
        results.append({'case': a['case'], 'component': a['component'], 'seed': a['seed'], 'block': a['block'],
                        'seconds': a['seconds'], 'before': a['before'], 'left_after': a['after'], 'right_after': b['after'],
                        'delta': (b['after'] - a['after']) / a['before'], 'left': a, 'right': b})
    if len(results) * 2 != len(selected):raise ValueError('unmatched comparison arm')
    return results


def structure(expr, conditions):
    from .. import kernel
    nodes = [];seen = set();stack = [expr]
    while stack:
        n = stack.pop()
        if n in seen:continue
        seen.add(n);nodes.append(n);stack.extend(n.args)
    numbers = [kernel.rational_value(n) for n in nodes if n.kind == 'number']
    powers = [int(kernel.rational_value(n.args[1])) for n in nodes if n.kind == 'pow']
    symbols = len(kernel.symbols(expr));leaves = kernel.ws.leaf_count(expr)
    return {'leaf_count': leaves, 'unique_nodes': len(nodes), 'variables': symbols,
            'root_kind': expr.kind, 'root_terms': len(expr.args) if expr.kind == 'add' else 1,
            'negative_power_nodes': sum(p < 0 for p in powers),
            'maximum_power': max(map(abs, powers), default=0), 'domain_conditions': len(conditions),
            'max_coefficient_bits': max((max(abs(q.numerator).bit_length(), q.denominator.bit_length()) for q in numbers), default=0),
            'size_stratum': 'below_100' if leaves < 100 else '100-299' if leaves < 300 else '300-999' if leaves < 1000 else '1000+',
            'variable_stratum': '1' if symbols == 1 else '2-3' if symbols <= 3 else '4+',
            'root_terms_stratum': '1-4' if expr.kind != 'add' or len(expr.args) <= 4 else '5-16' if len(expr.args) <= 16 else '17+'}


def trace_profile(document):
    return {'length': len(document['trace']), 'operations': [operation(s['action']) for s in document['trace']],
            'stop_reason': document['stop_reason'], 'cost': document['complexity_after']}


def telemetry(pairs, documents):
    """Use complete paired workers for counters; missing tails are never zeros."""
    complete = [p for p in pairs if p['left']['worker_completed'] and p['right']['worker_completed']]
    names = ('actions_attempted', 'identity_results', 'distinct_children', 'states_expanded', 'max_depth_reached',
             'network_seconds', 'kernel_seconds', 'checker_seconds', 'independent_check_seconds', 'controller_calls')
    values = {}
    for side in ('left', 'right'):
        stats = [documents[p[side]['artifact_key']]['envelope']['result']['stats'] for p in complete]
        values[side] = {name: float(np.mean([s[name] for s in stats])) if stats else None for name in names}
        values[side]['mean_selected_path_length'] = float(np.mean([len(documents[p[side]['artifact_key']]['envelope']['result']['trace']) for p in complete])) if complete else None
    return {'paired_requests': len(pairs), 'complete_paired_workers': len(complete),
            'censored_pairs': len(pairs) - len(complete), 'completed_worker_means': values}


def load_observations(directory, report):
    documents = {};observations = []
    for row in report['observations']:
        path = directory / row['artifact'];key = str(path.resolve())
        if sha(path) != row['sha256']:raise ValueError('timed observation checksum changed')
        with gzip.open(path, 'rb') as stream:raw = stream.read((32 << 20) + 1)
        if len(raw) > 32 << 20:raise ValueError('timed observation bound')
        saved = json.loads(raw)
        if saved['observation'] != {k: v for k, v in row.items() if k not in ('artifact', 'sha256')}:
            raise ValueError('timed observation identity changed')
        if not row['path_replayed']:raise ValueError('unchecked selected path')
        document = saved['envelope']['result']
        if (document['complexity_before'], document['complexity_after']) != (row['before'], row['after']):
            raise ValueError('timed path cost changed')
        documents[key] = saved;observations.append({**row, 'artifact_key': key})
    return observations, documents


def analyze(observations, documents, cases, left, right):
    pairs = paired_rows(observations, left, right);result = {}
    if any(p['before'] != cases[p['case']]['leaf_count'] or p['component'] != cases[p['case']]['component'] for p in pairs):
        raise ValueError('paired source differs from structural case')
    for seconds in sorted({p['seconds'] for p in pairs}):
        selected = [p for p in pairs if p['seconds'] == seconds]
        slices = {}
        for field in ('component', 'family', 'size_stratum', 'variable_stratum', 'root_kind', 'root_terms_stratum'):
            groups = defaultdict(list)
            for p in selected:groups[cases[p['case']][field]].append(p)
            slices[field] = {name: summarize(values) for name, values in sorted(groups.items())}
        roots = []
        for ident in sorted({p['case'] for p in selected}):
            rows = [p for p in selected if p['case'] == ident];middle = float(np.median([p['delta'] for p in rows]))
            representative = min(rows, key=lambda p: (abs(p['delta'] - middle), p['seed'], p['block']))
            paths = {side: trace_profile(documents[representative[side]['artifact_key']]['envelope']['result']) for side in ('left', 'right')}
            roots.append({'case': ident, **cases[ident], **summarize(rows),
                          'mean_left_cost': float(np.mean([p['left_after'] for p in rows])),
                          'mean_right_cost': float(np.mean([p['right_after'] for p in rows])),
                          'minimum_gain': min(p['delta'] for p in rows), 'maximum_gain': max(p['delta'] for p in rows),
                          'representative': {'seed': representative['seed'], 'block': representative['block'],
                                             'paths': paths, 'telemetry': telemetry([representative], documents)},
                          'telemetry': telemetry(rows, documents)})
        result[str(seconds)] = {'overall': summarize(selected), 'slices': slices, 'cases': roots,
            'outcome_telemetry': {name: telemetry([p for p in selected if outcome(p['delta']) == name], documents)
                                  for name in ('win', 'tie', 'loss')},
            'largest_consistent_wins': [r['case'] for r in sorted(roots, key=lambda r: -r['mean_root_normalized_gain']) if r['minimum_gain'] >= 0 and r['maximum_gain'] > 0][:8],
            'largest_consistent_losses': [r['case'] for r in sorted(roots, key=lambda r: r['mean_root_normalized_gain']) if r['maximum_gain'] <= 0 and r['minimum_gain'] < 0][:8]}
    return result


def training_heads(dataset, models):
    """Historical selected models on TRAIN only: quantify tail domination."""
    from . import scheduler as S, scheduler_data as D, scheduler_training as T
    data, manifest = D.load(dataset);part = data['train']
    rows = [r for r in manifest['cases'] if r['split'] == 'train']
    weights = T.panel_weights(part, rows)[..., None] * part['mask'] / np.maximum(part['mask'].sum(axis=-1, keepdims=True), 1)
    tail = part['y'][..., 0] > 16
    control = T.controls(part, rows)
    controls = {name: T.metrics(np.broadcast_to(value if value.ndim == 1 else value[None, :, None], part['y'].shape), part, rows)
                for name, value in control.items()}
    runs = []
    for seed in (0, 1, 2):
        p, m = S.load(Path(models) / f'seed-{seed}' / 'best');predicted = S.forward(p, part['x'])
        error = np.sum((predicted - part['y']) ** 2, axis=-1) * weights
        runs.append({'seed': seed, 'checkpoint': m['id'], 'train': T.metrics(predicted, part, rows),
                     'fraction_joint_error_on_targets_above_16': float(error[tail].sum() / max(error.sum(), 1e-20))})
    return {'scope': 'historically selected checkpoints; TRAIN diagnostics, no new fitting',
            'observations': int(part['mask'].sum()), 'tail_observations': int((tail * part['mask']).sum()),
            'tail_action_weight': float(weights[tail].sum()), 'controls': controls, 'runs': runs}


def replay_details(document):
    """Resolve selected target and variable choices, not just operation names."""
    from .. import kernel
    from ..actions import execute
    from ..contracts import Action, Budget
    budget = Budget(**document['budget']);current = kernel.decode(document['source_cbor'])
    conditions = kernel.conditions(current, budget);rows = []
    for step in document['trace']:
        action = Action.from_dict(step['action']);nodes = kernel.validate(current, budget)
        by_digest = {kernel.digest(n): n for n in nodes}
        target = by_digest[action.target]
        variable = by_digest.get(action.arguments.variable)
        before = kernel.ws.leaf_count(current)
        current = execute(current, action, budget=budget, conditions=conditions)
        if kernel.digest(current) != step['after']:raise ValueError('case replay endpoint differs')
        rows.append({'action_id': action.id, 'operation': operation(step['action']),
                     'target_is_source': action.target == action.source, 'target_leaves': kernel.ws.leaf_count(target),
                     'variable': kernel.text(variable) if variable is not None else None,
                     'before': before, 'after': kernel.ws.leaf_count(current)})
    if kernel.digest(current) != document['output_digest']:raise ValueError('case replay final endpoint differs')
    return rows
