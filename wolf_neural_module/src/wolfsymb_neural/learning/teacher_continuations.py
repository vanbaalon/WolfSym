"""Spend a sibling's existing continuation allowance on a checked teacher path.

Discovery is offline. Every sibling keeps the same configured action/state/time
allowance; following a supplied path consumes that allowance before native B2.
Unexecuted alternatives remain unknown, and coverage is always best-known.
"""
from dataclasses import replace
import time

from .. import kernel
from ..actions import StateCache, domain_digest, execute
from ..contracts import Action
from ..errors import ResourceLimit, VerificationError
from ..search.native import from_raw_action, native_limits
from ..serialization import digest_json
from .search_diagnostics import replay_guarded


def training_rows(source_rows, report):
    """Verified train improvements only; retain origins and all visited prefixes."""
    sources = {r['id']: r for r in source_rows}
    eligible = {r['case'] for r in report['paired'] if r['headroom']}
    for ident in sorted(eligible):
        row = sources[ident]
        if row['split'] != 'train' or row.get('evaluation_only'):
            raise ValueError('teacher augmentation accepts training only')
        candidates = [r for r in report['observations'] if r['case'] == ident and r['status'] == 'checked'
            and any(q['catalogue_compatible'] and q['all_steps_replayed'] for q in r['qualification'].values())]
        chosen = min(candidates, key=lambda r: (r['after'], r['steps'], r['method']))
        document = chosen['trace']
        replay_guarded(document)
        source = kernel.decode(row['expression_cbor'])
        if kernel.digest(source) != document['result']['source_digest']:
            raise VerificationError('teacher augmentation source differs')
        initial = tuple(document['initial_conditions'])
        if any(c not in initial for c in row.get('conditions', ())):
            raise VerificationError('teacher augmentation construction guards lost')
        from ..contracts import Budget
        budget = Budget(**document['result']['budget'])
        state = source
        states = [source]
        trace = document['result']['trace']
        memo = StateCache(budget)
        for raw in trace:
            state = execute(state, Action.from_dict(raw['action']), budget=budget, conditions=initial, memo=memo)
            states.append(state)
        for index, current in enumerate(states[:-1]):
            domain = {c['digest']: c for c in (*initial, *kernel.conditions(current, budget))}
            domain = tuple(domain[k] for k in sorted(domain))
            suffix = []
            for before, step in zip(states[index:], trace[index:]):
                action = replace(Action.from_dict(step['action']), domain_digest=domain_digest(before, domain, budget))
                suffix.append({**step, 'action': action.to_dict()})
            segments = list(row['provenance'].get('student_segments', ()))
            segments.append({'source_digest': kernel.digest(source), 'conditions': list(initial),
                'budget': document['result']['budget'], 'trace': trace[:index]})
            path_id = digest_json(document)
            yield {**row, 'id': digest_json(['strong-teacher-prefix/1', row['id'], path_id, index]),
                'expression_cbor': kernel.encode(current), 'conditions': domain, 'teacher_continuation': suffix,
                'provenance': {**row['provenance'], 'student_segments': segments, 'offline_teacher_method': chosen['method'],
                    'offline_teacher_path': path_id, 'teacher_prefix': index,
                    'offline_teacher_checkpoint': report['identity']['model_id'] if chosen['method'] == 'ns-s' else None}}


def guided_graph(session, expr, steps, *, budget, maximum, conditions):
    started = time.monotonic()
    maximum = max(1, min(maximum, budget.max_states))
    nodes, edges, attempts = [expr], [], []
    current = expr
    for step in steps:
        if len(edges) >= min(budget.max_actions, budget.max_depth) or len(nodes) >= maximum:
            break
        remaining = budget.seconds - (time.monotonic() - started)
        if remaining <= 0:
            raise ResourceLimit('teacher continuation wall time')
        expected = Action.from_dict(step['action'])
        with kernel.ws.time_limit(remaining):
            raw, _ = session.enumerate(current, native_limits(budget))
            live = next((a for a in raw if from_raw_action(a, budget, conditions) == expected), None)
            if live is None:
                raise VerificationError('teacher continuation is outside the configured catalogue/domain')
            tick = time.monotonic()
            child = session.apply(current, live['target'], live['operation'], native_limits(budget),
                live['subset'], live['variable'], live['inner_op'], live['coeff_op'])
            elapsed = time.monotonic() - tick
        if kernel.digest(child) != step['after']:
            raise VerificationError('teacher continuation endpoint differs')
        edges.append({**live, 'source_index': len(nodes)-1, 'target_index': len(nodes), 'seconds': elapsed})
        attempts.append({**live, 'source_index': len(nodes)-1, 'seconds': elapsed, 'status': 'exact',
                         'output_nodes': int(kernel.node_stats(child)[0])})
        nodes.append(child)
        current = child
    used = len(edges)
    remaining = replace(budget, seconds=max(0., budget.seconds-(time.monotonic()-started)),
        max_actions=max(0, budget.max_actions-used), max_depth=max(0, budget.max_depth-used),
        max_states=min(budget.max_states, max(1, maximum-used)))
    tail = session.graph(current, native_limits(remaining), max(1, maximum-used), 'best_first')
    for edge in tail['edges']:
        edges.append({**edge, 'source_index': edge['source_index']+used, 'target_index': edge['target_index']+used})
    for attempt in tail['attempts']:
        attempts.append({**attempt, 'source_index': attempt['source_index']+used})
    nodes.extend(tail['nodes'][1:])
    return {'nodes': nodes, 'edges': edges, 'attempts': attempts, 'complete': False,
        'timing_dependent': tail['timing_dependent'] or time.monotonic()-started > budget.seconds,
        'guided_actions': used, 'guided_work_charged': True}
