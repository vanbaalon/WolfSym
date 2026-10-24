"""Checked finite-graph headroom and deadline-admitted anytime diagnostics.

An offline path selector knows the graph in advance. Its replay time excludes
discovery and is conditional headroom, never deployable or global-optimum evidence.
"""
from collections import deque
from dataclasses import asdict, replace
import base64
import json
import math
from pathlib import Path
import sqlite3
import time
from urllib.parse import quote

from .. import kernel
from ..actions import execute, StateCache
from ..contracts import Action, ActionArguments, Budget, Check, Goal, SimplifyResult, Statistics, Step
from ..errors import ResourceLimit, VerificationError
from ..serialization import digest_json, load_json
from ..search.native import native_limits, from_raw_action
from .multistep import GuardedChecker

VERSION = 'checked-search-diagnostics/1'


def best_path(root, edges, costs, max_depth):
    """Minimum observed cost, then shortest path, inside this directed graph."""
    if type(max_depth) is not int or max_depth < 0 or root not in costs:
        raise ValueError('invalid graph root/depth')
    forward = {}
    for edge in sorted(edges, key=lambda e: e['id']):
        if edge['source'] not in costs or edge['target'] not in costs:
            raise ValueError('edge endpoint absent')
        forward.setdefault(edge['source'], []).append(edge)
    paths = {root: ()}
    pending = deque([root])
    while pending:
        source = pending.popleft()
        if len(paths[source]) >= max_depth:
            continue
        for edge in forward.get(source, ()):
            if edge['target'] not in paths:
                paths[edge['target']] = (*paths[source], edge)
                pending.append(edge['target'])
    endpoint = min(paths, key=lambda n: (costs[n], len(paths[n]), n))
    return {'endpoint': endpoint, 'cost': costs[endpoint], 'path': paths[endpoint],
            'reachable_nodes': len(paths), 'optimality': 'observed_graph_only'}


def anytime(incumbents, before, seconds, target=None):
    """Integrate checked incumbent cost; late observations never improve the area."""
    if before < 1 or not math.isfinite(seconds) or seconds < 0:
        raise ValueError('invalid anytime scale/budget')
    events = sorted(incumbents, key=lambda r: r['seconds'])
    cost, previous, area = before, 0., 0.
    hit = 0. if target is not None and before <= target else None
    admitted = [{'seconds': 0., 'cost': before}]
    for event in events:
        tick, value = event['seconds'], event['cost']
        if not math.isfinite(tick) or tick < 0 or type(value) is not int or value < 1:
            raise ValueError('invalid incumbent')
        if tick > seconds:
            continue
        area += (tick - previous) * cost
        previous = tick
        if value < cost:
            cost = value
            admitted.append(dict(event))
            if hit is None and target is not None and cost <= target:
                hit = tick
    area += (seconds - previous) * cost
    return {'normalized_anytime_cost': area / (seconds * before) if seconds else 1.,
            'final_admitted_cost': cost, 'target_cost': target,
            'time_to_target_seconds': hit, 'target_reached': hit is not None,
            'incumbents': admitted}


class GraphArchive:
    """Read-only access to an existing checked garden; no parallel expression store."""
    def __init__(self, directory):
        self.directory = Path(directory)
        uri = 'file:' + quote(str((self.directory / 'garden.sqlite').resolve())) + '?mode=ro'
        self.db = sqlite3.connect(uri, uri=True)
        if self.db.execute("SELECT count(*) FROM jobs WHERE status='quarantined'").fetchone()[0]:
            self.db.close()
            raise VerificationError('quarantine blocks diagnostics/mining')
        self._nodes = {}

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.db.close()

    def node(self, identity):
        if identity not in self._nodes:
            from ..garden.store import GardenStore
            blob, domain, cost, check = self.db.execute(
                'SELECT blob,domain,cost,check_json FROM nodes WHERE id=?', (identity,)).fetchone()
            # Reuse the bounded content-addressed blob reader without opening a writer.
            reader = object.__new__(GardenStore)
            reader.blobs = self.directory / 'blobs'
            expr = kernel.decode(base64.b64encode(reader.read_blob(blob)).decode())
            domain, check = json.loads(domain), json.loads(check)
            if (digest_json({'expression': kernel.digest(expr), 'conditions': domain, 'schema': 'garden-state/1'}) != identity
                    or kernel.ws.leaf_count(expr) != cost or check.get('status') != 'passed' or check.get('points', 0) < 8):
                raise VerificationError('unchecked or corrupt graph node')
            if len(self._nodes) >= 1024:
                self._nodes.clear()
            self._nodes[identity] = (expr, tuple(domain), cost)
        return self._nodes[identity]

    def graph(self, family):
        row = self.db.execute('SELECT split,status,provenance FROM families WHERE id=?', (family,)).fetchone()
        if row is None or row[1] != 'admitted':
            raise VerificationError('family is not admitted')
        root = self.db.execute('SELECT root FROM seeds WHERE family=?', (family,)).fetchone()[0]
        edges = []
        for ident, source, target, raw, exact, modular, seconds in self.db.execute(
                'SELECT id,source,target,action,exact,modular,seconds FROM edges WHERE family=? ORDER BY id', (family,)):
            action = Action.from_dict(json.loads(raw))
            if (exact != 1 or json.loads(modular)['status'] not in ('passed', 'not_sampled')
                    or ident != digest_json({'family': family, 'source': source, 'action': action.id, 'target': target})):
                raise VerificationError('unchecked or corrupt graph edge')
            edges.append({'id': ident, 'source': source, 'target': target, 'action': action, 'seconds': seconds})
        nodes = {root} | {e[k] for e in edges for k in ('source', 'target')}
        costs = {n: self.db.execute('SELECT cost FROM nodes WHERE id=?', (n,)).fetchone()[0] for n in nodes}
        return {'family': family, 'split': row[0], 'provenance': json.loads(row[2]), 'root': root, 'edges': edges, 'costs': costs}


def signature(action):
    """Candidate correspondence ignores stored domains, which are checked separately."""
    return action.source, action.target, action.operation, action.arguments


def replay_known_path(archive, graph, path, budget, *, visible_domain_only=False):
    """Replay an offline selected path only while every move is in the live catalogue."""
    started = time.monotonic()
    expr, initial, before = archive.node(graph['root'])
    if type(visible_domain_only) is not bool:raise ValueError('visible-domain option must be boolean')
    if visible_domain_only:initial = kernel.conditions(expr, budget)
    checker = GuardedChecker(expr, [kernel.decode(c['expression_cbor']) for c in initial], budget, point_count=8)
    session = kernel.ws._core.neural.Session()
    state, source_node, trace = expr, graph['root'], []
    best, best_trace, best_cost = expr, (), before
    stats = Statistics()
    reason, coverage = 'known_path_complete', True

    def deadline():
        if time.monotonic() - started >= budget.seconds:
            raise ResourceLimit('wall_time')

    try:
        for edge in path:
            deadline()
            if len(trace) >= budget.max_depth or stats.actions_attempted >= budget.max_actions:
                reason = 'resource_limit'
                stats.budget_limit = 'max_depth' if len(trace) >= budget.max_depth else 'max_actions'
                break
            if edge['source'] != source_node:
                raise VerificationError('disconnected offline path')
            with kernel.ws.time_limit(max(1e-9, budget.seconds - (time.monotonic() - started))):
                candidates, complete = session.enumerate(state, native_limits(budget))
                stats.enumeration_complete &= complete
                # Structural IDs are immutable and owning. Hash each source,
                # target and variable once, rather than rewalking every guard
                # document for each candidate merely to test correspondence.
                digests = {}
                def digest(e):
                    if e not in digests:
                        digests[e] = kernel.digest(e)
                    return digests[e]
                live = {(digest(a['source']), digest(a['target']), a['operation'],
                    ActionArguments(tuple(a['subset']), digest(a['variable']) if a['variable'] is not None else '',
                                    a['inner_op'], a['coeff_op'])): a for a in candidates}
                if signature(edge['action']) not in live:
                    coverage = False
                    reason = 'known_action_outside_catalogue'
                    break
                deadline()
                stats.actions_attempted += 1
                tick = time.monotonic()
                raw_action = live[signature(edge['action'])]
                action = from_raw_action(raw_action, budget, initial)
                child = session.apply(state, raw_action['target'], raw_action['operation'], native_limits(budget),
                    raw_action['subset'], raw_action['variable'], raw_action['inner_op'], raw_action['coeff_op'])
                stats.apply_call_seconds += time.monotonic() - tick
                expected, _, cost = archive.node(edge['target'])
                if child != expected:
                    raise VerificationError('known-path exact replay differs')
                tick = time.monotonic()
                checker.check(child)
                stats.checker_seconds += time.monotonic() - tick
                deadline()
            trace.append(Step(action, kernel.digest(child)))
            state, source_node = child, edge['target']
            stats.states_checked += 1
            stats.max_depth_reached = max(stats.max_depth_reached, len(trace))
            if cost < best_cost:
                best, best_cost, best_trace = child, cost, tuple(trace)
                stats.improvements.append({'seconds': time.monotonic() - started, 'cost': cost, 'depth': len(trace)})
    except (ResourceLimit, kernel.ws.errors.TimeBudgetExceeded) as error:
        reason = 'budget_exhausted'
        stats.budget_limit = 'wall_time' if isinstance(error, kernel.ws.errors.TimeBudgetExceeded) else str(error)
    stats.elapsed_seconds = time.monotonic() - started
    stats.budget_overrun_seconds = max(0., stats.elapsed_seconds - budget.seconds)
    conditions = {c['digest']: c for c in (*initial, *kernel.conditions(best, budget))}
    evidence = Check(True, 'true', 'exact', 'guarded-fraction/1' if best_trace else 'identity', 8 if best_trace else 0)
    if visible_domain_only:
        from ..check import verify
        evidence = verify(expr, best, budget=budget)
        if not evidence.accepted:raise VerificationError('public-domain path independent check failed')
    result = SimplifyResult(best, best_trace, before, best_cost,
        evidence,
        tuple(conditions[k] for k in sorted(conditions)), stats, reason, Goal(), 'offline_known_path', False,
        kernel.encode(expr), kernel.digest(expr), budget, True, 'observed_graph_only', kernel.encode(best))
    document = {'result': result.to_dict(), 'initial_conditions': list(initial), 'catalogue_compatible': coverage,
            'offline_discovery_excluded': True, 'deployable_speed_claim': False,
            'execution_backend': 'native_checked_primitive',
            'all_steps_replayed': len(trace) == len(path)}
    document['result']['stats']['elapsed_seconds'] = time.monotonic() - started
    document['result']['stats']['budget_overrun_seconds'] = max(0., document['result']['stats']['elapsed_seconds'] - budget.seconds)
    return document


def replay_guarded(document):
    """Independent replay for research paths with preserved construction guards."""
    result = document['result']
    budget = Budget(**result['budget'])
    initial = kernel.decode(result['source_cbor'])
    conditions = tuple(document['initial_conditions'])
    by_id = {}
    for condition in conditions:
        guard = kernel.decode(condition['expression_cbor'])
        if (condition['kind'] != 'nonzero' or kernel.digest(guard) != condition['digest']
                or kernel.text(guard) != condition['expression'] or guard.context != initial.context
                or condition['digest'] in by_id):
            raise VerificationError('invalid preserved domain')
        by_id[condition['digest']] = condition
    if any(by_id.get(c['digest']) != c for c in kernel.conditions(initial, budget)):
        raise VerificationError('visible input guards lost')
    if kernel.digest(initial) != result['source_digest']:
        raise VerificationError('input digest differs')
    checker = GuardedChecker(initial, [kernel.decode(c['expression_cbor']) for c in conditions], budget)
    current = initial
    memo = StateCache(budget)
    for step in result['trace']:
        current = execute(current, Action.from_dict(step['action']), budget=budget, conditions=conditions, memo=memo)
        if kernel.digest(current) != step['after']:
            raise VerificationError('guarded trace target differs')
    checker.check(current)
    expected = {c['digest']: c for c in (*conditions, *kernel.conditions(current, budget))}
    if (kernel.digest(current) != result['output_digest'] or current != kernel.decode(result['output_cbor'])
            or kernel.ws.leaf_count(current) != result['complexity_after']
            or kernel.ws.leaf_count(initial) != result['complexity_before']
            or list(result['conditions']) != [expected[k] for k in sorted(expected)]):
        raise VerificationError('guarded trace result or domain differs')
    return current


def balanced_cases(manifest, split, maximum):
    groups = {}
    for row in sorted(manifest['cases'], key=lambda r: r['id']):
        if row['split'] == split and 'tensors' in row:
            groups.setdefault(row['component'], []).append(row)
    return [group[i] for i in range(max(map(len, groups.values()), default=0))
            for _, group in sorted(groups.items()) if i < len(group)][:maximum]
