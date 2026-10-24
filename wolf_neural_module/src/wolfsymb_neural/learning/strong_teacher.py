"""Train-only, checked teacher discovery; offline effort is never a speed claim.

Teachers use existing search implementations. Saved paths retain construction
guards, remove cycles, and qualify against the student's actual action catalogue.
Only qualification replays exclude discovery time.
"""
from dataclasses import asdict, replace
import time

from .. import kernel
from ..actions import StateCache, domain_digest, execute
from ..contracts import Action, Step
from ..errors import VerificationError
from ..serialization import digest_json
from .multistep import GuardedChecker, erase_cycles
from .search_diagnostics import replay_known_path, replay_guarded

VERSION = 'strong-teacher/1'


def select_train(rows, maximum=24, minimum_leaves=100):
    """Ancestry round robin, larger inputs first; no solver outcomes consulted."""
    if type(maximum) is not int or maximum < 1:
        raise ValueError('positive teacher case count required')
    groups = {}
    seen = set()
    for row in rows:
        if row['split'] != 'train' or row.get('evaluation_only'):
            raise ValueError('strong teachers accept training inputs only')
        if row['id'] in seen:
            raise ValueError('duplicate teacher source')
        seen.add(row['id'])
        size = kernel.ws.leaf_count(kernel.decode(row['expression_cbor']))
        if size >= minimum_leaves:
            groups.setdefault(row['component'], []).append((size, row))
    for group in groups.values():
        group.sort(key=lambda p: (-p[0], p[1]['id']))
    return [group[i][1] for i in range(max(map(len, groups.values()), default=0))
            for _, group in sorted(groups.items()) if i < len(group)][:maximum]


class CheckedPath:
    """Owning ephemeral archive implementing the existing path-replay interface."""
    def __init__(self, row, result):
        if row['split'] != 'train' or row.get('evaluation_only'):
            raise ValueError('teacher path crossed training boundary')
        expr = kernel.decode(row['expression_cbor'])
        if kernel.digest(expr) != result.source_digest:
            raise VerificationError('teacher input differs')
        budget = result.budget
        items = {c['digest']: c for c in (*row.get('conditions', ()), *kernel.conditions(expr, budget))}
        conditions = tuple(items[k] for k in sorted(items))
        # Validate preserved guards before using them for identities or checks.
        for c in conditions:
            g = kernel.decode(c['expression_cbor'])
            if c['kind'] != 'nonzero' or kernel.digest(g) != c['digest'] or kernel.text(g) != c['expression'] or g.context != expr.context:
                raise VerificationError('invalid teacher construction guard')
        checker = GuardedChecker(expr, [kernel.decode(c['expression_cbor']) for c in conditions], budget, point_count=8)
        checker.check(expr)
        states, actions = [expr], []
        current = expr
        memo = StateCache(budget)
        visible = kernel.conditions(expr, budget)
        for step in result.trace:
            # Validate the original source-bound action before rebinding domains.
            child = execute(current, step.action, budget=budget, conditions=visible, memo=memo)
            if kernel.digest(child) != step.after:
                raise VerificationError('teacher step replay differs')
            action = replace(step.action, domain_digest=domain_digest(current, conditions, budget))
            if execute(current, action, budget=budget, conditions=conditions, memo=memo) != child:
                raise VerificationError('teacher guard rebinding differs')
            checker.check(child)
            states.append(child)
            actions.append(action)
            current = child
        if current != result.value or kernel.ws.leaf_count(current) != result.complexity_after:
            raise VerificationError('teacher endpoint differs')
        states, actions, self.cycles_removed = erase_cycles(states, actions)
        self.conditions = conditions
        self.nodes = {}
        ids = []
        for state in states:
            domain = {c['digest']: c for c in (*conditions, *kernel.conditions(state, budget))}
            domain = tuple(domain[k] for k in sorted(domain))
            ident = digest_json({'expression': kernel.digest(state), 'conditions': domain, 'schema': 'garden-state/1'})
            self.nodes[ident] = (state, domain, kernel.ws.leaf_count(state))
            ids.append(ident)
        self.edges = [{'id': digest_json([VERSION, row['id'], i, a.id]), 'source': ids[i],
                       'target': ids[i+1], 'action': a, 'seconds': 0.}
                      for i, a in enumerate(actions)]
        self.graph = {'root': ids[0], 'edges': self.edges, 'costs': {k: v[2] for k, v in self.nodes.items()}}

    def node(self, ident):
        return self.nodes[ident]

    def qualify(self, budget):
        document = replay_known_path(self, self.graph, self.edges, budget)
        replay_guarded(document)
        return document

    def document(self, result):
        """A replayable discovery observation; no per-edge timing is invented."""
        out = result.to_dict()
        out['trace'] = [Step(e['action'], kernel.digest(self.node(e['target'])[0])).to_dict() for e in self.edges]
        endpoint, domain, cost = self.node(self.edges[-1]['target'] if self.edges else self.graph['root'])
        out.update(conditions=list(domain), output_cbor=kernel.encode(endpoint), output_digest=kernel.digest(endpoint), complexity_after=cost)
        document = {'result': out, 'initial_conditions': list(self.conditions),
                    'offline_discovery_excluded': False, 'deployable_speed_claim': False,
                    'cycles_removed': self.cycles_removed, 'per_edge_discovery_times_available': False}
        replay_guarded(document)
        return document


def discover(row, budget, *, method='b2', policy=None):
    if row['split'] != 'train' or row.get('evaluation_only'):
        raise ValueError('teacher discovery accepts training inputs only')
    expr = kernel.decode(row['expression_cbor'])
    tick = time.monotonic()
    if method == 'ns-s':
        from .search import search
        policy.clear()
        result = search(expr, model=policy, budget=budget)
    elif method in ('b2', 'b3'):
        from ..search.native import search
        result = search(expr, budget=budget, strategy=method)
    else:
        raise ValueError('unsupported teacher method')
    discovery = time.monotonic() - tick
    path = CheckedPath(row, result)
    return path, result, {'method': method, 'discovery_seconds': discovery,
        'discovery_budget': asdict(budget), 'steps': len(path.edges), 'cycles_removed': path.cycles_removed,
        'before': result.complexity_before, 'after': result.complexity_after,
        'stats': asdict(result.stats), 'fallback': getattr(result, 'fallback_reason', None),
        'trace': path.document(result), 'globally_optimal': False}
