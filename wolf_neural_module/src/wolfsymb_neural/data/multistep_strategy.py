"""Authored multi-step strategies bound to replayable v2 catalogue actions.

A strategy is written by its author as a sequence of (target subexpression,
operation, arguments) steps. Each step becomes an exact v2 Action (source,
target, operation, arguments, domain digests) and runs through the module's
own executor, which checks every transformation exactly at the changed
subtree. The endpoint of the strategy is the example's reference, so every
reference is reachable by a replayable trace.
"""
import time

from .. import kernel
from ..actions import StateCache, domain_digest, enumerate_actions, execute
from ..contracts import ACTION_V2, Action, ActionArguments, Budget
from ..measures import leaf_count

BUDGET = Budget(catalogue='v2', max_nodes=400_000, max_terms=400_000, max_coefficient_bits=1 << 17,
                max_power=256, max_subsets=64, max_candidates=4096, max_depth=64)
ONE_SHOT = ('cancel', 'together', 'factor', 'expand', 'factor_content')


def has(node, symbol):
    return symbol in kernel.ws.free_symbols(node)


def den_factors(term):
    """Structural denominator factors: bases carrying negative integer powers."""
    factors = term.args if term.kind == 'mul' else (term,)
    return {f.args[0] for f in factors if f.kind == 'pow' and f.args[1].kind == 'number'
            and kernel.rational_value(f.args[1]) < 0}


class Strategy:
    """Apply authored steps to the current state; nodes are located by value."""

    def __init__(self, expr, conditions):
        self.initial = self.state = expr
        self.conditions = list(conditions)
        self.memo = StateCache(BUDGET)
        self.steps = []

    # ------------------------------------------------------------ selectors
    @property
    def root(self):
        return self.state

    def nodes(self):
        return [n for n in reversed(self.memo.nodes(self.state)) if n.kind in {'add', 'mul', 'pow'}]

    def find(self, predicate):
        for node in self.nodes():
            if predicate(node): return node
        raise ValueError('strategy target not found in current state')

    def term(self, predicate, within=None):
        node = within or self.state
        for arg in node.args:
            if predicate(arg): return arg
        raise ValueError('strategy term not found')

    # ---------------------------------------------------------- operations
    def apply(self, target, operation, *, terms=None, variable=None, inner='', coeff='', note=''):
        if target not in self.memo.nodes(self.state): raise ValueError('target is not a node of the current state')
        subset = ()
        if terms is not None:
            pick = terms if callable(terms) else (lambda a, wanted=tuple(terms): a in wanted)
            subset = tuple(i for i, a in enumerate(target.args) if pick(a))
            if len(subset) < 2: raise ValueError('merge needs at least two selected terms')
        arguments = ActionArguments(subset=subset, variable=kernel.digest(variable) if variable is not None else '',
                                    inner_op=inner or ('together' if operation == 'merge_terms' else ''), coeff_op=coeff)
        action = Action(self.memo.digest(self.state), self.memo.digest(target), operation, ACTION_V2, arguments,
                        self.memo.domain(self.state, self.conditions))
        before = leaf_count(self.state, BUDGET)
        after_state = execute(self.state, action, budget=BUDGET, memo=self.memo, conditions=self.conditions)
        if after_state == self.state: raise ValueError(f'step {operation} changed nothing')
        after = leaf_count(after_state, BUDGET)
        self.steps.append({'action': action.to_dict(), 'after': kernel.digest(after_state), 'operation': operation,
                           'note': note, 'leaves_before': before, 'leaves_after': after})
        self.state = after_state
        return after_state

    def merge(self, target, terms, note=''): return self.apply(target, 'merge_terms', terms=terms, note=note)
    def together(self, target, note=''): return self.apply(target, 'together', note=note)
    def cancel(self, target, note=''): return self.apply(target, 'cancel', note=note)
    def factor(self, target, note=''): return self.apply(target, 'factor', note=note)
    def expand(self, target, note=''): return self.apply(target, 'expand', note=note)
    def content(self, target, note=''): return self.apply(target, 'factor_content', note=note)
    def num(self, target, inner, note=''): return self.apply(target, 'num', inner=inner, note=note)
    def den(self, target, inner, note=''): return self.apply(target, 'den', inner=inner, note=note)
    def collect(self, target, variable, coeff='', note=''): return self.apply(target, 'collect', variable=variable, coeff=coeff, note=note)
    def apart(self, target, variable, note=''): return self.apply(target, 'apart', variable=variable, note=note)


def teach(initial, conditions, *, seconds=60., max_states=400, strategies=('b2', 'b3')):
    """Bounded native teacher search; every returned trace is re-executed in Python.

    Returns (final_state, steps, source) for the smallest checked endpoint; steps use
    the same record format as Strategy.steps. Native results are never trusted alone:
    the Python executor re-checks each step exactly at its changed subtree.
    """
    from ..search import native
    from ..contracts import Goal
    best = None
    for strategy in strategies:
        budget = Budget(catalogue='v2', seconds=seconds, max_states=max_states, max_actions=40000, max_depth=12,
                        max_candidates=512, max_subsets=32, max_nodes=400_000, max_terms=400_000,
                        max_coefficient_bits=1 << 17, max_power=256, growth_factor=8.)
        result = native.search(initial, goal=Goal(), budget=budget, strategy=strategy)
        if not result.trace: continue
        memo, state, steps = StateCache(BUDGET), initial, []
        for step in result.trace:
            before = leaf_count(state, BUDGET)
            state = execute(state, step.action, budget=BUDGET, memo=memo, conditions=conditions)
            if kernel.digest(state) != step.after: raise ValueError('native step disagrees with the Python executor')
            steps.append({'action': step.action.to_dict(), 'after': step.after, 'operation': step.action.operation,
                          'note': f'teacher {strategy}', 'leaves_before': before, 'leaves_after': leaf_count(state, BUDGET)})
        key = (leaf_count(state, BUDGET), len(steps))
        label = f'native_{strategy}_states{max_states}_stop={result.stop_reason}' + (f'_limit={result.stats.budget_limit}' if result.stats.budget_limit else '')
        if best is None or key < best[0]: best = (key, state, steps, label)
    return (best[1], best[2], best[3]) if best else (initial, [], 'none')


def replay(initial, conditions, steps):
    """Independent re-execution of a recorded trace from its source."""
    memo, state = StateCache(BUDGET), initial
    for step in steps:
        action = Action.from_dict(step['action'])
        state = execute(state, action, budget=BUDGET, memo=memo, conditions=conditions)
        if kernel.digest(state) != step['after']: raise ValueError('replayed step endpoint mismatch')
    return state


def difficulty(initial, final, conditions, *, seconds=20.):
    """How much a single operation could achieve, versus the authored path."""
    one_shot = {}
    for operation in ONE_SHOT:
        try: one_shot[operation] = leaf_count(kernel.transform(initial, operation, ActionArguments(), BUDGET.max_terms), BUDGET)
        except Exception: one_shot[operation] = None
    try: one_shot['factor_after_cancel'] = leaf_count(kernel.ws.factor(kernel.ws.cancel(initial)), BUDGET)
    except Exception: one_shot['factor_after_cancel'] = None
    started = time.monotonic(); best_single, tried, enumerated, time_capped = None, 0, True, False
    memo = StateCache(BUDGET); actions = ()
    try:
        actions, enumerated = enumerate_actions(initial, budget=BUDGET, memo=memo, conditions=conditions)
        for action in actions:
            if time.monotonic()-started > seconds: time_capped = True; break
            try: child = execute(initial, action, budget=BUDGET, memo=memo, conditions=conditions)
            except Exception: continue
            tried += 1; cost = leaf_count(child, BUDGET)
            best_single = cost if best_single is None else min(best_single, cost)
    except Exception: time_capped = True
    final_leaves, initial_leaves = leaf_count(final, BUDGET), leaf_count(initial, BUDGET)
    best_one_shot = min((v for v in one_shot.values() if v is not None), default=None)
    return {'initial_leaves': initial_leaves, 'final_leaves': final_leaves, 'one_shot_root': one_shot,
            'best_one_shot_root': best_one_shot, 'best_single_action': best_single, 'single_actions_tried': tried,
            'single_actions_enumerated': len(actions), 'catalogue_enumeration_complete': enumerated,
            'single_action_scan_complete': not time_capped,
            'beats_one_shot': best_one_shot is not None and final_leaves < best_one_shot,
            'beats_single_action': best_single is not None and final_leaves < best_single,
            'improves_input': final_leaves < initial_leaves}
