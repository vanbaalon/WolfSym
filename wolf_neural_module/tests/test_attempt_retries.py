from collections import Counter

import pytest

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import attempts as A, controller as M
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.search.native import available, native_limits, search

NATIVE = available() and kernel.ws._core.neural.capabilities().get('attempt_retries') == 'bounded-deferral/1'


def test_retry_configuration_requires_active_caps_and_valid_bounds():
    value = A.normalize({'seconds': .05, 'retry': {}})
    assert value['retry'] == {'seconds': .2, 'fraction': .75, 'every': 4, 'max_pending': 64}
    assert A.normalize(value) == value
    for settings in ({}, {'unknown': 1}, {'every': 0}, {'every': True}, {'max_pending': 1025},
                     {'seconds': float('inf')}, {'seconds': 0, 'fraction': 0}):
        cap = {'retry': settings} if not settings else {'seconds': .05, 'retry': settings}
        with pytest.raises(ValueError): A.normalize(cap)
    with pytest.raises(ValueError): DeadlineSolver(profile='legacy', attempt_limit=value)


@pytest.mark.skipif(not NATIVE, reason='optional bounded native retries')
def test_retry_recovers_an_exact_child_without_resetting_action_or_depth_limits():
    expr = kernel.parse('(x^2-1)/(x-1)')
    budget = Budget(seconds=3, catalogue='v3', max_actions=3, max_depth=1, max_candidates=1, max_subsets=0)
    session = kernel.ws._core.neural.Session()
    session.search_profile('audit-lazy')
    session.decision_trace(10000, 8 << 20)
    raw, _ = session.enumerate(expr, native_limits(budget))
    session.pending_oracle([next(a for a in raw if a['target'] == expr and a['operation'] == 'factor')])
    out = search(expr, budget=budget, session=session,
                 attempt_limit={'seconds': 1e-9, 'retry': {'seconds': 1, 'every': 1, 'max_pending': 2}})
    assert out.stats.attempt_retries == out.stats.retry_successes == out.stats.retry_improvements == 1
    assert out.stats.actions_attempted == 3 and out.stats.max_depth_reached == 1
    assert out.complexity_after < out.complexity_before and not out.search_complete
    assert replay(out.to_dict()) == out.value
    events = out.stats.decision_trace['events']
    ids = [e['action_id'] for e in events if e['kind'] == 'attempt']
    assert ids[0] == ids[2] and ids[0] != ids[1]
    assert max(Counter(ids).values()) == 2
    # Installing plain limits on a reused session explicitly disables retries.
    A.install(session, A.normalize({'seconds': 1e-9}))
    session.clear()
    no_retry = search(expr, budget=budget, session=session)
    assert no_retry.stats.attempt_retries == no_retry.stats.retry_deferred == 0


@pytest.mark.skipif(not NATIVE, reason='optional bounded native retries')
def test_public_and_isolated_retries_keep_checked_results_and_request_local_queues(tmp_path):
    p = M.initialize(width=0, catalogue='v3')
    p['input.w'].fill(0)
    p['input.b'][:] = [1, -30, 0]
    M.save(tmp_path, p, width=0)
    broken = tmp_path / 'missing'
    broken.mkdir()
    (broken / 'checkpoint.json').write_bytes((tmp_path / 'checkpoint.json').read_bytes())
    expr = kernel.parse('(x^2-1)/(x-1)')
    budget = Budget(seconds=3, catalogue='v3', max_actions=32, max_depth=2, max_candidates=2, max_subsets=0)
    cap = {'seconds': 1e-9, 'retry': {'seconds': .2, 'fraction': .75, 'every': 1, 'max_pending': 2}}
    for strategy, options in (('b2', {}), ('neural', {'model': tmp_path}), ('neural', {'model': tmp_path / 'missing'})):
        out = simplify(expr, backend='native', strategy=strategy, budget=budget, attempt_limit=cap, **options)
        assert out.stats.attempt_retries > 0 and out.stats.retry_pending_peak <= 2
        assert out.stats.actions_attempted <= budget.max_actions and out.stats.max_depth_reached <= budget.max_depth
        assert out.check.accepted and replay(out.to_dict()) == out.value
    with DeadlineSolver(tmp_path, profile='audit-lazy', handoff={'on_timeout': True},
                        attempt_limit=cap, reuse_admission=True) as solver:
        first = solver.solve_resident(expr, budget=budget)
        second = solver.solve_resident(expr, budget=budget)
    for envelope in (first, second):
        result = envelope['result']
        assert envelope['worker_completed'] and result['stats']['attempt_retries'] > 0
        assert result['stats']['actions_attempted'] <= budget.max_actions
        assert replay(result) == kernel.decode(result['output_cbor'])
    assert first['result']['stats']['retry_deferred'] == second['result']['stats']['retry_deferred']
