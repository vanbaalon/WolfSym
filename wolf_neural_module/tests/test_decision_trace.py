import json
import pytest
from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.search.native import available, search
from wolfsymb_neural.learning.deadline import DeadlineSolver

TRACING = available() and hasattr(kernel.ws._core.neural.Session, 'decision_trace')


@pytest.mark.skipif(not TRACING, reason='runtime 0.3.2 decision tracing')
def test_trace_is_bounded_serializable_and_disabled_by_default():
    e = kernel.parse('(x+y)^3+(x^2-1)/(x-1)')
    b = Budget(seconds=10, catalogue='v3', max_actions=24, max_candidates=4, max_subsets=4)
    base = kernel.ws._core.neural.Session(); base.search_profile('audit-lazy')
    control = search(e, budget=b, session=base)
    s = kernel.ws._core.neural.Session(); s.search_profile('audit-lazy'); s.decision_trace(10000, 1<<20, True)
    traced = search(e, budget=b, session=s)
    assert control.stats.decision_trace is None
    assert traced.value == control.value and traced.trace == control.trace
    assert traced.stats.actions_attempted == control.stats.actions_attempted
    log = traced.stats.decision_trace; json.dumps(traced.to_dict(), allow_nan=False)
    assert log['storage_bytes'] <= 1<<20 and log['omitted_events'] == 0
    assert log['state_encoding'] == 'base64-cbor'
    for event in log['events']:
        if 'state_cbor' in event:
            assert kernel.digest(kernel.decode(event['state_cbor'])) == event['source']
    assert {'attempt', 'result', 'exact_check', 'select'} <= {r['kind'] for r in log['events']}
    assert replay(traced.to_dict()) == traced.value
    s.clear(); s.decision_trace(1, 4096, True)
    bounded = search(e, budget=b, session=s).stats.decision_trace
    assert len(bounded['events']) <= 1 and bounded['omitted_events'] > 0


@pytest.mark.skipif(not TRACING, reason='runtime 0.3.2 decision tracing')
def test_isolated_trace_and_duplicate_verification_are_measured():
    with DeadlineSolver(profile='audit-lazy', trace_events=4096, trace_bytes=1<<20, capture_states=True) as solver:
        solver.warm()
        out = solver.solve_resident(kernel.parse('(x^2-1)/(x-1)'), budget=Budget(seconds=2, catalogue='v3', max_actions=24, max_candidates=4))
        assert out['worker_completed']
        stats = out['result']['stats']
        assert stats['decision_trace']['events']
        assert stats['independent_check_calls'] >= 1 and stats['callback_check_calls'] >= 1
        assert stats['callback_check_seconds'] > 0
        replay(out['result'])


@pytest.mark.parametrize('kwargs', [{'trace_events': 1}, {'trace_bytes': 1}, {'trace_events': -1},
                                   {'trace_events': 1, 'trace_bytes': 1<<25}, {'capture_states': 1}])
def test_invalid_trace_contract_is_rejected(kwargs):
    with pytest.raises(ValueError, match='trace bounds'):
        DeadlineSolver(**kwargs)
