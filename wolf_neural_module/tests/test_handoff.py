from dataclasses import replace

import pytest

from wolfsymb_neural import kernel, Budget, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.learning.handoff import normalize
from wolfsymb_neural.search.native import available, search

NATIVE = available() and kernel.ws._core.neural.capabilities().get('handoff') == 'deterministic-plateau/1'


def test_handoff_configuration_and_explicit_native_selection():
    assert normalize(None) is None and normalize(True)['stall_actions'] == 16
    for bad in (False, [], {'unknown': 1}, {'stall_actions': 0}, {'stall_actions': True},
                {'stall_seconds': -1}, {'min_remaining': float('nan')}, {'reprice': 1025}):
        with pytest.raises(ValueError):normalize(bad)
    for kwargs in ({'handoff': True}, {'strategy': 'neural', 'backend': 'python', 'handoff': True}):
        with pytest.raises(ValueError):simplify(kernel.parse('x+y'), **kwargs)
    for kwargs in ({'handoff': True}, {'checkpoint': 'x', 'handoff': True},
                   {'checkpoint': 'x', 'profile': 'audit-lazy', 'handoff': True, 'oracle_mode': 'priority'}):
        with pytest.raises(ValueError):DeadlineSolver(**kwargs)


def checkpoint(path):
    parameters = M.initialize(width=0,catalogue='v3')
    parameters['input.w'].fill(0);parameters['input.b'][:] = [.05,-30,0]
    parameters['input.w'][384+3,0] = .8
    M.save(path,parameters,width=0)


@pytest.mark.skipif(not NATIVE, reason='optional native handoff')
def test_public_handoff_waits_then_uses_one_checked_search(tmp_path):
    checkpoint(tmp_path);expr = kernel.parse('(x+y)^3+1/(x+1)')
    budget = Budget(seconds=3,catalogue='v3',max_actions=48,max_states=128,max_candidates=4,max_subsets=4)
    policy = M.ControllerPolicy(tmp_path,amortized=False)
    waiting = simplify(expr,strategy='neural',model=policy,backend='native',budget=budget,handoff={'stall_actions':1000000})
    session = kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    baseline = search(expr,budget=budget,session=session)
    assert waiting.stats.handoff_status == 'waiting' and waiting.stats.controller_calls == 0
    assert waiting.value == baseline.value
    assert [s.action.id for s in waiting.trace] == [s.action.id for s in baseline.trace]
    result = simplify(expr,strategy='neural',model=policy,backend='native',budget=budget,
                      handoff={'stall_actions':2,'stall_seconds':0,'min_remaining':0,'reprice':8})
    assert result.stats.handoff_status == 'active' and result.stats.handoff_actions >= 2
    assert 0 < result.stats.handoff_scored <= 8 and result.stats.handoff_repriced > 0
    assert result.stats.actions_attempted <= budget.max_actions
    assert replay(result.to_dict()) == result.value and result.check.accepted
    zero = simplify(expr,strategy='neural',model=policy,backend='native',budget=replace(budget,seconds=0),handoff=True)
    assert zero.value == expr and zero.stats.controller_calls == 0


@pytest.mark.skipif(not NATIVE, reason='optional native handoff')
def test_handoff_checkpoint_failure_keeps_checked_b2_fallback(tmp_path):
    checkpoint(tmp_path)
    _,manifest = M.load(tmp_path);weights = tmp_path / manifest['weights']['file'];weights.write_bytes(weights.read_bytes()[:-4])
    expr = kernel.parse('(x^2-1)/(x-1)')
    result = simplify(expr,strategy='neural',model=tmp_path,backend='native',budget=Budget(seconds=3,catalogue='v3'),handoff=True)
    assert result.stats.handoff_status == 'model_unavailable' and result.fallback_reason
    assert result.check.accepted and replay(result.to_dict()) == result.value


@pytest.mark.skipif(not NATIVE, reason='optional native handoff')
def test_isolated_handoff_does_not_carry_plateau_state_between_requests(tmp_path):
    checkpoint(tmp_path);expr = kernel.parse('(x+y)^3+1/(x+1)')
    budget = Budget(seconds=3,catalogue='v3',max_actions=32,max_candidates=4,max_subsets=4)
    with DeadlineSolver(tmp_path,profile='audit-lazy',reserve_every=4,reuse_admission=True,
                        handoff={'stall_actions':2,'stall_seconds':0,'min_remaining':0,'reprice':8}) as solver:
        first = solver.solve_resident(expr,budget=budget);second = solver.solve_resident(expr,budget=budget)
    for record in (first,second):
        assert record['worker_completed'] and record['result']['stats']['handoff_status'] == 'active'
        assert replay(record['result']) == kernel.decode(record['result']['output_cbor'])
        assert record['result']['stats']['actions_attempted'] <= budget.max_actions
    assert first['result']['stats']['handoff_actions'] == second['result']['stats']['handoff_actions']
