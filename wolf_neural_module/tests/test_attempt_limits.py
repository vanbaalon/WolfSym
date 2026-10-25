from dataclasses import replace

import pytest

from wolfsymb_neural import kernel, Budget, simplify
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import attempts as A, controller as M
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.search.native import available

NATIVE=available() and kernel.ws._core.neural.capabilities().get('attempt_limits')=='cooperative-per-attempt/1'


def test_attempt_configuration_is_explicit_and_bounded():
    assert A.normalize(None) is None and A.normalize({})=={'seconds':0,'fraction':0}
    for value in (True,[],{'unknown':1},{'seconds':-1},{'fraction':1.1},{'seconds':float('nan')},{'fraction':True}):
        with pytest.raises(ValueError):A.normalize(value)
    with pytest.raises(ValueError):simplify(kernel.parse('x+y'),backend='python',attempt_limit={'seconds':.01})
    with pytest.raises(ValueError):simplify(kernel.parse('x+y'),strategy='b4',attempt_limit={'seconds':.01})
    with pytest.raises(ValueError):DeadlineSolver('x',profile='audit-lazy',handoff={'on_timeout':True})


@pytest.mark.skipif(not NATIVE,reason='optional native attempt limits')
def test_public_capped_b2_replays_and_remains_retryable():
    expr=kernel.parse('(x^2-1)/(x-1)');budget=Budget(seconds=2,catalogue='v3',max_actions=8,max_candidates=2)
    capped=simplify(expr,backend='native',budget=budget,attempt_limit={'seconds':1e-9})
    assert capped.stats.attempt_timeouts>0 and not capped.search_complete
    assert capped.check.accepted and replay(capped.to_dict())==capped.value
    retry=simplify(expr,backend='native',budget=budget)
    assert retry.complexity_after<retry.complexity_before and retry.stats.attempt_timeouts==0
    zero=simplify(expr,backend='native',budget=replace(budget,seconds=0),attempt_limit={'fraction':.25})
    assert zero.value==expr and zero.stats.actions_attempted==0


@pytest.mark.skipif(not NATIVE,reason='optional native attempt limits')
def test_timeout_handoff_has_the_same_public_and_isolated_contract(tmp_path):
    p=M.initialize(width=0,catalogue='v3');p['input.w'].fill(0);p['input.b'][:]=[1,-30,0];M.save(tmp_path,p,width=0)
    expr=kernel.parse('(x+y)^3');budget=Budget(seconds=2,catalogue='v3',max_actions=2)
    handoff={'stall_actions':1000000,'stall_seconds':3600,'min_remaining':0,'reprice':8,'on_timeout':True}
    cap={'seconds':1e-9,'fraction':.25}
    direct=simplify(expr,strategy='neural',backend='native',model=tmp_path,budget=budget,handoff=handoff,attempt_limit=cap)
    assert direct.stats.handoff_reason=='attempt_timeout' and direct.stats.handoff_actions==1
    assert direct.stats.actions_attempted==2 and replay(direct.to_dict())==direct.value
    with DeadlineSolver(tmp_path,profile='audit-lazy',handoff=handoff,attempt_limit=cap,reuse_admission=True) as solver:
        result=solver.solve_resident(expr,budget=budget)
    assert result['worker_completed'] and result['result']['stats']['handoff_reason']=='attempt_timeout'
    assert result['result']['stats']['actions_attempted']==2
    assert replay(result['result'])==kernel.decode(result['result']['output_cbor'])
