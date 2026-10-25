import pytest

from wolfsymb_neural import Budget, kernel
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.search.native import available, search

NATIVE=available() and kernel.ws._core.neural.capabilities().get('proposal_memoization')=='owned-denominators/1'


def test_memoization_requires_explicit_boolean():
    for value in ('yes',1,[],None):
        with pytest.raises(ValueError):DeadlineSolver(proposal_memoization=value)


@pytest.mark.skipif(not NATIVE,reason='native owned denominator memoization')
def test_memoized_fixed_work_and_isolated_results_replay():
    expr=kernel.parse('1/(x+y)+1/(x+z)+1/(y+z)')
    budget=Budget(seconds=3,catalogue='v3',max_actions=64,max_candidates=8,max_subsets=8)
    results=[]
    for enabled in (False,True):
        session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy');session.proposal_memoization(enabled)
        session.decision_trace(10000,8<<20)
        result=search(expr,budget=budget,session=session);assert replay(result.to_dict())==result.value
        results.append(result)
    assert results[0].value==results[1].value
    assert [e['action_id'] for e in results[0].stats.decision_trace['events'] if e['kind']=='attempt']==[
        e['action_id'] for e in results[1].stats.decision_trace['events'] if e['kind']=='attempt']
    assert results[1].stats.denominator_cache_hits>0 and results[0].stats.denominator_cache_hits==0
    with DeadlineSolver(profile='audit-lazy',proposal_memoization=True,reuse_admission=True) as solver:
        envelope=solver.solve_resident(expr,budget=budget)
    assert envelope['worker_completed'] and envelope['result']['stats']['denominator_cache_hits']>0
    assert replay(envelope['result'])==kernel.decode(envelope['result']['output_cbor'])
