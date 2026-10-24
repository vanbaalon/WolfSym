import json
from pathlib import Path
import pytest

from wolfsymb_neural import Budget,Goal,kernel,simplify
from wolfsymb_neural.actions import enumerate_actions,execute
from wolfsymb_neural.check import replay
from wolfsymb_neural.search.native import available,from_raw_action,native_limits

pytestmark=pytest.mark.skipif(not available(),reason="optional native build")

@pytest.mark.parametrize("catalogue",["v1","v2"])
@pytest.mark.parametrize("strategy",["b0","b1","b2","b3","b4"])
def test_native_reference_trace_parity(catalogue,strategy):
    for text in ("(x^2-1)/(x-1)","1/(x+1)+1/(x-1)","(x+y)^3"):
        expr=kernel.parse(text); budget=Budget(seconds=30,max_actions=80,catalogue=catalogue)
        a=simplify(expr,budget=budget,strategy=strategy,backend="python")
        b=simplify(expr,budget=budget,strategy=strategy,backend="native")
        assert a.value==b.value and a.trace==b.trace
        assert a.stats.actions_attempted==b.stats.actions_attempted
        assert replay(b.to_dict())==b.value

def test_native_identity_cache_and_action_enumeration():
    n=kernel.ws._core.neural; session=n.Session(); expr=kernel.parse("(x^2-1)/(x-1)")
    assert n.ping(expr) is expr
    assert n.same_node(expr,kernel.parse("(x^2-1)/(x-1)"))
    budget=Budget(seconds=30,catalogue="v2")
    raw,complete=session.enumerate(expr,native_limits(budget))
    actions,python_complete=enumerate_actions(expr,budget=budget)
    assert tuple(from_raw_action(a,budget) for a in raw)==actions and complete==python_complete
    simplify(expr,budget=budget,backend="native")
    for action in actions:
        assert action==type(action).from_dict(action.to_dict())
    before=session.cache_info()
    session.enumerate(expr,native_limits(budget))
    assert session.cache_info()["traversals"]==before["traversals"]
    session.clear(); assert session.cache_info()["snapshots"]==0

def test_hard_goal_and_bounded_exhaustion():
    expr=kernel.parse("x^2-1"); goal=Goal(required_form="common_denominator_factored")
    result=simplify(expr,goal=goal,budget=Budget(seconds=30,catalogue="v2"),backend="native")
    assert result.goal_satisfied
    assert replay(result.to_dict())==result.value
    zero=simplify(expr,goal=goal,budget=Budget(seconds=0),backend="native")
    assert not zero.goal_satisfied and zero.value==expr
    bounded=simplify(kernel.parse("x"),strategy="b4",backend="native")
    assert bounded.optimality=="bounded_catalogue_depth"
    for backend in ('native','python'):
        infeasible=simplify(expr,goal=goal,budget=Budget(seconds=30,max_depth=0),strategy='b4',backend=backend)
        assert infeasible.search_complete and not infeasible.goal_satisfied
        assert infeasible.optimality=='not_claimed'


def test_hard_form_structural_precheck_preserves_reference_predicate():
    goal=Goal(required_form='common_denominator_factored')
    session=kernel.ws._core.neural.Session()
    limits=native_limits(Budget(seconds=30))
    for text in ('0','3/7','x','x+y','x^2-1','(x-1)*(x+1)',
                 '1/x+1/y','x+1/y','1/(1+1/x)+y','(1/x+1/y)^2+1',
                 '(x+y)/(x*y)','(x^2-1)/(x-1)','(x+y)^2/(x-y)',
                 'x/(x+y)+y/(x+y)','1/(x-y)-1/(y-x)',
                 '-2*x/3+4*y/7+5/11'):
        expr=kernel.parse(text)
        raw=session.search(expr,limits,'leaf_count','b0',goal.required_form)
        assert raw['value']==expr and not raw['trace']
        assert raw['goal_satisfied']==kernel.form_satisfied(expr,goal)
        assert raw['initial_goal_satisfied']==raw['goal_satisfied']


def test_native_raw_budget_validation_and_timing_observation():
    n=kernel.ws._core.neural; session=n.Session(); expr=kernel.parse('(x+y)^4')
    for name,value in [('seconds',float('nan')),('max_candidates',-1),('growth_factor',.5),('catalogue','bad')]:
        limits=n.Limits(); setattr(limits,name,value)
        for strategy in ('b0','b2','b3','b4'):
            with pytest.raises(ValueError): session.search(expr,limits,'leaf_count',strategy)
        with pytest.raises(ValueError): session.enumerate(expr,limits)
    limits=n.Limits(); limits.seconds=0
    graph=session.graph(expr,limits)
    assert graph['timing_dependent'] and not graph['complete'] and not graph['edges']
    for strategy in ('b2', 'b3', 'b4'):
        limits.seconds=30; limits.max_actions=16
        raw=session.search(expr,limits,'leaf_count',strategy)
        stats=raw['stats']
        assert stats['kernel_seconds']>0 and stats['apply_call_seconds']>0
        assert stats['kernel_seconds']+stats['checker_seconds']<=stats['elapsed_seconds']
        limits.seconds=0
        tiny=session.search(expr,limits,'leaf_count',strategy)
        assert tiny['value']==expr
        assert tiny['stats']['native_call_overrun_seconds']>=tiny['stats']['elapsed_seconds']


def test_native_cache_eviction_resource_retry_contexts_and_concurrency():
    from concurrent.futures import ThreadPoolExecutor
    n=kernel.ws._core.neural; session=n.Session(4096)
    loose=native_limits(Budget(seconds=30)); tight=native_limits(Budget(seconds=30,max_terms=1))
    expr=kernel.parse('(x+y)^4')
    with pytest.raises(Exception): session.apply(expr,expr,'expand',tight)
    expanded=session.apply(expr,expr,'expand',loose)
    assert expanded==kernel.ws.expand(expr)
    assert session.cache_info()['bytes_estimate']<=4096
    contexts=[kernel.ws.context(neural_test=str(i)) for i in range(8)]
    sources=[kernel.ws.symbol('x',context=context)**2-1 for context in contexts]
    def run(source):
        raw=session.search(source,loose,'leaf_count','b2')
        return raw['value'],raw['improvements']
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(run,sources))
    assert len({kernel.digest(value) for value,_ in results})==8
    assert all(events and events[0]['seconds']==0 for _,events in results)
    session.clear(); assert session.cache_info()['owned_nodes']==0


def test_subset_mutation_signs_constants_repeated_targets_and_truncation():
    from dataclasses import replace
    from wolfsymb_neural.contracts import ActionArguments
    expr=kernel.parse('y*(1/(x-1)-2/(x+1)+3/7)+(1/(x-1)-2/(x+1)+3/7)^2')
    budget=Budget(seconds=30,catalogue='v2')
    actions,_=enumerate_actions(expr,budget=budget)
    action=next(a for a in actions if a.operation=='merge_terms')
    expected=execute(expr,action,budget=budget)
    raw,_=kernel.ws._core.neural.Session().enumerate(expr,native_limits(budget))
    candidate=next(r for r in raw if from_raw_action(r,budget)==action)
    actual=kernel.ws._core.neural.Session().apply(expr,candidate['target'],'merge_terms',native_limits(budget),candidate['subset'],None,'together','')
    assert actual==expected
    with pytest.raises(ValueError): ActionArguments(subset=(1,0),inner_op='together')
    with pytest.raises(ValueError): ActionArguments(subset=(1,1),inner_op='together')
    with pytest.raises(ValueError): execute(expr+1,action,budget=budget)
    truncated=replace(budget,max_subsets=0)
    a=simplify(expr,budget=truncated,strategy='b4',backend='native')
    assert not a.search_complete and a.optimality=='not_claimed'


def test_native_content_contract_and_version():
    from wolfsymb_neural.contracts import ACTION_V2,ActionArguments
    n=kernel.ws._core.neural
    assert n.capabilities()['action_version']==ACTION_V2
    session=n.Session(); limits=native_limits(Budget(catalogue='v2'))
    for source in ('2*(x+y)*t+4*(x+y)*z','6*x^2+4*x','-2*x^2-4*x-6','2/3*x^2+4/5*x'):
        expr=kernel.parse(source)
        assert session.apply(expr,expr,'factor_content',limits)==kernel.transform(expr,'factor_content',ActionArguments(),10000)


def test_endpoint_timeout_returns_identity_without_restarting_search(monkeypatch):
    from wolfsymb_neural.errors import ResourceLimit
    from wolfsymb_neural.search import native
    expr=kernel.parse('(x^2-1)/(x-1)')
    calls=[]
    def timeout(*args, **kwargs):
        calls.append(True)
        raise ResourceLimit('wall_time')
    monkeypatch.setattr(native.EndpointVerifier,'check',timeout)
    result=native.search(expr,budget=Budget(seconds=30,max_actions=8))
    assert len(calls)>=1 and result.value==expr and result.check.accepted
    assert result.stop_reason=='verification_budget_exhausted'
    assert not result.trace and not result.search_complete
    assert result.stats.native_search_allowance_seconds < 30
    assert result.stats.failures[0]['stage']=='endpoint_verification'
    assert replay(result.to_dict())==expr


def test_verification_preserves_finalization_time_and_walks_input_once(monkeypatch):
    from types import SimpleNamespace
    from wolfsymb_neural.search import native
    expr=kernel.parse('(x^2-1)/(x-1)')
    clock=[0.]
    monkeypatch.setattr(native,'time',SimpleNamespace(monotonic=lambda:clock[0]))
    calls=[]
    original=kernel.conditions
    def conditions(value,budget):
        calls.append(value)
        return original(value,budget)
    monkeypatch.setattr(kernel,'conditions',conditions)
    def verification(*args,**kwargs):
        clock[0]=29. # Still inside the public 30 s allowance.
        kwargs['deadline']()
        pytest.fail('verification must stop before consuming finalization time')
    monkeypatch.setattr(native.EndpointVerifier,'check',verification)
    result=native.search(expr,budget=Budget(seconds=30,max_actions=8))
    assert result.value==expr and result.check.accepted and not result.trace
    assert result.stop_reason=='verification_budget_exhausted'
    assert result.stats.budget_overrun_seconds==0
    assert calls.count(expr)==1
