"""Versioned research profiles share the checked search and preserve hard caps."""
from dataclasses import replace
import pytest
from wolfsymb_neural import Budget,kernel
from wolfsymb_neural.actions import StateCache,enumerate_actions,execute
from wolfsymb_neural.check import replay
from wolfsymb_neural.search import baselines
from wolfsymb_neural.search.native import available,native_limits,from_raw_action,search

NATIVE=available() and hasattr(kernel.ws._core.neural.Session,'search_profile')


@pytest.mark.parametrize('profile',['audit-eager','audit-lazy'])
@pytest.mark.parametrize('text',['(x^2-1)/(x-1)+(y^2-1)/(y-1)',
    '(x+1)*(x+2)+(x+1)*(y+2)','1/(x+y)^2+1/(x+y)^3+1/(z+1)',
    '-2*x^2-4*x*y-2*y^2'])
@pytest.mark.skipif(not NATIVE,reason='pending-action native runtime required')
def test_fixed_work_python_native_profiles_replay_and_agree(profile,text):
    expr=kernel.parse(text);budget=Budget(seconds=10,catalogue='v2',max_actions=64,max_states=16,max_candidates=4,max_subsets=4,max_depth=3)
    session=kernel.ws._core.neural.Session();session.search_profile(profile,max_children=32)
    py=baselines.search(expr,budget=budget,_search_profile=profile,_max_children=32)
    native=search(expr,budget=budget,session=session)
    assert py.value==native.value
    assert [s.to_dict() for s in py.trace]==[s.to_dict() for s in native.trace]
    assert py.stats.actions_attempted==native.stats.actions_attempted
    assert py.stats.distinct_children==native.stats.distinct_children
    assert replay(py.to_dict())==py.value and replay(native.to_dict())==native.value
    assert native.stats.pending_peak<=16384


@pytest.mark.skipif(not NATIVE,reason='pending-action native runtime required')
def test_oracle_can_defer_siblings_and_only_execute_live_checked_actions():
    expr=kernel.parse('(x+1)*(x+2)+(x+1)*(y+2)')
    budget=Budget(seconds=10,catalogue='v2',max_actions=2,max_states=8,max_depth=4,max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    raw,_=session.enumerate(expr,native_limits(budget));first=next(a for a in raw if a['target']==expr and a['operation']=='expand')
    child=session.apply(expr,expr,'expand',native_limits(budget))
    raw,_=session.enumerate(child,native_limits(budget));second=next(a for a in raw if a['target']==child and a['operation']=='factor')
    session.clear();session.pending_oracle([first,second])
    native=search(expr,budget=budget,session=session)
    oracle=[from_raw_action(a,budget,kernel.conditions(expr,budget)) for a in (first,second)]
    py=baselines.search(expr,budget=budget,_search_profile='audit-lazy',_oracle=oracle)
    assert [s.action.operation for s in native.trace]==['expand','factor']
    assert [s.to_dict() for s in py.trace]==[s.to_dict() for s in native.trace]
    assert native.stats.oracle_hits>=2 and native.stats.actions_attempted==2
    assert replay(native.to_dict())==native.value


@pytest.mark.skipif(not NATIVE,reason='pending-action native runtime required')
def test_pending_truncation_zero_limits_and_cached_noop_accounting():
    expr=kernel.parse('(x^2-1)/(x-1)+(u+v)/(u+v+w)')
    budget=Budget(seconds=10,catalogue='v2',max_actions=512,max_states=32,max_candidates=8,max_depth=4)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',max_pending=2)
    result=search(expr,budget=budget,session=session)
    assert result.stats.pending_peak<=2 and result.stats.pending_discarded>0 and not result.search_complete
    for limit in ('actions','children','time'):
        session=kernel.ws._core.neural.Session();session.search_profile('audit-lazy',max_children=0 if limit=='children' else 64)
        b=replace(budget,seconds=0 if limit=='time' else 10,max_actions=0 if limit=='actions' else 512)
        out=search(expr,budget=b,session=session)
        assert out.stats.actions_attempted==0 and out.value==expr
    session=kernel.ws._core.neural.Session();session.search_profile('audit-eager')
    first=search(expr,budget=budget,session=session)
    second=search(expr,budget=budget,session=session)
    assert second.stats.cached_noops_skipped>0 and second.stats.actions_attempted<=budget.max_actions
    assert replay(first.to_dict())==first.value and replay(second.to_dict())==second.value
    with pytest.raises(ValueError):session.search_profile('unknown')


@pytest.mark.skipif(not NATIVE,reason='pending-action native runtime required')
def test_candidate_and_subset_proposals_are_syntactic_and_correspond():
    expr=kernel.parse('(a+b+c+d+e)^2/(x+y)^2+1/(x+y)^3+z/(w+1)')
    budget=Budget(catalogue='v2',max_candidates=4,max_subsets=4)
    memo=StateCache(budget,proposal_profile='audit')
    py,complete=enumerate_actions(expr,budget=budget,memo=memo)
    session=kernel.ws._core.neural.Session();session.search_profile('audit-eager')
    raw,ncomplete=session.enumerate(expr,native_limits(budget))
    assert [a.to_dict() for a in py]==[from_raw_action(a,budget).to_dict() for a in raw]
    assert complete==ncomplete


@pytest.mark.skipif(not NATIVE,reason='audited native runtime required')
def test_bounded_candidate_order_is_full_order_prefix_with_size_ties():
    expr=kernel.parse('+'.join(f'(x+{i})^2/(y+{i+1})' for i in range(1,33)))
    def targets(maximum):
        session=kernel.ws._core.neural.Session();session.search_profile('audit-eager')
        raw,_=session.enumerate(expr,native_limits(Budget(catalogue='v2',max_candidates=maximum,max_subsets=4)))
        return list(dict.fromkeys(kernel.digest(a['target']) for a in raw))
    full=targets(1000)
    for maximum in (0,1,4,16):
        assert targets(maximum)==full[:maximum]


def test_unknown_local_proof_is_not_cached_as_a_failure_or_admitted(monkeypatch):
    from wolfsymb_neural.errors import ResourceLimit
    expr=kernel.parse('(x+1)*(x+2)');budget=Budget(catalogue='v2',max_candidates=1)
    memo=StateCache(budget)
    actions,_=enumerate_actions(expr,budget=budget,memo=memo)
    action=next(a for a in actions if a.operation=='expand')
    original=kernel.equivalent
    monkeypatch.setattr(kernel,'equivalent',lambda *_:{'value':None,'trust':'unknown'})
    with pytest.raises(ResourceLimit,match='undecided'):execute(expr,action,budget=budget,memo=memo)
    assert not memo.operations
    result=baselines.search(expr,budget=replace(budget,seconds=2,max_actions=8))
    assert result.value==expr and result.stats.pruning
    monkeypatch.setattr(kernel,'equivalent',original)
    assert execute(expr,action,budget=budget,memo=memo)!=expr
