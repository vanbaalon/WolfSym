"""Versioned Horner actions preserve exactness, guards and legacy catalogues."""
from dataclasses import replace
import pytest

from wolfsymb_neural import Budget, Goal, kernel, simplify
from wolfsymb_neural.actions import StateCache, enumerate_actions, execute
from wolfsymb_neural.check import replay, verify
from wolfsymb_neural.contracts import Action, ActionArguments, ACTION_V2, ACTION_V3
from wolfsymb_neural.errors import InvalidTrace, ResourceLimit, UnsupportedFragment
from wolfsymb_neural.search.native import available, from_raw_action, native_limits

NATIVE = available('v3')


@pytest.mark.parametrize('text,var,expected', [
    ('x^3+2*x^2+3*x+4','x','((x+2)*x+3)*x+4'),
    ('2*x^8-3*x^4+7','x','(2*x^4-3)*x^4+7'),
    ('x^5/7-2*x^2/3','x','(x^3/7-2/3)*x^2'),
    ('x^2/(y+1)+2*x/(y+1)+3/y','x','(x/(y+1)+2/(y+1))*x+3/y'),
    ('x^2+y*x+1/2','x','(x+y)*x+1/2'),
    ('(x+1)^3','x','((x+3)*x+3)*x+1'),
])
def test_python_horner_reference_and_checked_action(text,var,expected):
    expr=kernel.parse(text);variable=next(v for v in kernel.symbols(expr) if v.name==var)
    budget=Budget(catalogue='v3',seconds=10)
    actions,_=enumerate_actions(expr,budget=budget,root_only=True)
    action=next(a for a in actions if a.operation=='horner' and a.arguments.variable==kernel.digest(variable))
    assert action.version==ACTION_V3 and Action.from_dict(action.to_dict())==action
    value=execute(expr,action,budget=budget)
    assert value==kernel.parse(expected)
    assert verify(expr,value).accepted


def test_legacy_catalogues_and_source_domain_bindings():
    expr=kernel.parse('(x^2+y*x+1)/(y+1)')
    for catalogue in ('v1','v2'):
        actions,_=enumerate_actions(expr,budget=Budget(catalogue=catalogue))
        assert not any(a.operation=='horner' for a in actions)
    budget=Budget(catalogue='v3')
    actions,_=enumerate_actions(expr,budget=budget)
    action=next(a for a in actions if a.operation=='horner')
    for mutation in (replace(action,domain_digest='0'*64),replace(action,source='0'*64)):
        with pytest.raises(InvalidTrace):execute(expr,mutation,budget=budget)
    with pytest.raises(InvalidTrace,match='catalogue v3'):
        execute(expr,action,budget=Budget(catalogue='v2'))
    with pytest.raises(ValueError,match='version or operation'):
        replace(action,version=ACTION_V2)


def test_nonpolynomial_degree_and_expansion_bounds_are_not_negative_cache_entries():
    x=kernel.parse('x')
    for text in ('1/(x+1)+x','x^-2+x'):
        expr=kernel.parse(text)
        with pytest.raises(UnsupportedFragment):kernel.horner(expr,x)
        actions,_=enumerate_actions(expr,budget=Budget(catalogue='v3'),root_only=True)
        assert not any(a.operation=='horner' and a.arguments.variable==kernel.digest(x) for a in actions)
    expr=kernel.parse('x^3*(x+1)^3')
    with pytest.raises(ResourceLimit,match='degree'):
        kernel.horner(expr,x,max_degree=4)
    with pytest.raises(ResourceLimit,match='degree'):
        kernel.horner(expr,x,budget=Budget(max_power=4))
    actions,complete=enumerate_actions(expr,budget=Budget(catalogue='v3',max_power=4),root_only=True)
    assert not complete and not any(a.operation=='horner' for a in actions)
    expr=kernel.parse('(x+1)^8');tight=Budget(catalogue='v3',max_terms=2)
    actions,_=enumerate_actions(expr,budget=tight,root_only=True)
    action=next(a for a in actions if a.operation=='horner')
    memo=StateCache(tight)
    with pytest.raises(kernel.ws.errors.ExpansionBudgetExceeded):execute(expr,action,budget=tight,memo=memo)
    with pytest.raises(kernel.ws.errors.ExpansionBudgetExceeded):
        kernel.horner(expr,x,budget=tight)
    assert not memo.operations
    assert verify(expr,execute(expr,action,budget=replace(tight,max_terms=20))).accepted
    def expired():raise ResourceLimit('test deadline')
    with pytest.raises(ResourceLimit,match='deadline'):
        kernel.horner(expr,x,deadline=expired)


def test_repeated_targets_context_and_python_search_replay():
    expr=kernel.parse('(x^2+x+1)^2+(x^2+x+1)^3')
    budget=Budget(catalogue='v3',seconds=10,max_actions=128,max_depth=3,max_candidates=8)
    target=kernel.parse('x^2+x+1')
    actions,_=enumerate_actions(expr,budget=budget)
    action=next(a for a in actions if a.operation=='horner' and a.target==kernel.digest(target))
    out=execute(expr,action,budget=budget)
    assert out==kernel.parse('(x*(x+1)+1)^2+(x*(x+1)+1)^3')
    result=simplify(expr,budget=budget,backend='python')
    assert replay(result.to_dict())==result.value
    other=kernel.ws.symbol('x',context=kernel.ws.context(horner_test='separate'))
    with pytest.raises(UnsupportedFragment):kernel.horner(target,other)


@pytest.mark.skipif(not NATIVE,reason='native catalogue v3 required')
@pytest.mark.parametrize('text', ['x^3+2*x^2+3*x+4',
    'x^2/(y+1)+2*x/(y+1)+3/y', '(x+1)^3', '(x^2+x+1)^2+(x^2+x+1)^3'])
def test_native_enumeration_action_and_search_trace_parity(text):
    expr=kernel.parse(text)
    budget=Budget(catalogue='v3',seconds=30,max_actions=128,max_depth=3,max_candidates=4,max_subsets=4)
    session=kernel.ws._core.neural.Session()
    raw,complete=session.enumerate(expr,native_limits(budget))
    actions,python_complete=enumerate_actions(expr,budget=budget)
    assert tuple(from_raw_action(a,budget) for a in raw)==actions and complete==python_complete
    for a in raw:
        if a['operation']!='horner':continue
        actual=session.apply(expr,a['target'],'horner',native_limits(budget),a['subset'],a['variable'],a['inner_op'],a['coeff_op'])
        assert actual==execute(expr,from_raw_action(a,budget),budget=budget)
    for strategy in ('b1','b2','b3','b4'):
        python=simplify(expr,budget=budget,backend='python',strategy=strategy)
        native=simplify(expr,budget=budget,backend='native',strategy=strategy)
        assert python.value==native.value and python.trace==native.trace
        assert python.stats.actions_attempted==native.stats.actions_attempted
        assert replay(native.to_dict())==native.value


@pytest.mark.skipif(not NATIVE,reason='native catalogue v3 required')
def test_native_resource_retries_and_v2_controller_rejection(tmp_path):
    from wolfsymb_neural.learning import controller
    expr=kernel.parse('(x+1)^8');x=kernel.parse('x')
    session=kernel.ws._core.neural.Session();loose=Budget(catalogue='v3',max_terms=20)
    expected=session.apply(expr,expr,'horner',native_limits(loose),[],x)
    with pytest.raises(Exception):session.apply(expr,expr,'horner',native_limits(replace(loose,max_terms=2)),[],x)
    assert session.apply(expr,expr,'horner',native_limits(loose),[],x)==expected
    with pytest.raises(ValueError,match='catalogue v3'):
        session.apply(expr,expr,'horner',native_limits(Budget(catalogue='v2')),[],x)
    mixed=kernel.parse('x^3*(x+1)^3');tight=replace(loose,max_power=4)
    a,complete=session.enumerate(mixed,native_limits(tight))
    assert not complete and not any(v['target']==mixed and v['operation']=='horner' for v in a)
    a,_=session.enumerate(mixed,native_limits(replace(tight,max_power=6)))
    assert any(v['target']==mixed and v['operation']=='horner' for v in a)
    controller.save(tmp_path,controller.initialize(width=0),width=0)
    result=simplify(expr,strategy='neural',budget=replace(loose,seconds=0),model=tmp_path,backend='native')
    assert result.fallback_reason and 'v2' in result.fallback_reason
    assert result.stats.network_seconds==0 and result.value==expr
    with pytest.raises(ValueError,match='catalogue v3'):
        session.controller_panel(expr,native_limits(loose))


def test_old_feature_contracts_refuse_v3_actions():
    from wolfsymb_neural.learning import arithmetic,features
    expr=kernel.parse('x^2+x+1');budget=Budget(catalogue='v3')
    actions,_=enumerate_actions(expr,budget=budget)
    with pytest.raises(ValueError,match='catalogue v3'):
        features.encode(expr,actions,budget=budget)
    with pytest.raises(ValueError,match='catalogue v3'):
        arithmetic.Encoder().prepare(expr,budget=budget).actions(actions,budget=budget)


def test_neural_auto_falls_back_to_python_when_native_lacks_v3(tmp_path,monkeypatch):
    from wolfsymb_neural.learning import controller
    from wolfsymb_neural.search import native
    controller.save(tmp_path,controller.initialize(width=0),width=0)
    monkeypatch.setattr(native,'available',lambda catalogue=None:catalogue!='v3')
    expr=kernel.parse('x^3+2*x^2+3*x+4')
    result=simplify(expr,model=tmp_path,strategy='neural',backend='auto',
                    budget=Budget(catalogue='v3',seconds=10,max_actions=6,max_candidates=1))
    assert result.fallback_reason and 'catalogue' in result.fallback_reason
    assert result.complexity_after<result.complexity_before and result.stats.network_seconds==0
    assert result.trace[0].action.operation=='horner'


@pytest.mark.parametrize('backend',['python','native'])
def test_horner_is_reachable_with_six_action_budget_and_zero_time_is_checked(backend):
    if backend=='native' and not NATIVE:pytest.skip('native catalogue v3 required')
    expr=kernel.parse('x^3+2*x^2+3*x+4')
    budget=Budget(catalogue='v3',seconds=10,max_actions=6,max_candidates=1)
    result=simplify(expr,budget=budget,backend=backend)
    assert result.complexity_after<result.complexity_before
    assert [s.action.operation for s in result.trace]==['horner']
    assert result.stats.actions_attempted==6
    assert replay(result.to_dict())==result.value
    zero=simplify(expr,budget=replace(budget,seconds=0),backend=backend)
    assert zero.value==expr and zero.stats.actions_attempted==0 and zero.check.accepted
    constrained=simplify(expr,goal=Goal(required_form='common_denominator_factored'),budget=budget,backend=backend)
    assert constrained.goal_satisfied and constrained.value==expr
    assert replay(constrained.to_dict())==expr
