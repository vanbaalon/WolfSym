"""Depth, frontier and local proof regressions independent of timing claims."""
from dataclasses import replace
import pytest

from wolfsymb_neural import Budget, kernel, simplify
from wolfsymb_neural.actions import StateCache, enumerate_actions, execute
from wolfsymb_neural.check import replay
from wolfsymb_neural.contracts import Action, Step
from wolfsymb_neural.errors import InvalidTrace, VerificationError
from wolfsymb_neural.search.native import available, native_limits


def test_replay_respects_recorded_depth_above_six():
    source = kernel.parse('(x+y)^3')
    budget = Budget(seconds=30, max_depth=8)
    base = simplify(source, budget=budget, strategy='b0', backend='python')
    value, trace = source, []
    for i in range(8):
        action = Action(kernel.digest(value), kernel.digest(value), 'expand' if i % 2 == 0 else 'factor')
        value = execute(value, action, budget=budget)
        trace.append(Step(action, kernel.digest(value)))
    assert value == source
    document = replace(base, trace=tuple(trace)).to_dict()
    assert replay(document) == source
    document['budget']['max_depth'] = 7
    with pytest.raises(InvalidTrace, match='trace length'):
        replay(document)


def test_shorter_path_invalidates_stale_frontier(monkeypatch):
    from wolfsymb_neural.search import baselines
    # All vertices are distinct exact representations of zero. The catalogue
    # isolates a diamond whose longer route queues D before a shorter route.
    values = [kernel.parse(f'(x+y)^{i}-({kernel.text(kernel.ws.expand(kernel.parse(f"(x+y)^{i}")))})')
              for i in range(2, 8)]
    s, a, b, c, d, e = values
    graph = {s:(a,b), a:(c,), b:(d,), c:(d,), d:(e,), e:()}
    costs = dict(zip(values, (100,10,20,5,50,60)))
    expanded = []
    def catalogue(expr, **kwargs):
        expanded.append(expr)
        return tuple(Action(kernel.digest(expr),kernel.digest(child),'factor') for child in graph[expr]), True
    def apply(expr, action, **kwargs):
        return next(child for child in graph[expr] if kernel.digest(child)==action.target)
    monkeypatch.setattr(baselines, 'enumerate_actions', catalogue)
    monkeypatch.setattr(baselines, 'execute', apply)
    monkeypatch.setattr(baselines, 'measure', lambda expr,*args,**kwargs:costs[expr])
    result = baselines.search(s,budget=Budget(seconds=30,max_states=6,max_actions=20,max_depth=6))
    assert expanded == [s,a,c,b,d,e]
    assert result.search_complete and result.stats.states_expanded == 6


def test_local_proof_failure_is_not_cached(monkeypatch):
    source = kernel.parse('(x+y)^2')
    action = next(a for a in enumerate_actions(source)[0] if a.operation=='expand')
    cache = StateCache(Budget())
    original = kernel.transform
    monkeypatch.setattr(kernel,'transform',lambda *args:source+1)
    with pytest.raises(VerificationError,match='local transformation'):
        execute(source,action,memo=cache)
    assert not cache.operations
    monkeypatch.setattr(kernel,'transform',original)
    assert execute(source,action,memo=cache)==kernel.ws.expand(source)


def test_subset_proposals_are_reused_with_owning_keys(monkeypatch):
    import wolfsymb_neural.actions as actions
    source=kernel.parse('1/(x+y)+1/(x-y)+z')
    cache=StateCache(Budget(catalogue='v2'))
    first=enumerate_actions(source,budget=cache.budget,memo=cache)
    monkeypatch.setattr(actions,'subset_proposals',lambda *args:pytest.fail('proposal cache miss'))
    assert enumerate_actions(source,budget=cache.budget,memo=cache)==first


@pytest.mark.skipif(not available(),reason='optional native runtime')
def test_guided_garden_is_bounded_deterministic_and_checked():
    n=kernel.ws._core.neural
    if n.version()<'0.1.5':pytest.skip('guided garden requires runtime 0.1.5')
    source=kernel.parse('(x^2-1)/(x-1)+(y+z)^3')
    limits=native_limits(Budget(seconds=30,catalogue='v2',max_actions=256,max_depth=12,max_candidates=2,max_subsets=8))
    session=n.Session()
    graph=session.graph(source,limits,30,'best_first')
    again=session.graph(source,limits,30,'best_first')
    assert graph['nodes']==again['nodes'] and len(graph['nodes'])<=30
    assert [(e['source_index'],e['target_index'],e['operation']) for e in graph['edges']]==[
        (e['source_index'],e['target_index'],e['operation']) for e in again['edges']]
    for edge in graph['edges']:
        assert kernel.equivalent(graph['nodes'][edge['source_index']],graph['nodes'][edge['target_index']])['value'] is True
    assert session.cache_info()['proposal_entries']>0
    with pytest.raises(ValueError):session.graph(source,limits,30,'invalid')
    limits.seconds=0
    assert session.graph(source,limits,30,'best_first')['timing_dependent']
