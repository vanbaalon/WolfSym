import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.search.native import available, native_limits, search


def test_staged_configuration_is_explicit():
    assert DeadlineSolver().proposal_schedule == 'legacy'
    for kwargs in ({'proposal_schedule': 'unknown'}, {'proposal_schedule': 'staged'},
                   {'proposal_schedule': 'staged', 'profile': 'audit-eager'}):
        with pytest.raises(ValueError):DeadlineSolver(**kwargs)
    assert DeadlineSolver(profile='audit-lazy', proposal_schedule='staged').proposal_schedule == 'staged'
    assert DeadlineSolver(profile='audit-lazy', proposal_schedule='typed').proposal_schedule == 'typed'


@pytest.mark.skipif(not available() or not hasattr(kernel.ws._core.neural.Session, 'proposal_schedule'), reason='optional staged runtime')
def test_native_stages_keep_catalogue_and_action_identity():
    from wolfsymb_neural.search.native import from_raw_action
    expr = kernel.parse('(x+y)^3+1/(x+1)+1/(y+1)')
    budget = Budget(catalogue='v3', max_candidates=4, max_subsets=2)
    session = kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    def ids(stage):
        actions, complete = session.enumerate(expr, native_limits(budget), stage)
        return {from_raw_action(a, budget, kernel.conditions(expr, budget)).id for a in actions}, complete
    full, complete = ids('all');prefix, prefix_complete = ids('primitives');tail, tail_complete = ids('remainder')
    assert prefix and tail and prefix.isdisjoint(tail)
    assert full == prefix | tail and complete == (prefix_complete and tail_complete)
    with pytest.raises(ValueError):session.enumerate(expr, native_limits(budget), 'invalid')


@pytest.mark.skipif(not available() or kernel.ws._core.neural.capabilities().get('typed_proposals') != 'structural-polynomial-prefix/1', reason='optional typed proposal runtime')
@pytest.mark.parametrize('text', ['x^2/(y+1)+x/y', '(x^2-1)/(x-1)'])
def test_cheap_typed_catalogue_defers_ambiguous_eligibility(text):
    from wolfsymb_neural.search.native import from_raw_action
    expr = kernel.parse(text);budget = Budget(catalogue='v3', max_candidates=4)
    session = kernel.ws._core.neural.Session();session.search_profile('audit-lazy')
    def catalogue(stage):
        raw, complete = session.enumerate(expr, native_limits(budget), stage)
        return [from_raw_action(a, budget, kernel.conditions(expr, budget)) for a in raw], complete
    cheap, _ = catalogue('cheap');deferred, _ = catalogue('deferred');full, _ = catalogue('all')
    assert {a.id for a in cheap}.isdisjoint({a.id for a in deferred})
    assert {a.id for a in cheap + deferred} == {a.id for a in full}
    x = kernel.digest(kernel.parse('x'))
    in_cheap = any(a.target == kernel.digest(expr) and a.operation == 'collect' and a.arguments.variable == x for a in cheap)
    assert in_cheap == text.startswith('x^2/')


@pytest.mark.skipif(not available() or not hasattr(kernel.ws._core.neural.Session, 'proposal_schedule'), reason='optional staged runtime')
@pytest.mark.parametrize('schedule', ['staged', 'typed'])
def test_staged_path_survives_process_admission_and_replays(schedule):
    if schedule == 'typed' and kernel.ws._core.neural.capabilities().get('typed_proposals') != 'structural-polynomial-prefix/1':
        pytest.skip('optional typed proposal runtime')
    expr = kernel.parse('(x^2-1)/(x-1)')
    budget = Budget(seconds=2, catalogue='v3', max_actions=24, max_candidates=4, max_depth=4)
    with DeadlineSolver(profile='audit-lazy', proposal_schedule=schedule, reuse_admission=True) as solver:
        out = solver.solve_resident(expr, budget=budget)
    assert out['worker_completed'] and out['proposal_schedule'] == schedule
    assert out['result']['complexity_after'] < out['result']['complexity_before']
    assert replay(out['result']) == kernel.decode(out['result']['output_cbor'])
