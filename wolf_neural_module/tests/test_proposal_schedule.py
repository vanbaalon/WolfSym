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


@pytest.mark.skipif(not available() or not hasattr(kernel.ws._core.neural.Session, 'proposal_schedule'), reason='optional staged runtime')
def test_staged_path_survives_process_admission_and_replays():
    expr = kernel.parse('(x^2-1)/(x-1)')
    budget = Budget(seconds=2, catalogue='v3', max_actions=24, max_candidates=4, max_depth=4)
    with DeadlineSolver(profile='audit-lazy', proposal_schedule='staged', reuse_admission=True) as solver:
        out = solver.solve_resident(expr, budget=budget)
    assert out['worker_completed'] and out['proposal_schedule'] == 'staged'
    assert out['result']['complexity_after'] < out['result']['complexity_before']
    assert replay(out['result']) == kernel.decode(out['result']['output_cbor'])
