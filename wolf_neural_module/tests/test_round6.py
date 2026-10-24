"""Protected shared-queue exploration and matched-update objective contracts."""
import os
from dataclasses import replace
import numpy as np
import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.check import replay
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.search.native import search

RESERVE = hasattr(kernel.ws._core, 'neural') and hasattr(kernel.ws._core.neural.Session, 'baseline_reserve')


def test_invalid_or_silent_reserve_settings_are_rejected():
    for value in (-1, 1025, True):
        with pytest.raises(ValueError):
            DeadlineSolver('checkpoint', profile='audit-lazy', reserve_every=value)
    with pytest.raises(ValueError):
        DeadlineSolver(reserve_every=4)
    with pytest.raises(ValueError):
        DeadlineSolver('checkpoint', profile='legacy', reserve_every=4)


@pytest.mark.skipif(not RESERVE, reason='native periodic reserve required')
def test_protected_worker_uses_one_budget_and_replayable_trace(tmp_path):
    p = M.initialize(width=0, catalogue='v3')
    p['input.w'].fill(0); p['input.b'][:] = [1, -30, 0]
    M.save(tmp_path, p, width=0)
    expr = kernel.parse('(x+y)^3+(x^2-1)/(x-1)')
    b = Budget(seconds=2, catalogue='v3', max_actions=20, max_candidates=4, max_subsets=4)
    with DeadlineSolver(tmp_path, profile='audit-lazy', reserve_every=4, amortized=False) as solver:
        envelope = solver.solve_resident(expr, budget=b)
    doc = envelope['result']
    assert envelope['worker_completed'] and envelope['resident_worker']
    assert doc['stats']['baseline_reserved_actions'] == doc['stats']['actions_attempted'] // 4
    assert replay(doc) == kernel.decode(doc['output_cbor'])


@pytest.mark.skipif(not RESERVE, reason='native periodic reserve required')
def test_reserve_is_disabled_by_default_and_respects_zero_budget(tmp_path):
    p = M.initialize(width=0, catalogue='v3'); M.save(tmp_path, p, width=0)
    session = kernel.ws._core.neural.Session(); session.search_profile('audit-lazy')
    M.ControllerPolicy(tmp_path).install(session)
    expr = kernel.parse('(x+y)^2')
    b = Budget(seconds=1, catalogue='v3', max_actions=8)
    assert search(expr, session=session, strategy='neural', budget=b).stats.baseline_reserved_actions == 0
    session.baseline_reserve(4)
    zero = search(expr, session=session, strategy='neural', budget=replace(b, seconds=0))
    assert zero.stats.actions_attempted == zero.stats.baseline_reserved_actions == 0


@pytest.mark.skipif(not RESERVE or os.environ.get('MLX_ENABLE_TF32') != '0', reason='native v3 and full float32 required')
def test_objective_exports_are_final_matched_updates_and_resume(tmp_path):
    pytest.importorskip('mlx.core')
    from wolfsymb_neural.learning import controller_data as D, objective_round
    rows = list(D.contrast_seeds(4))
    held = {**rows[-1], 'id': 'b' * 64, 'component': 'held-control', 'split': 'validation',
            'expression_cbor': kernel.encode(kernel.parse('x/(x+1)+3/(x+2)'))}
    dataset = tmp_path / 'data'
    D.prepare([*rows, held], dataset, budget=replace(D.DEFAULT, catalogue='v3', max_actions=2, max_candidates=1),
              panel_size=3, maximum=3, workers=1)
    config = {'training': {'epochs': 4, 'export': 'final_matched_updates', 'batch_size': 2,
                           'width': 0, 'conditional': True, 'seeds': [0], 'mode': 'near_best',
                           'semantic_weight': 0, 'sampler': 'ancestry_uniform', 'common_inference_log_seconds': -30},
              'variants': {'policy': {'objective': 'ns2', 'components': 'policy_only'}}}
    directory = tmp_path / 'models'
    report = objective_round.train(dataset, directory, config, seconds=30)
    assert report['equal_update_count'] and report['expected_steps_per_fit'] == 8
    assert report['runs'][0]['steps'] == 8 and not report['validation_selected_exports']
    p, checkpoint = M.load(directory / 'models/policy/seed-0/best')
    assert checkpoint['training']['step'] == 8
    np.testing.assert_allclose(M.forward(p, np.zeros((1, 413), np.float32))[:, 1], -30)
    assert objective_round.train(dataset, directory, config, seconds=30) == report
