import numpy as np
import pytest

from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning import controller_metrics as C


def panel():
    # A: terminal .50, eight actions; B: terminal .54, one action.
    return {'mask': np.ones((1, 2)), 'benefit': np.array([[.50, .46]]),
            'ns2_benefit': np.array([[.42, .45]])}


def test_terminal_and_work_metrics_disagree_without_changing_labels():
    b = panel(); scores = np.array([[.42, .45]])
    terminal = C.evaluate_scores(scores, b, [['a', 'b']], objective='terminal')
    work = C.evaluate_scores(scores, b, [['a', 'b']], objective='ns2')
    assert terminal['mean_best_known_regret'] == pytest.approx(.04)
    assert work['mean_best_known_regret'] == 0
    assert work['prediction_mse'] == 0
    assert terminal['policy_ce'] > work['policy_ce']


def test_unknown_live_winner_is_not_replaced_by_known_candidate():
    b = {'mask': np.array([[1, 1, 0]]), 'benefit': np.array([[0., 1., np.nan]])}
    r = C.evaluate_scores(np.array([[0., 1., 10.]]), b, [['a', 'b', 'c']])
    assert r['known_choice_indices'] == [1] and r['live_choice_indices'] == [2]
    assert r['live_choice_regrets'] == [None] and r['live_choice_unknown'] == 1
    assert r['live_known_mean_regret'] is None and r['observed_label_coverage'] == 2/3
    assert C.evaluate_scores(np.array([[0., 1., 10.]]), b, [['a', 'b', 'c']], live_choices=[0])['live_choice_regrets'] == [1.]


def test_quantization_and_padding_use_candidate_ids():
    b = {'mask': np.array([[1, 1, 0]]), 'benefit': np.array([[0., 1., 999.]])}
    r = C.evaluate_scores(np.array([[.0001, .0002, 100.]]), b, [['z', 'a']])
    assert r['live_choice_indices'] == [1] and r['mean_best_known_regret'] == 0
    with pytest.raises(ValueError, match='correspondence'):
        C.evaluate_scores(np.zeros((1, 3)), b, [['a']])


def test_empty_observations_are_finite_unknowns():
    b = {'mask': np.zeros((2, 2)), 'benefit': np.full((2, 2), np.nan)}
    r = C.evaluate_scores(np.zeros((2, 2)), b, [['a', 'b'], []])
    assert r['policy_ce'] is None and r['mean_best_known_regret'] is None
    assert r['live_choice_unknown'] == 1 and r['observed_candidates'] == 0


def test_advantage_masks_missing_reference_and_names_it_honestly():
    b = {**panel(), 'reference_gain': np.array([.1]), 'reference_known': np.zeros(1)}
    r = C.evaluate_scores(np.ones((1, 2)), b, [['a', 'b']], objective='b2_advantage')
    assert r['observed_candidates'] == 0 and r['live_choice_unknown'] == 1
    assert r['prediction_mse'] is None


def test_default_selection_is_versioned_and_objective_correct():
    p = M.initialize(0, 0); p['input.w'][:] = 0; p['input.b'][0] = .45
    b = {**panel(), 'x': np.zeros((1, 2, 412), np.float32)}
    r = C.evaluate(p, b, [['z', 'a']], objective='ns2')
    assert C.selection_metric() == 'objective_policy_ce'
    assert r['objective_mean_best_known_regret'] == 0
    assert r['objective_metrics']['terminal']['mean_best_known_regret'] == pytest.approx(.04)
    assert r['metrics_schema'] == C.VERSION
    with pytest.raises(ValueError): C.selection_metric('unknown')


@pytest.mark.parametrize('scores', [np.array([[np.inf, 0]]), np.array([[np.nan, 0]])])
def test_nonfinite_scores_rejected(scores):
    with pytest.raises(ValueError, match='non-finite'):
        C.evaluate_scores(scores, panel(), [['a', 'b']])
