import numpy as np
import pytest
from wolfsymb_neural.learning.preference_probe import design, fit_preferences, quantized_accuracy
from wolfsymb_neural.learning import controller as M


def test_existing_policy_design_preserves_typed_linear_scores():
    rng = np.random.default_rng(4);p = M.initialize(width=0, catalogue='v3', conditional=True)
    for k in p:p[k] = rng.normal(0, .02, p[k].shape).astype(np.float32)
    x = rng.normal(0, .3, (8, 413)).astype(np.float32)
    packed = np.concatenate((p['input.w'][:, 0], *[p['policy.' + k].reshape(-1) for k in ('op', 'inner', 'coeff')]))
    np.testing.assert_allclose(design(x) @ packed + p['input.b'][0], M.forward(p, x)[:, 0], atol=1e-5, rtol=1e-4)


def test_capacity_fit_and_quantized_action_id_ties():
    d = np.array([[1, 0], [0, 1], [1, 1]], np.float32);base = np.array([-2, -1, -3], np.float32)
    good = ['a', 'b', 'c'];bad = ['x', 'y', 'z']
    delta, report = fit_preferences(d, base, good, bad)
    assert quantized_accuracy(d @ delta + base, np.zeros(3), good, bad) == 1
    assert report['rank'] == 2 and report['exact_feature_aliases'] == 0
    _, alias = fit_preferences(np.zeros((1, 2)), [0], ['z'], ['a'])
    assert alias['exact_feature_aliases'] == 1
    assert quantized_accuracy([0], [0], ['z'], ['a']) == 0
    with pytest.raises(ValueError):fit_preferences([[np.nan, 0]], [0], ['a'], ['b'])
