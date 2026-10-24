"""Cheap priors exclude unknown labels, censored costs and expression identity."""
import numpy as np
import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.learning import controller as M
from wolfsymb_neural.learning.performance import operation_prior, constant_cost, fit_prior


def panel(benefit, *, op=0, mask=None, censored=None, log_seconds=None):
    n = len(benefit)
    x = np.zeros((n, 413), np.float32)
    x[:, 412 if op == 10 else 384 + op] = 1
    return {'x': x, 'ns2_benefit': np.array(benefit, np.float32),
            'mask': np.array(mask if mask is not None else [1] * n, np.float32),
            'cost_mask': np.ones(n, np.float32),
            'censored': np.array(censored if censored is not None else [0] * n, np.float32),
            'log_seconds': np.array(log_seconds if log_seconds is not None else [-10] * n, np.float32)}


def test_unknown_benefits_and_censored_times_do_not_become_bad_actions():
    p, report = operation_prior([('a', panel([.4, -100], mask=[1, 0],
                                                    censored=[0, 1], log_seconds=[-12, 100]))])
    assert report['operations']['factor']['known_actions'] == 1
    assert report['operations']['factor']['uncensored_timings'] == 1
    assert M.forward(p, panel([0])['x'])[0, 0] == pytest.approx(.4)
    assert M.forward(p, panel([0])['x'])[0, 1] == -12


def test_ancestry_balancing_is_not_an_action_frequency_prior():
    panels = [('dense', panel([1.] * 100)), ('sparse', panel([0.]))]
    p, _ = operation_prior(panels)
    assert M.forward(p, panel([0])['x'])[0, 0] == pytest.approx(.5)
    repeated, _ = operation_prior([panels[0], panels[0], panels[1]])
    np.testing.assert_array_equal(p['input.w'], repeated['input.w'])


def test_prior_ignores_all_expression_target_variable_and_subset_features():
    p, _ = operation_prior([('a', panel([.4]))])
    x = np.random.default_rng(12).normal(size=(4, 413)).astype(np.float32)
    x[:, 384:394] = 0
    x[:, 412] = 0
    x[:, 384] = 1
    actual = M.forward(p, x)
    np.testing.assert_allclose(actual, np.repeat(actual[:1], 4, axis=0))
    assert not np.any(p['semantic.w'])


def test_horner_tag_and_safe_native_checkpoint(tmp_path):
    p, _ = operation_prior([('a', panel([.75], op=10))])
    M.save(tmp_path, p, width=0, training={'configuration': {'operation_only_prior': True}})
    loaded, _ = M.load(tmp_path)
    x = panel([0], op=10)['x']
    assert M.forward(loaded, x)[0, 0] == pytest.approx(.75)
    if not hasattr(kernel.ws._core, 'neural'):
        return
    native = kernel.ws._core.neural.controller_predict_typed(
        0, p['input.w'].ravel().tolist(), p['input.b'].tolist(), [], [], 413, [], [], [], x.tolist())
    np.testing.assert_allclose(M.forward(p, x), native, atol=1e-5, rtol=1e-4)


def test_missing_observations_and_ambiguous_tags_are_rejected():
    with pytest.raises(ValueError, match='observed TRAIN'):
        operation_prior([])
    invalid = panel([.1]); invalid['x'][0, 385] = 1
    with pytest.raises(ValueError, match='one-hot'):
        operation_prior([('a', invalid)])


@pytest.mark.parametrize('width', [0, 32, 64])
def test_cost_controls_preserve_other_heads_including_conditional_policy(width):
    p = M.initialize(4, width, conditional=True, catalogue='v3')
    x = np.random.default_rng(2).normal(size=(16, 413)).astype(np.float32)
    before = M.forward(p, x)
    changed = constant_cost(p, width, -12)
    after = M.forward(changed, x)
    np.testing.assert_array_equal(before[:, [0, 2]], after[:, [0, 2]])
    np.testing.assert_allclose(after[:, 1], -12)
    assert not np.array_equal(p['input.w' if not width else 'output.w'], changed['input.w' if not width else 'output.w'])


def test_fit_prior_never_opens_validation_tensors(tmp_path):
    from wolfsymb_neural.learning.checkpoint import sha, write_tensors
    from wolfsymb_neural.serialization import digest_json
    import json
    dataset = tmp_path / 'data'; dataset.mkdir()
    artifact = dataset / 'cases' / ('a' * 64 + '.safetensors')
    arrays = panel([.3]); write_tensors(artifact, arrays)
    train = {'id': 'a' * 64, 'split': 'train', 'component': 'owned',
             'tensors': {'sha256': sha(artifact), 'shapes': {k: list(v.shape) for k, v in arrays.items()}}}
    # An invalid validation artifact would fail immediately if the fitter read it.
    held = {'id': 'b' * 64, 'split': 'validation', 'component': 'held',
            'tensors': {'sha256': 'invalid', 'shapes': {}}}
    manifest = {'identity': {'budget': {'catalogue': 'v3'}}, 'cases': [train, held]}
    manifest['id'] = digest_json(manifest)
    (dataset / 'dataset.json').write_text(json.dumps(manifest))
    result = fit_prior(dataset, tmp_path / 'prior')
    assert result['train_panels'] == 1 and result['validation_tensors_read'] is False
    assert len(set(result['checkpoint_ids'])) == 1
    assert fit_prior(dataset, tmp_path / 'prior') == result
    snapshot = tmp_path / 'prior' / 'performance-source.py'
    snapshot.write_text('changed')
    with pytest.raises(ValueError, match='frozen prior'):
        fit_prior(dataset, tmp_path / 'prior')
