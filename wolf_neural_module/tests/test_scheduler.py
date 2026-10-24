import json
import os
from types import SimpleNamespace

import numpy as np
import pytest

from wolfsymb_neural.learning import scheduler as S, scheduler_data as D, scheduler_training as T
from wolfsymb_neural.serialization import digest_json


def edge(a, b, ident):
    return {'source': a, 'target': b, 'action': SimpleNamespace(id=ident), 'seconds': .001}


def test_joint_labels_follow_work_witness_not_independent_terminal_minimum():
    case = {'root': 'r', 'split': 'train', 'component': 'c', 'actions': [{'id': 'a'}, {'id': 'missing'}]}
    graph = {'split': 'train', 'provenance': {'component': 'c'}, 'costs': {'r': 100, 'm': 50, 'b': 49.5},
             'edges': [edge('r', 'm', 'a'), edge('m', 'b', 'b')]}
    values, witnesses = D.labels(case, graph, 3)
    np.testing.assert_array_equal(values['mask'], np.tile([1, 0, 0], (8, 1)))
    np.testing.assert_array_equal(values['y'][:, 0], np.tile([.5, 1 / 8], (8, 1)))
    assert witnesses[-1]['actions']['a']['endpoint'] == 'm'
    assert witnesses[-1]['actions']['a']['witness_actions'] == ['a']
    with pytest.raises(ValueError):D.labels({**case, 'split': 'validation'}, graph, 3)


def test_horizon_is_an_input_and_growth_target_is_preserved():
    case = {'root': 'r', 'split': 'train', 'component': 'c', 'actions': [{'id': 'a'}]}
    graph = {'split': 'train', 'provenance': {'component': 'c'}, 'costs': {'r': 100, 'g': 150, 'b': 10},
             'edges': [edge('r', 'g', 'a'), edge('g', 'b', 'b')]}
    values, _ = D.labels(case, graph, 1)
    np.testing.assert_allclose(values['y'][:2, 0], [[1.5, 1 / 8], [.1, 2 / 8]])
    x = S.features(np.zeros((2, 413), np.float32), [1, 2])
    np.testing.assert_array_equal(x[:, -1], [1 / 8, 2 / 8])
    for h in (0, 9, 1.5, np.inf):
        with pytest.raises(ValueError):S.features(np.zeros(413), h)


def test_score_uses_root_units_and_counts_selected_action_once():
    def score(r, terminal, steps, prefix=0, h=8):
        return S.priority(source_ratio=r, prefix_depth=prefix, benefit=.4, log_seconds=-30,
                          remaining_seconds=1, horizon=h, prediction=[terminal, steps / 8], mode='decomposed')
    assert score(2, .58, 2, 3) == 1_210_000
    assert score(2, .55, 5, 3) == 1_180_000
    assert score(1, 1.5, 1, h=1) == 1_510_000
    assert score(1, .1, 2) == 120_000
    # The legacy combined target cannot distinguish these two witnesses.
    assert .58 + .01 * 2 == pytest.approx(.55 + .01 * 5)
    np.testing.assert_array_equal(S.decoded([20, 3], 2), [16, 2])
    np.testing.assert_array_equal(S.decoded([-1, -3], 8), [0, 1])
    with pytest.raises(ValueError):S.decoded([np.nan, 1], 2)
    with pytest.raises(ValueError):S.priority(source_ratio=1, prefix_depth=0, benefit=1, log_seconds=-30,
                                             remaining_seconds=1, horizon=2, mode='decomposed')


def test_conditional_pair_forward_and_safe_bound_checkpoint(tmp_path):
    p = S.initialize(3)
    x = np.zeros((2, 414), np.float32);x[:, 0] = 2;x[:, 413] = 1;x[0, 384] = 1;x[1, 385] = 1
    p['typed.op'][0, :4] = [.1, .2, .3, .4]
    p['input.w'].fill(0);p['input.b'].fill(0)
    np.testing.assert_allclose(S.forward(p, x), [[.2, .4], [.6, .8]])
    manifest = S.save(tmp_path, p, parent_policy='a' * 64)
    loaded, _ = S.load(tmp_path, parent_policy='a' * 64)
    np.testing.assert_array_equal(S.forward(p, x), S.forward(loaded, x))
    with pytest.raises(ValueError):S.load(tmp_path, parent_policy='b' * 64)
    policy = S.SchedulerPolicy(tmp_path, parent_policy='a' * 64)
    assert not policy.parameters['input.w'].flags.writeable
    m = json.loads((tmp_path / 'checkpoint.json').read_text())
    m['contract']['outputs'].reverse();m.pop('id');m['id'] = digest_json(m)
    (tmp_path / 'checkpoint.json').write_text(json.dumps(m))
    with pytest.raises(ValueError):S.load(tmp_path)
    S.save(tmp_path, p, parent_policy='a' * 64)
    artifact = tmp_path / manifest['weights']['file'];artifact.write_bytes(artifact.read_bytes() + b'x')
    with pytest.raises(ValueError):S.load(tmp_path)


def fixture_data():
    rng = np.random.default_rng(2);data = {};cases = []
    for split, n in (('train', 3), ('validation', 2)):
        x = rng.normal(0, .01, (n, 8, 2, 413)).astype(np.float32)
        x[..., 384:403] = 0;x[..., 412] = 0;x[:, :, 0, 384] = 1;x[:, :, 1, 385] = 1
        x = S.features(x, np.arange(1, 9)[None, :, None])
        y = np.zeros((n, 8, 2, 2), np.float32);y[..., 0] = [.4, .8];y[..., 1] = 1 / 8
        data[split] = {'x': x, 'y': y, 'mask': np.ones((n, 8, 2), np.float32)}
        cases.extend({'split': split, 'component': split + str(i % 2)} for i in range(n))
    return data, {'id': 'c' * 64, 'cases': cases}


def test_weights_balance_ancestry_before_panels_and_horizons():
    data, m = fixture_data();rows = [r for r in m['cases'] if r['split'] == 'train']
    w = T.panel_weights(data['train'], rows)
    np.testing.assert_allclose(w.sum(axis=1), [.25, .5, .25])
    data['train']['mask'][0, 1:] = 0
    w = T.panel_weights(data['train'], rows)
    assert w[0, 0] == .25 and w[0, 1:].sum() == 0
    means = T.controls(data['train'], rows)
    np.testing.assert_allclose(means['global'], [.6, 1 / 8])


@pytest.mark.skipif(os.environ.get('MLX_ENABLE_TF32') != '0', reason='full float32 required')
def test_training_parity_finite_gradients_and_exact_interrupted_resume(tmp_path, monkeypatch):
    pytest.importorskip('mlx.core')
    monkeypatch.setattr(D, 'load', lambda _: fixture_data())
    args = {'parent_policy': 'a' * 64, 'epochs': 2, 'batch_size': 4, 'seconds': 30}
    first = T.train('fixture', tmp_path / 'resume', max_steps=2, **args)
    assert first['status'] == 'checkpointed' and first['step'] == 2
    report = T.train('fixture', tmp_path / 'resume', **args)
    full = T.train('fixture', tmp_path / 'full', **args)
    assert full['numpy_mlx_parity'] and report['executed_steps'] == full['executed_steps'] == 12
    a, ma = S.load(tmp_path / 'resume');b, mb = S.load(tmp_path / 'full')
    for k in a:np.testing.assert_array_equal(a[k], b[k])
    assert ma['training'] == mb['training']
    assert report['selected_validation'] == full['selected_validation']
    assert report['selected_validation']['joint_mse'] < report['initial_validation']['joint_mse']
    with pytest.raises(ValueError):T.train('fixture', tmp_path / 'resume', **{**args, 'batch_size': 3})
