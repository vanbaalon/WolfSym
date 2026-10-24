import pytest

from wolfsymb_neural.learning.case_analysis import consistency, paired_rows, summarize, telemetry


def observation(case, method, after, block=0):
    return {'case': case, 'method': method, 'after': after, 'before': 100, 'component': 'c',
            'seed': 0, 'block': block, 'seconds': .1, 'worker_completed': False}


def test_pairing_preserves_source_budget_and_repetition_identity():
    rows = [observation('a', 'left', 20), observation('a', 'right', 50),
            observation('a', 'left', 60, 1), observation('a', 'right', 50, 1)]
    pairs = paired_rows(rows, 'left', 'right')
    assert [p['delta'] for p in pairs] == [.3, -.1]
    s = summarize(pairs)
    assert (s['roots'], s['paired_requests'], s['wins'], s['losses']) == (1, 2, 1, 1)
    assert s['root_consistency'] == {'mixed_signs': 1}
    assert s['mean_root_normalized_gain'] == pytest.approx(.1)
    with pytest.raises(ValueError):paired_rows(rows[:-1], 'left', 'right')
    with pytest.raises(ValueError):paired_rows([*rows, rows[0]], 'left', 'right')
    with pytest.raises(ValueError):paired_rows([rows[0], {**rows[1], 'before': 50}], 'left', 'right')


def test_case_weighting_does_not_count_repeats_as_extra_roots():
    pairs = [{'case': 'a', 'delta': 1., 'before': 100, 'left_after': 0, 'right_after': 100}] * 4
    pairs += [{'case': 'b', 'delta': -1., 'before': 100, 'left_after': 100, 'right_after': 0}]
    s = summarize(pairs)
    assert s['roots'] == 2 and s['paired_requests'] == 5
    assert s['mean_root_normalized_gain'] == 0
    assert consistency([0, 0]) == 'all_ties'
    assert consistency([0, .1]) == 'wins_and_ties'
    assert consistency([-.1, -.2]) == 'all_losses'


def test_incomplete_worker_counters_are_not_imputed_as_complete_zeros():
    pairs = paired_rows([observation('a', 'left', 20), observation('a', 'right', 50)], 'left', 'right')
    result = telemetry(pairs, {})
    assert result['complete_paired_workers'] == 0 and result['censored_pairs'] == 1
    assert result['completed_worker_means']['left']['actions_attempted'] is None


def test_training_tail_contribution_uses_masks_and_ancestry_weights(monkeypatch):
    import numpy as np
    from wolfsymb_neural.learning import case_analysis as A, scheduler as S, scheduler_data as D
    data = {'x': np.zeros((1, 8, 2, 414), np.float32), 'y': np.zeros((1, 8, 2, 2), np.float32),
            'mask': np.ones((1, 8, 2), np.float32)}
    data['y'][..., 0] = [1, 20];data['y'][..., 1] = 1 / 8
    p = {k: np.zeros_like(v) for k, v in S.initialize().items()};p['input.b'][:] = [1, 1 / 8]
    monkeypatch.setattr(D, 'load', lambda _: ({'train': data}, {'cases': [{'split': 'train', 'component': 'c'}]}))
    monkeypatch.setattr(S, 'load', lambda _: (p, {'id': 'historical'}))
    report = A.training_heads('unused', 'unused')
    assert report['observations'] == 16 and report['tail_observations'] == 8
    assert report['tail_action_weight'] == .5
    assert all(r['fraction_joint_error_on_targets_above_16'] == 1 for r in report['runs'])
    data['mask'][:, :, 1] = 0
    report = A.training_heads('unused', 'unused')
    assert report['observations'] == 8 and report['tail_observations'] == 0
    assert report['tail_action_weight'] == 0
