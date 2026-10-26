from copy import deepcopy

import pytest

from wolfsymb_neural.learning import fresh_ranking as R
from test_fresh_confirmation import inputs


def test_waves_preserve_isolation_and_report_shortage_without_replacement():
    rows, index, base, families, partition = inputs()
    result = R.select_waves(rows, index, base, families, partition, identity={})
    # Three unused instances per fit group: second wave cannot silently fill four.
    assert len(result['cases']) == 36
    assert sum(result['shortages_by_wave'][1].values()) == 12
    assert len({c['id'] for c in result['cases']}) == 36
    assert not {c['id'] for c in result['cases']} & {c['id'] for c in base}
    assert result == R.select_waves(rows[::-1], index, base[::-1], families, partition, identity={})
    reserved = result['cases'][0]['renaming']
    blocked = R.select_waves(rows, index, base, families, partition, identity={}, protected_keys=[reserved])
    assert all(c['renaming'] != reserved for c in blocked['cases'])


def decisions():
    return [{'root': f'r{i}', 'cluster': f'c{i // 3}', 'seen_mechanism': True,
             'models': {str(s): {'live_regret': .01} for s in range(3)},
             'baselines': {b: {'live_regret': .1} for b in ('constant', 'operation_mean', 'catalogue_order')}}
            for i in range(12)]


def test_primary_clusters_roots_and_seeds_and_requires_every_baseline():
    rows = decisions(); result = R.paired_summary(rows)
    assert result['passed']
    for comparison in result['comparisons'].values():
        assert comparison['complete_roots'] == 12
        assert comparison['components'] == 4
        assert comparison['paired_seed_choices'] == 36
        assert comparison['mean_regret_advantage'] == pytest.approx(.09)
        assert comparison['component_clustered_95_ci'] == pytest.approx([.09, .09])
    for row in rows: row['baselines']['catalogue_order']['live_regret'] = 0
    assert not R.paired_summary(rows)['passed']


def test_unresolved_live_choice_blocks_positive_known_only_result():
    rows = decisions(); rows[0]['models']['0']['live_regret'] = None
    result = R.paired_summary(rows)
    assert not result['passed']
    assert result['comparisons']['constant']['unresolved_paired_choices'] == 1
    assert result['comparisons']['constant']['complete_roots'] == 11
    assert result['comparisons']['constant']['mean_regret_advantage'] > 0


def test_unseen_challenges_do_not_count_as_primary_or_inflate_coverage():
    rows = decisions(); extra = deepcopy(rows[0]); extra.update(root='challenge', seen_mechanism=False)
    assert R.paired_summary(rows + [extra]) == R.paired_summary(rows)
    rows[0]['seen_mechanism'] = False
    assert not R.paired_summary(rows)['passed']
    with pytest.raises(ValueError, match='duplicate mathematical root'):
        R.paired_summary(rows + [rows[0]])
    del rows[0]['models']['2']
    with pytest.raises(ValueError, match='all three'):
        R.paired_summary(rows)


def test_panel_uses_live_root_and_proper_target_controls_without_outcomes():
    actions = []
    for target in ('root', 'small', 'large'):
        for op, inner in (('factor', ''), ('num', 'factor'), ('den', 'factor')):
            actions.append({'id': f'{target}-{op}', 'source': 'root', 'target': target,
                            'operation': op, 'arguments': {'inner_op': inner, 'coeff_op': ''}})
    context = {'source': 'root', 'actions': actions}
    roles = {'root': 'root_rational', 'small': 'proper_rational', 'large': 'proper_rational'}
    panel = R.choose_panel(context, roles, {'root': 200, 'small': 20, 'large': 70}, 6)
    assert [a['target'] for a in panel] == ['root'] * 3 + ['large'] * 3
    assert len({a['id'] for a in panel}) == 6
    assert all(a in actions for a in panel)
    assert panel == R.choose_panel({**context, 'actions': actions[::-1]}, roles,
                                   {'root': 200, 'small': 20, 'large': 70}, 6)
