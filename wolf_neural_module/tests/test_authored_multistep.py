import copy
import json

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import authored_multistep as A
from wolfsymb_neural.data import multistep_families as F
from wolfsymb_neural.data import multistep_strategy as M
from wolfsymb_neural.data.authored_extra_families import parse_written
from wolfsymb_neural.errors import VerificationError
from wolfsymb_neural.search.native import available


def _strategy_example():
    expr, _ = parse_written('3/(s+1)+2/(t+1)+(s-1)/((s+1)*(t+1))+5/(s+t)')
    s, t = kernel.ws.symbols('s t')
    S = M.Strategy(expr, kernel.conditions(expr, M.BUDGET))
    S.merge(S.root, lambda a: (t+1) in M.den_factors(a))
    # together leaves the merged denominator expanded; factor it so (s+1) is visible again
    S.den(S.term(lambda a: any(f.kind == 'add' and len(f.args) == 4 for f in M.den_factors(a))), 'factor')
    S.merge(S.root, lambda a: (s+1) in M.den_factors(a))
    return expr, S


def test_authored_steps_bind_to_replayable_v2_actions():
    expr, S = _strategy_example()
    assert len(S.steps) == 3 and all(step['action']['version'] == 'rational-macros/2.1' for step in S.steps)
    assert M.replay(expr, S.conditions, S.steps) == S.state
    assert kernel.ws.equivalent(expr, S.state) is True


def test_replay_rejects_a_tampered_endpoint_or_action():
    expr, S = _strategy_example()
    bad = copy.deepcopy(S.steps); bad[0]['after'] = '0'*64
    with pytest.raises(ValueError): M.replay(expr, S.conditions, bad)
    bad = copy.deepcopy(S.steps); bad[2]['action']['operation'] = 'expand'
    with pytest.raises(ValueError): M.replay(expr, S.conditions, bad)


def test_difficulty_requires_beating_one_shot_and_single_actions():
    expr, S = _strategy_example()
    d = M.difficulty(expr, S.state, S.conditions, seconds=30)
    assert d['single_action_scan_complete'] and d['single_actions_tried'] == d['single_actions_enumerated']
    assert d['final_leaves'] < d['initial_leaves']
    trivial = M.difficulty(expr, kernel.ws.cancel(expr), S.conditions, seconds=30)
    assert not trivial['beats_one_shot']


def test_nontrivial_rule_and_selection_cap(monkeypatch):
    monkeypatch.setattr(A, 'TARGET', 5); monkeypatch.setattr(A, 'CAP', 2)
    good = {'error': None}
    rows = []
    for f in ('fa', 'fb', 'fc'):
        for k in range(4):
            rows.append({'family': f, 'key': f'k={k}', 'slot': A.slot_id(f, f'k={k}'), 'input_digest': f'{f}{k}', 'steps': [{}]*(2+k % 2),
                         'difficulty': {'beats_one_shot': True, 'beats_single_action': k != 3, 'single_action_scan_complete': True, 'initial_leaves': 10+k}})
    rows.append(dict(rows[0], key='dup', slot=A.slot_id('fa', 'dup')))
    rows.append({'family': 'fa', 'key': 'one', 'slot': 'x', 'input_digest': 'one', 'steps': [{}], 'difficulty': rows[0]['difficulty']})
    first, second = A.select(rows), A.select(list(reversed(rows)))
    assert first['selection_digest'] == second['selection_digest'] and first['selected'] == 5
    assert max(first['per_family'].values()) <= 2
    assert first['rejections']['single_action_as_good'] == 3 and first['rejections']['fewer_than_two_steps'] == 1
    assert len(first['exact_input_duplicates_removed']) == 1


def test_every_registered_family_builds_and_declares_inspiration():
    catalogue_size = 178
    for family in F.FAMILIES:
        item = F.candidates(family)[0]
        assert item['motifs'] and all(0 <= i < catalogue_size for i in item['motifs'])
        built = item['build']()
        if built is not None: kernel.validate(built['input'], M.BUDGET)


@pytest.mark.skipif(not available(), reason='native teacher required')
def test_wrong_recorded_endpoint_is_a_disagreement(tmp_path):
    row = A.plan_case('pole_bucket_merge', 'k=3')
    assert row['steps'], 'teacher produced a trace'
    (tmp_path/'plans').mkdir()
    tampered = dict(row); tampered['final_digest'] = '0'*64
    (tmp_path/'plans'/f"{row['slot']}.json").write_text(json.dumps(tampered))
    with pytest.raises(ValueError, match='endpoint'):
        A.check_case(tmp_path, {'slot': row['slot'], 'family': row['family'], 'key': row['key'], 'steps': len(row['steps'])})


@pytest.mark.skipif(not available(), reason='native teacher required')
def test_kernel_disagreement_raises_quarantining_error(tmp_path, monkeypatch):
    from wolfsymb_neural.contracts import Check
    row = A.plan_case('pole_bucket_merge', 'k=3')
    (tmp_path/'plans').mkdir(); (tmp_path/'plans'/f"{row['slot']}.json").write_text(json.dumps(row))
    monkeypatch.setattr(A, 'verify', lambda *a, **k: Check(False, 'false', 'exact', 'not_run', 0, 'forced'))
    with pytest.raises(VerificationError):
        A.check_case(tmp_path, {'slot': row['slot'], 'family': row['family'], 'key': row['key'], 'steps': len(row['steps'])})
