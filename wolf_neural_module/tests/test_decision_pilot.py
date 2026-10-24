from dataclasses import asdict, replace

import pytest

from wolfsymb_neural import kernel, Budget
from wolfsymb_neural.learning import oracle as O
from wolfsymb_neural.learning.decision_pilot import select
from wolfsymb_neural.learning.deadline import DeadlineSolver
from wolfsymb_neural.serialization import digest_json
from wolfsymb_neural.search.native import available


def row(i, component='c'):
    return {'id': f'{i:064x}', 'root': f'r{i}', 'component': component, 'split': 'train', 'tensors': {},
            'provenance': {'source': 'original_constructor', 'external_expression_used': False}}


def test_input_only_component_selection_is_stable_and_deduplicates_inputs():
    rows = [row(i) for i in range(7)];costs = {r['root']: (i + 1) * 100 for i, r in enumerate(rows)}
    chosen = select(rows, costs)
    assert [r['root'] for r in chosen] == ['r0', 'r6', 'r3', 'r1']
    assert select(list(reversed(rows)), costs) == chosen
    keys = {r['root']: r['root'] for r in rows};keys['r6'] = 'r0'
    assert len({keys[r['root']] for r in select(rows, costs, input_keys=keys)}) == 4
    assert select([*rows, {**row(100), 'split': 'validation'}], costs) == chosen
    with pytest.raises(ValueError):select([{**rows[0], 'evaluation_only': True}, *rows[1:]], costs)
    with pytest.raises(ValueError):select(rows[:2], costs)


def test_oracle_options_are_explicit_and_cannot_silently_change_default_search():
    for kwargs in ({'oracle_mode': 'unknown'}, {'oracle_mode': 'priority'},
                   {'checkpoint': 'model', 'oracle_mode': 'priority'},
                   {'checkpoint': 'model', 'profile': 'audit-lazy', 'oracle_mode': 'priority', 'scheduler_checkpoint': 'sidecar'}):
        with pytest.raises(ValueError):DeadlineSolver(**kwargs)
    expr = kernel.parse('x+y')
    with pytest.raises(ValueError):DeadlineSolver().solve(expr, _oracle_hint={})
    with pytest.raises(ValueError):DeadlineSolver('model', profile='audit-lazy', oracle_mode='priority').solve(expr)


def test_hint_binding_and_raw_expression_ownership():
    expr = kernel.parse('x+y');target = expr;budget = Budget(catalogue='v3', max_depth=8)
    action = {'source': kernel.encode(expr), 'target': kernel.encode(target), 'variable': None,
              'operation': 'factor', 'subset': [], 'inner_op': '', 'coeff_op': ''}
    hint = O.pack(expr, budget, [action]);raw = O.decode(hint, expr, budget)
    assert raw[0]['source'] == expr and raw[0]['target'] == expr
    assert O.decode(hint, expr, replace(budget, seconds=.1))
    with pytest.raises(ValueError):O.decode(hint, expr, replace(budget, max_actions=1))
    with pytest.raises(ValueError):O.decode(hint, kernel.parse('z+1'), budget)
    wrong = {**hint, 'actions': [{**action, 'target': kernel.encode(kernel.parse('z'))}]}
    wrong.pop('id');wrong['id'] = digest_json(wrong)
    with pytest.raises(ValueError):O.decode(wrong, expr, budget)
    with pytest.raises(ValueError):O.pack(expr, budget, [action] * 9)


def test_pilot_checkpoint_rejects_corruption(tmp_path):
    import gzip, json
    from wolfsymb_neural.learning.decision_pilot import write_checked, read_checked
    path = tmp_path / 'case.json.gz';write_checked(path, {'observation': {'value': 1}})
    assert read_checked(path)['observation']['value'] == 1
    payload = read_checked(path);payload['observation']['value'] = 2
    path.write_bytes(gzip.compress(json.dumps(payload).encode()))
    with pytest.raises(ValueError, match='checksum'):read_checked(path)


def test_truncated_log_does_not_turn_unobserved_action_into_a_bad_move():
    from wolfsymb_neural.learning.decision_pilot import witness_observation
    action = {'id': 'a', 'source': 's', 'operation': 'factor', 'target': 't', 'arguments': {'variable': '', 'subset': []}}
    case = {'observation': {'teacher_qualified': True}, 'qualification': {'result': {'trace': [{'action': action}]}}, 'root_catalogue': [action]}
    event = {'action_id': 'a', 'source': 's', 'kind': 'proposal', 'elapsed_seconds': .01}
    envelope = {'worker_completed': True, 'result': {'stats': {'decision_trace': {'omitted_events': 1, 'events': [event]}}}}
    assert witness_observation(case, envelope, .1)['steps'][0]['status'] == 'unknown_after_observed_proposal'
    envelope['result']['stats']['decision_trace']['omitted_events'] = 0
    assert witness_observation(case, envelope, .1)['steps'][0]['status'] == 'proposed_not_attempted'


@pytest.mark.skipif(not available(), reason='optional native inference')
def test_isolated_research_hint_is_not_evidence_and_does_not_leak_between_requests(tmp_path):
    from wolfsymb_neural.learning import controller as M
    from wolfsymb_neural.check import replay
    p = M.initialize(width=0, catalogue='v3');p['input.w'].fill(0);p['input.b'][:] = [1, -30, 0]
    M.save(tmp_path, p, width=0)
    expr = kernel.parse('(x^2-1)/(x-1)');budget = Budget(seconds=2, catalogue='v3', max_actions=24, max_candidates=4, max_depth=4)
    action = {'source': kernel.encode(expr), 'target': kernel.encode(expr), 'variable': None,
              'operation': 'factor', 'subset': [], 'inner_op': '', 'coeff_op': ''}
    for mode in ('decode_only', 'priority'):
        with DeadlineSolver(tmp_path, profile='audit-lazy', reserve_every=4, oracle_mode=mode,
                            amortized=False, reuse_admission=True) as solver:
            first = solver.solve_resident(expr, budget=budget, _oracle_hint=O.pack(expr, budget, [action]))
            assert first['worker_completed'] and first['oracle_mode'] == mode
            assert first['result']['stats']['oracle_hits'] > 0 if mode == 'priority' else first['result']['stats']['oracle_hits'] == 0
            assert replay(first['result']) == kernel.decode(first['result']['output_cbor'])
            second = solver.solve_resident(expr, budget=budget, _oracle_hint=O.pack(expr, budget, []))
            assert second['result']['stats']['oracle_hits'] == 0
