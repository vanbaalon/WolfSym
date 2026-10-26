from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from wolfsymb_neural.learning import coverage_repair as R, controller_data as D, inner_partition as P
from wolfsymb_neural.learning import teacher_lineage as L
from wolfsymb_neural.learning.checkpoint import sha, write_tensors
from wolfsymb_neural.learning.performance import save
from wolfsymb_neural.serialization import digest_json
from test_fresh_confirmation import inputs
from test_typed_coverage import store


def sources():
    _, raw, base, _, partition = inputs()
    index = {r['id']: r for r in raw.values()}
    cases = []
    for c in base:
        if next(g for g in partition['groups'] if c['component'] in g['members'])['inner_split'] != 'fit': continue
        c = deepcopy(c); c['provenance']['source_root_id'] = c['id']
        c['path_context'] = {'source': index[c['id']]['digest']}; cases.append(c)
    return cases, index, partition


def test_selection_is_bounded_whole_fit_ancestry_and_order_independent():
    cases, index, partition = sources()
    first = R.select_sources(cases, index, partition, set())
    assert len(first) == 12 and len({r['component'] for r in first}) == 12
    assert first == R.select_sources(cases[::-1], index, partition, set())
    with pytest.raises(ValueError, match='twelve'): R.select_sources(cases, index, partition, set(), 13)
    with pytest.raises(ValueError, match='reserved or retired'):
        R.select_sources(cases, index, partition, {cases[0]['id']})
    altered = deepcopy(cases); altered[0]['provenance']['evaluation_only'] = True
    with pytest.raises(ValueError, match='reserved or retired'):
        R.select_sources(altered, index, partition, set())


def test_only_a_distinct_checked_prefix_is_nominated():
    cases, index, partition = sources(); prefix = deepcopy(cases[0])
    prefix.update(id='prefix', root='stored-node', path_context={'source': 'different-source'})
    result = R.select_sources([*cases, prefix], index, partition, set())
    assert next(r for r in result if r['root'] == cases[0]['id'])['prefix'] == 'prefix'
    prefix['path_context']['source'] = cases[0]['path_context']['source']
    result = R.select_sources([*cases, prefix], index, partition, set())
    assert next(r for r in result if r['root'] == cases[0]['id'])['prefix'] is None


def test_coverage_requires_executed_diverse_alternatives_not_many_factoring_labels():
    def action(op): return {'operation': op, 'source': 's', 'target': 't', 'arguments': {'inner_op': ''}}
    cases = [{'component': 'a', 'actions': [action('cancel'), action('together')]},
             {'component': 'b', 'actions': [action('cancel'), action('together')]}]
    config = {'minimum_resolved_panels': 2, 'minimum_components': 2,
              'minimum_nonfactoring_returns': 4, 'minimum_repeated_nonfactoring_signatures': 2}
    batch = {'mask': np.ones((2, 2), np.float32)}
    assert R.coverage(batch, cases, config)['passed']
    batch['mask'][0, 1] = 0
    assert not R.coverage(batch, cases, config)['passed']
    batch['mask'].fill(1)
    for c in cases:
        for a in c['actions']: a['operation'] = 'factor'
    assert not R.coverage(batch, cases, config)['passed']


def test_sparse_action_reservation_retains_controls_and_only_uses_live_candidates():
    def action(op, target, inner=''):
        return {'id': op + target, 'operation': op, 'source': 'root', 'target': target,
                'arguments': {'inner_op': inner, 'coeff_op': ''}}
    live = [action(op, target, inner) for target in ('root', 'proper')
            for op, inner in (('factor', ''), ('num', 'factor'), ('den', 'factor'))]
    live += [action('horner', 'root'), action('horner', 'proper'), action('together', 'proper')]
    context = {'source': 'root', 'actions': live}; roles = {'root': 'root_rational', 'proper': 'proper_polynomial'}
    panel = R.repair_panel(context, roles, {'root': 200, 'proper': 80}, 12)
    assert {a['id'] for a in panel} == {a['id'] for a in live}
    assert len(panel) == 9 and len({a['id'] for a in panel}) == 9
    assert panel == R.repair_panel({**context, 'actions': live[::-1]}, roles, {'root': 200, 'proper': 80}, 12)


def test_hidden_control_preserves_features_floors_and_original_artifacts(tmp_path):
    originals, _, partition = sources(); original = originals[0]
    line = L.make(partition['id'], [{'kind': 'deterministic_b2', 'checkpoint': None,
                                   'path': 'unit-test', 'sha256': 'a' * 64}])
    for name, ident in (('base', 'b' * 64), ('new', 'c' * 64)):
        c, arrays = store(tmp_path / name, ident)
        if name == 'new':
            arrays['mask'][2] = 0
            c['observations'] = [{'status': 'checked'}, {'status': 'checked'}, {'status': 'timing_censored'}]
            path = tmp_path / name / 'cases' / (ident + '.safetensors')
            write_tensors(path, arrays); c['tensors']['sha256'] = sha(path)
        c.update(component=original['component'], provenance={**original['provenance'], 'teacher_lineage': line})
        m = {'schema': D.VERSION, 'identity': {'features': 'arithmetic-relations/5',
             'budget': {'catalogue': 'v3'}}, 'cases': [c]}; m['id'] = digest_json(m)
        save(tmp_path / name / 'dataset.json', m)
    tensor = tmp_path / 'new/cases' / ('c' * 64 + '.safetensors'); before = sha(tensor)
    batches = {}
    for hidden in (True, False):
        out = tmp_path / str(hidden)
        R.fitting_view(tmp_path / 'base', tmp_path / 'new', out, partition, hidden)
        batches[hidden], _ = D.load(out, require_clean_teacher=True)
    np.testing.assert_array_equal(batches[True]['train']['x'], batches[False]['train']['x'])
    R.matched_views(batches[True]['train'], batches[False]['train'], 1)
    assert batches[True]['train']['mask'][1].sum() == 0
    assert batches[False]['train']['mask'][1].sum() == 2
    assert batches[True]['train']['witness_floor_mask'][1].sum() == 0
    assert batches[False]['train']['witness_floor_mask'][1].sum() == 1
    assert sha(tensor) == before
    manifest = D._manifest(tmp_path / 'new/dataset.json')
    manifest['cases'][0]['provenance']['evaluation_only'] = True
    save(tmp_path / 'new/dataset.json', manifest)
    with pytest.raises(ValueError, match='reserved source'):
        R.fitting_view(tmp_path / 'base', tmp_path / 'new', tmp_path / 'blocked', partition, False)


def fits():
    return [{'arm': a, 'seed': s, 'new': {'mean_best_known_regret': .005},
             'old': {'mean_best_known_regret': .005}, 'parent_old': {'mean_best_known_regret': .005},
             'steps': 320, 'rng': {'state': s}} for a in ('hidden', 'visible') for s in (0, 1, 2)]


def test_matched_view_guard_preserves_inherited_floors_and_every_feature():
    hidden = {k: np.zeros((2, 3), np.float32) for k in ('x', 'witness_floor_mask', 'witness_ns2_benefit', 'mask', 'ns2_benefit')}
    visible = deepcopy(hidden); visible['witness_floor_mask'][1, 1] = 1
    R.matched_views(hidden, visible, 1)
    visible['witness_floor_mask'][0, 1] = 1
    with pytest.raises(AssertionError): R.matched_views(hidden, visible, 1)
    visible = deepcopy(hidden); visible['x'][1, 1] = 1
    with pytest.raises(AssertionError): R.matched_views(hidden, visible, 1)


def test_explicit_source_amendment_preserves_original_pin_and_rejects_protocol_changes(tmp_path):
    previous = {'source_sha256': 'old', 'config': {'epochs': 20}, 'teacher_sha256': 'teacher'}
    save(tmp_path / 'identity.json', previous)
    current = {**previous, 'source_sha256': 'new'}
    with pytest.raises(ValueError, match='explicit pinned'): R.pin_execution(tmp_path, current)
    amendment = {'previous_identity_sha256': sha(tmp_path / 'identity.json'),
                 'old_source_sha256': 'old', 'new_source_sha256': 'new', 'completed_controls': [],
                 'frozen_teacher': {'path': 'identity.json', 'sha256': sha(tmp_path / 'identity.json')}}
    path = tmp_path / 'amendment.json'; save(path, amendment)
    R.pin_execution(tmp_path, current, path)
    assert D._manifest(tmp_path / 'identity.json') == previous
    assert D._manifest(tmp_path / 'execution-amendment.json') == amendment
    with pytest.raises(ValueError, match='cannot change data, protocol'):
        R.pin_execution(tmp_path, {**current, 'config': {'epochs': 21}}, path)


def test_fitting_gate_requires_all_final_seeds_and_both_retention_controls():
    config = {'maximum_new_regret': .01, 'retention_allowance': .01}
    rows = fits(); assert R.fit_gate(rows, config)['passed']
    rows[-1]['new']['mean_best_known_regret'] = .02
    assert not R.fit_gate(rows, config)['passed']
    rows = fits(); rows[-1]['old']['mean_best_known_regret'] = .02
    rows[2]['old']['mean_best_known_regret'] = .1
    assert not R.fit_gate(rows, config)['passed']  # Frozen parent still protects retention.
    rows = fits(); rows[-1]['rng'] = {'state': -1}
    assert not R.fit_gate(rows, config)['passed']
    with pytest.raises(ValueError, match='six matched'): R.fit_gate(rows[:-1], config)
