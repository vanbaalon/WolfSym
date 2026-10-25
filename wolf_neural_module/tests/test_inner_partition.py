from copy import deepcopy
import pytest

from wolfsymb_neural.learning.inner_partition import freeze, role, select, validate
from wolfsymb_neural.serialization import digest_json


def row(i, *, split='train', component=None, **provenance):
    return {'id': str(i), 'component': component or f'group-{i}', 'split': split,
            'provenance': {'external_expression_used': False, **provenance}}


def test_partition_is_order_independent_and_preserves_global_train():
    rows = [row(i) for i in range(16)]
    manifest = freeze(rows, {}, identity={'source': 'fixture'})
    assert manifest == freeze(list(reversed(rows)), {}, identity={'source': 'fixture'})
    assert manifest['fit_components'] == 12 and manifest['transfer_components'] == 4
    assert manifest['coverage_gate_passed']
    fit, transfer = select(rows, manifest, 'fit'), select(rows, manifest, 'transfer')
    assert {r['component'] for r in fit}.isdisjoint(r['component'] for r in transfer)
    assert len(fit) == 12 and len(transfer) == 4
    assert all(r['split'] == 'train' and r['inner_partition'] == manifest['id'] for r in fit+transfer)
    assert all(r['inner_split'] == 'fit' for r in fit)


def test_transitive_ancestry_canonical_and_outer_reservations_close_together():
    rows = [dict(row('a'), family='fa'), dict(row('b'), family='fb'),
            row('c', student_root_id='b'), row('held', split='validation', ancestry='reserved'),
            row('d', ancestry='reserved', student_root_id='c')]
    families = {name: {'canonical': 'same-canonical', 'split': 'train', 'status': 'admitted', 'provenance': {}}
                for name in ('fa', 'fb')}
    manifest = freeze(rows, families, identity={})
    assert len(manifest['groups']) == 1
    group = manifest['groups'][0]
    assert group['inner_split'] == 'excluded' and 'crosses_global_partition' in group['excluded_reasons']
    assert manifest['eligible_components'] == 0
    with pytest.raises(ValueError): role(rows[0], manifest)
    with pytest.raises(ValueError): select(rows, manifest, 'fit')


def test_metadata_family_status_and_explicit_aliases_are_conservative():
    family = {'canonical': 'canonical', 'split': 'test', 'status': 'quarantined',
              'provenance': {'component': 'alias', 'seed_id': 'parent'}}
    rows = [dict(row('a'), family='f'), row('parent'), row('x', component='alias')]
    m = freeze(rows, {'f': family}, identity={})
    assert len(m['groups']) == 1
    assert m['groups'][0]['inner_split'] == 'excluded'
    assert 'unadmitted_garden_family' in m['groups'][0]['excluded_reasons']
    with pytest.raises(ValueError): freeze(rows, {}, identity={})
    with pytest.raises(ValueError): freeze([row(0), row(0)], {}, identity={})


def test_derived_rows_inherit_known_parent_and_cannot_cross_or_invent_groups():
    rows = [row(i) for i in range(16)]; m = freeze(rows, {}, identity={})
    fit = select(rows, m, 'fit')[0]; transfer = select(rows, m, 'transfer')[0]
    derived = row('new-route', component=fit['component'], source_root_id=fit['id'])
    assert role(derived, m) == 'fit'
    with pytest.raises(ValueError): role(row('unknown', component=fit['component']), m)
    with pytest.raises(ValueError): role({**derived, 'split': 'validation'}, m)
    forged = deepcopy(derived); forged['provenance']['student_root_id'] = transfer['id']
    with pytest.raises(ValueError): role(forged, m)
    forged = deepcopy(derived); forged['provenance']['descriptor'] = {'component': transfer['component']}
    with pytest.raises(ValueError): role(forged, m)
    with pytest.raises(ValueError): role(row('external', component=fit['component'], source_root_id=fit['id'], external_expression_used=True), m)


def test_assignment_and_coverage_cannot_be_changed_by_rehashing():
    m = freeze([row(i) for i in range(16)], {}, identity={})
    assert validate(m) is m
    broken = deepcopy(m); broken['groups'][0]['inner_split'] = 'transfer' if broken['groups'][0]['inner_split'] == 'fit' else 'fit'
    broken.pop('id'); broken['id'] = digest_json(broken)
    with pytest.raises(ValueError): validate(broken)
    small = freeze([row(i) for i in range(12)], {}, identity={})
    assert small['transfer_components'] == 3 and not small['coverage_gate_passed']
    with pytest.raises(ValueError): select([row(0)], small, 'fit')


def test_only_full_state_links_join_components_not_shared_variables_or_operations():
    rows = [row(0), row(1)]
    # A common subexpression target is not an equivalent full-state identity.
    for i, r in enumerate(rows):
        r['provenance']['student_segments'] = [{'source_digest': f'full-{i}', 'trace': [
            {'action': {'source': f'full-{i}', 'target': 'shared-x', 'operation': 'factor'}, 'after': f'after-{i}'}]}]
    assert freeze(rows, {}, identity={})['eligible_components'] == 2
    rows[1]['provenance']['student_segments'][0]['trace'][0]['after'] = 'after-0'
    assert freeze(rows, {}, identity={})['eligible_components'] == 1
