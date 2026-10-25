from copy import deepcopy
import json
import sqlite3

import pytest

from wolfsymb_neural.learning import fresh_confirmation as F
from wolfsymb_neural.learning import inner_partition as P
from wolfsymb_neural.serialization import digest_json


def inputs():
    rows = []; index = {}; base = []; families = {}
    for i in range(16):
        component = f'group-{i:02d}'
        for variant, leaves in enumerate((150, 180, 230, 1200)):
            ident = f'{i}-{variant}'
            descriptor = {'schema': 'owned/1', 'family': 'recipe', 'component': component,
                          'split': 'train', 'variant': variant}
            row = {'id': ident, 'component': component, 'split': 'train', 'provenance': {
                'source': 'original_constructor', 'external_expression_used': False, 'descriptor': descriptor}}
            rows.append(row)
            index[digest_json(descriptor)] = {'id': ident, 'descriptor': descriptor,
                'status': 'screened', 'canonical': 'c'+ident, 'renaming': 'r'+ident,
                'digest': 'd'+ident, 'leaves': leaves, 'stratum': '1000_10000' if leaves > 999 else '100_299'}
            if variant == 0:
                row['family'] = ident; base.append(row)
                families[ident] = {'status': 'admitted', 'provenance': {**row['provenance'],
                    'seed_id': ident, 'root_digest': 'd'+ident}}
    partition = P.freeze(base, {k: {**v, 'split': 'train', 'canonical': k} for k, v in families.items()}, identity={})
    return rows, index, base, families, partition


def test_selection_reuses_fit_assignment_excludes_equivalents_and_is_order_independent():
    rows, index, base, families, partition = inputs()
    fit = {g['canonical_component'] for g in partition['groups'] if g['inner_split'] == 'fit'}
    target = next(r for r in rows if r['component'] in fit and r['id'].endswith('-1'))
    index[digest_json(target['provenance']['descriptor'])]['renaming'] = 'r'+base[0]['id']
    result = F.select(rows, index, base, families, partition, identity={})
    assert result == F.select(rows[::-1], index, base[::-1], families, partition, identity={})
    assert len(result['cases']) == 24
    assert {r['component'] for r in result['cases']} == fit
    assert target['id'] not in {r['id'] for r in result['cases']}
    assert all(r['evaluation_only'] and not r['training_admitted'] for r in result['cases'])
    assert all(r['family_parent_id'] in {r['id'] for r in base} for r in result['cases'])
    assert all('source_root_id' not in r for r in result['cases'])
    assert len({r['renaming'] for r in result['cases']}) == 24
    assert sum(r['stratum'] == '1000_10000' for r in result['cases']) == 12
    with pytest.raises(ValueError, match='new or conflicting parent'):
        P.role(next(r for r in rows if r['id'] == result['cases'][0]['id']), partition)


def test_missing_or_broken_family_origin_blocks_confirmation():
    rows, index, base, families, partition = inputs()
    families[base[0]['family']]['provenance']['root_digest'] = 'unrelated'
    with pytest.raises(ValueError, match='recorded descendant'):
        F.select(rows, index, base, families, partition, identity={})
    p = families[base[0]['family']]['provenance']
    p.update(seed_id='derived', student_root_id=base[0]['id'], student_segments=[{
        'source_digest': 'd'+base[0]['id'],
        'trace': [{'action': {'source': 'd'+base[0]['id']}, 'after': 'unrelated'}]}])
    # Admitted descendants inherit the mathematical family's exclusion keys.
    F.select(rows, index, base, families, partition, identity={})
    p['student_segments'][0]['trace'][0]['action']['source'] = 'wrong-source'
    with pytest.raises(ValueError, match='broken family ancestry trace'):
        F.select(rows, index, base, families, partition, identity={})
    del families[base[0]['family']]
    with pytest.raises(ValueError, match='missing trained family'):
        F.select(rows, index, base, families, partition, identity={})


def test_selection_rejects_unknown_input_roles_and_never_replaces_outcome_failures():
    rows, index, base, families, partition = inputs()
    result = F.select(rows, index, base, families, partition, identity={})
    first = result['cases'][0]
    altered = deepcopy(rows)
    next(r for r in altered if r['id'] == first['id'])['provenance']['descriptor']['component'] = 'other'
    with pytest.raises(ValueError, match='source/role'):
        F.select(altered, index, base, families, partition, identity={})
    # A key-only frozen reservation excludes a candidate before any solver run.
    reserved = F.select(rows, index, base, families, partition, identity={}, protected_keys=[first['renaming']])
    assert first['id'] not in {r['id'] for r in reserved['cases']}


def test_sqlite_index_only_needs_scalar_metadata_not_expression_blobs(tmp_path):
    path = tmp_path/'staging.sqlite'
    with sqlite3.connect(path) as db:
        db.execute('CREATE TABLE cases(id,descriptor,result)')
        db.execute('INSERT INTO cases VALUES(?,?,?)', ('x', json.dumps({'family': 'f'}), json.dumps({
            'status': 'screened', 'row': {'id': 'seed', 'expression_cbor': 'intentionally not decodable'},
            'canonical': 'c', 'renaming': 'r', 'digest': 'd', 'leaves': 101, 'stratum': '100_299'})))
    item = next(iter(F.staging_index(path).values()))
    assert item['id'] == 'seed' and item['leaves'] == 101
    assert 'expression_cbor' not in item


def test_paired_schedule_and_grouped_summary_do_not_count_seeds_as_families():
    rows, index, base, families, partition = inputs()
    cohort = F.select(rows, index, base, families, partition, identity={})
    requests = F.schedule(cohort, [0, 1, 2], [.1, 1.], 19)
    assert requests == F.schedule(cohort, [0, 1, 2], [.1, 1.], 19)
    assert len(requests) == 288
    costs = {r['id']: r['leaves'] for r in cohort['cases']}
    observations = [{**r, 'before': costs[r['case']], 'after': costs[r['case']]*(.8 if r['arm'] == 'policy' else .9),
                     'path_replayed': True} for r in requests]
    report = F.summarize(cohort, observations, requests)
    assert report['paths_replayed'] == 288
    for item in report['comparisons'].values():
        assert item['components'] == 12 and item['pairs'] == 72
        assert item['wins'] == 72 and item['mean_root_normalized_gain'] == pytest.approx(.1)
        assert item['component_clustered_95_ci'] == pytest.approx([.1, .1])
    with pytest.raises(ValueError, match='incomplete or duplicate'):
        F.summarize(cohort, observations[:-1], requests)
    bad = deepcopy(observations); bad[0]['before'] += 1
    with pytest.raises(ValueError, match='paired input/check'):
        F.summarize(cohort, bad, requests)
    with pytest.raises(ValueError, match='incomplete or duplicate'):
        F.summarize(cohort, observations+[observations[0]], requests)
    partial = F.summarize(cohort, observations[1:], requests, censored=[requests[0]])
    assert len(partial['pairs']) == 143 and len(partial['incomplete_pairs']) == 1
    assert partial['paths_replayed'] == 287
    with pytest.raises(ValueError, match='incomplete or duplicate'):
        F.summarize(cohort, observations, requests, censored=[requests[0]])


def test_public_trace_qualification_checks_identity_independently_and_rejects_mutation():
    from wolfsymb_neural import simplify, Budget, kernel
    from wolfsymb_neural.errors import InvalidTrace
    value = kernel.parse('(x^2-1)/(x-1)')
    result = simplify(value, strategy='b2', backend='python', budget=Budget(seconds=0, catalogue='v3'))
    document = result.to_dict()
    assert F.qualify_result(document) == {'public_trace_replay': True, 'independent_points': 8, 'passed': True}
    document['output_digest'] = '0'*64
    with pytest.raises(InvalidTrace, match='output endpoint mismatch'):
        F.qualify_result(document)
