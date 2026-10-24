import copy

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import search_seed_families as F
from wolfsymb_neural.data import search_seeds as S
from wolfsymb_neural.search.native import available


def test_registry_is_diverse_documented_and_separates_tags_from_ancestry():
    assert len(F.FAMILIES) >= 40 and not set(F.FAMILIES) & set(F.EXCLUDED)
    for name, (component, tags, explanation, phenomena, maker, related) in F.FAMILIES.items():
        assert component and tags and explanation and phenomena and callable(maker)
        assert component not in tags
    for families in S.SHARED_MECHANISMS.values():
        assert set(families) <= set(F.FAMILIES)


def test_every_family_rebuilds_identically_from_recorded_parameters():
    for family in F.FAMILIES:
        item = F.candidates(family)[0]
        built = item['build']()
        if built is None: continue
        again = F.candidate(family, item['key'])['build']()
        assert kernel.digest(built[0]) == kernel.digest(again[0])
        assert S.supported(built[0]) is None
        assert item['rng_seed'].startswith(item['key'].split(':')[0]+'|')


def _row(family, key, leaves, *, digest=None, symbols=2, nodes=50, renaming=None):
    names = [f's{i}' for i in range(symbols)]
    row = {'family': family, 'key': key, 'seed_id': S.seed_id(family, key), 'params': {'k': key}, 'rng_seed': key,
           'digest': digest or f'{family}:{key}', 'leaves': leaves, 'dag_nodes': nodes, 'symbols': names, 'unsupported': None,
           'stratum': S.stratum(leaves), 'encoder_eligible': nodes <= 512 and symbols <= 8}
    row['keys'] = {'canonical_key': f'c:{family}:{key}', 'canonical_status': 'computed',
                   'renaming_key': renaming or f'r:{family}:{key}', 'renaming_status': 'computed'}
    return row


def test_allocation_is_balanced_deterministic_and_excludes_leaks(monkeypatch):
    monkeypatch.setattr(S, 'QUOTAS', {'100_299': 4, '300_999': 4, '1000_10000': 2}); monkeypatch.setattr(S, 'PER_FAMILY', 3)
    rows = [_row(f, f'{f}{i}', leaves) for f in 'abcd' for i, leaves in enumerate((150, 160, 400, 500, 2000, 50, 20000))]
    rows.append(_row('a', 'dup', 150, digest='a:a0'))                    # structural duplicate
    rows.append(_row('b', 'wide', 150, nodes=900))                         # encoder-ineligible
    rows.append(_row('c', 'leak', 150, renaming='r-test'))                 # frozen validation/test family
    rows.append(_row('d', 'train', 150, renaming='r-train'))               # frozen train family: recorded, kept
    index = {'name': 'frozen', 'kind': 'frozen_corpus', 'structural': set(), 'canonical': None, 'renaming': {'r-train', 'r-test'},
             'frozen_eval': {'structural': set(), 'renaming': {'r-test'}}}
    first, second = S.allocate(rows, [index]), S.allocate(list(reversed(rows)), [index])
    assert first['selection_digest'] == second['selection_digest'] and first['selected'] == 10 and not first['shortages']
    assert max(first['per_family'].values()) <= 3 and len(first['per_family']) == 4

    ex = first['exclusions']
    assert [e['seed_id'] for e in ex['exact_duplicate']] == [S.seed_id('a', 'dup')]
    assert ex['encoder_ineligible'][0]['dag_nodes'] == 900 and ex['frozen_validation_or_test_collision'] == [S.seed_id('c', 'leak')]
    assert len(ex['size_under_100']) == 4 and len(ex['size_over_10000']) == 4
    train = S.overlap_for(rows[-1], [index])['frozen']
    assert train['renaming'] is True and train['frozen_validation_or_test'] is False


def test_allocation_reports_shortage_instead_of_padding(monkeypatch):
    monkeypatch.setattr(S, 'QUOTAS', {'100_299': 5, '300_999': 1, '1000_10000': 1}); monkeypatch.setattr(S, 'PER_FAMILY', 2)
    rows = [_row(f, f'{f}{i}', leaves) for f in 'ab' for i, leaves in enumerate((150, 160, 170, 400, 2000))]
    document = S.allocate(rows, [])
    assert document['selected'] == 4 and sum(document['shortages'].values()) == 3 and max(document['per_family'].values()) <= 2


def _slot(family='erlang_recursion', key='erlang:quantity=blocking,servers=4'):
    row = S.screen_case(family, key)
    assert row['stratum'] in S.STRATA and row['encoder_eligible']
    return {**{k: row[k] for k in ('seed_id', 'family', 'key', 'params', 'rng_seed', 'digest', 'leaves', 'dag_nodes', 'symbols', 'stratum', 'keys')},
            'overlap': {}}


def test_record_regenerates_round_trips_and_rejects_relabeling():
    slot = _slot(); row = S.record_case(slot)
    assert S.validate_record(row, slot) is row
    assert row['split'] == 'unassigned' and row['training_admitted'] is False
    assert row['verification']['defined_sample']['status'] == 'passed' and row['domain']['construction_divisors']
    assert kernel.digest(kernel.decode(row['expression_cbor'])) == slot['digest']
    for field, value in (('split', 'train'), ('training_admitted', True)):
        bad = copy.deepcopy(row); bad[field] = value
        with pytest.raises(ValueError): S.validate_record(bad, slot)
        bad['id'] = S.digest_json({k: v for k, v in bad.items() if k != 'id'})
        with pytest.raises(ValueError, match='relabeling'): S.validate_record(bad, slot)
    with pytest.raises(ValueError, match='reproducible'): S.record_case({**slot, 'digest': '0'*64})


def test_defined_sample_avoids_construction_divisors():
    x, _ = kernel.ws.symbols('x y')
    result = S.defined_sample(1/(x-1)+x, [x-1], lambda: None)
    assert result['status'] == 'passed' and result['undefined_points'] == 0


def test_diagnostic_categories():
    step = lambda before, after: {'leaves_before': before, 'leaves_after': after}
    assert S._categorise(100, []) == 'unresolved_no_trace'
    assert S._categorise(100, [step(100, 120)]) == 'unresolved_no_improvement'
    assert S._categorise(100, [step(100, 40)]) == 'one_step'
    assert S._categorise(100, [step(100, 60), step(60, 40)]) == 'observed_multi_step'
    assert S._categorise(100, [step(100, 130), step(130, 40)]) == 'temporary_growth'


def test_diagnostic_sample_is_stratified_and_deterministic():
    slots = [{'seed_id': f'{f}-{i}', 'family': f, 'stratum': s} for f in 'abcdefghijklmnopqrstuvwxy' for i, s in enumerate(S.STRATA*2)]
    first, second = S.diagnostic_sample(slots), S.diagnostic_sample(list(reversed(slots)))
    assert [s['seed_id'] for s in first] == [s['seed_id'] for s in second]
    assert {s: sum(x['stratum'] == s for x in first) for s in S.STRATA} == {s: S.DIAGNOSTIC_PER_STRATUM for s in S.STRATA}


@pytest.mark.skipif(not available(), reason='native search required')
def test_diagnostic_trace_replays_and_is_checked():
    result = S.diagnose_case(_slot(), seconds=120)
    assert result['category'] in {'one_step', 'observed_multi_step', 'temporary_growth', 'unresolved_no_trace', 'unresolved_no_improvement'}
    assert result['limits']['max_states'] == S.DIAGNOSTIC_BUDGET['max_states']
    if result['steps']:
        assert result['checks']['trace_replay'] == 'passed' and result['checks']['independent_endpoint']['status'] == 'passed'
        assert result['best_found_leaves'] == result['steps'][-1]['leaves_after']


def test_water_filling_serves_every_family_with_supply(monkeypatch):
    monkeypatch.setattr(S, 'QUOTAS', {'100_299': 6, '300_999': 0, '1000_10000': 0}); monkeypatch.setattr(S, 'PER_FAMILY', 6)
    rows = [_row(f, f'{f}{i}', 150) for f, n in (('a', 6), ('b', 6), ('c', 1), ('d', 1)) for i in range(n)]
    assert S.allocate(rows, [])['per_family'] == {'a': 2, 'b': 2, 'c': 1, 'd': 1}


def test_nonconstant_equivalence_overlap_is_excluded_but_constant_identities_are_kept(monkeypatch):
    monkeypatch.setattr(S, 'QUOTAS', {'100_299': 2, '300_999': 0, '1000_10000': 0})
    seen, zero = _row('a', 'seen', 150, renaming='r-old'), _row('b', 'zero', 160, renaming='r-zero')
    seen['keys']['value_class'], zero['keys']['value_class'] = 'nonconstant', 'constant_zero'
    index = {'name': 'old', 'kind': 'authored_collection', 'structural': set(), 'canonical': set(), 'renaming': {'r-old', 'r-zero'}, 'frozen_eval': {}}
    document = S.allocate([seen, zero, _row('c', 'fresh', 170)], [index])
    assert [e['seed_id'] for e in document['exclusions']['equivalence_overlap_with_existing_collection']] == [seen['seed_id']]
    assert {s['seed_id'] for s in document['slots']} == {zero['seed_id'], S.seed_id('c', 'fresh')}
