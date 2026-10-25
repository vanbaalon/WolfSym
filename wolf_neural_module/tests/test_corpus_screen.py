import pytest

from wolfsymb_neural.learning.corpus_screen import screen


def candidate(ident, family, component='connected', split='train', **keys):
    return ({'id': ident, 'family': family, 'digest': 'expr-'+ident,
             'keys': keys, 'strategy': {'uphill_steps': 1}},
            {'id': ident, 'family': family, 'component': component, 'split': split})


def test_shared_construction_reserves_the_entire_existing_component():
    a, ar = candidate('a', 'cramer_projection'); b, br = candidate('b', 'unrelated-looking')
    base = [{'component': 'reserved-solve', 'split': 'validation',
             'provenance': {'descriptor': {'family': 'pade'}}}]
    link = {'candidate_families': ['cramer_projection'], 'base_families': ['pade'],
            'relation': 'shared_construction_mechanism', 'mechanism': 'cramer_solve'}
    r = screen([a,b], [ar,br], base, canonical_owners={}, structural_owners={}, mechanism_links=[link])
    assert r['records_by_status'] == {'excluded_cross_global_partition': 2}
    assert r['components'][0]['families'] == ['cramer_projection','unrelated-looking']
    assert r['fitting_admitted'] == 0 and not r['global_roles_changed']
    assert r == screen([b,a], [br,ar], base, canonical_owners={}, structural_owners={}, mechanism_links=[link])


def test_existing_validation_and_unlinked_sources_are_never_automatically_admitted():
    a, ar = candidate('a','a',component='a',split='validation')
    b, br = candidate('b','b',component='b')
    r = screen([a,b],[ar,br],[],canonical_owners={},structural_owners={},mechanism_links=[])
    assert r['records_by_status'] == {'requires_frozen_inner_extension_and_complete_overlap_audit':1,
                                      'reserved_original_validation':1}
    assert r['v3_replays'] == 0 and r['expression_decodes'] == 0


def test_positive_full_expression_or_canonical_match_propagates_reservation():
    a, ar = candidate('a','a',canonical_key='canonical'); b, br = candidate('b','b')
    for canonical, structural in [({'canonical':{('held','test')}},{}),({}, {'expr-b':{('held','test')}})]:
        r = screen([a,b],[ar,br],[],canonical_owners=canonical,structural_owners=structural,mechanism_links=[])
        assert r['components'][0]['status'] == 'excluded_cross_global_partition'
        assert r['components'][0]['records'] == 2


def test_theme_names_and_unknown_mechanisms_do_not_manufacture_ancestry():
    a, ar = candidate('a','a')
    link = {'relation':'shared_theme','mechanism':'determinants','candidate_families':['a'],'base_families':['pade']}
    with pytest.raises(ValueError): screen([a],[ar],[],canonical_owners={},structural_owners={},mechanism_links=[link])
    link['relation']='shared_construction_mechanism'
    with pytest.raises(ValueError): screen([a],[ar],[],canonical_owners={},structural_owners={},mechanism_links=[link])
    with pytest.raises(ValueError): screen([a],[],[],canonical_owners={},structural_owners={},mechanism_links=[])
