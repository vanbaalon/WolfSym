import gzip
import json
from collections import Counter

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.contracts import Check
from wolfsymb_neural.data import authored_extra as A
from wolfsymb_neural.data import authored_extra_families as F
from wolfsymb_neural.errors import VerificationError


def _slot(family, key, band='control_under_100'):
    return {'slot': A.slot_id(family, key), 'family': family, 'key': key, 'band': band, 'input_leaves': 0,
            'method': 'assistant_authored_literal'}


@pytest.fixture
def test_families(monkeypatch):
    families = dict(F.FAMILIES)
    families['zz_domain'] = ('test_group', lambda: [F.lit('a', '(x-x)/(y-1)', '0', 'erased divisor', role='hidden_zero')], [])
    families['zz_bad'] = ('test_group', lambda: [F.lit('a', 'x+1', 'x+2', 'wrong reference'),
                                                 F.lit('b', 'x+3', 'x+3', 'never reached')], [])
    monkeypatch.setattr(F, 'FAMILIES', families)
    return families


def test_registry_has_fifty_construction_families_each_with_an_authored_literal():
    assert len(F.FAMILIES) >= 50
    for name in F.FAMILIES:
        items = F.candidates(name)
        assert len({c['key'] for c in items}) == len(items)
        assert any(c['method'] == 'assistant_authored_literal' for c in items)
        for link in F.related(name):
            assert link['relation'] in ('same_mechanism', 'special_case', 'generalization', 'shared_theme')
            assert link['conservative_link'] == (link['relation'] != 'shared_theme')


@pytest.mark.parametrize('text', ('f(x)', 'x.__class__', 'x[0]', '1.5*x', 'True', 'x**y', 'x**257', 'x//y', '[x,y]', 'e*x', 'pi+1'))
def test_written_grammar_rejects_non_rational_or_executable_syntax(text):
    with pytest.raises(ValueError): F.parse_written(text)


def test_divisors_are_captured_before_normalization_can_erase_them():
    expr, dom = F.parse_written('(x-x)/(y-1)+z/(z/(w+1))')
    assert expr == kernel.parse('w+1')
    assert set(dom.guards.values()) == {kernel.parse('y-1'), kernel.parse('z/(w+1)'), kernel.parse('w+1')}
    with pytest.raises(ValueError): F.parse_written('x/(2-2)')


def test_literal_reference_has_separate_exact_and_independent_statuses():
    row = A.check_case('cauchy_determinant', 'literal-2', 60)
    assert row['checks']['exact_kernel'] == {'status': 'true', 'trust': 'exact'}
    assert row['checks']['module_sampler']['status'] == 'passed'
    assert row['checks']['independent_endpoint']['points'] == 8
    assert row['authoring']['method'] == 'assistant_authored_literal'
    assert row['training_admitted'] is False and row['split'] == 'unassigned'
    assert {kernel.decode(c['expression_cbor']) for c in row['conditions']['input']} == {
        kernel.parse('(a+p)*(b+q)'), kernel.parse('(a+q)*(b+p)')}


def test_identity_controls_are_still_independently_evaluated():
    row = A.check_case('rational_bezier', 'literal-1', 60)
    assert row['review']['normalized_identity']
    assert row['checks']['module_sampler']['status'] == 'identity'
    assert row['checks']['independent_endpoint']['status'] == 'passed'


def test_domain_condition_survives_a_construction_that_normalizes_to_zero(test_families):
    row = A.check_case('zz_domain', 'a', 30)
    assert kernel.decode(row['expression_cbor']) == kernel.ws.number(0)
    assert [kernel.decode(c['expression_cbor']) for c in row['conditions']['input']] == [kernel.parse('y-1')]
    assert row['checks']['independent_endpoint']['points'] == 8


def test_build_resumes_detects_corruption_and_exports(tmp_path, test_families):
    slots = [_slot('zz_domain', 'a'), _slot('cauchy_determinant', 'literal-2'), _slot('eikonal_shuffle', 'literal-2')]
    A.write_plan(tmp_path, slots)
    A.build(tmp_path, workers=1, seconds=600, inprocess=True, limit=1)
    assert A.status(tmp_path)['checked'] == 1
    with pytest.raises(ValueError): A.export(tmp_path)
    report = A.build(tmp_path, workers=2, seconds=600, inprocess=True)
    assert report['checked'] == 3 and report['complete']
    manifest = A.export(tmp_path)
    with gzip.open(tmp_path/'export'/'authored_extra_500.jsonl.gz', 'rt') as stream:
        assert len(stream.read().splitlines()) == 3 == manifest['records']
    path = tmp_path/'slots'/f"{slots[1]['slot']}.json"
    row = json.loads(path.read_text()); row['size']['input_leaves'] += 1; path.write_text(json.dumps(row))
    with pytest.raises(ValueError, match='checksum'): A.build(tmp_path, workers=1, seconds=600, inprocess=True)
    with pytest.raises(ValueError, match='checksum'): A.export(tmp_path)


def test_changed_environment_cannot_resume_in_the_same_directory(tmp_path, monkeypatch):
    A.write_plan(tmp_path, [_slot('eikonal_shuffle', 'literal-2')])
    monkeypatch.setattr(A, 'identity', lambda: {'schema': 'changed'})
    with pytest.raises(ValueError, match='changed'): A.build(tmp_path, workers=1, seconds=60, inprocess=True)


def test_disagreement_quarantines_the_family_and_blocks_release(tmp_path, test_families):
    slots = [_slot('zz_bad', 'a'), _slot('zz_bad', 'b'), _slot('eikonal_shuffle', 'literal-2')]
    A.write_plan(tmp_path, slots)
    report = A.build(tmp_path, workers=1, seconds=600, inprocess=True)
    assert report['quarantined_families'] == ['zz_bad'] and not report['complete']
    assert report['checked'] == 1
    assert not (tmp_path/'slots'/f"{slots[1]['slot']}.json").exists()
    with pytest.raises(VerificationError): A.export(tmp_path)
    with pytest.raises(VerificationError): A.export(tmp_path, partial=True)


def test_inconclusive_verification_stays_pending_without_quarantine(tmp_path, monkeypatch):
    monkeypatch.setattr(A, 'verify', lambda *a, **k: Check(False, 'unknown', 'none', 'not_run', 0, 'kernel_did_not_prove_equality'))
    A.write_plan(tmp_path, [_slot('eikonal_shuffle', 'literal-2')])
    report = A.build(tmp_path, workers=1, seconds=600, inprocess=True)
    assert report['checked'] == 0 and report['unresolved'] and not report['quarantined_families']


def test_subprocess_worker_checks_one_slot(tmp_path):
    A.write_plan(tmp_path, [_slot('eikonal_shuffle', 'literal-2')])
    report = A.build(tmp_path, workers=1, seconds=600)
    assert report['checked'] == 1 and report['complete']


def test_allocation_meets_quotas_within_family_bounds_and_is_deterministic():
    sizes = []
    leaves = {'control_under_100': 50, '100_299': 150, '300_999': 500, '1000_10000': 2000}
    for f in range(50):
        for b, count in zip(A.BANDS, (4, 4, 4, 3)):
            for k in range(count):
                sizes.append({'family': f'f{f:02d}', 'key': f'{b}-{k}', 'method': 'procedural_instance',
                              'input_leaves': leaves[b]+k, 'reference_leaves': 1, 'digest': f'{f}-{b}-{k}'})
    sizes.append(dict(sizes[0], key='duplicate'))
    for f in range(50):
        sizes.append({'family': f'f{f:02d}', 'key': 'literal', 'method': 'assistant_authored_literal',
                      'input_leaves': 20, 'reference_leaves': 5, 'digest': f'lit-{f}'})
    sizes.append({'family': 'f00', 'key': 'erased', 'method': 'procedural_instance', 'input_leaves': 1,
                  'reference_leaves': 1, 'digest': 'zero'})
    first, second = A.allocate(sizes), A.allocate(list(reversed(sizes)))
    assert first['plan_digest'] == second['plan_digest']
    assert first['band_totals'] == A.QUOTAS and not first['band_shortages']
    assert all(8 <= n <= 11 for n in Counter(s['family'] for s in first['slots']).values())
    assert len(first['exact_input_duplicates_removed']) == 1
    assert sum(s['key'] == 'literal' for s in first['slots']) == 50 == first['literals_selected']
    assert first['erased_by_normalization'] == [A.slot_id('f00', 'erased')]
