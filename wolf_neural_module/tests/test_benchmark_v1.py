import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data.benchmark_v1 import (
    REGISTRY, STRATA, audit_registry, registry_manifest, renaming_fingerprint,
    sized_expression,
)
from wolfsymb_neural.data.templates import TEMPLATES
from wolfsymb_neural.measures import leaf_count


def test_exact_equivalence_and_renaming_orbits_keep_removable_poles_together():
    key = renaming_fingerprint(kernel.parse('(x^2-y^2)/(x-y)'))
    assert key == renaming_fingerprint(kernel.parse('a+b'))
    assert key != renaming_fingerprint(kernel.parse('a-b'))
    assert renaming_fingerprint(kernel.parse('x+2*y+3*z')) == renaming_fingerprint(kernel.parse('2*r+3*p+q'))
    assert renaming_fingerprint(kernel.parse('x-x')) == renaming_fingerprint(kernel.parse('y-y'))
    with pytest.raises(ValueError, match='at most four'):
        renaming_fingerprint(kernel.parse('a+b+c+d+e'))
    with pytest.raises(ValueError):
        renaming_fingerprint(kernel.parse('x'), seconds=0)


def test_related_template_assignment_is_checked_before_parameter_sampling():
    assert registry_manifest()['split_counts'] == {'train': 18, 'validation': 6, 'test': 6}
    assert not audit_registry(samples=1, assignments=TEMPLATES)['passed']
    report = audit_registry(samples=2)
    assert report['passed'], report['violations'] or report['unresolved']
    assert report['checked'] == 60
    assert not report['corpus_gate_met']


@pytest.mark.parametrize('stratum', range(3))
@pytest.mark.parametrize('template', ('weighted_numerators', 'nested_horner', 'mixed_derivative', 'disguised_zero'))
def test_sized_construction_regenerates_without_padding(template, stratum):
    expr, descriptor = sized_expression(template, 123, stratum)
    lower, upper = STRATA[stratum]
    assert lower <= leaf_count(expr) <= upper
    other, second = sized_expression(template, 123, stratum)
    assert expr == other and descriptor == second
    assert template in REGISTRY
