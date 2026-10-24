import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import owned_extensions as X, owned_staging as S
from wolfsymb_neural.data.authored_extra_families import V, R


def partition():
    return {'records': [{'family': relative, 'split': 'train', 'component': component[7:]}
                        for relative, component in X.RECIPES.values() if relative]}


@pytest.mark.parametrize('name', X.RECIPES)
def test_extensions_regenerate_with_conservative_ancestry_and_guards(name):
    descriptors = [d for d in X.descriptors(partition(), count=24) if d['recipe'] == name]
    for d in descriptors:
        row = X.row(d)
        assert row == X.regenerate(row['provenance'])
        assert row['component'] == X.RECIPES[name][1] and row['split'] == 'train'
        assert row['provenance']['external_expression_used'] is False
        assert row['conditions']
    assert len({X.row(d)['expression_cbor'] for d in descriptors}) >= 4


def test_held_ancestry_cannot_be_reassigned_by_a_recipe_name():
    p = partition(); p['records'][0]['split'] = 'validation'
    with pytest.raises(ValueError, match='historical TRAIN ancestry'):
        list(X.descriptors(p))
    d = next(X.descriptors(partition()))
    for key, value in [('component', 'invented-independent-family'), ('split', 'validation'),
                       ('stage', True), ('index', -1), ('family', 'wrong')]:
        bad = {**d, key: value}
        with pytest.raises(ValueError): X.row(bad)


def test_newton_derivative_capture_matches_independent_differentiation():
    d = next(d for d in X.descriptors(partition()) if d['recipe'] == 'newton_residual' and d['stage'] == 1)
    x, y = V('x y'); f = x**3+(y+2)*x*x+3*x+y
    expected = kernel.differentiate(x-f/kernel.differentiate(f, x), x)
    assert kernel.equivalent(kernel.decode(X.row(d)['expression_cbor']), expected)['value'] is True


def test_implicit_sensitivities_match_hessian_identity():
    x, y, u = V('x y u')
    F = u**3+(x+y)*u*u+(y+2)*u+R(1, 2)*x*x+x*y+2*x
    diff = kernel.differentiate
    Fu = diff(F, u); ux = -diff(F, x)/Fu; uy = -diff(F, y)/Fu
    expected = -(diff(diff(F, x), y)+diff(diff(F, x), u)*uy
                 +diff(diff(F, y), u)*ux+diff(Fu, u)*ux*uy)/Fu
    expected = kernel.ws.substitute(expected, {u: (x*x+y)/(x+2)})
    d = next(d for d in X.descriptors(partition()) if d['recipe'] == 'implicit_sensitivity' and d['stage'] == 1)
    assert kernel.equivalent(kernel.decode(X.row(d)['expression_cbor']), expected)['value'] is True


def test_extension_screen_uses_the_bounded_disposable_worker():
    d = next(d for d in X.descriptors(partition()) if d['recipe'] == 'newton_residual' and d['stage'] == 0)
    result = S._worker({'descriptor': d, 'timeout': 25})
    assert result['status'] == 'screened', result
    assert result['independent_defined_points'] == 8
    assert result['row']['provenance']['constructor_version'] == X.VERSION
