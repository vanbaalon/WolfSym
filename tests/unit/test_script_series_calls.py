"""The reference's ordinary series calls also work in .ws/notebook scripts."""
import io
import pytest
import wolfsymb as w
from wolfsymb.script import run_text
from wolfsymb.errors import ScriptError


def test_reference_series_call_and_script_binder_agree():
    it = run_text('a := series(sin(x)/x, x, 0, 6)\nb := series[x -> 0](sin(x)/x)', out=io.StringIO())
    assert it.env['a'].to_text('strict') == it.env['b'].to_text('strict')
    x = w.symbol('x')
    assert it.env['a'].to_text('strict') == w.series(w.sin(x)/x, x, 0, 6).to_text('strict')
    assert str(it.env['a'].remainder_exponent) == '7'


def test_defaults_shift_infinity_and_rational_order():
    it = run_text('a := series(exp(x), x)\nb := series(log(x), x, 1, 3)\nc := series(1/(1-x), x, oo, 4)\nd := series(sqrt(x)*(1+x), x, 0, 3/2)', out=io.StringIO())
    x = w.symbol('x')
    from fractions import Fraction
    for name, expected in [('a', w.series(w.exp(x), x)), ('b', w.series(w.log(x), x, 1, 3)), ('c', w.series(1/(1-x), x, w.oo, 4)), ('d', w.series(w.sqrt(x)*(1+x), x, 0, Fraction(3,2)))]:
        assert it.env[name].to_text('strict') == expected.to_text('strict')


@pytest.mark.parametrize('code', ['series()', 'series(x)', 'series(x, x, 0, 6, 9)'])
def test_bad_series_arity_is_an_explicit_error(code):
    with pytest.raises(ScriptError, match='series') as error:
        run_text(code, out=io.StringIO())
    assert error.value.code == 'E_ARITY'
