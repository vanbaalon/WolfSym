"""W10-23: the C++ series engine's constant zero test proves zero for constants that vanish through relations the canonical
form does not know (trigonometric: cos(4) - 2 cos(2)^2 + 1, sin^2 + cos^2 - 1; logarithmic), by the zero-test ladder
(cpp/zerotest), and never treats a nonzero but tiny constant as zero (pi - 355/113, exp(pi sqrt(163)) - 640320^3 - 744)."""
import mpmath
import pytest

import wolfsymb as ws
from wolfsymb import api

x = ws.symbol("x")

ZEROS = [
    "Cos[4] - 2 Cos[2]^2 + 1",
    "Sin[2]^2 + Cos[2]^2 - 1",
    "Log[4] - 2 Log[2]",
    "Sin[1]^2 + Cos[1]^2 - 1",
    "Cos[2] - Cos[1]^2 + Sin[1]^2",
]
TINY = ["Pi - 355/113", "Exp[Pi Sqrt[163]] - 640320^3 - 744"]

# shapes where the engine must decide whether the coefficient vanishes (leading term, square root, cancellation)
SERIES_FORMS = ["1/(({Z}) x + x^2)", "Sqrt[({Z}) x + x^2]", "(({Z}) x^2 + x^3)/x^3", "1/(({Z}) x^3 + x^2 + x^4)"]
LIMIT_FORMS = [
    "(({Z}) x + x^2)/(({Z}) x^2 + x)",
    "(({Z}) x + x^2)/x^2",
    "(({Z}) + x)/x",
    "(({Z}) x + x^3)/x^2",
]


def parse(text):
    return ws.run(text, "mathematica")


def _series(form, z, order=3):
    return ws.series(parse(form.format(Z=z)), x, 0, order)


def _value(s, at):
    """The truncated series polynomial at x = at (a Fraction), through the Arb evaluator."""
    b = api.evaluate(s.truncate(), {x: ws.rational(at.numerator, at.denominator)}, backend="arb", digits=40)
    with mpmath.workdps(50):
        return mpmath.mpc(mpmath.mpf(b.real), mpmath.mpf(b.imag))


def _same_series(a, b):
    """Same orders (printed O term) and the same value at two points: the zero coefficients may stay written out."""
    from fractions import Fraction
    assert str(a)[-6:] == str(b)[-6:]
    for at in (Fraction(1, 7), Fraction(2, 11)):
        va, vb = _value(a, at), _value(b, at)
        with mpmath.workdps(50):
            assert abs(va - vb) <= mpmath.mpf(10) ** -25 * (1 + abs(vb))


def _limit(form, z):
    return ws.limit(parse(form.format(Z=z)), x, 0)


@pytest.mark.parametrize("z", ZEROS)
@pytest.mark.parametrize("form", SERIES_FORMS)
def test_series_decides_like_zero(form, z):
    _same_series(_series(form, z), _series(form, "0"))


@pytest.mark.parametrize("z", ZEROS)
@pytest.mark.parametrize("form", LIMIT_FORMS)
def test_limit_decides_like_zero(form, z):
    assert str(_limit(form, z)) == str(_limit(form, "0"))


@pytest.mark.parametrize("z", ZEROS)
def test_series_linear_term_is_zero(z):
    # the written-out series may keep the zero term; it has the value of the series with 0
    _same_series(_series("({Z}) x + x^2", z), _series("({Z}) x + x^2", "0"))


@pytest.mark.parametrize("z", TINY)
def test_tiny_nonzero_is_not_zero(z):
    # limit of (Z x + x^2)/(Z x^2 + x) at 0 is Z itself
    r = _limit("(({Z}) x + x^2)/(({Z}) x^2 + x)", z)
    assert str(r) != "0"
    assert str(r) == str(parse(z))
    s = _series("1/(({Z}) x + x^2)", z)
    assert "1 / x^2" not in str(s)  # the leading term is 1/(Z x), not 1/x^2
    assert str(_limit("(({Z}) + x)/x", z)) != "0"


def test_singular_constant_is_not_proved_zero():
    # the ladder reads log(0) as a value: log(0) tanh(I pi) must stay undecided, never "0" or a finite coefficient
    f = parse("Log[x - x] Tanh[I Pi]")
    r = ws.limit(f, x, 0)
    assert str(r) in ("Unknown", "Indeterminate") or "log(0)" in str(r)
    with pytest.raises(Exception):
        ws.series(parse("1/(Log[0] Tanh[I Pi] x + x^2)"), x, 0, 3)
