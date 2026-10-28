"""Wave 10, W10-4: the C++ Gruntz driver (cpp/series/gruntz, wolfsymb.gruntz_native) against its Python reference
(wolfsymb.gruntz, limitprep, gruntz_complex), and the oscillation soundness rule: a factor that depends on an
oscillation and can vanish on the path (sin(x) - 1/2) is not bounded away from zero, so exp(-x)/(sin(x) - 1/2) has no
limit (it was 0)."""
import pytest

import wolfsymb as ws
from wolfsymb import api, gruntz_native

from tests.unit.test_limits_c6b import CORPUS, _point

x = ws.symbol("x")

native = pytest.mark.skipif(not hasattr(api._core, "gruntz_one"), reason="C++ Gruntz driver not built")


def _both(f, point):
    """The limit by the C++ driver and by the Python reference."""
    old = gruntz_native.set_enabled(True)
    try:
        a = ws.limit(f, x, point)
        gruntz_native.set_enabled(False)
        b = ws.limit(f, x, point)
    finally:
        gruntz_native.set_enabled(old)
    return a, b


@native
@pytest.mark.parametrize("text,point,expected", CORPUS)
def test_corpus_parity(text, point, expected):
    a, b = _both(ws.run(text, "mathematica"), _point(point))
    assert repr(a) == repr(b)


VANISHING = ["exp(-x)/(sin(x) - 1/2)", "x*exp(-x)/(sin(x) - 1/2)", "exp(-x)/sin(x)", "exp(-x)/(sin(x) - 1)",
             "exp(-x)/(sin(x)^2 - 1/4)", "exp(-x)/(cos(x) + sin(x))", "1/(x*(sin(x) - 1/2))", "exp(-x)/cos(2*x + 1)",
             "exp(-x)*log(sin(x) + 1)", "exp(-x^2)/(sin(x)*cos(x))", "exp(-x)*(sin(x) + 1/2)^(-1/2)"]
BOUNDED_AWAY = [("exp(-x)/(sin(x) + 2)", 0), ("x*exp(-x)/(cos(x) + 3)", 0), ("exp(-x)/(sin(x)^2 + 1/4)", 0),
                ("exp(-x)*log(sin(x) + 3)", 0), ("(sin(x) + 2)^(1/x)", 1), ("exp(-x)*sin(x)", 0)]


@pytest.mark.parametrize("text", VANISHING)
@pytest.mark.parametrize("cpp", [True, False])
def test_vanishing_oscillation_is_not_bounded_away(text, cpp):
    old = gruntz_native.set_enabled(cpp)
    try:
        r = ws.limit(ws.parse(text), x, ws.oo)
    finally:
        gruntz_native.set_enabled(old)
    assert r is ws.Unknown or r is ws.Indeterminate, (text, r)


@pytest.mark.parametrize("text,value", BOUNDED_AWAY)
@pytest.mark.parametrize("cpp", [True, False])
def test_oscillation_bounded_away_from_zero(text, value, cpp):
    old = gruntz_native.set_enabled(cpp)
    try:
        r = ws.limit(ws.parse(text), x, ws.oo)
    finally:
        gruntz_native.set_enabled(old)
    assert r == value


@native
@pytest.mark.parametrize("text", ["exp(x)/(1 - 1/x)", "x^x/exp(x*log(x) - x)", "exp(exp(x))/(x + exp(-x))",
                                  "log(x + exp(x))"])
def test_asymptotic_parity(text):
    from wolfsymb.gruntz import gruntz_asymptotic
    f = ws.parse(text)
    old = gruntz_native.set_enabled(True)
    try:
        a = gruntz_asymptotic(f, x, 2)
        gruntz_native.set_enabled(False)
        b = gruntz_asymptotic(f, x, 2)
    finally:
        gruntz_native.set_enabled(old)
    assert repr(a) == repr(b)


@native
@pytest.mark.parametrize("text", ["factorial(x)^(1/x)/x", "Gamma(x + 1/2)/(Gamma(x)*sqrt(x))", "(2^x + 3^x)^(1/x)",
                                  "(3^x + 5^x)^(1/x)", "binomial(2*x, x)^(1/x)", "pochhammer(x, x)^(1/x)/x"])
def test_limitprep_parity(text):
    a, b = _both(ws.parse(text), ws.oo)
    assert repr(a) == repr(b)


# W10-6: sin/cos of one argument lie on the unit circle, and sign-changing bases give proved Indeterminate only.
CIRCLE_ZERO = ["exp(-x)/(sin(x) + cos(x) + 2)", "exp(-x)/(3*sin(x) + 4*cos(x) + 6)",
               "x*exp(-x)/(2*sin(2*x) - cos(2*x) + 3)", "exp(-x)/(sin(x) + cos(x) + 3/2)"]
CIRCLE_TOUCHING = ["exp(-x)/(sin(x) + cos(x))", "exp(-x)/(3*sin(x) + 4*cos(x) + 5)",
                   "exp(-x)/(sin(x) + cos(x) + 1)", "exp(-x)/(sin(x) + cos(x) + 1/2)",
                   "exp(-x)/(sin(x) + cos(2*x) + 2)"]      # the last: different arguments, box [-1, 1]^2 contains 0
INDETERMINATE = ["x/sin(x)", "cos(x + 1)/sin(x + 1)", "sin(x) + exp(-x)/(sin(x) - sin(1/3))"]
NOT_DECIDED = ["1 + exp(-x)/sin(x)", "x + exp(-x)/sin(x)", "exp(-x)/sin(x)"]   # terms near the zeros are unbounded


@pytest.mark.parametrize("text", CIRCLE_ZERO)
@pytest.mark.parametrize("cpp", [True, False])
def test_unit_circle_bounds_the_base_away_from_zero(text, cpp):
    old = gruntz_native.set_enabled(cpp)
    try:
        assert ws.limit(ws.parse(text), x, ws.oo) == 0
    finally:
        gruntz_native.set_enabled(old)


@pytest.mark.parametrize("text", CIRCLE_TOUCHING + NOT_DECIDED)
@pytest.mark.parametrize("cpp", [True, False])
def test_touching_or_vanishing_base_is_not_zero(text, cpp):
    old = gruntz_native.set_enabled(cpp)
    try:
        r = ws.limit(ws.parse(text), x, ws.oo)
    finally:
        gruntz_native.set_enabled(old)
    assert r is ws.Unknown, (text, r)


@pytest.mark.parametrize("text", INDETERMINATE)
@pytest.mark.parametrize("cpp", [True, False])
def test_sign_changing_base_is_indeterminate(text, cpp):
    old = gruntz_native.set_enabled(cpp)
    try:
        r = ws.limit(ws.parse(text), x, ws.oo)
    finally:
        gruntz_native.set_enabled(old)
    assert r is ws.Indeterminate, (text, r)


# W10-8: coefficients such as x exp(2 x^3 log(x + 1/x) - ...) - x are screened one sample point at a time after the
# zero test (the reference's order); the exact substitution at x = 101 has millions of digits (C++ took 2 s).
HUGE_POWERS = [("x*(((x + 1/x)^(((x + 1/x)^3)*2)) - (x^((x^3)*2)))", "oo"),
               ("x*((((1/(x + 1/x))*(((x + 1/x))^(3)))/((x + 1/x)^(((x + 1/x)^3)*(2)))) - "
                "(((1/x)*((x)^(3)))/(x^((x^3)*(2)))))", 0),
               ("x*(((x + 1/x)^((x + 1/x)^3)) - (x^(x^3)))", "oo")]


@native
@pytest.mark.parametrize("text,value", HUGE_POWERS)
def test_huge_exact_powers_are_not_sampled(text, value):
    import time
    f = ws.parse(text)
    a, b = _both(f, ws.oo)
    assert repr(a) == repr(b)
    assert a is ws.oo if value == "oo" else a == value
    old = gruntz_native.set_enabled(True)
    try:
        t = time.perf_counter()
        ws.limit(f, x, ws.oo)
        assert time.perf_counter() - t < 0.5
    finally:
        gruntz_native.set_enabled(old)


# W10-13: Gruntz's _leading asks the series engine for the lowest term alone before the order loop (the order-2
# expansion also builds the next coefficient, 1 MB of text for log(tanh(x^(x + I)))/(x - 1/2)). The zoo refinement
# (two one-sided complex-Gruntz passes) took ~10 s, ~4.4 s now (idle machine).
@native
def test_zoo_refinement_of_a_huge_second_coefficient():
    import time
    f = ws.log(ws.tanh(x**(x + ws.I))) / (x - ws.rational(1, 2))
    old = gruntz_native.set_enabled(True)
    try:
        t = time.perf_counter()
        a = ws.limit(f, x, ws.rational(1, 2))
        dt = time.perf_counter() - t
        gruntz_native.set_enabled(False)
        b = ws.limit(f, x, ws.rational(1, 2))
    finally:
        gruntz_native.set_enabled(old)
    assert a is api.zoo and b is api.zoo
    assert dt < 8.0


@native
@pytest.mark.parametrize("text", ["exp(x)*log(x)/exp(x + log(x))", "log(x + log(x))/log(x)", "exp(x + exp(-x)) - exp(x)",
                                  "log(exp(x) + x)/x", "(1 + 1/x)^x"])
def test_leading_first_parity(text):
    f = ws.parse(text)
    a, b = _both(f, ws.oo)
    assert repr(a) == repr(b)
