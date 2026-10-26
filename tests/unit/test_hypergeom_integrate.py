"""HG-11: integrals answered with the hypergeometric heads (wolfsymb/hypergeom/recognize.py).

Indefinite answers (incomplete Beta, Euler-type products of linear powers) are checked here by differentiation
at sample points; definite answers (Euler, Laplace, G&R 3.197.1, the incomplete Beta at the end points) against
the certified numerical integral (integrate(..., backend="arb")) or mpmath's quadrature."""

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hypergeom.recognize import integrate_hypergeometric

r = w.rational
x, a, b, c, z = w.symbols("x a b c z")
oo = api.oo


def ev(e, vals=None):
    return complex(w.evaluate(api.substitute(e, vals) if vals else e, backend="arb", digits=30))


def assert_antiderivative(F, f, params=None):
    params = params or {}
    for pt in (r(1, 5), r(1, 2), r(4, 5)):
        vals = {**params, x: pt}
        u, v = ev(api.diff(F, x), vals), ev(f, vals)
        assert abs(u - v) <= 1e-25 * max(1.0, abs(v))


def numeric(f, lo, hi):
    return complex(w.integrate(f, x, lo, hi, backend="arb", digits=25))


def mp_quad(f, lo, hi, params=None):
    from wolfsymb.hypergeom.recognize import _mp_value
    g = api.substitute(f, params) if params else f
    mp.mp.dps = 25
    return complex(mp.quad(lambda t: _mp_value(g, {"x": t}), [lo, hi]))


# ---------------------------------------------------------------------------------------------- indefinite

@pytest.mark.parametrize("f", [
    x ** r(1, 3) * (1 + x ** 2) ** r(1, 2),
    (1 + x ** 2) ** r(1, 3),
    x ** r(1, 2) * (1 - x) ** r(1, 3),
    (1 + x ** 3) ** r(1, 3) / x,                       # alpha = -1 branch
    (2 + 3 * x) ** r(1, 3) * (1 + x) ** r(1, 4),         # (a + b x)^p (c + d x)^q
])
def test_incomplete_beta_antiderivatives(f):
    F = w.integrate(f, x)
    assert "hypergeometric2F1" in str(F)
    assert_antiderivative(F, f)


def test_symbolic_exponents():
    f = x ** a * (1 + x ** 2) ** b
    F = w.integrate(f, x)
    assert str(F) == "x^(a + 1) * hypergeometric2F1(-b, (a + 1) / 2, (a + 3) / 2, -x^2) / (a + 1)"
    assert_antiderivative(F, f, {a: r(1, 3), b: r(-2, 7)})


def test_elementary_and_elliptic_cases_keep_their_routes():
    assert "hypergeometric" not in str(w.integrate(x * (1 + x ** 2) ** r(1, 3), x))      # elementary
    assert "ellipticF" in str(w.integrate((1 + x ** 3) ** r(1, 2), x))                 # elliptic route
    assert integrate_hypergeometric(api.sin(x) * x ** r(1, 3), x) is None
    with pytest.raises(UnsupportedDomainError):
        w.integrate(x ** r(1, 3) * (1 + x ** 2) ** r(1, 2), x, special=False)


# ---------------------------------------------------------------------------------------------- definite

def test_euler_integral_numeric():
    f = x ** r(1, 3) * (1 - x) ** r(1, 4) * (1 - x / 2) ** r(-1, 3)
    v = w.integrate(f, x, 0, 1)
    assert "hypergeometric2F1(1/3, 4/3, 31/12, 1/2)" in str(v)
    assert abs(ev(v) - numeric(f, 0, 1)) < 1e-18


def test_euler_integral_symbolic_with_region():
    f = x ** (b - 1) * (1 - x) ** (c - b - 1) * (1 - z * x) ** (-a)
    v = w.integrate(f, x, 0, 1, assume="0 < b < c && z < 1")
    assert str(v) == "Gamma(b) * Gamma(c - b) * hypergeometric2F1(a, b, c, z) / Gamma(c)"
    vals = {a: r(1, 3), b: r(1, 2), c: r(7, 4), z: r(-2, 3)}
    assert abs(ev(v, vals) - mp_quad(f, 0, 1, vals)) < 1e-12
    # without assumptions: the strip appears as the region of a piecewise result (never silently)
    f2 = x ** (b - 1) * (1 - x) ** (c - b - 1) * (1 - x / 3) ** r(-1, 2)
    v2 = w.integrate(f2, x, 0, 1)
    assert v2.kind == "call" and "piecewise" in str(v2) and "0 < b" in str(v2) and "0 < c - b" in str(v2)


def test_outside_the_strip_is_refused():
    f = x ** r(-3, 2) * (1 - x) ** r(1, 3) * (1 + x) ** r(1, 2)                # diverges at 0
    with pytest.raises(UnsupportedDomainError):
        w.integrate(f, x, 0, 1)


def test_shifted_interval_and_kummer_1f1():
    f = (x - 1) ** r(1, 3) * (3 - x) ** r(1, 2) * (x + 1) ** r(-1, 3)
    v = w.integrate(f, x, 1, 3)
    assert "hypergeometric2F1" in str(v)
    assert abs(ev(v) - numeric(f, 1, 3)) < 1e-18
    f = x ** r(1, 2) * (1 - x) ** r(1, 3) * api.exp(x / 2)
    v = w.integrate(f, x, 0, 1)
    assert "hypergeometric1F1(3/2, 17/6, 1/2)" in str(v)
    assert abs(ev(v) - numeric(f, 0, 1)) < 1e-18


def test_laplace_type_tricomi_u():
    f = x ** r(1, 2) * api.exp(-2 * x) * (1 + x) ** r(1, 3)
    v = w.integrate(f, x, 0, oo)
    assert "hypergeometricU(3/2, 17/6, 2)" in str(v)
    assert abs(ev(v) - mp_quad(f, 0, mp.inf)) < 1e-15


def test_gr_3_197_1_and_incomplete_beta_at_the_ends():
    f = x ** r(1, 2) * (1 + x) ** (-2) * (2 + x) ** r(-1, 2)
    v = w.integrate(f, x, 0, oo)
    assert "hypergeometric2F1" in str(v)
    assert abs(ev(v) - mp_quad(f, 0, mp.inf)) < 1e-15
    f = x ** r(1, 3) * (1 + x ** 2) ** r(1, 2)
    v = w.integrate(f, x, 0, 1)
    assert str(v) == "3 * hypergeometric2F1(-1/2, 2/3, 5/3, -1) / 4"
    assert abs(ev(v) - numeric(f, 0, 1)) < 1e-18
