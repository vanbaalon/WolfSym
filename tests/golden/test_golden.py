"""Independently verified results, each with its source."""

from math import comb

import mpmath
import pytest

import wolfsymb as ws

x, y, z, t = ws.symbols("x y z t")


def test_fateman_term_count_small():
    # f = (1 + x + y + z + t)^n; f*(f + 1) has every monomial of degree <= 2n in
    # four variables: C(2n + 4, 4) terms (135,751 for n = 20, the V1 §5.2 benchmark).
    n = 6
    f = (1 + x + y + z + t) ** n
    p = ws.expand(f * (f + 1))
    assert len(p.args) == comb(2 * n + 4, 4)


def test_binomial_coefficients():
    p = ws.expand((x + y) ** 25)
    for k in range(26):
        assert ws.coeff(p, x**k * y ** (25 - k)) == comb(25, k)


def test_gaussian_integer_powers():
    # (1 + i)^n = 2^(n/2) e^(i n pi/4): (1 + i)^8 = 16, (1 + i)^10 = 32 i.
    assert ws.expand((1 + ws.I) ** 8) == 16
    assert ws.expand((1 + ws.I) ** 10) == 32 * ws.I


def test_zeta_values_numerically():
    mpmath.mp.dps = 60
    v = ws.evaluate(ws.zeta(3), backend="arb", digits=50)
    assert v.real[:45] == mpmath.nstr(mpmath.zeta(3), 50)[:45]
    w = ws.evaluate(ws.zeta(2) - ws.pi**2 / 6, backend="arb", digits=40)
    assert abs(complex(w)) < 1e-35


@pytest.mark.parametrize("expr_text", ["sin(x)^3 * exp(x/2)", "log(1 + x^2) / (x + 3)", "x^x", "atan(x)^2 * cosh(x)"])
def test_derivatives_against_mpmath(expr_text):
    # Third derivatives compared with mpmath's numerical differentiation at x = 7/10.
    mpmath.mp.dps = 40
    e = ws.parse(expr_text)
    d3 = ws.diff(e, x, 3)
    exact = complex(ws.evaluate(d3, {x: ws.rational(7, 10)}, backend="arb", digits=30))
    f = ws.to_text(e).replace("^", "**")
    namespace = {"sin": mpmath.sin, "cos": mpmath.cos, "exp": mpmath.exp, "log": mpmath.log,
                 "atan": mpmath.atan, "cosh": mpmath.cosh}
    fn = lambda v: eval(f, dict(namespace, x=v))  # noqa: E731 - trusted test input
    numeric = complex(mpmath.diff(fn, mpmath.mpf(7) / 10, 3))
    assert abs(exact - numeric) < 1e-20 * max(1, abs(numeric))


def test_partial_fractions_recombine():
    # sum_{k=1}^{6} 1/(x + k) over a common denominator: the numerator is the
    # derivative of prod (x + k) (logarithmic derivative), an independent check.
    s = sum(1 / (x + k) for k in range(1, 7))
    n, d = ws.fraction(s)
    prod = ws.expand(ws.parse("(x+1)*(x+2)*(x+3)*(x+4)*(x+5)*(x+6)"))
    assert d == prod
    assert n == ws.diff(prod, x)
