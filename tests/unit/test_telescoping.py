"""Integration plan P8, D3: parametric integrals (wolfsymb.telescoping).

Creative telescoping (Almkvist-Zeilberger) with the differential equation solved and its constants fixed by
values of the integral; differentiation under the integral sign; moments of the complete elliptic integrals
(G&R 6.14x) by their integral representation and hyperlogarithms.
"""

import pytest

import wolfsymb as w
from wolfsymb import cos, cosh, exp, oo, pi, sin, sqrt
from wolfsymb.definite import catalan, lastMethod
from wolfsymb.telescoping import creativeTelescoping, ellipticMoment, parametricODE

x, t = w.symbols("x t")
q = w.rational
G = catalan()
K, E = w.ellipticK, w.ellipticE


def close(got, want, sample=None, digits=30):
    if sample:
        got, want = w.substitute(got, sample), w.substitute(want, sample)
    g = complex(w.evaluate(got, backend="arb", digits=digits + 10))
    e = complex(w.evaluate(want, backend="arb", digits=digits + 10))
    return abs(g - e) <= 10.0 ** (-digits) * max(1.0, abs(e))


def test_almkvist_zeilberger_operator_and_certificate():
    f = exp(-x ** 2 + w.I * t * x)
    cs, cert = creativeTelescoping(f, x, t)
    assert [w.together(c) for c in cs] == [t / 2, 1]
    # L f = D_x certificate
    lhs = cs[0] * f + cs[1] * w.diff(f, t)
    assert w.together(lhs - w.diff(cert, x)) == 0


def test_parametric_ode_is_returned():
    info = parametricODE(x * exp(-x ** 2 + w.I * t * x), x, -oo, oo, t)
    assert [w.together(c) for c in info["operator"]] == [w.together(t / 2 - 1 / t), 1]
    assert info["inhomogeneity"] == 0
    info = parametricODE(exp(-x - t ** 2 / x) / sqrt(x), x, 0, oo, t, "t > 0")
    assert [w.together(c) for c in info["operator"]] == [-4, 0, 1]      # F'' = 4 F


def test_ode_of_the_complete_elliptic_integral():
    # K(t) = int_0^1 dx/sqrt((1 - x^2)(1 - t x^2)): Legendre's equation t(1 - t) y'' + (1 - 2t) y' - y/4 = 0
    info = parametricODE(1 / sqrt((1 - x ** 2) * (1 - t * x ** 2)), x, 0, 1, t, "0 < t < 1")
    c0, c1, c2 = info["operator"]
    assert w.together(c1 / c2 - (1 - 2 * t) / (t * (1 - t))) == 0
    assert w.together(c0 / c2 + 1 / (4 * t * (1 - t))) == 0
    assert info["inhomogeneity"] == 0


PARAMETRIC = [
    (exp(-x ** 2) * cos(t * x), 0, oo, None, sqrt(pi) * exp(-t ** 2 / 4) / 2),
    (exp(-x ** 2) * cos(t * x), -oo, oo, None, sqrt(pi) * exp(-t ** 2 / 4)),
    (exp(-x ** 2) * cosh(t * x), 0, oo, None, sqrt(pi) * exp(t ** 2 / 4) / 2),
    (x * exp(-x ** 2) * sin(t * x), 0, oo, None, sqrt(pi) * t * exp(-t ** 2 / 4) / 4),
    (exp(-x - t ** 2 / x) / sqrt(x), 0, oo, "t > 0", sqrt(pi) * exp(-2 * t)),
    (exp(-t * x) * sin(x) / x, 0, oo, "t > 0", pi / 2 - w.atan(t)),
]


@pytest.mark.parametrize("f,lo,hi,assume,want", PARAMETRIC, ids=[str(c[0])[:40] for c in PARAMETRIC])
def test_parametric_integrals(f, lo, hi, assume, want):
    r = w.integrate(f, x, lo, hi, assume=assume)
    for tv in (q(1, 3), q(7, 5), q(5, 2)):
        assert close(r, want, {t: tv}), r
    assert lastMethod()["method"] == "creative telescoping"


ELLIPTIC = [
    (K(x ** 2), 2 * G),                                   # G&R 6.141.1
    (x * K(x ** 2), 1),
    (x * E(x ** 2), q(2, 3)),
    (E(x ** 2), q(1, 2) + G),
    (x ** 2 * K(x ** 2), (1 + 2 * G) / 4),
    (x ** 3 * K(x ** 2), q(5, 9)),
    (x ** 3 * E(x ** 2), q(14, 45)),
    (E(x ** 2) - (1 - x ** 2) * K(x ** 2), q(3, 4) - G / 2),
    (K(x), 2),                                            # parameter forms
    (E(x), q(4, 3)),
    (x * K(x), q(10, 9)),
]


@pytest.mark.parametrize("f,want", ELLIPTIC, ids=[str(c[0])[:40] for c in ELLIPTIC])
def test_elliptic_moments(f, want):
    r = w.integrate(f, x, 0, 1)
    assert close(r, want), r
    assert lastMethod()["method"] == "elliptic moments"


def test_elliptic_moment_function():
    assert close(ellipticMoment(w.number(1), x, "K"), 2 * G)
    assert close(ellipticMoment(x, x, "E"), q(2, 3))
