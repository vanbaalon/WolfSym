"""Indefinite integrals of algebraic and trigonometric-algebraic integrands (integration plan P5): square
roots of linear, quadratic, cubic and quartic radicands, and Gradshteyn–Ryzhik 2.58-type forms."""

import pytest

import wolfsymb as w
from wolfsymb.algint import integrate_algebraic, integrate_trig
from wolfsymb.calculus import integrate
from wolfsymb.integration import integrate_numeric

x, k = w.symbols("x k")
q = w.rational
D = w.sqrt(1 - k ** 2 * w.sin(x) ** 2)


def check(F, f, a, b, par=None):
    par = par or {}
    d = complex(w.evaluate(w.substitute(F, {**par, x: b}) - w.substitute(F, {**par, x: a}), backend="arb", digits=20))
    n = complex(integrate_numeric(w.substitute(f, par) if par else f, x, a, b, 20))
    assert abs(d - n) < 1e-14 * max(1, abs(n))


ALGEBRAIC = [  # integrand, interval
    (1 / w.sqrt(1 - x ** 2), (q(1, 5), q(3, 5))),
    (w.sqrt(1 - x ** 2), (q(1, 5), q(3, 5))),
    (w.sqrt(x ** 2 + x + 1), (q(1, 5), q(3, 5))),
    (1 / ((x + 2) * w.sqrt(x ** 2 + 1)), (q(1, 5), q(3, 5))),
    (x ** 2 / w.sqrt(x + 1), (q(1, 5), q(3, 5))),
    (x / w.sqrt(x ** 2 - 1), (2, 3)),
    (x ** 2 / w.sqrt(x ** 3 + 1), (1, 2)),
    (1 / w.sqrt(x ** 3 - x), (2, 3)),
    (1 / ((x + 2) * w.sqrt(x ** 3 - x)), (2, 3)),
    (1 / w.sqrt(1 - x ** 2) + x / w.sqrt(1 - x ** 4) + w.sqrt(1 + x), (q(1, 5), q(3, 5))),
]


@pytest.mark.parametrize("f,ab", ALGEBRAIC, ids=[str(c[0])[:40] for c in ALGEBRAIC])
def test_algebraic_antiderivatives(f, ab):
    F = integrate(f, x)
    check(F, f, *ab)


def test_elementary_and_canonical_forms():
    assert integrate(1 / w.sqrt(1 - x ** 2), x) == w.asin(x)
    assert integrate(x / w.sqrt(1 - x ** 4), x) == w.asin(x ** 2) / 2        # odd: u = x^2 halves the degree
    smp = {x: q(1, 3), k: q(1, 2)}
    assert integrate_algebraic(1 / w.sqrt((1 - x ** 2) * (1 - k ** 2 * x ** 2)), x, smp) == w.ellipticF(w.asin(x), k ** 2)
    assert integrate_algebraic(w.sqrt((1 - k ** 2 * x ** 2) / (1 - x ** 2)), x, smp) == w.ellipticE(w.asin(x), k ** 2)


TRIG = [D ** -1, D, w.sin(x) ** 2 / D, w.sin(x) * w.cos(x) / D, 1 / (1 + w.cos(x)), w.tan(x) / D,
        1 / (w.sin(x) * D), w.cos(x) ** 2 / D ** 3, w.sqrt(w.sin(x)), w.sin(x) ** 3 / D]


@pytest.mark.parametrize("f", TRIG, ids=[str(f)[:40] for f in TRIG])
def test_trigonometric_antiderivatives(f):
    F = integrate_trig(f, x, {x: q(7, 10), k: q(1, 2)})
    check(F, f, q(1, 2), q(9, 10), {k: q(1, 2)})


def test_legendre_forms_with_amplitude_x():
    # G&R 2.580-2.584: F(x, k), E(x, k) and (F - E)/k^2 with amplitude x
    assert integrate(1 / D, x) == w.ellipticF(x, k ** 2)
    assert integrate(D, x) == w.ellipticE(x, k ** 2)
    assert w.expand(integrate(w.sin(x) ** 2 / D, x) - (w.ellipticF(x, k ** 2) - w.ellipticE(x, k ** 2)) / k ** 2) == 0
