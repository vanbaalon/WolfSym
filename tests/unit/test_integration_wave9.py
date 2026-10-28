"""W9-3: reduction of order by linear algebra, half-integer Bessel bases, dilogarithm and Legendre complete-integral
routes, exact interior-pole test, rational integrals over the line by the antiderivative."""
import random

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb.calculus import dsolve_domains, substitute_function
from wolfsymb.integrate_fast import exact_zero

x = w.parse("x")
y = w.function("y", 1)
Y = y(x)


def D(k=1):
    return w.diff(Y, x, k)


def _residual_zero(eq, sol):
    res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
    return exact_zero(res, x)


@pytest.mark.parametrize("eq,shape", [
    (lambda: D(2) - 2 * x * D(1) + 6 * Y, "erfi(x)"),                          # Hermite: exp(x^2) / y1^2
    (lambda: D(2) - 2 * x * D(1) + 4 * Y, "erfi(x)"),
    (lambda: x * D(2) + (1 - x) * D(1) + 2 * Y, "expIntegralEi(x)"),          # Laguerre: exp(x) / (x y1^2)
    (lambda: D(2) - x * D(1) + Y, "erfi(sqrt(2) * x / 2)"),
    (lambda: (1 - x ** 2) * D(2) - 2 * x * D(1) + 12 * Y, "log(x - 1) - log(x + 1)"),   # Legendre Q_3
])
def test_reduction_of_order_fast(eq, shape):
    e = eq()
    sol = w.dsolve(e, Y)
    assert shape in str(sol), sol
    assert _residual_zero(e, sol), sol


@pytest.mark.parametrize("eq,heads", [
    (lambda: x ** 2 * D(2) + 2 * x * D(1) + (x ** 2 - 6) * Y, {"sin", "cos"}),  # spherical Bessel n = 2
    (lambda: x ** 2 * D(2) + x * D(1) + (x ** 2 - w.rational(25, 4)) * Y, {"sin", "cos"}),
    (lambda: x ** 2 * D(2) + x * D(1) + (4 * x ** 2 - w.rational(9, 4)) * Y, {"sin", "cos"}),
    (lambda: x ** 2 * D(2) + 2 * x * D(1) - (x ** 2 + 2) * Y, {"exp"}),       # modified, n = 1
])
def test_half_integer_bessel_elementary(eq, heads):
    e = eq()
    sol = w.dsolve(e, Y)
    assert "bessel" not in str(sol), sol
    assert all(h in str(sol) for h in heads), sol
    assert _residual_zero(e, sol), sol


def test_complex_order_bessel_skips_kovacic():
    e = D(2) + 2 * D(1) / x + (1 + 1 / x ** 2) * Y
    assert "besselJ" in str(w.dsolve(e, Y))


def test_dilog_route_random():
    from wolfsymb.definite import Problem, _dilog_route
    rng = random.Random(11)
    hits = 0
    for _ in range(400):
        A, B, C, Dd = [rng.randint(-4, 4) for _ in range(4)]
        if (C, Dd) == (0, 0):
            continue
        a = w.rational(rng.randint(-6, 6), rng.randint(1, 4))
        b = a + w.rational(rng.randint(1, 8), rng.randint(1, 4))
        f = w.log(A + B * x) / (C + Dd * x)
        if f == 0:
            continue
        v = _dilog_route(Problem(f, x, a, b, None))
        if v is None:
            continue
        hits += 1
        with mp.workdps(30):
            ref = mp.quad(lambda s: mp.log(A + B * s) / (C + Dd * s), [float(a.to_python()), float(b.to_python())])
        assert abs(complex(w.evaluate(v, backend="arb", digits=25)) - complex(ref)) < 1e-9 * max(1, abs(ref)), (f, a, b, v)
    assert hits >= 30


@pytest.mark.parametrize("f,lo,hi,printed", [
    ("log(1 + x)/x", "0", "1", "pi^2 / 12"),
    ("log(1 - x)/x", "0", "1", "-pi^2 / 6"),
    ("log(x)/(1 - x)", "0", "1", "-pi^2 / 6"),
    ("1/sqrt(1 - sin(x)^2/7)", "0", "pi/2", "ellipticK(1/7)"),
    ("sqrt(1 - sin(x)^2/3)", "0", "pi/2", "ellipticE(1/3)"),
    ("1/sqrt(1 - cos(x)^2/5)", "0", "pi/2", "ellipticK(1/5)"),
    ("1/sqrt(1 - x^4)", "0", "1", "ellipticK(-1)"),
    ("sqrt(1 - x^2/3)/sqrt(1 - x^2)", "0", "1", "ellipticE(1/3)"),
    ("x/sqrt(1 - x^4)", "0", "1", "pi / 4"),
    ("x^2/(x^6 + 2)", "-oo", "oo", "sqrt(2) * pi / 6"),
    ("log(1 + x)/(1 + x^2)", "0", "1", "pi * log(2) / 8"),
])
def test_definite_forms(f, lo, hi, printed):
    b = lambda s: w.oo if s == "oo" else (-w.oo if s == "-oo" else w.parse(s))   # noqa: E731
    assert str(w.integrate(w.parse(f), x, b(lo), b(hi))) == printed


@pytest.mark.parametrize("f,lo,hi", [("1/x", -1, 1), ("1/(x - 1/2)", 0, 1), ("1/(x^2 - 1)", 0, 2), ("1/x^2", -1, 1),
                                     ("1/(x^2 - 2)", 0, 2)])
def test_interior_poles_diverge(f, lo, hi):
    with pytest.raises(w.errors.UnsupportedDomainError):
        w.integrate(w.parse(f), x, lo, hi)


def test_interior_poles_outside():
    assert str(w.integrate(w.parse("1/(x^2 - 2)"), x, 2, w.oo)) == "-sqrt(2) * log(3 - 2 * sqrt(2)) / 4"
    assert w.integrate(w.parse("1/(x^2 + 1)"), x, -w.oo, w.oo) == w.pi
