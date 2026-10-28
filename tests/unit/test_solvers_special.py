"""Solvers with special functions (round-2 plan B3): erf/Ei antiderivatives, Hermite reduction, Bessel
and Airy equations, polynomial solutions with reduction of order, Frobenius series."""

import io

import pytest

import wolfsymb as w
from wolfsymb.calculus import dsolve, frobenius, integrate
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.script import run_text

x, a, nu, t = w.symbols("x a nu t")
y = w.function("y", 1)


def D(f, n=1):
    return w.diff(f, x, n)


@pytest.mark.parametrize("f", [
    w.exp(-x ** 2), x ** 2 * w.exp(-x ** 2), x ** 3 * w.exp(-2 * x ** 2 + x), w.exp(-a * x ** 2),
    w.exp(x) / x, w.exp(2 * x) / (x - 1), w.exp(x) / (x * (x - 1)), w.exp(x) / x ** 3,
    9 / ((x ** 2 - 1) * (3 * x ** 2 - 1) ** 2), 1 / (x ** 2 + 1) ** 2, 1 / (x ** 2 + x + 1) ** 2,
    (x + 2) / (x ** 2 - 3) ** 2, 1 / (x ** 2 - 2),
])
def test_antiderivatives_are_verified(f):
    from wolfsymb.calculus import is_zero
    F = integrate(f, x)
    assert is_zero(w.diff(F, x) - f, positive=True)


def test_erf_and_ei_forms():
    assert integrate(w.exp(-x ** 2), x) == w.sqrt(w.pi) * w.erf(x) / 2
    assert integrate(w.exp(x) / x, x) == w.expIntegralEi(x)
    assert "erf" in w.to_text(integrate(x ** 2 * w.exp(-x ** 2), x))


def test_bessel_and_airy_equations():
    bessel = x ** 2 * D(y(x), 2) + x * D(y(x)) + (x ** 2 - nu ** 2) * y(x)
    s = dsolve(bessel, y(x))
    assert "besselJ(nu, x)" in w.to_text(s) and "besselY(nu, x)" in w.to_text(s)
    s = dsolve(x ** 2 * D(y(x), 2) + x * D(y(x)) + (4 * x ** 2 - 1) * y(x), y(x))
    assert "besselJ(1, 2 * x)" in w.to_text(s)
    s = dsolve(x ** 2 * D(y(x), 2) + x * D(y(x)) - (x ** 2 + w.rational(1, 4)) * y(x), y(x))
    t = w.to_text(s)   # half-integer order: elementary (Kovacic, C7), e.g. (C1 * exp(x) + C2 * exp(-x)) / sqrt(x)
    assert "exp(x)" in t and "exp(-x)" in t and "sqrt(x)" in t and "bessel" not in t
    s = dsolve(D(y(x), 2) - x * y(x), y(x))
    assert "airyAi(x)" in w.to_text(s) and "airyBi(x)" in w.to_text(s)
    s = dsolve(D(y(x), 2) - (2 * x + 4) * y(x), y(x))
    assert "airyAi" in w.to_text(s)


def test_polynomial_solutions_and_reduction_of_order():
    s = dsolve((1 - x ** 2) * D(y(x), 2) - 2 * x * D(y(x)) + 6 * y(x), y(x))      # Legendre l = 2
    assert "log" in w.to_text(s) and w.leaf_count(s) < 80
    s = dsolve(D(y(x), 2) - 2 * x * D(y(x)) + 6 * y(x), y(x))                    # Hermite n = 3: H_3 and erfi
    assert "erfi(x)" in w.to_text(s)                                              # (special answers, plan P7)
    assert w.simplify(w.diff(s, x, 2) - 2 * x * w.diff(s, x) + 6 * s) == 0


def test_frobenius_series():
    s = frobenius(x ** 2 * D(y(x), 2) + x * D(y(x)) + (x ** 2 - w.rational(1, 4)) * y(x), y(x), 6)
    assert len(s) == 2                                                              # sin(x)/sqrt(x), cos(x)/sqrt(x)
    r = w.rational
    assert w.expand(s[0] - (w.sqrt(x) - x ** r(5, 2) / 6 + x ** r(9, 2) / 120 - x ** r(13, 2) / 5040)) == 0
    assert w.expand(s[1] - (x ** r(-1, 2) - x ** r(3, 2) / 2 + x ** r(7, 2) / 24 - x ** r(11, 2) / 720)) == 0
    j0 = frobenius(x * D(y(x), 2) + D(y(x)) + x * y(x), y(x), 6)                  # Bessel J0; the log solution is skipped
    assert len(j0) == 1 and j0[0] == 1 - x ** 2 / 4 + x ** 4 / 64 - x ** 6 / 2304


def test_script_forms():
    out = io.StringIO()
    it = run_text("""
s := dsolve(x^2 diff[x, x](y(x)) + x diff[x](y(x)) + (x^2 - 4) y(x) = 0, y(x))
check(s = C1 besselJ(2, x) + C2 besselY(2, x))
f := frobenius(x diff[x, x](y(x)) + diff[x](y(x)) + x y(x) = 0, y(x), 4)
check(f = {1 - x^2/4 + x^4/64})
g := integrate(exp(-x^2), x)
check(g = sqrt(pi) erf(x) / 2)
""", out=out)
    assert it.failed == [], out.getvalue()
