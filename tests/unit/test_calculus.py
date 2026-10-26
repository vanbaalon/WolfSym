"""Integration, differential equations, Euler-Lagrange equations and power-series recurrences."""

import pytest

import wolfsymb as ws
from wolfsymb import cos, diff, exp, log, oo, pi, sin, sqrt
from wolfsymb.calculus import (dsolve, euler_lagrange, integrate, is_zero, power_expand, power_recurrence,
                               simplify_full, substitute_function)
from wolfsymb.errors import UnsupportedDomainError

x, r, t, k, a, M, b = ws.symbols("x r t k a M b")
y = ws.function("y", 1)
A = ws.function("A", 1)


@pytest.mark.parametrize("f", [x ** 5, 1 / x, 1 / (x ** 2 + 1), (2 * x + 3) / (x ** 2 + 2 * x + 5), 1 / (x * (1 - x)),
                               x ** 2 * exp(-2 * x), x * sin(3 * x), sin(x) ** 2 * cos(x) ** 3, x * log(x),
                               2 * x * exp(x ** 2), exp(-x) * cos(x), x * exp(-x) * sin(2 * x), 1 / sqrt(k / x),
                               cos(x) / sin(x)])
def test_antiderivatives_differentiate_back(f):
    F = integrate(f, x)
    assert is_zero(diff(F, x) - f, positive=True)
    assert "I" not in str(F)


def test_unknown_functions_and_definite_integrals():
    assert integrate(diff(A(r), r) / A(r), r) == log(A(r))
    assert integrate(diff(A(r), r, 2), r) == diff(A(r), r)
    assert integrate(x ** 3 * exp(-x), x, 0, oo) == 6
    assert integrate(exp(-x) * sin(x), x, 0, oo) == ws.rational(1, 2)
    assert integrate(1 / (1 + x ** 2), x, -oo, oo) == pi
    assert integrate(exp(-x ** 2), x, -oo, oo) == sqrt(pi)
    assert simplify_full(integrate(x ** 2 * exp(-a * x ** 2), x, -oo, oo) - sqrt(pi) / (2 * a ** ws.rational(3, 2))) == 0
    assert integrate(x * exp(-a * x ** 2), x, 0, oo) == 1 / (2 * a)
    assert integrate(sin(x) ** 3, x, 0, pi) == ws.rational(4, 3)
    with pytest.raises(UnsupportedDomainError):
        integrate(exp(x ** 3), x)


@pytest.mark.parametrize("eq,expected", [
    (diff(y(x), x) - y(x), ws.symbol("C1") * exp(x)),
    (diff(y(x), x, 2) + k ** 2 * y(x), ws.symbol("C1") * cos(k * x) + ws.symbol("C2") * sin(k * x)),
    (diff(y(x), x, 2) - 3 * diff(y(x), x) + 2 * y(x), ws.symbol("C1") * exp(2 * x) + ws.symbol("C2") * exp(x)),
    (x ** 2 * diff(y(x), x, 2) + x * diff(y(x), x) - 4 * y(x), ws.symbol("C1") * x ** 2 + ws.symbol("C2") / x ** 2),
])
def test_dsolve_closed_forms(eq, expected):
    assert simplify_full(dsolve(eq, y(x)) - expected) == 0


def test_dsolve_classes_are_verified():
    C1 = ws.symbol("C1")
    # linear first order, separable (Schwarzschild's G_tt), Euler-Cauchy with complex roots,
    # forced oscillator with resonance, y missing, power-law relation solved for y
    for eq in [diff(y(x), x) + y(x) / x - x, diff(y(x), x) - y(x) * (1 - y(x)) / x,
               x ** 2 * diff(y(x), x, 2) + x * diff(y(x), x) + y(x), diff(y(x), x, 2) + y(x) - cos(x),
               diff(y(x), x, 2) + 2 * diff(y(x), x) / x, diff(y(x), x) - sqrt(k / y(x))]:
        sol = dsolve(eq, y(x))
        for s in (sol if isinstance(sol, list) else [sol]):
            assert is_zero(substitute_function(eq, y(x), s), positive=True)
    # constants avoid names already present
    sol = dsolve(diff(y(x), x) - C1 * y(x), y(x))
    assert "C2" in str(sol)
    assert "airyAi(x)" in str(dsolve(diff(y(x), x, 2) - x * y(x), y(x)))    # Airy (special-function forms)
    with pytest.raises(UnsupportedDomainError):
        dsolve(diff(y(x), x, 3) - exp(x) * y(x), y(x))   # third order, not of hypergeometric type: unsupported
    assert "hypergeometricPFQ" in str(dsolve(diff(y(x), x, 3) - x * y(x), y(x)))   # HG-11: 0F2 in x^4/64


def test_substitute_function_and_euler_lagrange():
    e = A(r) ** 2 * diff(A(r), r, 2)
    assert substitute_function(e, A(r), r ** 3) == r ** 6 * 6 * r
    assert substitute_function(e, A(r), lambda s: exp(s)) == exp(3 * r)
    L = diff(y(x), x) ** 2 / 2 - k * y(x) ** 2 / 2
    assert euler_lagrange(L, y(x)) == -k * y(x) - diff(y(x), x, 2)
    # two fields: L = phi' psi'  gives  -psi'' and -phi''
    phi, psi = ws.function("phi", 1), ws.function("psi", 1)
    E = euler_lagrange(diff(phi(t), t) * diff(psi(t), t), [phi(t), psi(t)])
    assert E == [-diff(psi(t), t, 2), -diff(phi(t), t, 2)]


def test_power_recurrence_and_power_expand():
    m = ws.symbol("m")
    rec = power_recurrence(diff(y(x), x, 2) - 2 * x * diff(y(x), x) + 2 * k * y(x), y(x))
    assert set(rec) == {-2, 0}
    assert simplify_full(rec[-2] - m * (m - 1)) == 0 and simplify_full(rec[0] - 2 * (k - m)) == 0
    assert power_expand(sqrt(x ** 2 * k)) == x * sqrt(k)
    assert power_expand(log(x * k ** 2)) == log(x) + 2 * log(k)


def test_zero_test_is_sound():
    from wolfsymb.calculus import zero_test
    y_, z_ = ws.symbols("y z")
    rr = sqrt(x ** 2 + y_ ** 2 + z_ ** 2)
    lap = sum(diff(diff(1 / rr, v), v) for v in (x, y_, z_))
    assert zero_test(lap) == (True, "canonical")
    assert zero_test(sin(x) ** 2 + cos(x) ** 2 - 1) == (True, "canonical")
    assert zero_test(x ** 2 - 1) == (False, "canonical")
    # dependent radicals are never declared nonzero: sqrt(4 x) = 2 sqrt(x)
    assert zero_test(sqrt(4 * x) - 2 * sqrt(x))[0] is not False
    assert zero_test(sqrt(x ** 2 * k) - x * sqrt(k))[0] is not False
