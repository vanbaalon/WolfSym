"""HG-11: dsolve recognises hypergeometric equations (wolfsymb/hypergeom/recognize.py, ode_basis).

Every general solution is checked independently here: substituted into the equation and evaluated with Arb at
points inside |x| < 1 (parameters and constants at sample values), and the two (three) basis functions are
checked to be independent through their Wronskian."""

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.calculus import substitute_function
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hypergeom.recognize import ode_basis

r = w.rational
x, a, b, c = w.symbols("x a b c")
y = api.function("y", 1)(x)
D = lambda e, k=1: api.diff(e, x, k)
PTS = [r(1, 9), r(2, 7), r(3, 11)]
SAMPLE = {a: r(2, 9), b: r(3, 13), c: r(5, 11)}


def ev(e, vals):
    return complex(w.evaluate(api.substitute(e, vals), backend="arb", digits=30))


def assert_solves(eq, sol, consts=("C1", "C2")):
    """sol satisfies eq at sample points, and the coefficients of the constants are independent."""
    res = substitute_function(eq, y, sol)
    num = api.fraction(api.together(res))[0] if res.kind != "add" else res
    terms = list(api.expand(num).args) if api.expand(num).kind == "add" else [num]
    cs = {api.symbol(n): r(k + 2, k + 5) for k, n in enumerate(consts)}
    for pt in PTS:
        vals = {**SAMPLE, **cs, x: pt}
        vs = [ev(t, vals) for t in terms]
        assert abs(ev(num, vals)) <= 1e-22 * max(abs(v) for v in vs)     # the whole residual at 30 digits
    if not cs:
        return
    basis = [api.substitute(sol, {s: (1 if s == t else 0) for s in cs}) for t in cs]
    rows = [[ev(D(f, i) if i else f, {**SAMPLE, x: PTS[1]}) for f in basis] for i in range(len(basis))]
    assert abs(complex(mp.det(mp.matrix(rows)))) > 1e-12


def test_gauss_generic():
    eq = x * (1 - x) * D(y, 2) + (c - (a + b + 1) * x) * D(y) - a * b * y
    sol = w.dsolve(eq, y)
    assert "hypergeometric2F1(a, b, c, x)" in str(sol) and "x^(1 - c)" in str(sol)
    assert_solves(eq, sol)


def test_gauss_numeric_and_terminating_second_solution():
    eq = x * (1 - x) * D(y, 2) + (r(5, 2) - (r(1, 3) + r(1, 2) + 1) * x) * D(y) - r(1, 6) * y
    sol = w.dsolve(eq, y)
    assert "hypergeometric2F1(1/2, 1/3, 5/2, x)" in str(sol)
    assert_solves(eq, sol)


def test_gauss_logarithmic_case_is_frobenius_correct():
    # a = b = 1/2, c = 1: exponents 0, 0 at x = 0 and at x = 1 (both logarithmic): K(x), K(1 - x)
    eq = x * (1 - x) * D(y, 2) + (1 - 2 * x) * D(y) - r(1, 4) * y
    sol = w.dsolve(eq, y)
    assert "ellipticK(x)" in str(sol) and "ellipticK(1 - x)" in str(sol)
    assert_solves(eq, sol)


def test_gauss_polynomial_solution():
    eq = x * (1 - x) * D(y, 2) + (r(1, 2) - (-2 + r(1, 3) + 1) * x) * D(y) + 2 * r(1, 3) * y
    sol = w.dsolve(eq, y)
    assert_solves(eq, sol)


def test_kummer_generic_and_integer_b():
    eq = x * D(y, 2) + (b - x) * D(y) - a * y
    sol = w.dsolve(eq, y)
    assert "hypergeometric1F1(a, b, x)" in str(sol)
    assert_solves(eq, sol)
    eq = x * D(y, 2) + (2 - x) * D(y) - r(1, 3) * y          # b = 2: the second solution is U (logarithmic)
    sol = w.dsolve(eq, y)
    assert "hypergeometricU(1/3, 2, x)" in str(sol)
    assert_solves(eq, sol)


def test_0f1_and_bessel():
    eq = x * D(y, 2) + b * D(y) - y
    sol = w.dsolve(eq, y)
    assert "hypergeometric0F1(b, x)" in str(sol) or "besselI(b - 1, 2 * sqrt(x))" in str(sol)
    assert_solves(eq, sol)
    eq = x * D(y, 2) + D(y) + y                                 # b = 1: Bessel J_0, Y_0 of 2 sqrt(x)
    sol = w.dsolve(eq, y)
    assert "besselY(0, 2 * sqrt(x))" in str(sol)
    assert_solves(eq, sol)


def test_power_change_of_variable():
    # Legendre's equation with a non-integer degree: 2F1 in x^2
    eq = (1 - x ** 2) * D(y, 2) - 2 * x * D(y) + r(4, 9) * y
    sol = w.dsolve(eq, y)
    assert "x^2" in str(sol)
    assert_solves(eq, sol)
    # Hermite's equation: Kummer in x^2
    eq = D(y, 2) - 2 * x * D(y) + r(2, 3) * y
    sol = w.dsolve(eq, y)
    # written with parabolicCylinderD since W9-6 (Weber form), before as Kummer's 1F1(-1/6, 1/2, x^2)
    assert "parabolicCylinderD(1/3" in str(sol) or "hypergeometric1F1(-1/6, 1/2, x^2)" in str(sol)
    assert_solves(eq, sol)


def test_affine_and_moebius_changes():
    A, B, C = r(1, 5), r(2, 7), r(3, 4)
    z = (x - 1) / 2                                             # affine: z = (x - 1)/2
    eq = z * (1 - z) * 4 * D(y, 2) + (C - (A + B + 1) * z) * 2 * D(y) - A * B * y
    sol = w.dsolve(eq, y)
    assert "(x - 1) / 2" in str(sol)
    assert_solves(eq, sol)
    t = x / (x + 1)                                             # Möbius
    dt, d2t = api.diff(t, x), api.diff(t, x, 2)
    Ut = D(y) / dt
    Utt = (D(y, 2) - Ut * d2t) / dt ** 2
    eq = api.together(t * (1 - t) * Utt + (C - (A + B + 1) * t) * Ut - A * B * y)
    sol = w.dsolve(eq, y)
    assert "hypergeometric2F1" in str(sol)
    assert_solves(eq, sol)


def test_gauge_transform():
    A, B, C = r(1, 5), r(2, 7), r(3, 4)
    g = x ** r(1, 3) * (1 - x) ** r(1, 4)
    gauss = lambda f: x * (1 - x) * D(f, 2) + (C - (A + B + 1) * x) * D(f) - A * B * f
    eq = api.together(gauss(y / g) * g)
    sol = w.dsolve(eq, y)
    assert "(1 - x)^(1/4)" in str(sol)
    assert_solves(eq, sol)


def test_exponential_gauge_whittaker():
    eq = D(y, 2) + (-r(1, 4) + r(1, 3) / x + (r(1, 4) - r(1, 9)) / x ** 2) * y
    sol = w.dsolve(eq, y)
    assert "exp(x / 2)" in str(sol) and "hypergeometric1F1" in str(sol)
    assert_solves(eq, sol)


def test_third_order_theta_form():
    th = lambda f: x * api.diff(f, x)
    t1 = th(y)
    t2 = th(t1)
    t3 = th(t2)
    # θ(θ + 1/2)(θ + 2/3) - x (θ + 1/3)(θ + 1/4)(θ + 1): 3F2(1/3, 1/4, 1; 3/2, 5/3; x)
    L = api.expand(t3 + (r(1, 2) + r(2, 3)) * t2 + r(1, 3) * t1)
    M = api.expand(t3 + (r(1, 3) + r(1, 4) + 1) * t2 + (r(1, 12) + r(1, 3) + r(1, 4)) * t1 + r(1, 12) * y)
    eq = L - x * M
    sol = w.dsolve(eq, y)
    assert "hypergeometricPFQ" in str(sol) and "C3" in str(sol)
    assert_solves(eq, sol, ("C1", "C2", "C3"))


def test_initial_value_problem_at_a_regular_point():
    A, B, C = r(1, 5), r(2, 7), r(3, 4)
    eq = x * (1 - x) * D(y, 2) + (C - (A + B + 1) * x) * D(y) - A * B * y
    sol = w.dsolve(eq, y, (api.substitute(y, {x: r(1, 2)}), 1), (api.substitute(D(y), {x: r(1, 2)}), 0))
    assert not ({"C1", "C2"} & {str(s) for s in api.free_symbols(sol)})
    assert abs(ev(sol, {x: r(1, 2)}) - 1) < 1e-20
    assert abs(ev(D(sol), {x: r(1, 2)})) < 1e-20
    assert_solves(eq, sol, ())


def test_ode_basis_unrecognised():
    assert ode_basis([x ** 3 + 1, x, 1 + x ** 4], x) is None
    with pytest.raises(UnsupportedDomainError):
        w.dsolve(D(y, 3) + x ** 2 * D(y) + api.exp(x) * y, y)
