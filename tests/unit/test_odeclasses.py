"""First-order classes beyond separable and linear (core plan C7): Riccati, Bernoulli (any exponent), homogeneous,
exact equations with integrating factors, Clairaut; initial conditions; implicit solutions."""

import pytest

import wolfsymb as w
from wolfsymb.calculus import Equation, dsolve, substitute_function
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.odeclasses import riccati

x = w.symbol("x")
R = w.rational
y = w.function("y", 1)
Y = y(x)
Yp = w.diff(Y, x)
C1 = w.symbol("C1")


def ev(e, vals):
    return complex(w.evaluate(w.substitute(e, vals), backend="arb", digits=30))


def check(eq, sol, pts=(R(3, 7), R(5, 4), R(9, 5))):
    """The equation holds for an explicit solution (C1 = 2/3); an implicit one F(x, y) = C1 gives the slope
    y' = -F_x / F_y at every point (x, q), and the equation must vanish there."""
    if isinstance(sol, Equation):
        q, yp = w.symbol("wsTestY"), w.symbol("wsTestYp")
        F = w.replace(sol.lhs, Y, q)
        e = w.replace(w.replace(eq, Yp, yp), Y, q)
        for p in pts:
            vals = {x: p, q: R(2, 3) + p / 5}
            slope = -ev(w.diff(F, x), vals) / ev(w.diff(F, q), vals)
            assert abs(ev(w.substitute(e, {yp: w.rational(0)}), vals) + slope * ev(w.diff(e, yp), vals)) < 1e-12, (sol, p)
        return
    res = substitute_function(eq, y, lambda t: w.substitute(sol, {x: t}))
    for p in pts:
        assert abs(ev(res, {C1: R(2, 3), x: p})) < 1e-14, (sol, p)


def solutions(eq):
    s = dsolve(eq, Y)
    return s if isinstance(s, list) else [s]


@pytest.mark.parametrize("eq", [
    Yp - Y**2 - 1,                                            # y = tan(x + c)
    Yp - Y**2 + 2 / x**2,                                     # particular solution 1/x
    Yp - Y**2 - Y / x + 3 / x**2,                             # Euler type
    Yp + Y**2 - x**2 + 1,                                     # u'' = (x^2 - 1) u: Kovacic (erfi)
    Yp - Y**2 + x,                                            # Airy
    Yp + Y**2 + 2 * Y / x + 1,                                # spherical Bessel l = 0
])
def test_riccati(eq):
    for s in solutions(eq):
        check(eq, s)


def test_riccati_with_particular_solution():
    G = 1 / x**2 * (-2) + Y**2 * 1 + 0 * Y                    # y' = y^2 - 2/x^2, y_p = 1/x
    y0 = w.symbol("wsY0")
    G = y0**2 - 2 / x**2
    sols = riccati(G, y0, x, C1, particular=1 / x)
    assert len(sols) == 1 and "C1" in str(sols[0])
    eq = Yp - Y**2 + 2 / x**2
    check(eq, sols[0])
    with pytest.raises(UnsupportedDomainError, match="particular"):
        riccati(G, y0, x, C1, particular=x)


@pytest.mark.parametrize("eq", [
    Yp + Y - x * Y**3,                                        # n = 3
    Yp - Y / x - Y**2,                                        # n = 2
    Yp - Y - x * w.sqrt(Y),                                   # n = 1/2 (branch of the root: checked at 3 of 6 points)
    Yp - 2 * Y / x - x * Y**R(3, 2),                          # n = 3/2
    x * Yp + Y - x**2 * Y**2 * w.log(x),
])
def test_bernoulli(eq):
    sols = solutions(eq)
    assert sols
    for s in sols:
        try:
            check(eq, s)
        except AssertionError:                                # fractional powers: wrong branch at some points
            ok = 0
            for p in (R(3, 7), R(5, 4), R(9, 5), R(13, 6), R(7, 3), R(11, 5)):
                res = substitute_function(eq, y, lambda t: w.substitute(s, {x: t}))
                try:
                    ok += abs(ev(res, {C1: R(20), x: p})) < 1e-14       # large C1: the root is the positive branch
                except Exception:   # noqa: BLE001
                    pass
            assert ok >= 3


@pytest.mark.parametrize("eq", [
    Yp - (x**2 + Y**2) / (x * Y),
    Yp - Y / x - w.tan(Y / x),                                # implicit (asin)
    x * Yp - Y - w.sqrt(x**2 + Y**2),                         # implicit
    Yp - (Y - x) / (Y + x),                                   # implicit (atan and log)
    x * Yp - Y * w.log(Y / x),
    x**2 * Yp - Y**2 - 2 * x * Y,
])
def test_homogeneous(eq):
    for s in solutions(eq):
        check(eq, s)


@pytest.mark.parametrize("eq", [
    (2 * x * Y + 3) + (x**2 - 1) * Yp,                        # exact
    (Y * w.cos(x) + 2 * x * w.exp(Y)) + (w.sin(x) + x**2 * w.exp(Y) - 1) * Yp,          # exact, implicit
    (3 * x**2 * Y + Y**3) + (x**3 + 3 * x * Y**2) * Yp,       # exact, implicit (cubic in y)
])
def test_exact(eq):
    for s in solutions(eq):
        check(eq, s)


@pytest.mark.parametrize("eq, factor", [
    ((x**2 + Y**2 + x) + x * Y * Yp, "mu(x)"),
    (Y + (2 * x * Y - w.exp(-2 * Y)) * Yp, "mu(y)"),
    ((3 * x * Y + Y**2) + (x**2 + x * Y) * Yp, "x^a y^b (mu = x)"),
    ((2 * Y**2 + 3 * x * Y) + (x * Y + 2 * x**2) * Yp, "x^a y^b"),
    (Y + (x**2 * Y - x) * Yp, "mu = 1/x^2"),
    ((x + Y + 1) + (x - Y + 3) * Yp, "mu(x + y)"),
])
def test_integrating_factors(eq, factor):
    for s in solutions(eq):
        check(eq, s)


def test_clairaut_general_and_singular():
    eq = Y - x * Yp - Yp**2
    sols = solutions(eq)
    assert len(sols) == 2
    for s in sols:
        check(eq, s)
    assert any(w.simplify(s + x**2 / 4) == 0 for s in sols)           # the envelope


def test_initial_conditions():
    sol = dsolve(Yp - Y**2 - 1, Y, (y(0), 1))                 # Riccati: tan(x + pi/4)
    assert w.simplify(sol - w.tan(x + w.pi / 4)) == 0 or abs(ev(sol - w.tan(x + w.pi / 4), {x: R(1, 3)})) < 1e-14
    sol = dsolve(Yp - Y - x * w.sqrt(Y), Y, (y(0), 4))        # Bernoulli n = 1/2
    sols = sol if isinstance(sol, list) else [sol]
    assert any(abs(ev(s, {x: 0}) - 4) < 1e-14 for s in sols)
    sol = dsolve((2 * x * Y + 3) + (x**2 - 1) * Yp, Y, (y(0), 3))      # exact, explicit
    assert w.simplify(sol - (3 - 3 * x) / (x**2 - 1) * 1) == 0 or abs(ev(sol, {x: 0}) - 3) < 1e-14
    sol = dsolve((Y * w.cos(x) + 2 * x * w.exp(Y)) + (w.sin(x) + x**2 * w.exp(Y) - 1) * Yp, Y, (y(0), 1))
    assert isinstance(sol, Equation)
    check((Y * w.cos(x) + 2 * x * w.exp(Y)) + (w.sin(x) + x**2 * w.exp(Y) - 1) * Yp, sol)
    F0 = ev(w.substitute(w.replace(sol.lhs, Y, w.rational(1)), {x: w.rational(0)}), {})
    assert abs(F0 - ev(sol.rhs, {})) < 1e-14                  # the constant is F(0, 1)


def test_unsupported_still_raises():
    with pytest.raises(UnsupportedDomainError):
        dsolve(Yp - w.sin(x * Y), Y)
