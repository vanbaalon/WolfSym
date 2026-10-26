"""The pseudo-elliptic test (integration plan E3 step 3, wolfsymb.torsion) and the P5/P6 completions: torsion
orders of residue divisors, elementary logarithmic parts (Abel, Chebyshev), "not elementary" decisions, forms
continuous on the real line for quartics without real roots, and the trigonometric entries of
Gradshteyn-Ryzhik 2.591, 2.617, 2.621 (our own instances). Every antiderivative is checked by differentiation
and by certified quadrature on intervals."""

from fractions import Fraction as Fr

import pytest

import wolfsymb as w
from wolfsymb import torsion as T
from wolfsymb.algint import integrate_algebraic, integrate_trig, pseudoelliptic
from wolfsymb.calculus import integrate, is_zero
from wolfsymb.elliptic import definite
from wolfsymb.integration import integrate_numeric

x = w.symbol("x")
q = w.rational


def quad_check(F, f, a, b, par=None, tol=1e-14):
    par = par or {}
    d = complex(w.evaluate(w.substitute(F, {**par, x: b}) - w.substitute(F, {**par, x: a}), backend="arb", digits=25))
    n = complex(integrate_numeric(w.substitute(f, par) if par else f, x, a, b, 25))
    assert abs(d - n) < tol * max(1, abs(n)), (d, n)


def deriv_check(F, f, points, par=None):
    """F' = f numerically at the points (for derivatives of elliptic functions of composite amplitudes)."""
    par = par or {}
    d = w.diff(F, x) - f
    for p in points:
        v = complex(w.evaluate(w.substitute(d, {**par, x: p}), backend="arb", digits=25))
        assert abs(v) < 1e-18


def heads(e):
    out, stack = set(), [e]
    while stack:
        n = stack.pop()
        if n.kind == "call":
            out.add(n.name)
        stack.extend(n.args)
    return out


# ---------------------------------------------------------------- pseudo-elliptic integrals (elementary)

PSEUDO = [  # integrand, interval, torsion orders
    (x / w.sqrt(x ** 4 + 10 * x ** 2 - 96 * x - 71), (5, 6), [8]),                     # Chebyshev
    ((x ** 2 - 1) / ((x ** 2 + 1) * w.sqrt(x ** 4 + 1)), (q(1, 5), q(3, 5)), [1]),       # Euler
    ((x ** 2 + 1) / ((x ** 2 - 1) * w.sqrt(x ** 4 + 1)), (q(1, 5), q(3, 5)), [1]),
    ((1 - x ** 2) / ((1 + x ** 2) * w.sqrt(x ** 4 + 3 * x ** 2 + 1)), (-2, 3), [1]),
    ((1 + x ** 2) / ((1 - x ** 2) * w.sqrt(x ** 4 - x ** 2 + 1)), (q(1, 5), q(3, 5)), [1]),
    (1 / (x * w.sqrt(x ** 3 + 1)), (1, 2), [3]),
    ((x - 1) / ((x + 1) * w.sqrt(x ** 4 + x ** 3 + x ** 2 + x + 1)), (q(1, 5), 3), [2]),
]


@pytest.mark.parametrize("f,ab,orders", PSEUDO, ids=[str(c[0])[:40] for c in PSEUDO])
def test_pseudo_elliptic_elementary(f, ab, orders):
    r = pseudoelliptic(f, x)
    assert r["elementary"] is True and r["orders"] == orders
    F = r["antiderivative"]
    assert not heads(F) & {"ellipticF", "ellipticE", "ellipticPi", "carlsonRF", "carlsonRJ", "carlsonRC"}
    assert is_zero(w.diff(F, x) - f)
    quad_check(F, f, *ab)


def test_chebyshev_single_logarithm():
    # Chebyshev (1853): int x dx / sqrt(x^4 + 10 x^2 - 96 x - 71) = log(p + q sqrt(...)) / 8, degree-8 Pell solution
    f = x / w.sqrt(x ** 4 + 10 * x ** 2 - 96 * x - 71)
    F = integrate(f, x)
    assert F.kind == "mul" and w.leaf_count(F) < 90
    assert sum(1 for n in [F] + list(F.args) if n.kind == "call" and n.name == "log") == 1


def test_euler_arctangent():
    f = (x ** 2 - 1) / ((x ** 2 + 1) * w.sqrt(x ** 4 + 1))
    F = integrate(f, x)
    assert w.expand(F + w.sqrt(2) / 2 * w.atan(w.sqrt(2) * x / w.sqrt(x ** 4 + 1))) == 0


# ---------------------------------------------------------------- not elementary: decided

NOT_ELEMENTARY = [  # integrand, interval, orders (torsion classes found before a non-exact remainder)
    (1 / w.sqrt(x ** 3 + 1), (1, 2), []),                            # first kind only
    (x ** 2 / w.sqrt(x ** 4 + x + 1), (-3, 2), []),                  # second kind, no residues (plan P5 gate)
    (1 / ((x - 2) * w.sqrt(x ** 3 + 1)), (q(1, 2), 1), [3]),         # torsion of order 3 plus a first-kind part
    (1 / ((x + 2) * w.sqrt(x ** 3 - x)), (2, 3), []),                # a residue divisor of infinite order
]


@pytest.mark.parametrize("f,ab,orders", NOT_ELEMENTARY, ids=[str(c[0])[:40] for c in NOT_ELEMENTARY])
def test_not_elementary(f, ab, orders):
    r = pseudoelliptic(f, x)
    assert r["elementary"] is False and r["orders"] == orders
    if ab is not None:
        F = r["antiderivative"]
        quad_check(F, f, *ab)
        deriv_check(F, f, [(2 * q(1, 1) * ab[0] + ab[1]) / 3])


def test_torsion_replaces_third_kind_by_a_logarithm():
    # the residue divisor (2, 3) - (2, -3) on y^2 = x^3 + 1 has order 3: log instead of Pi / R_J
    f = 1 / ((x - 2) * w.sqrt(x ** 3 + 1))
    F = integrate(f, x)
    assert "log" in heads(F) and not heads(F) & {"ellipticPi", "carlsonRJ"}
    quad_check(F, f, q(1, 2), q(3, 2))


def test_parameters_are_not_decided():
    k = w.symbol("k")
    r = pseudoelliptic(1 / ((x - 2) * w.sqrt((1 - x ** 2) * (1 - k ** 2 * x ** 2))), x, {x: q(1, 3), k: q(1, 2)})
    assert r["elementary"] is None


# ---------------------------------------------------------------- the torsion machinery

def test_number_field_arithmetic():
    F = T.Field([-2, 0, 1])                    # Q(sqrt 2)
    a = (Fr(1), Fr(1))                         # 1 + sqrt 2
    assert F.mul(a, F.inv(a)) == F.one
    assert F.trace(a) == 2


def test_order_of_a_torsion_point_modulo_primes():
    # y^2 = x^3 + 1: (2, 3) has order 6, so (2, 3) - (2, -3) ~ 2 (2, 3) has order 3
    s = [Fr(1), Fr(0), Fr(0), Fr(1)]
    classes = T.analyse(s, {}, [([Fr(1)], [Fr(-2), Fr(1)])])
    assert len(classes) == 1
    n, mem, einf, scale = T.torsion_order(classes[0], s)
    assert n == 3
    a, b = T.construct(classes[0], s, n, mem, einf)
    P = classes[0].P
    assert P.deg(b) >= 0


def test_infinite_order_is_detected():
    s = [Fr(0), Fr(-1), Fr(0), Fr(1)]          # y^2 = x^3 - x; pole at x = -2 (s(-2) = -6)
    classes = T.analyse(s, {}, [([Fr(1)], [Fr(2), Fr(1)])])
    n, mem, einf, scale = T.torsion_order(classes[0], s)
    assert n is None


# ---------------------------------------------------------------- quartics without real roots: continuous forms

CONTINUOUS = [
    1 / w.sqrt(x ** 4 + x ** 2 + 1),
    x ** 2 / w.sqrt(x ** 4 + x ** 2 + 1),
    (x ** 2 + x + 1) / w.sqrt(x ** 4 + 1),
    1 / w.sqrt((x ** 2 + 1) * (x ** 2 + x + 2)),
    1 / w.sqrt(x ** 4 + 4 * x ** 3 + 8 * x ** 2 + 8 * x + 5),
    1 / w.sqrt((x ** 2 + 1) * (2 * x ** 2 + 1)),
    x ** 2 / w.sqrt((x ** 2 + 1) * (2 * x ** 2 + 1)),
    1 / w.sqrt(x ** 4 + x + 1),                                    # irreducible: the Weierstrass route
    x ** 2 / w.sqrt(x ** 4 + x + 1),
    (x ** 2 + 3) / w.sqrt(x ** 4 + 2 * x ** 3 + 3 * x ** 2 + 2 * x + 5),
]


@pytest.mark.parametrize("f", CONTINUOUS, ids=[str(f)[:40] for f in CONTINUOUS])
def test_continuous_on_the_real_line(f):
    F = integrate(f, x)
    deriv_check(F, f, [q(-7, 3), q(1, 5), q(9, 2)])
    for a, b in [(q(1, 2), 1), (-1, q(1, 2)), (-5, -2), (-30, 30), (-20, q(1, 2))]:
        quad_check(F, f, a, b, tol=1e-12)


def test_even_complex_quartic_closed_forms():
    assert integrate(1 / w.sqrt(x ** 4 + x ** 2 + 1), x) == w.ellipticF(2 * w.atan(x), q(1, 4)) / 2
    F = integrate(x ** 2 / w.sqrt(x ** 4 + x ** 2 + 1), x)
    assert w.leaf_count(F) < 60
    deriv_check(F, x ** 2 / w.sqrt(x ** 4 + x ** 2 + 1), [q(-7, 3), q(1, 5), q(9, 2)])


def test_plan_gate_without_root_objects():
    # plan P5 gate: int x^2/sqrt(x^4 + x + 1) dx in elliptic form, no Root objects (Mathematica: 908 leaves of Root
    # objects in 12 s); real and continuous on the whole line
    F = integrate(x ** 2 / w.sqrt(x ** 4 + x + 1), x)
    assert not heads(F) & {"root", "Root", "rootSum"} and {"ellipticF", "ellipticE"} <= heads(F)
    assert w.leaf_count(F) < 908
    assert abs(complex(w.evaluate(w.substitute(F, {x: q(7, 3)}), backend="arb", digits=20)).imag) < 1e-25


def test_even_integrand_odd_antiderivative():
    # base 0 for an even integrand whose region contains 0: the form is odd (valid on both sides of 0)
    f = 1 / w.sqrt((1 - x ** 2) * (x ** 2 + 4))
    F = integrate(f, x)
    quad_check(F, f, q(-9, 10), q(9, 10))
    quad_check(F, f, q(-1, 2), q(1, 3))


# ---------------------------------------------------------------- G&R entries completed in P5/P6 (own instances)

def test_square_roots_in_the_pole_factors():
    # G&R 3.166.12-type: the radicand x^4 + 1 splits over Q(sqrt 2) against the pole factor
    u = q(1, 4)
    f = (x ** 2 + x * w.sqrt(2) + 1) / ((x ** 2 - x * w.sqrt(2) + 1) * w.sqrt(x ** 4 + 1))
    v = definite(f, x, u, 1)
    assert v is not None
    n = complex(integrate_numeric(f, x, u, 1, 25))
    assert abs(complex(w.evaluate(v, backend="arb", digits=25)) - n) < 1e-15
    # G&R 3.174.1-type: sqrt(3) in the coefficients
    g = 1 / (1 + (1 + w.sqrt(3)) * x) ** 2 * w.sqrt((1 - x + x ** 2) / (x * (1 + x)))
    v = integrate(g, x, 0, q(1, 2))
    n = complex(integrate_numeric(g, x, 0, q(1, 2), 25))
    assert abs(complex(w.evaluate(v, backend="arb", digits=25)) - n) < 1e-15


TRIG = [  # G&R 2.591.2, 2.591.3, 2.617.4a, 2.621.5-8 with numbers
    (1 / ((2 + w.tan(x)) ** 2 * w.sqrt(1 - w.sin(x) ** 2 / 4)), (q(1, 10), 1)),
    (1 / ((3 + w.tan(x)) ** 3 * w.sqrt(1 - w.sin(x) ** 2 * q(9, 16))), (q(1, 5), q(6, 5))),
    ((w.sqrt(2) + w.sin(x) + w.cos(x)) / w.sqrt(2 + w.sin(x) + w.cos(x)), (-2, q(1, 2))),
    ((1 + w.cos(x)) / ((1 + w.sin(x) + w.cos(x)) * w.sqrt(w.sin(2 * x))), (q(1, 10), q(7, 5))),
    ((1 - w.sin(x) + w.cos(x)) / ((1 + w.sin(x) + w.cos(x)) * w.sqrt(w.sin(2 * x))), (q(1, 10), q(7, 5))),
    ((1 + w.sin(x) + w.cos(x)) / ((1 + w.cos(x) + q(3, 4) * w.sin(x)) * w.sqrt(w.sin(2 * x))), (q(1, 10), q(7, 5))),
]


@pytest.mark.parametrize("f,ab", TRIG, ids=[str(c[0])[:40] for c in TRIG])
def test_trigonometric_entries(f, ab):
    a, b = ab
    F = integrate_trig(f, x, {x: (a + b) / 2}, (a, b))
    assert F is not None
    quad_check(F, f, a, b, tol=1e-13)
    deriv_check(F, f, [(2 * q(1, 1) * a + b) / 3])


def test_phase_shift_with_a_parametric_amplitude():
    # G&R 2.617.4a: the answer as compact as G&R's (two Legendre terms)
    a, b, c = w.symbols("a b c")
    f = (w.sqrt(b ** 2 + c ** 2) + b * w.sin(x) + c * w.cos(x)) / w.sqrt(a + b * w.sin(x) + c * w.cos(x))
    smp = {a: q(2), b: q(1), c: q(1)}
    F = integrate_trig(f, x, {**smp, x: q(-3, 4)}, (-2, q(1, 2)))
    assert w.leaf_count(F) <= 210
    quad_check(F, f, -2, q(1, 2), smp, tol=1e-13)


def test_trig_route_rejects_a_free_variable():
    # sin(x)/x: x outside the trigonometric functions must not be treated as a constant after t = tan(x/2)
    assert integrate_trig(w.sin(x) / x, x, {x: q(7, 10)}) is None
    assert integrate_trig(1 / (x * (1 + w.cos(x))), x, {x: q(7, 10)}) is None


def test_no_endless_recursion():
    # the theta route (even quartics with complex roots) calls the trigonometric route, which calls the
    # algebraic route again: guarded, and fast
    import time
    t0 = time.perf_counter()
    f = (x ** 2 + 1) ** 2 / (((x ** 2 + 1) ** 2 - 4 * q(1, 9) * x ** 2) * w.sqrt(x ** 4 + 1))
    v = definite(f, x, q(1, 2), w.oo)
    assert v is not None and time.perf_counter() - t0 < 30
    n = complex(integrate_numeric(f, x, q(1, 2), w.oo, 20))
    assert abs(complex(w.evaluate(v, backend="arb", digits=20)) - n) < 1e-14
