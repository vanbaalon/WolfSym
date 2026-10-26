"""Indefinite integrals of algebraic and trigonometric-algebraic integrands (integration plan P5): square
roots of linear, quadratic, cubic and quartic radicands, and Gradshteyn–Ryzhik 2.58-type forms."""

import pytest

import wolfsymb as w
from wolfsymb.algint import integrate_algebraic, integrate_trig
from wolfsymb.calculus import integrate, is_zero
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


# ---------------------------------------------------------------- continuous third-kind forms, quartics without real roots

import random
from fractions import Fraction as Fr

from wolfsymb.algint import pseudoelliptic
from wolfsymb import hyperelliptic as H


def _E(p):
    p = Fr(p)
    return w.rational(p.numerator, p.denominator) if p.denominator != 1 else p.numerator


def _val(F, p):
    try:
        return complex(w.evaluate(w.substitute(F, {x: _E(p)}), backend="arb", digits=20))
    except Exception:  # noqa: BLE001 - a removable singularity of the closed form (exactly zero): move aside
        return complex(w.evaluate(w.substitute(F, {x: _E(Fr(p) + Fr(1, 10 ** 15))}), backend="arb", digits=30))


def assert_continuous_on_the_line(f, F, poles=(), pts=None, tol=1e-10):
    """F is real (up to its own constant) and F(b) - F(a) = int_a^b f on every segment between the points that does
    not contain a pole: the antiderivative has no jump on the real line."""
    pts = pts or [Fr(k, 2) for k in range(-12, 13)] + [Fr(-40), Fr(40)]
    pts = sorted(set(pts))
    vals = [_val(F, p) for p in pts]
    for k in range(len(pts) - 1):
        a, b = pts[k], pts[k + 1]
        if any(a <= pp <= b for pp in poles):
            continue
        d = vals[k + 1] - vals[k]
        n = complex(integrate_numeric(f, x, _E(a), _E(b), 18))
        assert abs(d - n) < tol * max(1, abs(n)), (a, b, d, n)


def test_pi_form_on_the_whole_line_x4_plus_1():
    # the gate: real and continuous on R (the pole x = 2 splits it in two), compact, Pi in Legendre's form
    f = 1 / ((x - 2) * w.sqrt(x ** 4 + 1))
    F = integrate(f, x)
    assert w.leaf_count(F) < 700 and "ellipticPi" in str(F) and "carlson" not in str(F)
    assert_continuous_on_the_line(f, F, poles=[2])
    assert all(abs(_val(F, p).imag) < 1e-15 for p in (Fr(-30), Fr(-1), Fr(1), Fr(5), Fr(60)))


def test_x_over_sqrt_cyclotomic_quartic_is_answered_compactly():
    f = x / w.sqrt(x ** 4 + x ** 3 + x ** 2 + x + 1)
    r = pseudoelliptic(f, x)
    assert r["elementary"] is False                       # infinite order: an elliptic integral remains
    F = integrate(f, x)
    assert w.leaf_count(F) < 300 and "ellipticPi" in str(F)
    assert_continuous_on_the_line(f, F)


def _random_third_kind(seed):
    R = random.Random(seed)
    while True:
        qs = []
        for _ in range(2):
            b = R.randint(-3, 3)
            c = R.randint(b * b // 4 + 1, 6)
            qs.append((b, c))
        if qs[0] == qs[1]:
            continue
        P = [1]
        for b, c in qs:
            P = [sum(P[i] * [c, b, 1][k - i] for i in range(len(P)) if 0 <= k - i < 3) for k in range(len(P) + 2)]
        pole = R.choice([-3, -2, -1, 1, 2, 3, 4])
        a, b0 = R.choice([0, 0, 1, 2, -1]), R.choice([1, 1, 2, 3, -1])
        s = sum(w.number(c) * x ** k for k, c in enumerate(P))
        return (a * x + b0) / ((x - pole) * w.sqrt(s)), pole


@pytest.mark.parametrize("seed", range(30))
def test_random_third_kind_quartics_without_real_roots_are_continuous(seed):
    f, pole = _random_third_kind(seed)
    F = integrate(f, x)
    assert_continuous_on_the_line(f, F, poles=[pole], pts=[Fr(k) for k in range(-9, 10, 2)] + [Fr(-50), Fr(50)], tol=1e-9)


def test_multiple_intervals_are_piecewise():
    # x^3 - 2 x^2 - 16 x + 32 = (x - 2)(x - 4)(x + 4): the domain is [-4, 2] and [4, oo); one formula holds on one
    # interval, the result is a piecewise function with the right antiderivative on each
    f = 1 / ((x - 1) * w.sqrt(x ** 3 - 2 * x ** 2 - 16 * x + 32))
    F = integrate(f, x)
    assert F.kind == "call" and F.name == "piecewise"
    for a, b in ((Fr(-7, 2), Fr(-2)), (Fr(-1, 2), Fr(1, 2)), (Fr(3, 2), Fr(7, 4)), (Fr(5), Fr(9)), (Fr(20), Fr(50))):
        d = _val(F, b) - _val(F, a)
        n = complex(integrate_numeric(f, x, _E(a), _E(b), 18))
        assert abs(d - n) < 1e-10 * max(1, abs(n))


# ---------------------------------------------------------------- genus >= 2: Hermite reduction

def _reduction_error(R, s):
    G, B, extras = H.reduce(R, s, x)
    rest = sum((b * x ** i for i, b in B.items()), w.number(0)) + sum((A / qq for qq, A in extras), w.number(0))
    return w.cancel(w.together(R - (w.diff(G, x) * s + G * w.diff(s, x) / 2) - rest)), G, B, extras


def test_genus_two_derivatives_are_integrated_exactly():
    s = x ** 5 + x + 1
    y = w.sqrt(s)
    for g in (y / (x ** 2 + 1), x * y, y / (x - 2) ** 2, (3 * x + 1) * y / (x ** 2 + x + 1)):
        f = w.diff(g, x)
        F = integrate(f, x)
        assert "integral" not in str(F)
        assert is_zero(w.diff(F, x) - f)


def test_genus_two_hermite_reduction_leaves_only_basis_integrals():
    s = x ** 6 + x + 1
    f = x ** 9 / w.sqrt(s)
    F = integrate(f, x)
    # x^4 sqrt(s)/7 plus multiples of the second-kind classes x^3/y and x^4/y, as unevaluated integrals
    nodes = [n for n in [F] + list(F.args) if "integral" in str(n)]
    assert nodes and "integral" in str(F)
    err, G, B, extras = _reduction_error(x ** 9, s)
    assert err == 0 and set(B) == {3, 4} and not extras
    v1, r1 = H.numeric_value(F, x, q(3, 2), 20)
    v0, r0 = H.numeric_value(F, x, q(1, 2), 20)
    assert abs((v1 - v0) - complex(integrate_numeric(f, x, q(1, 2), q(3, 2), 20))) < 1e-12 + r1 + r0


def test_genus_two_third_kind_and_logarithmic_part():
    s = (x ** 2 + 1) * (x ** 4 + x ** 2 + 2)                 # Pell-Abel: (x^4 + x^2 + 1)^2 - x^2 s = 1
    f = (8 * x ** 2 + 4) / w.sqrt(s)
    F = integrate(f, x)
    assert F.kind == "call" and F.name == "log" or "log" in str(F)
    assert "integral" not in str(F)
    assert is_zero(w.diff(F, x) - f)
    err, G, B, extras = _reduction_error(1 / (x ** 3 + 1), x ** 5 + x + 1)
    assert err == 0 and extras


# ---------------------------------------------------------------- one real root: Pi on the whole domain

def _domain_check(f, F, intervals, tol=1e-9):
    """F(b) - F(a) = int_a^b f on points of each domain interval (lo, hi) (None: unbounded), F real."""
    for lo, hi in intervals:
        if lo is None:
            pts = [hi - Fr(30), hi - Fr(6), hi - Fr(2), hi - Fr(1, 2), hi - Fr(1, 20)]
        elif hi is None:
            pts = [lo + Fr(1, 20), lo + Fr(1, 2), lo + Fr(2), lo + Fr(6), lo + Fr(30)]
        else:
            pts = [lo + (hi - lo) * Fr(k, 10) for k in (1, 3, 5, 7, 9)]
        vals = [_val(F, p) for p in pts]
        assert all(abs(v.imag) < 1e-9 * max(1, abs(v)) for v in vals), (lo, hi, vals)
        for k in range(len(pts) - 1):
            n = complex(integrate_numeric(f, x, _E(pts[k]), _E(pts[k + 1]), 18))
            assert abs(vals[k + 1] - vals[k] - n) < tol * max(1, abs(n)), (lo, hi, pts[k], vals[k + 1] - vals[k], n)


def test_cubic_with_one_real_root_and_a_pole():
    # x^3 + x + 1 has one (irrational) real root, domain [r, oo); poles in and outside the domain
    for pole in (1, -1, 5):
        f = 1 / ((x - pole) * w.sqrt(x ** 3 + x + 1))
        F = integrate(f, x)
        assert "carlson" not in str(F) and "piecewise" not in str(F).split("(")[0]
        r = -0.6823278038280193
        iv = [(Fr(-67, 100), Fr(pole)) , (Fr(pole), None)] if pole > r else [(Fr(-67, 100), None)]
        _domain_check(f, F, [(lo, hi) for lo, hi in iv if lo != Fr(pole) or hi is not None])


def test_cubic_one_real_root_first_kind_irrational_root():
    f = -1 / w.sqrt(x ** 3 + 2 * x ** 2 + 3 * x - 3)
    F = integrate(f, x)
    _domain_check(f, F, [(Fr(3, 4), None)])


def test_quartic_with_two_real_roots_third_kind():
    # x^4 - 6x^3 - 5x^2 - x - 4: roots -1.0696, 6.7729, a complex pair; the pole x = 1 is outside the domain
    # (the radicand is negative there: a conjugate pair of Pi parameters), domain (-oo, -1.0696] u [6.7729, oo)
    f = 2 / ((x - 1) * w.sqrt(x ** 4 - 6 * x ** 3 - 5 * x ** 2 - x - 4))
    F = integrate(f, x)
    assert "carlson" not in str(F)
    _domain_check(f, F, [(None, Fr(-107, 100)), (Fr(678, 100), None)])


def test_quartic_with_a_rational_root_by_u_equals_one_over_x_minus_r():
    # lc < 0 with two real roots: (x + 2)(x - 2)(-x^2 - x - 5)... via u = 1/(x - r), the cubic route
    f = 1 / ((x - 5) * w.sqrt(-x ** 4 - x ** 3 - x ** 2 + 4 * x + 20))
    F = integrate(f, x)
    assert "carlson" not in str(F)
    _domain_check(f, F, [(Fr(-19, 10), Fr(19, 10))])


# ---------------------------------------------------------------- compactness: R_J -> Pi where the fourth argument keeps its sign

def test_third_power_of_a_pole_in_sin_gives_pi_not_carlson_rj():
    # G&R 2.586.3: 1/((a + sin x)^3 sqrt(1 - k^2 sin^2 x)); the fourth argument of R_J, (1 - k^2 sin^2 x - a^2 k^2 cos^2 x)/(1 - a^2 k^2),
    # is positive on the whole interval (a root of the quadratic in sin x lies outside [-1, 1])
    a = w.symbol("a")
    f = 1 / ((a + w.sin(x)) ** 3 * w.sqrt(1 - k ** 2 * w.sin(x) ** 2))
    sample = {x: q(7, 10), k: q(1, 2), a: q(4, 5)}
    F = integrate_trig(f, x, sample, (q(1, 10), q(4, 5)))
    assert "carlsonRJ" not in str(F) and "ellipticPi" in str(F) and w.leaf_count(F) < 800    # G&R's form: 580 leaves (was 16x)
    par = {k: q(1, 2), a: q(4, 5)}
    check(F, f, q(1, 10), q(4, 5), par)
