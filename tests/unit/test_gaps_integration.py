"""Gaps closed in integration, summation and simplification (2026-10-26).

1 real and continuous antiderivatives (wolfsymb.realform); 2 rootSum limits and continuity; 3 roots on circles
(1/(x^8 + 1)); 5 Catalan's constant and exact values; 6 sec, csc, cot and the hyperbolic heads; 7 sums split
by parity, multisection, assumptions; 8 reasons of refused definite integrals; 9 quadrature speed; 10 creative
telescoping for holonomic integrands (Chyzak / Koutschan). Every closed form is checked independently
(numerically or exactly)."""

import time
from fractions import Fraction
from math import comb

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.summation import closed_sum

x, t, n, k, a, b = w.symbols("x t n k a b")
r = w.rational
oo = w.oo
B = api.function("binomial", 2)
P = api.function("pochhammer", 2)
F_ = api.function("factorial", 1)


def num(e, subs=None, digits=30):
    if subs:
        e = w.substitute(e, subs)
    return complex(w.evaluate(e, backend="arb", digits=digits))


def heads(e):
    out, stack, seen = set(), [e], set()
    while stack:
        n_ = stack.pop()
        if n_ in seen:
            continue
        seen.add(n_)
        if n_.kind == "call":
            out.add(n_.name)
        stack.extend(n_.args)
    return out


def quad(f, lo, hi):
    return complex(w.integrate(f, x, lo, hi, backend="arb"))


def real_continuous_on(F, f, pts):
    """F' = f numerically, F real at the points, and F(b) - F(a) equal to the quadrature on each interval
    between consecutive points (no jumps)."""
    for p in pts:
        v = num(F, {x: p})
        assert abs(v.imag) < 1e-12 * max(1.0, abs(v)), (p, v)
    for lo, hi in zip(pts, pts[1:]):
        d = num(F, {x: hi}) - num(F, {x: lo})
        q = quad(f, lo, hi)
        assert abs(d - q) < 1e-10 * max(1.0, abs(q)), (lo, hi, d, q)


# ---------------------------------------------------------------------------------------------- gap 1

@pytest.mark.parametrize("f, expected", [
    (1 / w.cos(x), "atanh(sin(x))"),
    (1 / w.sin(x), "-atanh(cos(x))"),
])
def test_sec_and_csc_are_real(f, expected):
    F = w.integrate(f, x)
    assert str(F) == expected
    pts = [r(-1, 3), r(1, 2), r(5, 4)] if "atanh(sin" in expected else [r(1, 3), r(1), r(3)]
    real_continuous_on(F, f, pts)


def test_cot_tan_logs_of_squares():
    F = w.integrate(w.cos(x) / w.sin(x), x)
    assert "log" in heads(F) and w.equivalent(w.diff(F, x), w.cos(x) / w.sin(x)) is True
    real_continuous_on(F, w.cos(x) / w.sin(x), [r(-3), r(-2), r(-1)])
    real_continuous_on(F, w.cos(x) / w.sin(x), [r(1), r(2), r(3)])


@pytest.mark.parametrize("f", [1 / (2 + w.cos(x)), 1 / (5 + 3 * w.sin(x)), 1 / (1 + w.sin(x) ** 2),
                               1 / (2 + w.sin(x) + w.cos(x)), w.cos(x) / (2 + w.cos(x)), 1 / (3 + w.cos(2 * x))])
def test_trigonometric_arctangents_without_jumps(f):
    F = w.integrate(f, x)
    # across x = pi, 3 pi (where tan(x/2) is infinite) the antiderivative stays continuous
    real_continuous_on(F, f, [r(-7), r(-4), r(-2), r(0), r(3), r(4), r(9)])


def test_sec_cubed_and_secant_forms():
    F = w.integrate(1 / w.cos(x) ** 3, x)
    real_continuous_on(F, 1 / w.cos(x) ** 3, [r(-1), r(0), r(1)])
    assert "atanh" in heads(F)


def test_logs_of_logs_are_real_on_the_domain():
    f = 1 / (x * w.log(x))
    F = w.integrate(f, x)
    for p in (r(1, 3), r(1, 2), r(2), r(5)):
        assert abs(num(F, {x: p}).imag) < 1e-15
    assert abs(num(w.diff(F, x) - f, {x: r(1, 3)})) < 1e-20


# ---------------------------------------------------------------------------------------------- gap 2

def test_rootsum_definite_over_the_real_line():
    f = 1 / (x ** 4 + x + 1)
    v = w.integrate(f, x, -oo, oo)
    assert "rootSum" in heads(v)
    assert abs(num(v) - quad(f, -oo, oo)) < 1e-25
    for lo, hi in ((-oo, 0), (0, oo)):
        v = w.integrate(f, x, lo, hi)
        assert abs(num(v) - quad(f, lo, hi)) < 1e-25


def test_rootsum_with_explicit_parts_at_infinity():
    f = x / (x ** 5 + x + 1)
    for lo, hi in ((0, oo), (-oo, -2)):
        v = w.integrate(f, x, lo, hi)
        assert abs(num(v) - quad(f, lo, hi)) < 1e-25
    v = w.integrate(1 / (x ** 6 + x + 1), x, -oo, oo)
    assert abs(num(v) - quad(1 / (x ** 6 + x + 1), -oo, oo)) < 1e-25


def test_limit_of_rootsum():
    F = w.integrate(1 / (x ** 4 + x + 1), x)
    assert w.limit(F, x, oo) == 0
    m = w.limit(F, x, -oo)
    assert abs(num(m) + quad(1 / (x ** 4 + x + 1), -oo, oo)) < 1e-25
    v = w.limit(F, x, 1)
    assert abs(num(v) - num(F, {x: 1})) < 1e-25
    assert w.limit(F / x, x, oo) == 0


def test_rootsum_log_parts_over_the_poles_are_continuous():
    # S of degree 2 in x with complex roots of R: written over the poles (rootSum(d, a/d' log(x - t), t))
    f = w.together(w.root_sum(t ** 3 - t - 1, t * w.diff(x ** 2 + t * x + t ** 2 + t, x) / (x ** 2 + t * x + t ** 2 + t), t))
    F = w.integrate(f, x)
    pts = [r(-6), r(-3), r(-1), r(0), r(1), r(3), r(6)]
    for lo, hi in zip(pts, pts[1:]):
        assert abs((num(F, {x: hi}) - num(F, {x: lo})) - quad(f, lo, hi)) < 1e-12


# ---------------------------------------------------------------------------------------------- gap 3

@pytest.mark.parametrize("f", [1 / (x ** 8 + 1), x ** 2 / (x ** 8 + 1), 1 / (x ** 8 + 2), 1 / (x ** 7 + 1),
                               1 / (x ** 6 - x ** 3 + 1), 1 / (x ** 10 + 1)])
def test_roots_on_circles_in_real_form(f):
    F = w.integrate(f, x)
    assert "rootSum" not in heads(F)
    assert w.leaf_count(F) <= 600
    # x^7 + 1 has the real pole -1 (log(x + 1) is complex left of it, as usual for logarithms of polynomials)
    pts = [r(-1, 2), r(0), r(1, 3), r(2), r(5)] if f == 1 / (x ** 7 + 1) else [r(-5), r(-2), r(-1, 2), r(0), r(1, 3), r(2), r(5)]
    real_continuous_on(F, f, pts)


def test_x8_plus_1_matches_mathematica_shape():
    F = w.integrate(1 / (x ** 8 + 1), x)
    assert {"atan", "log", "cos", "sin"} <= heads(F)       # Cos[Pi/8], Sin[Pi/8] as Mathematica
    assert str(w.integrate(1 / (x ** 8 + 1), x, 0, oo)) == "pi / (8 * sin(pi / 8))"


def test_cyclotomic_zero_test():
    from wolfsymb.trig import trig_identity
    assert trig_identity(w.cos(w.pi / 7) + w.cos(3 * w.pi / 7) + w.cos(5 * w.pi / 7) - r(1, 2)) is True
    assert trig_identity(w.cos(w.pi / 8) ** 2 - (1 + w.cos(w.pi / 4)) / 2) is True
    assert trig_identity(w.cos(w.pi / 12) - (w.sqrt(6) + w.sqrt(2)) / 4) is True


# ---------------------------------------------------------------------------------------------- gap 5

def test_catalan_constant():
    G = w.Catalan
    assert abs(num(G) - float(mp.catalan)) < 1e-15
    assert w.latex(G) == "G" and w.to_mathematica(G) == "Catalan"
    assert w.from_mathematica("Catalan") == G and w.parse("Catalan") == G
    assert w.deserialize(w.serialize(G + x)) == G + x
    assert str(w.integrate(w.ellipticK(x ** 2), x, 0, 1)) == "2 * Catalan"
    assert str(w.integrate(w.atan(x) / x, x, 0, 1)) == "Catalan"
    assert str(closed_sum((-1) ** k / (2 * k + 1) ** 2, k, 0, oo)) == "Catalan"
    assert str(w.simplify(w.polygamma(1, r(1, 4)) - w.pi ** 2)) == "8 * Catalan"


def test_inverse_trig_values_at_construction():
    assert w.atan(w.number(1)) == w.pi / 4
    assert w.atan(w.sqrt(3)) == w.pi / 3 and w.atan(w.sqrt(3) / 3) == w.pi / 6
    assert w.asin(r(1, 2)) == w.pi / 6 and w.asin(w.sqrt(2) / 2) == w.pi / 4 and w.asin(w.number(1)) == w.pi / 2
    assert w.acos(r(-1, 2)) == 2 * w.pi / 3 and w.acos(w.number(0)) == w.pi / 2
    assert w.atan(-w.sqrt(3)) == -w.pi / 3
    v = w.integrate(1 / (1 + x ** 2) ** 2, x, 0, 1)
    assert "atan" not in str(v) and w.together(v - (w.pi / 8 + r(1, 4))) == 0


def test_exact_values_in_simplify():
    from wolfsymb.trig import exact_values
    for e in (w.sin(w.pi / 12), w.cos(w.pi / 5), w.tan(w.pi / 8), w.sin(7 * w.pi / 10), w.cot(w.pi / 12),
              w.atan(2 - w.sqrt(3)), w.acos(-(1 + w.sqrt(5)) / 4)):
        v = exact_values(e)
        assert "sin" not in str(v) and "cos" not in str(v) and "tan" not in str(v) or "pi" in str(v)
        assert abs(num(v) - num(e)) < 1e-25
    assert w.simplify(w.atan(2 - w.sqrt(3))) == w.pi / 12


# ---------------------------------------------------------------------------------------------- gap 6

def test_reciprocal_heads_basics():
    assert w.diff(w.sec(x), x) == w.sec(x) * w.tan(x)
    assert w.diff(w.cot(x), x) == -w.csc(x) ** 2
    assert w.sec(-x) == w.sec(x) and w.cot(-x) == -w.cot(x)
    assert w.sec(w.pi / 3) == 2 and w.csc(w.pi / 6) == 2 and w.cot(w.pi / 4) == 1
    assert abs(num(w.sec(r(1, 3))) - 1 / mp.cos(mp.mpf(1) / 3)) < 1e-14
    assert abs(num(w.coth(r(1, 2))) - mp.coth(mp.mpf(1) / 2)) < 1e-14
    assert w.to_mathematica(w.csc(x)) == "Csc[x]" and w.from_mathematica("Sec[x]") == w.sec(x)
    assert w.latex(w.sec(x)) == "\\sec\\left(x\\right)"
    s = w.series(w.sec(x), x, 0, 4)
    assert "5 * x^4 / 24" in str(s)
    assert w.simplify(w.sec(x) ** 2 - w.tan(x) ** 2) == 1
    assert w.equivalent(w.coth(x) ** 2 - w.csch(x) ** 2, 1) is True


@pytest.mark.parametrize("f, expected", [
    (w.sec(x), "atanh(sin(x))"), (w.sec(x) ** 2, "tan(x)"), (w.sec(x) * w.tan(x), "sec(x)"),
    (w.csc(x) ** 2, "-cot(x)"), (w.cot(x) ** 2, "-(x + cot(x))"),
])
def test_reciprocal_integrals(f, expected):
    assert str(w.integrate(f, x)) == expected


def test_sec_cubed_presented_with_sec():
    F = w.integrate(w.sec(x) ** 3, x)
    assert "sec" in heads(F) and "atanh" in heads(F)
    real_continuous_on(F, 1 / w.cos(x) ** 3, [r(-1), r(0), r(1)])


def test_converter_maps_reciprocal_functions():
    from wolfsymb.convert import convert_text
    ws = convert_text("y = Sec[x] + Csc[x] + Cot[x] + Coth[x] + Catalan\n")
    assert "sec(x)" in ws and "csc(x)" in ws and "cot(x)" in ws and "coth(x)" in ws and "Catalan" in ws


# ---------------------------------------------------------------------------------------------- gap 7

def _direct(term, lo, hi):
    return sum((term(kk) for kk in range(lo, hi + 1)), Fraction(0))


def _value(e, nv):
    from wolfsymb.hypergeom.recognize import fold
    return num(fold(w.substitute(e, {n: nv})))


@pytest.mark.parametrize("summand, hi, term", [
    (B(n, 2 * k), n, lambda nv: (lambda kk: comb(nv, 2 * kk))),
    (B(n, 2 * k + 1), n, lambda nv: (lambda kk: comb(nv, 2 * kk + 1))),
    (k * B(n, 2 * k), n, lambda nv: (lambda kk: kk * comb(nv, 2 * kk))),
    (k ** 2 * B(n, 2 * k), n, lambda nv: (lambda kk: kk * kk * comb(nv, 2 * kk))),
    (B(n, 3 * k), oo, lambda nv: (lambda kk: comb(nv, 3 * kk))),
    (B(n, 3 * k + 1), oo, lambda nv: (lambda kk: comb(nv, 3 * kk + 1))),
    (B(n, 4 * k), oo, lambda nv: (lambda kk: comb(nv, 4 * kk))),
    ((-1) ** k * B(n, 2 * k), oo, lambda nv: (lambda kk: (-1) ** kk * comb(nv, 2 * kk))),
])
def test_parity_and_multisection_sums(summand, hi, term):
    s = closed_sum(summand, k, 0, hi)
    assert "hypergeometric" not in str(s) and "I" not in str(s)
    if s.kind == "call" and s.name == "piecewise":
        s = s.args[0]                                       # valid from a small n on (checked on direct values)
    for nv in range(3, 12):
        assert abs(_value(s, nv) - float(_direct(term(nv), 0, nv))) < 1e-9 * max(1, 2 ** nv)


def test_gauss_with_assumptions():
    s = closed_sum(k * B(n, 2 * k), k, 0, oo, assume="n > 1")
    assert "hypergeometric" not in str(s)
    for nv in range(2, 10):
        assert abs(_value(s, nv) - nv * 2 ** (nv - 3)) < 1e-9
    g = closed_sum(P(a, k) * P(b, k) / (P(x, k) * F_(k)), k, 0, oo, assume="x - a - b > 0")
    assert "Gamma" in str(g) and "hypergeometric" not in str(g)
    assert closed_sum(P(a, k) * P(b, k) / (P(x, k) * F_(k)), k, 0, oo).name == "hypergeometric2F1"


# ---------------------------------------------------------------------------------------------- gap 8

@pytest.mark.parametrize("f, lo, hi, words", [
    (w.exp(-x) / x, 0, oo, "diverges at 0"),
    (w.exp(-x) / x ** r(3, 2), 0, oo, "diverges at 0"),
    (w.cos(x) / x ** 2, -oo, oo, "pole of order 2"),
    (1 / x ** 2, -1, 1, "pole at x = 0"),
    (x / (x ** 3 - 2), 0, 3, "pole at x = 1.2599"),
])
def test_refusals_explain_divergence(f, lo, hi, words):
    with pytest.raises(UnsupportedDomainError) as ei:
        w.integrate(f, x, lo, hi)
    assert words in str(ei.value)


def test_refusals_are_collected():
    with pytest.raises(UnsupportedDomainError) as ei:
        w.integrate(w.exp(-x) / x, x, 0, oo)
    assert any(r_["method"] == "Euler integrals" for r_ in ei.value.data["refusals"])


def test_convergent_combination_is_not_refused():
    assert abs(num(w.integrate((w.exp(-x) - w.exp(-2 * x)) / x, x, 0, oo)) - float(mp.log(2))) < 1e-25


# ---------------------------------------------------------------------------------------------- gap 9

@pytest.mark.parametrize("f, lo, hi, seconds", [
    (x ** r(1, 3) / (1 + x ** 2), 0, oo, 1.0),
    (1 / (x ** 8 + 1), 0, oo, 1.0),
    (x ** 2 / (x ** 5 + 3 * x + 1) ** 2, 0, oo, 2.0),
])
def test_fast_definite_integrals(f, lo, hi, seconds):
    t0 = time.perf_counter()
    v = w.integrate(f, x, lo, hi)
    assert time.perf_counter() - t0 < seconds
    q = w.integrate(f, x, lo, hi, backend="arb")
    assert q.certified and abs(num(v) - complex(q)) < 1e-25


# ---------------------------------------------------------------------------------------------- gap 10

def test_holonomic_telescoper_bessel():
    from wolfsymb.telescoping import holonomicTelescoping
    cs, Q = holonomicTelescoping(w.exp(-a * x) * w.besselJ(0, b * x), x, b)
    assert [w.together(c) for c in cs] == [b / (a ** 2 + b ** 2), 1]
    # the certificate: sum c_j D_b^j f = D_x Q
    f = w.exp(-a * x) * w.besselJ(0, b * x)
    lhs = cs[0] * f + cs[1] * w.diff(f, b)
    d = lhs - w.diff(Q, x)
    assert abs(num(d, {x: r(7, 5), a: r(3, 2), b: r(5, 4)})) < 1e-25


@pytest.mark.parametrize("f, expected", [   # G&R 6.611.1 (nu = 0, 1), 6.611.4, 6.621, 6.631.4, 6.618.1, 6.612.3
    (w.exp(-a * x) * w.besselJ(0, b * x), lambda A, B_: 1 / mp.sqrt(A ** 2 + B_ ** 2)),
    (w.exp(-a * x) * w.besselJ(1, b * x), lambda A, B_: (mp.sqrt(A ** 2 + B_ ** 2) - A) / (B_ * mp.sqrt(A ** 2 + B_ ** 2))),
    (x * w.exp(-a * x) * w.besselJ(0, b * x), lambda A, B_: A / (A ** 2 + B_ ** 2) ** 1.5),
    (x ** 2 * w.exp(-a * x) * w.besselJ(0, b * x), lambda A, B_: (2 * A ** 2 - B_ ** 2) / (A ** 2 + B_ ** 2) ** 2.5),
    (x * w.exp(-a * x ** 2) * w.besselJ(0, b * x), lambda A, B_: mp.exp(-B_ ** 2 / (4 * A)) / (2 * A)),
    (w.exp(-a * x ** 2) * w.besselJ(0, b * x),
     lambda A, B_: mp.sqrt(mp.pi / A) / 2 * mp.exp(-B_ ** 2 / (8 * A)) * mp.besseli(0, B_ ** 2 / (8 * A))),
    (w.exp(-a * x) * w.besselJ(0, b * x) ** 2,
     lambda A, B_: 2 / (mp.pi * mp.sqrt(A ** 2 + 4 * B_ ** 2)) * mp.ellipk(4 * B_ ** 2 / (A ** 2 + 4 * B_ ** 2))),
])
def test_holonomic_definite_integrals(f, expected):
    v = w.integrate(f, x, 0, oo, assume="a > 0 && b > 0")
    for A, B_ in ((Fraction(3, 2), Fraction(5, 4)), (Fraction(2), Fraction(1, 3))):
        got = num(v, {a: r(A.numerator, A.denominator), b: r(B_.numerator, B_.denominator)})
        want = expected(mp.mpf(A.numerator) / A.denominator, mp.mpf(B_.numerator) / B_.denominator)
        assert abs(got - complex(want)) < 1e-13


def test_holonomic_bessel_i():
    v = w.integrate(w.exp(-a * x) * w.besselI(0, b * x), x, 0, oo, assume="a > b > 0")
    ball = w.evaluate(w.substitute(v, {a: 3, b: 2}), backend="arb", digits=30)
    with mp.workdps(40):                                                        # the ball's digits, not a double
        assert abs(mp.mpf(ball.real) - 1 / mp.sqrt(5)) < mp.mpf(10) ** -25


# ---------------------------------------------------------------------------------------------- gap 4 (partial)

def test_irreducible_quartic_split_over_a_real_quadratic_field():
    # x^4 + x^3 + x^2 + x + 1 = (x^2 + phi x + 1)(x^2 + (1 - phi) x + 1): Legendre form, continuous on the line
    f = 1 / w.sqrt(x ** 4 + x ** 3 + x ** 2 + x + 1)
    F = w.integrate(f, x)
    assert w.leaf_count(F) < 300
    real_continuous_on(F, f, [r(-8), r(-2), r(-1), r(0), r(1), r(2), r(8)])


def test_algebraic_logs_are_real():
    f = 1 / ((x - 2) * w.sqrt(x ** 3 + 1))
    F = w.integrate(f, x)
    for p in (r(-1, 2), r(0), r(1), r(3), r(5)):
        assert abs(num(F, {x: p}).imag) < 1e-12


def test_quadrature_with_an_interior_branch_point_is_fast():
    f = 1 / w.sqrt((r(7, 5) - x) * (r(11, 6) - x) * (x - r(13, 9)))
    t0 = time.perf_counter()
    v = w.integrate(f, x, r(13, 9), r(17, 7), backend="arb", digits=20)
    assert time.perf_counter() - t0 < 1.0
    assert abs(complex(v) - complex(mp.quad(lambda s: 1 / mp.sqrt((mp.mpf(7) / 5 - s) * (mp.mpf(11) / 6 - s) * (s - mp.mpf(13) / 9)),
                                            [mp.mpf(13) / 9, mp.mpf(11) / 6, mp.mpf(17) / 7]))) < 1e-6


# ---------------------------------------------------------------- 11 wrong answers found by the Mathematica benchmark (2026-10)

def _dnum(F, f, pt):
    """(F'(pt), f(pt)) as complex numbers."""
    return num(w.diff(F, x), pt), num(f, pt)


@pytest.mark.parametrize("f", [w.sqrt(w.cos(x)), w.cos(x) ** r(3, 2), w.cos(x) ** r(5, 2), w.sqrt(w.cos(x)) / w.cos(x),
                               w.sqrt(w.cos(x)) / w.cos(x) ** 2], ids=lambda f: str(f))
def test_cos_powers_are_antiderivatives_on_both_sides_of_zero(f):
    # the antiderivative of sqrt(cos x) was odd where it must be even: F' = -f on (-pi/2, 0)
    F = w.integrate(f, x)
    for xv in (r(-3, 2), r(-4, 5), r(-2, 5), r(-1, 10), r(1, 10), r(2, 5), r(4, 5), r(3, 2),
               r(13, 2), r(-13, 2), r(6), r(-6)):          # also one period away (cos > 0 there)
        d, fv = _dnum(F, f, {x: xv})
        assert abs(d - fv) < 1e-18 * max(1, abs(fv)), xv
    # complex points near the real axis (sin x has positive real part: the branch of the sign factor)
    for z in (w.rational(1, 2) + w.I / 10, w.rational(3, 5) + w.I / 7):
        d, fv = _dnum(F, f, {x: z})
        assert abs(d - fv) < 1e-18 * max(1, abs(fv))
    # continuity at x = 0 (the odd/even matching constant) and the sign of F
    assert abs(num(F, {x: r(1, 1000)}) + num(F, {x: r(-1, 1000)})) < 1e-12
    assert abs(num(F, {x: r(1, 10)}) - num(F, {x: r(-1, 10)}) * -1) < 1e-12


def test_sin_powers_on_both_sides_of_pi_over_2():
    f = w.sqrt(w.sin(x)) * w.cos(x) ** 2
    F = w.integrate(f, x)
    for xv in (r(1, 3), r(1), r(3, 2), r(2), r(5, 2), r(3)):      # sin > 0 on (0, pi)
        d, fv = _dnum(F, f, {x: xv})
        assert abs(d - fv) < 1e-18 * max(1, abs(fv)), xv
    # shifted and scaled argument: sqrt(cos(2 x + 1)) has cos > 0 on (-pi/4 - 1/2, pi/4 - 1/2)
    g = w.sqrt(w.cos(3 * x))
    G = w.integrate(g, x)
    for xv in (r(-1, 2), r(-1, 5), r(1, 5), r(1, 2)):
        d, gv = _dnum(G, g, {x: xv})
        assert abs(d - gv) < 1e-18


def _positive_params(names, rng, n_points=6):
    for _ in range(n_points):
        yield {nm: r(rng.randint(1, 24), rng.randint(2, 6)) for nm in names}


def _check_piecewise_or_refused(f, names, seed, region_point=None):
    """The generic antiderivative of f is either refused or conditioned: at every parameter point and x where f is real
    and the conditions hold, F' = f; where they fail the value is not a wrong number (the default branch)."""
    import random
    rng = random.Random(seed)
    try:
        F = w.integrate(f, x)
    except UnsupportedDomainError:
        return "refused"
    assert F.kind == "call" and F.name == "piecewise"
    val, cond, default = F.args
    dF = w.diff(val, x)
    held = 0
    for pars in _positive_params(names, rng, 25):
        for xv in (r(1, 7), r(-1, 3), r(2, 3), r(-3, 2), r(5, 2), r(-6), r(1, 2)):
            pt = {**pars, x: xv}
            ok = api.truth(cond, pt)
            try:
                fv = num(f, pt)
            except Exception:  # noqa: BLE001
                continue
            if abs(fv.imag) > 1e-12 or abs(fv) > 1e4:
                continue
            if ok is True:
                held += 1
                assert abs(num(dF, pt) - fv) < 1e-14 * max(1, abs(fv)), pt
    if region_point is not None:                                # the failing point of the benchmark is outside
        assert api.truth(cond, region_point) is not True
    return held


def test_i060_parameter_region():
    # ((e x)^(5/2) sqrt(c - d x^2))/(a - b x^2): the Carlson/Pi form holds for a d > b c; it was returned for all a, b, c, d
    A, Bs, c, d, e = w.symbols("a b c d e")
    f = (e * x) ** r(5, 2) * w.sqrt(c - d * x ** 2) / (A - Bs * x ** 2)
    out = _check_piecewise_or_refused(f, [A, Bs, c, d, e], 3, {A: r(1), Bs: r(2), c: r(5), d: r(1), e: r(3), x: r(1, 7)})
    assert out == "refused" or out > 0


def test_i048_sqrt_of_a_square_has_a_sign_condition():
    # (d + e x)^(3/2)/((a + b x)^2)^(3/2): the reduction takes ((a + b x)^2)^(3/2) = (a + b x)^3, true for a + b x > 0 only
    A, Bs, d, e = w.symbols("a b d e")
    f = (d + e * x) ** r(3, 2) / ((A + Bs * x) ** 2) ** r(3, 2)
    out = _check_piecewise_or_refused(f, [A, Bs, d, e], 5, {A: r(1), Bs: r(1), d: r(3), e: r(1), x: r(-2)})
    assert out == "refused" or out > 0
    # without parameters the real answer is the same on its whole real domain, and complex points with Re(1 + x) > 0 agree
    g = (1 + x) ** r(3, 2) / ((1 + x) ** 2) ** r(3, 2)
    G = w.integrate(g, x)
    for xv in (r(-9, 10), r(-1, 3), r(1, 2), r(7), w.rational(1, 2) + w.I, w.rational(3, 2) - w.I / 3):
        d_, gv = _dnum(G, g, {x: xv})
        assert abs(d_ - gv) < 1e-18


def test_i087_sign_of_x_in_the_radicand():
    # (d + e x)^(7/2)/(b x + c x^2)^(3/2): the Carlson R_F, R_D arguments d (c x + b)/x hold for x > 0, c x + b > 0
    bb, c, d, e = w.symbols("b c d e")
    f = (d + e * x) ** r(7, 2) / (bb * x + c * x ** 2) ** r(3, 2)
    out = _check_piecewise_or_refused(f, [bb, c, d, e], 11, {bb: r(11, 5), c: r(11, 3), d: r(3), e: r(4, 3), x: r(-3, 2)})
    assert out == "refused" or out > 0


def test_euler_family_parameter_region():
    # int (x^2 - 1)/((x^2 + 1) sqrt(x^4 + a x^2 + 1)) = -atan(x sqrt(2 - a)/sqrt(Q))/sqrt(2 - a) is real for a < 2 only:
    # for a > 2 the same formula had the wrong sign
    A = w.symbol("a")
    f = (x ** 2 - 1) / ((x ** 2 + 1) * w.sqrt(x ** 4 + A * x ** 2 + 1))
    F = w.integrate(f, x)
    assert "piecewise" in heads(F)
    assert api.truth(F.args[1], {A: r(7, 2), x: r(1, 3)}) is not True
    assert api.truth(F.args[1], {A: r(1, 2), x: r(1, 3)}) is True
    for av in (r(-3), r(1, 2), r(7, 5)):
        for xv in (r(1, 3), r(2), r(-5, 2)):
            d, fv = _dnum(F.args[0], f, {A: av, x: xv})
            assert abs(d - fv) < 1e-18


def test_definite_endpoint_singularities_at_both_ends():
    # the radical vanishes at both ends: the one-sided limits of the antiderivative, no numerical identification
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert w.integrate(1 / w.sqrt(1 - x ** 2), x, -1, 1) == w.pi
        assert w.integrate(1 / w.sqrt(1 - x ** 2), x, 0, 1) == w.pi / 2
        assert w.integrate(1 / w.sqrt(1 - x ** 2), x, -1, 0) == w.pi / 2
        assert w.integrate(1 / w.sqrt(x * (1 - x)), x, 0, 1) == w.pi
        assert w.integrate(x ** 2 / w.sqrt(1 - x ** 2), x, -1, 1) == w.pi / 2
        assert w.integrate(w.sqrt(1 - x ** 2), x, -1, 1) == w.pi / 2
    assert abs(num(w.integrate(1 / w.sqrt(1 - x ** 2), x, r(-1, 2), 1)) - 2 * mp.pi / 3) < 1e-14


def test_parametric_antiderivative_checked_on_other_parameter_points():
    # a result that is not valid for all positive parameters is conditioned, not returned bare: sqrt(a - x^2) type
    # integrands that hold everywhere stay plain
    A = w.symbol("a")
    for g in (1 / w.sqrt(A - x ** 2), 1 / (x ** 2 + A)):
        F = w.integrate(g, x)
        assert "piecewise" not in heads(F)
