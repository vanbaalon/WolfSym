"""HG-11: sums of hypergeometric terms (wolfsymb/hypergeom/recognize.py through summation.closed_sum).

Each closed form is checked independently: finite sums exactly against direct summation for several values of
the bound (math.comb / Fraction arithmetic), infinite sums against mpmath's own functions or nsum."""

from fractions import Fraction
from math import comb, factorial

import mpmath as mp
import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.hypergeom import recognize as R
from wolfsymb.summation import closed_sum

r = w.rational
k, n, m, x, a, b, c = w.symbols("k n m x a b c")
F = api.function("factorial", 1)
B = api.function("binomial", 2)
P = api.function("pochhammer", 2)
oo = api.oo


def value(e, subs=None):
    """A complex value of e (factorial/binomial/pochhammer folded exactly first)."""
    e = R.fold(api.substitute(e, subs) if subs else e)
    return complex(w.evaluate(e, backend="arb", digits=30))


def close(u, v, tol=1e-13):
    return abs(u - v) <= tol * max(1.0, abs(v))


def mpq(e):
    q = Fraction(str(e))
    return mp.mpf(q.numerator) / q.denominator


def direct(term, lo, hi):
    """sum_{k=lo}^{hi} term(k) with exact Python arithmetic."""
    return sum((term(kk) for kk in range(lo, hi + 1)), Fraction(0))


# ---------------------------------------------------------------------------------------------- finite sums

def test_vandermonde_squares():
    s = closed_sum(B(n, k) ** 2, k, w.number(0), n)
    assert "hypergeometric" not in str(s)
    for nv in range(0, 9):
        assert close(value(s, {n: nv}), comb(2 * nv, nv))


def test_alternating_binomial_over_k_plus_one():
    s = closed_sum((-1) ** k * B(n, k) / (k + 1), k, w.number(0), n)
    assert api.together(s - 1 / (n + 1)) == 0


def test_dixon_terminating():
    # sum (-1)^k binomial(2n, k)^3 = (-1)^n (3n)!/(n!)^3 (Dixon's theorem; found by Zeilberger + product)
    s = closed_sum((-1) ** k * B(2 * n, k) ** 3, k, w.number(0), 2 * n)
    for nv in range(0, 7):
        want = (-1) ** nv * factorial(3 * nv) // factorial(nv) ** 3
        assert close(value(s, {n: nv}), want)
        assert direct(lambda kk: (-1) ** kk * comb(2 * nv, kk) ** 3, 0, 2 * nv) == want


def test_saalschuetz_symbolic():
    term = P(-n, k) * P(a, k) * P(b, k) / (F(k) * P(c, k) * P(1 + a + b - c - n, k))
    s = closed_sum(term, k, w.number(0), n)
    assert "hypergeometric" not in str(s)
    vals = {a: r(1, 3), b: r(2, 7), c: r(9, 5)}
    for nv in range(0, 5):
        t = api.substitute(term, {**vals, n: nv})
        want = sum(value(t, {k: kk}) for kk in range(0, nv + 1))
        assert close(value(s, {**vals, n: nv}), want)


def test_chu_vandermonde_two_binomials():
    s = closed_sum(B(n, k) * B(m, k), k, w.number(0), n)
    for nv in range(0, 5):
        for mv in range(0, 4):
            assert close(value(s, {n: nv, m: mv}), comb(nv + mv, nv))


def test_gosper_indefinite():
    s = closed_sum(k * F(k), k, w.number(0), n)
    assert str(s) == "factorial(n + 1) - 1"
    s = closed_sum(k * B(n, k), k, w.number(0), n)
    for nv in range(0, 6):
        assert close(value(s, {n: nv}), nv * 2 ** max(nv - 1, 0) if nv else 0)


def test_zeilberger_inhomogeneous():
    s = closed_sum(B(n, k) / (k + 1), k, w.number(0), n)        # (2^(n+1) - 1)/(n + 1)
    for nv in range(0, 7):
        assert close(value(s, {n: nv}), (2 ** (nv + 1) - 1) / (nv + 1))
    s = closed_sum(B(n + k, k) / api.number(2) ** k, k, w.number(0), n)    # 2^n (non-natural upper boundary)
    for nv in range(0, 7):
        assert close(value(s, {n: nv}), 2 ** nv)


def test_terminating_without_closed_form_is_a_head():
    s = closed_sum(B(n, k) ** 3, k, w.number(0), n)              # Franel numbers
    assert "hypergeometricPFQ" in str(s)
    for nv in range(0, 5):
        assert close(value(s, {n: nv}), sum(comb(nv, kk) ** 3 for kk in range(nv + 1)))


def test_partial_sum_of_exponential_series():
    s = closed_sum(x ** k / F(k), k, w.number(0), n)
    assert "hypergeometric1F1" in str(s)
    for nv in range(0, 4):
        want = sum(Fraction(2, 3) ** kk / factorial(kk) for kk in range(nv + 1))
        assert close(value(s, {n: nv, x: r(2, 3)}), float(want))


# ---------------------------------------------------------------------------------------------- infinite sums

def test_bessel_value():
    s = closed_sum(1 / (F(k) * F(k + 1)), k, w.number(0), oo)
    assert str(s) == "besselI(1, 2)"
    assert close(value(s), complex(mp.besseli(1, 2)))


def test_binomial_series_and_heads():
    assert api.together(closed_sum(P(a, k) * x ** k / F(k), k, w.number(0), oo) - (1 - x) ** (-a)) == 0
    s = closed_sum(P(a, k) * P(b, k) / (P(c, k) * F(k)) * x ** k, k, w.number(0), oo)
    assert s == w.hypergeometric2F1(a, b, c, x)
    s = closed_sum(api.number(2) ** k * P(a, k) / (F(k) * P(b, k)), k, w.number(0), oo)
    assert s == w.hypergeometric1F1(a, b, 2)


def test_elementary_values():
    assert str(closed_sum((-1) ** k / F(2 * k + 1), k, w.number(0), oo)) == "sin(1)"
    assert str(closed_sum(x ** (2 * k) / F(2 * k), k, w.number(0), oo)) == "cosh(x)"
    assert closed_sum(k / F(k + 1), k, w.number(1), oo) == 1                       # Gosper (telescoping)
    assert closed_sum(F(2 * k) / F(k) ** 2 / api.number(4) ** k * x ** k, k, w.number(0), oo) == 1 / api.sqrt(1 - x)
    s = closed_sum(B(2 * k, k) / (k + 1) / api.number(4) ** k, k, w.number(0), oo)  # Catalan numbers at 1/4
    assert s == 2


def test_gauss_and_kummer_values():
    t = P(r(1, 3), k) * P(r(1, 4), k) / (F(k) * P(r(5, 2), k))
    s = closed_sum(t, k, w.number(0), oo)
    assert "hypergeometric" not in str(s)
    assert close(value(s), complex(mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 4, mp.mpf(5) / 2, 1)))
    t = (-1) ** k * P(r(1, 3), k) * P(r(1, 5), k) / (F(k) * P(1 + r(1, 3) - r(1, 5), k))
    s = closed_sum(t, k, w.number(0), oo)
    assert "Gamma" in str(s)
    assert close(value(s), complex(mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 5, 1 + mp.mpf(1) / 3 - mp.mpf(1) / 5, -1)))


def test_divergent_and_unsplit():
    with pytest.raises(UnsupportedDomainError, match="diverges"):
        closed_sum(P(r(1, 2), k) ** 2 / F(k) ** 2, k, w.number(0), oo)             # 2F1(1/2, 1/2; 1; 1)
    with pytest.raises(UnsupportedDomainError, match="diverges"):
        closed_sum(F(k) * api.number(2) ** k, k, w.number(0), oo)
    with pytest.raises(UnsupportedDomainError, match="linear factors"):
        closed_sum(1 / (k ** 3 + 2), k, w.number(1), oo)                         # the rational route's message (k^2 + d is supported since wave 7)


# ---------------------------------------------------------------------------------------------- building blocks

def test_term_ratio_and_pfq_form():
    assert api.together(R.term_ratio(B(n, k) ** 2 * x ** k, k) - (n - k) ** 2 * x / (k + 1) ** 2) == 0
    t0, up, lo, X = R.as_pfq(B(n, k) ** 2, k, w.number(0))
    assert t0 == 1 and sorted(map(str, up)) == ["-n", "-n"] and lo == [w.number(1)] and X == 1
    with pytest.raises(R.NotHypergeometric):
        R.term_ratio(api.sin(k) / F(k), k)


def test_closed_pfq_dixon_and_dougall_numeric():
    A_, B_, C_ = r(1, 3), r(-1, 5), r(-1, 7)
    val, rule = R.closed_pfq([A_, B_, C_], [1 + A_ - B_, 1 + A_ - C_], w.number(1))
    assert rule == "dixon"
    mp.mp.dps = 30
    ref = mp.hyper([mp.mpf(1) / 3, -mp.mpf(1) / 5, -mp.mpf(1) / 7],
                   [1 + mp.mpf(1) / 3 + mp.mpf(1) / 5, 1 + mp.mpf(1) / 3 + mp.mpf(1) / 7], 1)
    assert close(value(val), complex(ref))
    a_, b_, c_, d_ = r(1, 2), r(1, 7), r(-1, 9), r(1, 11)
    up = [a_, 1 + a_ / 2, b_, c_, d_]
    lo = [a_ / 2, 1 + a_ - b_, 1 + a_ - c_, 1 + a_ - d_]
    val, rule = R.closed_pfq(up, lo, w.number(1))
    assert rule == "dougall5F4"
    ref = mp.hyper([mpq(u) for u in up], [mpq(v) for v in lo], 1)
    assert close(value(val), complex(ref))


def test_closed_pfq_dougall_7f6_terminating():
    a_, b_, c_, d_, mm = r(1, 3), r(2, 7), r(1, 5), r(3, 11), 3
    e_ = 1 + 2 * a_ - b_ - c_ - d_ + mm               # 1 + 2a = b + c + d + e - m
    up = [a_, 1 + a_ / 2, b_, c_, d_, e_, w.number(-mm)]
    lo = [a_ / 2, 1 + a_ - b_, 1 + a_ - c_, 1 + a_ - d_, 1 + a_ - e_, 1 + a_ + mm]
    val, rule = R.closed_pfq(up, lo, w.number(1))
    assert rule == "dougall7F6"
    # direct terminating sum
    tot, t = Fraction(0), Fraction(1)
    fr = lambda e: Fraction(str(e))
    for j in range(mm + 1):
        tot += t
        num, den = Fraction(1), Fraction(j + 1)
        for u in up:
            num *= fr(u) + j
        for v in lo:
            den *= fr(v) + j
        t = t * num / den
    assert R.T(val - api.rational(tot.numerator, tot.denominator)) == 0


def test_gosper_and_hyper():
    Rk = R.gosper(k * F(k), k)
    assert Rk is not None and api.together(api.substitute(Rk, {k: k + 1}) * (k + 1) ** 2 / k - Rk - 1) == 0
    assert R.gosper(1 / F(k), k) is None
    # y(n + 2) - (n + 4) y(n + 1) + 2 (n + 1) y(n) = 0 has the solution n! (ratio n + 1)
    rhos = R.hyper_solutions([2 * (n + 1), -(n + 4), w.number(1)], n)
    assert any(api.together(rr - (n + 1)) == 0 for rr in rhos)


def test_script_sums():
    from wolfsymb.script import run_text
    import io
    out = io.StringIO()
    run_text("sum[k : 0 .. n](binomial(n, k)^2)\nsum[k : 0 .. inf](1/(factorial(k) factorial(k + 1)))\n"
             "sum[k : 0 .. 2 n]((-1)^k binomial(2 n, k)^3)", out=out)
    txt = out.getvalue()
    assert "factorial(2 * n) / factorial(n)^2" in txt
    assert "besselI(1, 2)" in txt
    assert "(-1)^n * factorial(3 * n) / factorial(n)^3" in txt
