"""Nested harmonic sums at complex argument (cpp/polylog/ssum, wolfsymb.harmonic_sums)."""
from fractions import Fraction

import mpmath as mp
import pytest

import wolfsymb as ws
from wolfsymb import citations, parse
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.harmonic_sums import ssum, ssum_continue, ssum_mellin, ssum_series, ssum_stuffle

WORDS = [(1,), (-1,), (2, 1), (1, 1), (-2, 1), (1, -2), (-1, -1), (3, -1, 1), (-1, 2, -1), (2, 1, 1, -1)]


def num(e, n=None, digits=30):
    if n is not None:
        e = ws.substitute(e, {parse("n"): parse(n)})
    v = ws.evaluate(e, backend="arb", digits=digits)
    return mp.mpc(str(v.real), str(v.imag))


def direct(a, n):
    if not a:
        return Fraction(1)
    return sum((Fraction((1 if a[0] > 0 else -1) ** i, i ** abs(a[0])) * direct(a[1:], i) for i in range(1, n + 1)), Fraction(0))


@pytest.mark.parametrize("a", WORDS)
def test_finite_sums(a):
    for n in (0, 1, 4, 5):
        assert str(ssum(n, *a)) == str(direct(a, n))


@pytest.mark.parametrize("parity", ["even", "odd"])
@pytest.mark.parametrize("a", WORDS)
def test_series_against_values(a, parity):
    with mp.workdps(30):
        for p in (-3, -2, -1, 0, 3):
            s = ssum_series(ssum("n", *a), "n", p, 4, parity=parity).truncate()
            x = f"{p} + 1/100000"
            assert abs(num(s, x) - num(ssum(parse(x), *a, parity=parity))) < mp.mpf(10) ** -18
        s = ssum_series(ssum("n", *a), "n", "oo", 8, parity=parity).truncate()
        assert abs(num(s, "200") - num(ssum(parse("200 + 10^-40"), *a, parity=parity))) < mp.mpf(10) ** -15


def test_constant_term_is_the_finite_sum():
    for a in WORDS:
        for n in (2, 3):
            s = ssum_series(ssum("n", *a), "n", n, 0, parity="odd" if n % 2 else "even").truncate()
            assert str(s) == str(direct(a, n))


def test_mellin_representation():
    P, M = ssum_mellin((-2, 1), "x")
    assert str(P) == "0"
    f = lambda x: num(ws.substitute(M, {parse("x"): parse(f"{int(x * 2**60)}/2^60")}), digits=16)
    n = mp.mpf("0.7")
    got = mp.quad(lambda x: (x ** n - 1) / (x + 1) * f(x), [0, 0.2, 1])
    assert abs(got - num(parse("sSumEven(7/10, -2, 1)"))) < 1e-8


def test_mixed_expression_and_parity_of_the_argument():
    e = "gamma(n)*sSum(n - 1, 2) + sSum(n, 1)^2*sSum(2*n + 1, -2)/n"
    s = ssum_series(e, "n", 0, 3).truncate()
    with mp.workdps(30):
        v = num(ssum_continue(e, "n"), "1/100000")
        assert abs(num(s, "1/100000") / v - 1) < 1e-20
    assert str(ssum_continue("sSum(2*n + 1, -1)", "n", "even")) == "sSumOdd(2 * n + 1, -1)"


def test_limit_products_and_errors():
    assert str(ws.limit(parse("sSum(n, 2, 1)"), parse("n"), ws.oo)) == "2 * zeta(3)"
    assert str(ssum_stuffle("sSum(n, 1)*sSum(n, -2)")) == str(parse("sSum(n,1,-2) + sSum(n,-2,1) - sSum(n,-3)"))
    with pytest.raises(UnsupportedDomainError):
        ws.series(parse("sSum(n, -2)"), parse("n"), 0, 2)
    with pytest.raises(UnsupportedDomainError):
        ws.evaluate(parse("sSum(-2, 2, 1)"), backend="arb", digits=20)
    with pytest.raises(UnsupportedDomainError):
        parse("sSum(n, 2, 0)")


def test_mathematica_names_and_citations():
    t = ws.to_mathematica(parse("sSum(n, 2, 1) + sSumEven(n, -2) + sSumOdd(n, -2)")) if hasattr(ws, "to_mathematica") else None
    if t is not None:
        assert "SSum[{2, 1}, n]" in t and "SSumEven[{-2}, n]" in t
    with citations.track() as c:
        ssum_series("sSum(n, -2, 1)", "n", -1, 1)
    assert {"Vermaseren1999", "KotikovVelizhanin2005"} <= set(c.keys)


def test_certified_only_when_proved():
    cert = lambda e: ws.evaluate(parse(e), backend="arb", digits=20).certified
    assert not cert("sSum(1/3, 2, 1)") and not cert("zSum(1/3, 2)")
    assert cert("sSum(-1, 1, 1)")  # -pi^2/6, from the exact Laurent expansion
