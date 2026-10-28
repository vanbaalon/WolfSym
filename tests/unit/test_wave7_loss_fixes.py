"""Wave 7 (W7-1): fixes found by tests/benchmarks/core_wave7.py. Every closed form is checked against mpmath."""
import mpmath as mp
import pytest

from wolfsymb.errors import UnsupportedDomainError

import wolfsymb as w
from wolfsymb import definite, summation

pa = w.parse
x, k, n, a = (w.symbols(s)[0] for s in "x k n a".split())


def num(e, sub=None, dps=20):
    v = w.evaluate(w.substitute(e, sub) if sub else e, backend="arb", digits=dps)
    return mp.mpc(str(v.real), str(v.imag))


@pytest.mark.parametrize("f,lo,ref", [
    ("1-1/k^2", 2, lambda: mp.mpf(1) / 2),
    ("1+1/k^2", 1, lambda: mp.sinh(mp.pi) / mp.pi),
    ("k^2/(k^2-1/4)", 1, lambda: mp.pi / 2),
    ("(k+1/2)*(k+3/2)/((k+1)*(k+1))", 1, lambda: 8 / (3 * mp.pi)),
    ("1+1/(k*(k+2))", 1, lambda: mp.mpf(2)),
])
def test_infinite_products(f, lo, ref):
    r = summation.closed_product(pa(f), k, w.number(lo), w.oo)
    assert abs(num(r) - ref()) < 1e-15
    ex = pa(f)
    with mp.workdps(25):
        direct = mp.nprod(lambda t: eval(f.replace("k", "t").replace("^", "**")), [lo, mp.inf])
    assert abs(num(r) - direct) < 1e-10


def test_infinite_product_divergent_is_refused():
    with pytest.raises(UnsupportedDomainError):
        summation.closed_product(pa("1+1/k"), k, w.number(1), w.oo)


@pytest.mark.parametrize("lo", [-2, 0, 1, 3])
def test_quadratic_denominator_sum(lo):
    r = summation.closed_sum(pa("1/(k^2+a^2)"), k, w.number(lo), w.oo)
    sub = {a: w.rational(3, 2)}
    with mp.workdps(25):
        ref = mp.nsum(lambda t: 1 / (t * t + mp.mpf(9) / 4), [lo, mp.inf])
    assert abs(num(r, sub) - ref) < 1e-12
    assert "coth" in str(r)


def test_polynomial_geometric_symbolic_ratio():
    r = summation.closed_sum(pa("k^2*x^k"), k, w.number(0), w.oo)
    assert abs(num(r, {x: w.rational(1, 3)}) - mp.mpf(1) / 3 * (1 + mp.mpf(1) / 3) / (1 - mp.mpf(1) / 3) ** 3) < 1e-15


@pytest.mark.parametrize("e,val", [
    ("(2^n+3^n)^(1/n)", "3"), ("(4^n+3^n+n^5)^(1/n)", "4"), ("(2^n+3^n+5^n)^(2/n)", "25"),
    ("factorial(n)^(1/n)/n", "exp(-1)"), ("Gamma(n+1/2)/(Gamma(n)*sqrt(n))", "1"),
    ("binomial(2*n,n)^(1/n)", "4"),
    ("n*(Gamma(n+1)/(sqrt(2*pi*n)*(n/exp(1))^n)-1)", "1/12"),
    ("Gamma(n+1)/(sqrt(2*pi*n)*(n/exp(1))^n)-1", "0"),
])
def test_sequence_limits(e, val):
    r = w.limit(pa(e), n, w.oo)
    assert w.equivalent(r, pa(val)) is True


def test_limit_does_not_treat_gamma_as_opaque():
    # was -1 (the multiseries dropped gamma); gamma(1/n)/n -> 1, was 0
    assert str(w.limit(pa("gamma(1/n)/n"), n, w.oo)) in ("Unknown", "1")


def test_limit_undecidable_stays_unknown():
    # the neglected Stirling terms decide this one: no guess
    assert str(w.limit(pa("n^3*(gamma(n+1)/(sqrt(2*pi*n)*(n/exp(1))^n)-1)"), n, w.oo)) in ("oo", "Unknown")


def test_series_gamma_laurent_and_regular():
    s = w.series(pa("Gamma(x)"), x, 0, 3)
    assert w.equivalent(s.coefficient(-1), w.number(1)) is True
    assert w.equivalent(s.coefficient(0), -w.EulerGamma) is True
    s1 = w.series(pa("Gamma(1+x)"), x, 0, 3)
    c2 = num(s1.coefficient(2))
    assert abs(c2 - (mp.euler ** 2 / 2 + mp.pi ** 2 / 12)) < 1e-15
    sm = w.series(pa("Gamma(x)"), x, -1, 1)
    assert w.equivalent(sm.coefficient(-1), w.number(-1)) is True
    # a numerical check of the truncated series
    t = w.series(pa("Gamma(x)*sin(x)"), x, 0, 5).normal()
    xv = w.rational(1, 100)
    assert abs(num(t, {x: xv}) - mp.gamma(mp.mpf(1) / 100) * mp.sin(mp.mpf(1) / 100)) < 1e-9


def test_gamma_is_euler_gamma_and_other_names_stay_opaque():
    """parse("gamma(...)") is the built-in Gamma (as in scripts); an undeclared other name is a user function:
    no Gamma series and no Stirling limit for it."""
    n = w.symbol("n")
    assert pa("gamma(x)") == pa("Gamma(x)") and pa("gamma(x)").head.is_builtin
    s = w.series(pa("gamma(x)"), x, 0, 2)
    assert str(s).startswith("1 / x - EulerGamma") and "'(0)" not in str(s)
    assert str(w.limit(pa("userFn(n+1)^(1/n)/n"), n, w.oo)) == "Unknown"
    assert str(w.limit(pa("gamma(n+1)^(1/n)/n"), n, w.oo)) == "exp(-1)"
    assert str(w.limit(pa("Gamma(n+1)^(1/n)/n"), n, w.oo)) == "exp(-1)"
    assert not pa("userFn(x)").head.is_builtin


def test_solve_radical_with_parameter():
    S = w.solve([pa("sqrt(x+a)-x+1")], [x])
    r = S.exact()
    assert len(r) == 2                                     # both roots of x^2 - 3x + 1 - a: each valid on part of a
    vals = sorted(num(s[x], {a: w.rational(3, 2)}).real for s in r)
    assert abs(vals[1] - (3 + mp.sqrt(11)) / 2) < 1e-15
    assert abs(vals[0] - (3 - mp.sqrt(11)) / 2) < 1e-15    # spurious at a = 3/2: carries a condition
    r1 = w.solve([pa("x-sqrt(a*x+1)")], [x]).exact()
    assert len(r1) == 1                                    # the other root is never valid at the samples


def test_fourier_tail_by_contour_rotation():
    assert w.equivalent(w.integrate(pa("sin(x)/x"), x, 0, w.oo), pa("pi/2")) is True
    assert w.equivalent(w.integrate(pa("x*sin(x)/(x^2+1)"), x, 0, w.oo), pa("pi*exp(-1)/2")) is True
    assert definite.verify(pa("pi/2"), pa("sin(x)/x"), x, w.number(0), w.oo)
    assert not definite.verify(pa("pi/2*(1+1/10^6)"), pa("sin(x)/x"), x, w.number(0), w.oo)


def test_rsolve_fibonacci_checks():
    nn = n
    sol = w.rsolve([pa("a(n+2)-a(n+1)-a(n)"), pa("a(0)"), pa("a(1)-1")], pa("a(n)"), nn)
    assert abs(num(sol, {nn: w.number(30)}) - 832040) < 1e-6
