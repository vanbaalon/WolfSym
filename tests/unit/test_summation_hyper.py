"""Summation by creative telescoping with Hyper (A = B, chapters 5-8): Zeilberger recurrences up to order 3, Petkovsek's
Hyper for homogeneous recurrences of order <= 3 and inhomogeneous ones (particular solutions with rational
multipliers, Abramov's universal denominator), m-fold hypergeometric solutions (m = 2) and sums of similar terms.
Every closed form is compared with the exact sum at n = 1..8 (all these sums are integers or are checked to 30 digits)."""

import time
from fractions import Fraction
from math import comb

import pytest

import wolfsymb as w
from wolfsymb import api
from wolfsymb.hypergeom import recognize as R
from wolfsymb.summation import closed_sum

k, n, m = w.symbols("k n m")
B = api.function("binomial", 2)
N = w.number


def cb(a, b):
    return comb(a, b) if 0 <= b <= a else 0


def value(e, nv):
    return complex(w.evaluate(R.fold(api.substitute(e, {n: nv})), backend="arb", digits=40))


# name, summand, lower, upper (functions of n), exact term function (n, k), k range
IDENTITIES = [
    ("A=B 5.1 sum C(n,k)^2", B(n, k) ** 2, N(0), n, lambda nv, kv: cb(nv, kv) ** 2, lambda nv: range(0, nv + 1)),
    ("sum C(n,k) 2^k", B(n, k) * 2 ** k, N(0), n, lambda nv, kv: cb(nv, kv) * 2 ** kv, lambda nv: range(0, nv + 1)),
    ("sum k^2 C(n,k)", k ** 2 * B(n, k), N(0), n, lambda nv, kv: kv * kv * cb(nv, kv), lambda nv: range(0, nv + 1)),
    ("sum C(2k,k) C(2n-2k,n-k) = 4^n", B(2 * k, k) * B(2 * n - 2 * k, n - k), N(0), n,
     lambda nv, kv: cb(2 * kv, kv) * cb(2 * nv - 2 * kv, nv - kv), lambda nv: range(0, nv + 1)),
    ("A=B 6.1 sum_{k<=n} C(n+k,k)/2^k = 2^n", B(n + k, k) / 2 ** k, N(0), n,
     lambda nv, kv: Fraction(cb(nv + kv, kv), 2 ** kv), lambda nv: range(0, nv + 1)),
    ("sum_{k<=n} C(2n,k) (inhomogeneous)", B(2 * n, k), N(0), n, lambda nv, kv: cb(2 * nv, kv), lambda nv: range(0, nv + 1)),
    ("sum_{k<=n} k C(2n,k)", k * B(2 * n, k), N(0), n, lambda nv, kv: kv * cb(2 * nv, kv), lambda nv: range(0, nv + 1)),
    ("sum_{k<=n} C(2n+1,k) = 4^n", B(2 * n + 1, k), N(0), n, lambda nv, kv: cb(2 * nv + 1, kv), lambda nv: range(0, nv + 1)),
    ("Fibonacci: sum C(n-k,k) (Hyper, order 2)", B(n - k, k), N(0), n,
     lambda nv, kv: cb(nv - kv, kv), lambda nv: range(0, nv + 1)),
    ("Jacobsthal: sum C(n+k,2k) 2^k (Hyper, order 2)", B(n + k, 2 * k) * 2 ** k, N(0), n,
     lambda nv, kv: cb(nv + kv, 2 * kv) * 2 ** kv, lambda nv: range(0, nv + 1)),
    ("sum (-1)^k C(n,k)^2 (2-fold)", (-1) ** k * B(n, k) ** 2, N(0), n,
     lambda nv, kv: (-1) ** kv * cb(nv, kv) ** 2, lambda nv: range(0, nv + 1)),
    ("sum C(n,k) C(n,k+1) = C(2n,n+1)", B(n, k) * B(n, k + 1), N(0), n,
     lambda nv, kv: cb(nv, kv) * cb(nv, kv + 1), lambda nv: range(0, nv + 1)),
    ("sum C(n,k) C(2k,k) (-1/4)^k", B(n, k) * B(2 * k, k) * w.rational(-1, 4) ** k, N(0), n,
     lambda nv, kv: Fraction(cb(nv, kv) * cb(2 * kv, kv) * (-1) ** kv, 4 ** kv), lambda nv: range(0, nv + 1)),
    ("sum (-1)^k C(n,k) C(n+k,k) = (-1)^n", (-1) ** k * B(n, k) * B(n + k, k), N(0), n,
     lambda nv, kv: (-1) ** kv * cb(nv, kv) * cb(nv + kv, kv), lambda nv: range(0, nv + 1)),
    ("sum C(n,k) C(2n,n-k) = C(3n,n)", B(n, k) * B(2 * n, n - k), N(0), n,
     lambda nv, kv: cb(nv, kv) * cb(2 * nv, nv - kv), lambda nv: range(0, nv + 1)),
    ("sum (-1)^k C(2n,k)^2 = (-1)^n C(2n,n)", (-1) ** k * B(2 * n, k) ** 2, N(0), 2 * n,
     lambda nv, kv: (-1) ** kv * cb(2 * nv, kv) ** 2, lambda nv: range(0, 2 * nv + 1)),
    ("Dixon: sum (-1)^k C(2n,n+k)^3 (k = -n..n)", (-1) ** k * B(2 * n, n + k) ** 3, -n, n,
     lambda nv, kv: (-1) ** kv * cb(2 * nv, nv + kv) ** 3, lambda nv: range(-nv, nv + 1)),
    ("sum (-1)^k C(n,k) C(2n-2k,n) = 2^n", (-1) ** k * B(n, k) * B(2 * n - 2 * k, n), N(0), n,
     lambda nv, kv: (-1) ** kv * cb(nv, kv) * cb(2 * nv - 2 * kv, nv), lambda nv: range(0, nv + 1)),
    ("sum C(n,k)/C(2n,k) = (2n+1)/(n+1)", B(n, k) / B(2 * n, k), N(0), n,
     lambda nv, kv: Fraction(cb(nv, kv), cb(2 * nv, kv)), lambda nv: range(0, nv + 1)),
    ("sum k^2 C(n,k)^2", k ** 2 * B(n, k) ** 2, N(0), n,
     lambda nv, kv: kv * kv * cb(nv, kv) ** 2, lambda nv: range(0, nv + 1)),
]


@pytest.mark.parametrize("name,term,lo,hi,py,rng", IDENTITIES, ids=[i[0][:48] for i in IDENTITIES])
def test_identity(name, term, lo, hi, py, rng):
    t0 = time.perf_counter()
    s = closed_sum(term, k, lo, hi)
    assert time.perf_counter() - t0 < 2.0
    assert "sum(" not in str(s) and "hypergeometricPFQ" not in str(s), s
    for nv in range(1, 9):
        exact = sum((Fraction(py(nv, kv)) for kv in rng(nv)), Fraction(0))
        got = value(s, nv)
        assert abs(got - float(exact)) <= 1e-25 * max(1.0, abs(float(exact))), (nv, got, exact)


def test_zeilberger_order_three_for_fifth_powers():
    z = R.zeilberger(B(n, k) ** 5, n, k, max_order=3)
    assert z is not None and len(z[0]) == 4                        # order 3
    coeffs = z[0]
    for nv in range(2, 8):
        vals = [sum(comb(nv + j, kv) ** 5 for kv in range(nv + j + 1)) for j in range(4)]
        cs = [R.fold(api.substitute(c, {n: nv})) for c in coeffs]
        tot = sum(Fraction(str(c)) * v for c, v in zip(cs, vals))
        assert tot == 0                                             # S(n) is annihilated: boundary terms vanish


def test_hyper_order_three():
    # solutions 2^n, 3^n, n!: the recurrence from the Casoratian
    cs = [-6 * (n ** 2 + 2) * (n + 1), 5 * n ** 3 + 11 * n ** 2 - 2 * n + 28, -(n ** 3 + 6 * n ** 2 - 8 * n + 17),
          n ** 2 - 2 * n + 3]
    sols = R.hyper_solutions([api.expand(c) for c in cs], n)
    got = {str(api.together(s)) for s in sols}
    assert {"2", "3", "n + 1"} <= got
    sols = R.hyper_solutions([N(-30), N(31), N(-10), N(1)], n)
    assert sorted(int(str(s)) for s in sols) == [2, 3, 5]


def test_particular_solutions_of_inhomogeneous_recurrences():
    # y(n+2) - 3 y(n+1) + 2 y(n) = 5^n has y = 5^n/12; = 1 has y = -n (rational solution)
    y = R.particular_solution([N(2), N(-3), N(1)], 5 ** n, n)
    assert api.together(y - 5 ** n / 12) == 0
    assert R.rational_solution([N(2), N(-3), N(1)], N(1), n) == -n
    # a combination of similar terms: (n + 1) 2^n and 2^n merge into one term
    h = (n + 1) * 2 ** n + 2 ** n
    y = R.particular_solution([N(2), N(-3), N(1)], h, n)
    assert y is not None
    for nv in range(0, 6):
        resid = api.substitute(y, {n: nv + 2}) - 3 * api.substitute(y, {n: nv + 1}) + 2 * api.substitute(y, {n: nv}) \
            - api.substitute(h, {n: nv})
        assert abs(complex(w.evaluate(R.fold(resid), backend="arb", digits=30))) < 1e-20


def test_similar_terms_combine():
    g = R.combine_similar(B(n, k) * (n - k) + B(n, k + 1) * (k + 1), k)
    assert g is not None and len(g) == 1                            # both are rational multiples of C(n, k)
    q = R.similar_quotient(B(n, k + 1), B(n, k), k)
    assert api.together(q - (n - k) / (k + 1)) == 0


def test_gosper_on_a_sum_of_similar_terms():
    # sum_k (n - 2k) C(n,k) telescopes as a whole although neither part does
    s = closed_sum((n - 2 * k) * B(n, k), k, N(0), m)
    for nv, mv in ((5, 3), (6, 2), (7, 7)):
        exact = sum((nv - 2 * kv) * comb(nv, kv) for kv in range(mv + 1))
        assert abs(complex(w.evaluate(R.fold(api.substitute(s, {n: nv, m: mv})), backend="arb", digits=30)) - exact) < 1e-20
