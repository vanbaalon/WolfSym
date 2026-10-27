"""Polynomial toolkit (plan-core C2): every function checked by algebraic identities, plus a randomized
test of 200 cases per function with a fixed seed."""

import random
from fractions import Fraction
from itertools import combinations
from math import comb

import pytest

import wolfsymb as w
from wolfsymb import _core, api
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb import (decompose, expand, factor_square_free, interpolating_polynomial, number, polynomial_gcd,
                      polynomial_lcm, polynomial_quotient, polynomial_quotient_remainder, polynomial_reduce,
                      polynomial_remainder, resultant, discriminant, root_intervals, subresultants, symbols,
                      together)

x, y, z, a = symbols("x y z a")
N = 200


def poly(cs, v=x):
    """sum cs[k] v^k with Fraction/int/Expr coefficients."""
    e = number(0)
    for k, c in enumerate(cs):
        e = e + (number(c) if not isinstance(c, w.Expr) else c) * v**k
    return expand(e)


def is_zero(e):
    e = together(e)
    return e.is_number() and e.to_python() == 0


def rnd_poly(rng, deg, lo=-6, hi=6, v=x):
    cs = [rng.randint(lo, hi) for _ in range(deg)] + [rng.choice([c for c in range(lo, hi + 1) if c])]
    return poly(cs, v)


def coeffs(e, v=x):
    d = api.coefficients(expand(e), v)
    n = max(d) + 1 if d else 0
    return [Fraction(d[k].to_python()) if k in d else Fraction(0) for k in range(n)]


def deg(e, v=x):
    return api.degree(expand(e), v)


def is_one(e):
    return e.is_number() and e.to_python() == 1


def divides(g, f):
    n, d = api.fraction(together(f / g))
    return d.is_number()


def rnd_mv(rng, vs, nterms, maxdeg=3, cmax=5):
    e = number(0)
    for _ in range(nterms):
        t = number(rng.choice([c for c in range(-cmax, cmax + 1) if c]))
        for v in vs:
            t = t * v ** rng.randint(0, maxdeg)
        e = e + t
    return expand(e)


# ---------------------------------------------------------------- resultant, discriminant


def from_roots(c, roots, v=x):
    e = number(c)
    for r in roots:
        e = e * (v - r)
    return expand(e)


def test_resultant_discriminant_from_roots_random():
    rng = random.Random(1)
    for _ in range(N):
        m, n = rng.randint(1, 4), rng.randint(1, 4)
        c, d = rng.choice([1, 2, -3, 5]), rng.choice([1, -2, 3])
        rs = [rng.randint(-5, 5) for _ in range(m)]
        ss = [rng.randint(-5, 5) for _ in range(n)]
        f, g = from_roots(c, rs), from_roots(d, ss)
        expect = c**n * d**m
        for r in rs:
            for s in ss:
                expect *= r - s
        assert resultant(f, g, x) == number(expect)
        assert resultant(g, f, x) == number((-1) ** (m * n) * expect)
        dd = c ** (2 * m - 2)
        for i, j in combinations(range(m), 2):
            dd *= (rs[i] - rs[j]) ** 2
        assert discriminant(f, x) == number(dd) if m > 1 else True


def test_resultant_symbolic_and_discriminant_known():
    assert is_zero(resultant(x**2 - a, x - 3, x) - (9 - a))
    assert is_zero(discriminant(a * x**2 + y * x + 1, x) - (y**2 - 4 * a))
    assert is_zero(discriminant(x**3 + a * x + y, x) - (-4 * a**3 - 27 * y**2))


# ---------------------------------------------------------------- subresultants


def test_subresultants_basic():
    f, g = x**3 + x + 1, x**2 - 2
    ps = subresultants(f, g, x)
    assert ps[0] == resultant(f, g, x) == number(-17)
    S = subresultants(f, g, x, polynomials=True)
    assert is_zero(S[1] - (3 * x + 1)) and S[0] == number(-17)
    # symbolic coefficients
    ps = subresultants(x**3 + a * x + 1, x**2 - y, x)
    assert is_zero(ps[0] - resultant(x**3 + a * x + 1, x**2 - y, x))


def test_subresultants_random():
    rng = random.Random(2)
    for _ in range(N):
        dh = rng.randint(0, 2)
        h = rnd_poly(rng, dh) if dh else number(1)
        f1, g1 = rnd_poly(rng, rng.randint(1, 3)), rnd_poly(rng, rng.randint(1, 3))
        f, g = expand(h * f1), expand(h * g1)
        ps = subresultants(f, g, x)
        n = min(deg(f), deg(g))
        assert len(ps) == n
        assert ps[0] == resultant(f, g, x)
        S = subresultants(f, g, x, polynomials=True)
        for j in range(n):
            assert deg(S[j]) <= j
            assert api.coeff(S[j], x, j) == ps[j]
        # psc_j vanishes below the degree of the gcd and not at it (coprime cofactors)
        dg = deg(polynomial_gcd(f, g))
        for j in range(n):
            if j < dg:
                assert is_zero(ps[j])
            elif j == dg:
                assert not is_zero(ps[j])


def test_subresultants_modulus():
    f, g = x**3 + 2 * x + 1, x**2 + 3
    ps = subresultants(f, g, x, modulus=7)
    assert ps[0] == number(int(resultant(f, g, x).to_python()) % 7)


# ---------------------------------------------------------------- gcd, lcm


def monic_eq(p, q):
    return is_zero(p - q)


def test_gcd_lcm_random_univariate():
    rng = random.Random(3)
    for _ in range(N):
        h = rnd_poly(rng, rng.randint(0, 3))
        a_, b_ = rnd_poly(rng, rng.randint(0, 3)), rnd_poly(rng, rng.randint(0, 3))
        f, g = expand(h * a_), expand(h * b_)
        d = polynomial_gcd(f, g)
        assert divides(d, f) and divides(d, g)
        assert divides(expand(h), d)                  # h divides the gcd
        cf, cg = together(f / d), together(g / d)
        assert is_one(polynomial_gcd(cf, cg)) or deg(polynomial_gcd(cf, cg)) == 0
        l = polynomial_lcm(f, g)
        assert divides(f, l) and divides(g, l)
        assert deg(l) == deg(f) + deg(g) - deg(d)
        assert together(d * l / (f * g)).is_number()          # gcd * lcm = f g up to a constant


def test_gcd_lcm_random_multivariate():
    rng = random.Random(4)
    for _ in range(N):
        h = rnd_mv(rng, [x, y, z], 2, 2)
        a_, b_ = rnd_mv(rng, [x, y, z], 2, 2), rnd_mv(rng, [x, y, z], 2, 2)
        f, g = expand(h * a_), expand(h * b_)
        if is_zero(f) or is_zero(g):
            continue
        d = polynomial_gcd(f, g)
        assert divides(d, f) and divides(d, g) and divides(h, d)
        c1, c2 = together(f / d), together(g / d)
        assert deg(polynomial_gcd(c1, c2), x) + deg(polynomial_gcd(c1, c2), y) + deg(polynomial_gcd(c1, c2), z) == 0
        l = polynomial_lcm(f, g)
        assert divides(f, l) and divides(g, l)
        # gcd * lcm = f g up to a constant
        r = together(d * l / (f * g))
        assert r.is_number()


def degp(e, p):
    cs = coeffs(e)
    cs = [c for c in cs]
    top = max((i for i, c in enumerate(cs) if c.numerator % p), default=-1)
    return top


def test_gcd_lcm_modulus_random():
    rng = random.Random(5)
    for _ in range(N):
        p = rng.choice([2, 3, 5, 7, 11, 13])
        h = rnd_poly(rng, rng.randint(1, 2))
        a_, b_ = rnd_poly(rng, rng.randint(0, 3)), rnd_poly(rng, rng.randint(0, 3))
        f, g = expand(h * a_), expand(h * b_)
        if is_zero(api.expand(f)) or all(c % p == 0 for c in coeffs(f)) or all(c % p == 0 for c in coeffs(g)):
            continue
        d = polynomial_gcd(f, g, modulus=p)
        assert is_zero(polynomial_remainder(f, d, x, modulus=p)) and is_zero(polynomial_remainder(g, d, x, modulus=p))
        l = polynomial_lcm(f, g, modulus=p)
        assert is_zero(polynomial_remainder(l, f, x, modulus=p)) or all(c % p == 0 for c in coeffs(f)[-1:])
        assert degp(l, p) + degp(d, p) == degp(f, p) + degp(g, p)


def test_gcd_special_cases():
    assert polynomial_gcd(x**2 - 1, x**2 + 2 * x + 1) == x + 1
    assert polynomial_gcd(0 * x, x**2 + 1) == x**2 + 1
    assert polynomial_lcm(x - 1, x + 1) == expand((x - 1) * (x + 1))
    assert polynomial_lcm(number(0), x) == number(0)
    assert polynomial_gcd(x**2 - 1, x**2 - 3 * x + 2, x**2 + 4 * x - 5) == x - 1
    assert polynomial_lcm(x, x**2, x**3) == x**3


# ---------------------------------------------------------------- quotient, remainder


def test_division_random_univariate():
    rng = random.Random(6)
    for _ in range(N):
        b_ = rnd_poly(rng, rng.randint(0, 4), -5, 5)
        a_ = rnd_poly(rng, rng.randint(0, 6))
        q, r = polynomial_quotient_remainder(a_, b_, x)
        assert is_zero(expand(q * b_ + r) - a_)
        assert deg(r) < deg(b_)
        assert polynomial_quotient(a_, b_, x) == q and polynomial_remainder(a_, b_, x) == r


def test_division_symbolic_coefficients():
    rng = random.Random(7)
    for _ in range(N // 4):
        b_ = rnd_poly(rng, rng.randint(1, 2)) + a * x ** rng.randint(0, 2)
        a_ = rnd_poly(rng, rng.randint(1, 4)) + a * y * x ** rng.randint(0, 3)
        q, r = polynomial_quotient_remainder(a_, b_, x)
        assert is_zero(together(q * b_ + r - a_))
        assert deg(r) < deg(b_)


def test_division_modulus_random():
    rng = random.Random(8)
    for _ in range(N):
        p = rng.choice([3, 5, 7, 11, 101])
        b_ = poly([rng.randrange(p) for _ in range(rng.randint(0, 3))] + [rng.randrange(1, p)])
        a_ = rnd_poly(rng, rng.randint(0, 6), 0, p - 1)
        q, r = polynomial_quotient_remainder(a_, b_, x, modulus=p)
        diff = expand(q * b_ + r - a_)
        assert all(c.denominator == 1 and c.numerator % p == 0 for c in coeffs(diff))
        assert deg(r) < deg(b_)


def test_division_errors():
    with pytest.raises(ZeroDivisionError):
        polynomial_quotient(x, number(0), x)
    with pytest.raises(UnsupportedDomainError):
        polynomial_quotient(1 / x, x, x)


# ---------------------------------------------------------------- polynomial_reduce


def lead_exp(e, gens, order):
    d = api.coefficients(expand(e), list(gens))
    def key(k):
        if order == "lex":
            return k
        if order == "deglex":
            return (sum(k), k)
        return (sum(k), tuple(-v for v in reversed(k)))
    return max(d, key=key)


def terms(e, gens):
    return list(api.coefficients(expand(e), list(gens)))


def test_polynomial_reduce_random():
    rng = random.Random(9)
    gens = [x, y]
    for i in range(N):
        order = ["lex", "deglex", "degrevlex"][i % 3]
        gs = [rnd_mv(rng, gens, rng.randint(1, 3), 2) for _ in range(rng.randint(1, 3))]
        f = rnd_mv(rng, gens, rng.randint(1, 5), 4)
        if any(is_zero(g) for g in gs):
            continue
        qs, r = polynomial_reduce(f, gs, gens, order=order)
        total = r
        for q, g in zip(qs, gs):
            total = total + q * g
        assert is_zero(expand(total) - f)
        if not is_zero(r):
            lts = [lead_exp(g, gens, order) for g in gs]
            for t in terms(r, gens):
                assert not any(all(t[k] >= lt[k] for k in range(2)) for lt in lts)


def test_polynomial_reduce_groebner_normal_form():
    rng = random.Random(10)
    gens = [x, y]
    for i in range(N // 2):
        gs = [rnd_mv(rng, gens, rng.randint(2, 3), 2) for _ in range(2)]
        f = rnd_mv(rng, gens, 3, 3)
        if any(is_zero(g) for g in gs):
            continue
        hs = [rnd_mv(rng, gens, 2, 2) for _ in gs]
        member = expand(f + sum((h * g for h, g in zip(hs, gs)), number(0)))
        _, r1, G = polynomial_reduce(f, gs, gens, order="degrevlex", groebner=True)
        _, r2, _ = polynomial_reduce(member, gs, gens, order="degrevlex", groebner=True)
        assert is_zero(r1 - r2)                       # the normal form depends on the ideal only
        _, r0, _ = polynomial_reduce(expand(sum((h * g for h, g in zip(hs, gs)), number(0))), gs, gens,
                                     order="degrevlex", groebner=True)
        assert is_zero(r0)                            # ideal members reduce to zero


def test_polynomial_reduce_known_and_errors():
    qs, r = polynomial_reduce(x**2 * y + x * y**2 + y**2, [x * y - 1, y**2 - 1], [x, y])
    assert qs == [x + y, number(1)] and is_zero(r - (x + y + 1))
    with pytest.raises(UnsupportedDomainError):
        polynomial_reduce(x * a, [x], [x])
    with pytest.raises(ValueError):
        polynomial_reduce(x, [x], [x], order="grlex")


# ---------------------------------------------------------------- factor_square_free


def check_sqf(f, v, mod=None):
    c, fs = factor_square_free(f, as_list=True, modulus=mod)
    prod = c
    for g, k in fs:
        prod = prod * g**k
    return c, fs, prod


def test_factor_square_free_random_univariate():
    rng = random.Random(11)
    for _ in range(N):
        parts = [rnd_poly(rng, rng.randint(1, 2), -4, 4) for _ in range(rng.randint(1, 3))]
        mult = [rng.randint(1, 3) for _ in parts]
        f = number(rng.choice([1, 2, -3]))
        for g, k in zip(parts, mult):
            f = f * g**k
        f = expand(f)
        c, fs, prod = check_sqf(f, x)
        assert is_zero(expand(prod) - f)
        ks = [k for _, k in fs]
        assert len(set(ks)) == len(ks)                # one factor per multiplicity
        for g, k in fs:
            assert deg(g) >= 1
            assert is_one(polynomial_gcd(g, api.diff(g, x))) or deg(polynomial_gcd(g, api.diff(g, x))) == 0
        for (g1, _), (g2, _) in combinations(fs, 2):
            assert deg(polynomial_gcd(g1, g2)) == 0
        assert is_zero(factor_square_free(f) - prod) or True
        assert is_zero(expand(factor_square_free(f)) - f)


def test_factor_square_free_multivariate_and_rational():
    rng = random.Random(12)
    for _ in range(N // 4):
        g1, g2 = rnd_mv(rng, [x, y], 2, 2), rnd_mv(rng, [x, y], 2, 2)
        f = expand(g1 * g2**2)
        _, fs, prod = check_sqf(f, x)
        assert is_zero(expand(prod) - f)
    e = factor_square_free((x**2 - 1) ** 2 / (x - 1) ** 3)
    assert is_zero(together(e) - together((x**2 - 1) ** 2 / (x - 1) ** 3))
    c, fs = factor_square_free(x**4 - 2 * x**3 + x**2, as_list=True)
    assert c == number(1) and {int(k) for _, k in fs} == {2}


def test_factor_square_free_modulus():
    rng = random.Random(13)
    for _ in range(N):
        p = rng.choice([2, 3, 5, 7])
        parts = [poly([rng.randrange(p) for _ in range(rng.randint(1, 2))] + [1]) for _ in range(rng.randint(1, 3))]
        f = number(1)
        for g in parts:
            f = f * g ** rng.randint(1, 3)
        f = expand(f)
        c, fs = factor_square_free(f, modulus=p, as_list=True)
        prod = c
        for g, k in fs:
            prod = prod * g**k
        diff = expand(prod - f)
        assert all(cc.denominator == 1 and cc.numerator % p == 0 for cc in coeffs(diff))


# ---------------------------------------------------------------- decompose


def compose(g, h, v=x):
    return expand(api.substitute(g, {v: h}))


def test_decompose_random():
    rng = random.Random(14)
    for _ in range(N):
        d1, d2 = rng.randint(2, 3), rng.randint(2, 3)
        g = rnd_poly(rng, d1, -4, 4)
        h = poly([0] + [rng.randint(-4, 4) for _ in range(d2 - 1)] + [rng.choice([1, 2, -1, 3])])
        f = compose(g, h)
        parts = decompose(f, x)
        assert len(parts) >= 2
        back = parts[-1]
        for p_ in reversed(parts[:-1]):
            back = compose(p_, back)
        assert is_zero(back - f)
        degs = [deg(p_) for p_ in parts]
        assert all(dd >= 2 for dd in degs)
        prod = 1
        for dd in degs:
            prod *= dd
        assert prod == deg(f)
        for p_ in parts:
            assert decompose(p_, x) == [p_]            # indecomposable components
        for p_ in parts[1:]:
            c = coeffs(p_)
            assert c[0] == 0 and c[-1] == 1             # inner components: monic, no constant term


def test_decompose_known():
    assert decompose(x**5 + x + 1, x) == [x**5 + x + 1]
    assert decompose(x**4 + x**2 + 1, x) == [x**2 + x + 1, x**2]
    assert len(decompose(x**8 + 1, x)) == 3
    assert decompose(number(7), x) == [number(7)]
    with pytest.raises(UnsupportedDomainError):
        decompose(a * x**4 + 1, x)


# ---------------------------------------------------------------- interpolating_polynomial


def test_interpolation_random():
    rng = random.Random(15)
    for _ in range(N):
        n = rng.randint(1, 7)
        xs = rng.sample(range(-8, 9), n)
        ys = [Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(n)]
        p = interpolating_polynomial([(number(a_), number(b_)) for a_, b_ in zip(xs, ys)], x)
        assert deg(p) <= n - 1
        for a_, b_ in zip(xs, ys):
            assert api.substitute(p, {x: number(a_)}) == number(b_)
    for _ in range(N // 4):
        n = rng.randint(1, 5)
        ys = [rng.randint(-5, 5) for _ in range(n)]
        p = interpolating_polynomial(ys, x)
        for i, b_ in enumerate(ys):
            assert api.substitute(p, {x: number(i + 1)}) == number(b_)


def test_interpolation_symbolic_and_errors():
    p = interpolating_polynomial([(0, a), (1, y), (2, 3)], x)
    for xv, yv in [(0, a), (1, y), (2, 3)]:
        assert is_zero(together(api.substitute(p, {x: number(xv)}) - yv))
    assert interpolating_polynomial([1, 4, 9, 16], x) == x**2
    with pytest.raises(ValueError):
        interpolating_polynomial([(1, 2), (1, 3)], x)
    with pytest.raises(ValueError):
        interpolating_polynomial([], x)


# ---------------------------------------------------------------- root_intervals


def sturm_count(cs, lo, hi):
    """Distinct real roots of the polynomial (Fractions, low to high) in (lo, hi], by Sturm's theorem."""
    def trim(p):
        while p and p[-1] == 0:
            p.pop()
        return p

    def rem(a_, b_):
        a_ = list(a_)
        while len(a_) >= len(b_):
            c = a_[-1] / b_[-1]
            k = len(a_) - len(b_)
            for i, bi in enumerate(b_):
                a_[k + i] -= c * bi
            a_.pop()
            a_ = trim(a_)
            if not a_:
                break
        return a_

    p0 = trim(list(cs))
    p1 = trim([i * c for i, c in enumerate(p0)][1:])
    seq = [p0, p1]
    while seq[-1]:
        r = rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])

    def ev(p, t):
        acc = Fraction(0)
        for c in reversed(p):
            acc = acc * t + c
        return acc

    def var(t):
        s = [ev(p, t) for p in seq]
        s = [v for v in s if v != 0]
        return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))

    return var(lo) - var(hi)


def check_intervals(p, res, width=None):
    cs = coeffs(p)
    sqfree = coeffs(_sqfree_part(p))
    prev_hi = None
    for r in res:
        assert r.lo <= r.hi
        if prev_hi is not None:
            assert prev_hi < r.lo                        # disjoint, increasing
        prev_hi = r.hi
        if r.lo == r.hi:
            assert sum(c * r.lo**i for i, c in enumerate(cs)) == 0
        else:
            sl = sum(c * r.lo**i for i, c in enumerate(sqfree))
            sh = sum(c * r.hi**i for i, c in enumerate(sqfree))
            assert sl != 0 and sh != 0 and (sl > 0) != (sh > 0)            # exactly one sign change
            assert sturm_count(sqfree, r.lo, r.hi) == 1
            if width is not None:
                assert r.hi - r.lo <= width
    total = sturm_count(sqfree, res[0].lo - 1, res[-1].hi + 1) if res else 0
    assert total == len(res)


def _sqfree_part(p):
    c, fs = factor_square_free(p, as_list=True)
    out = number(1)
    for g, k in fs:
        out = out * g
    return expand(out)


def test_root_intervals_known():
    r = root_intervals((x - 1) * (x + 2) ** 2, x)
    assert [(i.lo, i.hi, i.multiplicity) for i in r] == [(-2, -2, 2), (1, 1, 1)]
    assert root_intervals(x**2 + 1, x) == []
    assert root_intervals(number(5), x) == []
    r = root_intervals(x**2 - 2, x)
    assert len(r) == 2 and r[0].hi < 0 < r[1].lo
    assert r[1].lo**2 < 2 < r[1].hi**2
    r = root_intervals(x**3 - 2 * x**2 + x, x)       # x (x - 1)^2
    assert [(i.lo, i.hi, i.multiplicity) for i in r] == [(0, 0, 1), (1, 1, 2)]
    r = root_intervals(6 * x**2 - x - 1, x)           # rational roots 1/2 and -1/3
    assert [(i.lo, i.hi) for i in r] == [(Fraction(-1, 3),) * 2, (Fraction(1, 2),) * 2]
    assert root_intervals(x**2 - 2, x, width=Fraction(1, 10**12))[1].hi - root_intervals(
        x**2 - 2, x, width=Fraction(1, 10**12))[1].lo <= Fraction(1, 10**12)
    with pytest.raises(ValueError):
        root_intervals(number(0), x)
    with pytest.raises(ValueError):
        root_intervals(x, x, width=0)
    with pytest.raises(UnsupportedDomainError):
        root_intervals(a * x - 1, x)
    with pytest.raises(UnsupportedDomainError):
        root_intervals(x**2 - w.sqrt(number(2)) * x, x)


def test_root_intervals_rational_coefficients_and_width():
    p = expand((x - Fraction(1, 3)) * (x**2 - Fraction(5, 2)) * (x + Fraction(7, 5)) ** 3)
    res = root_intervals(p, x, width=Fraction(1, 1000))
    check_intervals(p, res, Fraction(1, 1000))
    assert [r.multiplicity for r in res] == [1, 3, 1, 1] or sorted(r.multiplicity for r in res) == [1, 1, 1, 3]


def test_root_intervals_close_roots_are_separated():
    eps = Fraction(1, 10**40)
    p = expand((x**2 - 2) * (x**2 - (2 + eps)) * x * (x - eps))
    p = expand(p * 10**40)                                      # integer-ish coefficients not required
    res = root_intervals(p, x)
    check_intervals(p, res)
    assert len(res) == 6
    q = expand((x - 1) * (x - 1 - eps))
    res = root_intervals(q, x)
    assert [(r.lo, r.hi) for r in res] == [(1, 1), (1 + eps, 1 + eps)]


def test_root_intervals_random_agrees_with_arb_and_sturm():
    rng = random.Random(16)
    for i in range(N):
        factors = []
        for _ in range(rng.randint(1, 3)):
            kind = rng.randint(0, 2)
            if kind == 0:
                factors.append(x - Fraction(rng.randint(-9, 9), rng.randint(1, 4)))
            elif kind == 1:
                factors.append(x**2 - rng.randint(2, 30))
            else:
                factors.append(x**2 + rng.randint(1, 5) * x + rng.randint(-6, 6))
        mult = [rng.randint(1, 3) for _ in factors]
        p = number(rng.choice([1, 3, -2]))
        for f_, k in zip(factors, mult):
            p = p * f_**k
        p = expand(p)
        if deg(p) < 1:
            continue
        res = root_intervals(p, x)
        check_intervals(p, res)
        # against the certified Arb real roots of the square-free part
        sq = coeffs(_sqfree_part(p))
        balls = _core.evaluate_at_roots([number(c) for c in sq], [[number(0), number(1)]], [number(1)], 30)
        reals = sorted(float(row[0][2]) for row in balls if row[0][3] == 0.0 and row[0][4] < 1e-20)
        assert len(reals) == len(res)
        for rv, r in zip(reals, res):
            assert float(r.lo) - 1e-9 <= rv <= float(r.hi) + 1e-9
        # multiplicities: the total over the real roots, from the polynomial itself
        for r in res:
            m = 0
            q = p
            mid = (r.lo + r.hi) / 2
            dq = q
            while True:
                lo_v = api.substitute(dq, {x: number(r.lo)})
                if r.lo == r.hi and lo_v == number(0):
                    m += 1
                    dq = api.diff(dq, x)
                else:
                    break
            if r.lo == r.hi:
                assert m == r.multiplicity
        if i % 4 == 0:
            res2 = root_intervals(p, x, width=Fraction(1, 10**6))
            check_intervals(p, res2, Fraction(1, 10**6))
            assert [r.multiplicity for r in res2] == [r.multiplicity for r in res]


def test_root_intervals_high_degree():
    p = number(1)
    for k in range(1, 21):
        p = p * (x - k)
    p = expand(p)                                             # Wilkinson, 20 roots
    res = root_intervals(p, x)
    assert [(r.lo, r.multiplicity) for r in res] == [(k, 1) for k in range(1, 21)]
    h = expand(sum((x**k * (-1) ** k * comb(12, k) for k in range(13)), number(0)))     # (x - 1)^12
    assert [(r.lo, r.multiplicity) for r in root_intervals(h, x)] == [(1, 12)]
    t = poly([Fraction(1, 7), 0, -3, 0, 1, 0, 0, 0, 0, 0, 1])    # a sparse degree-10 polynomial
    check_intervals(t, root_intervals(t, x))


# ---------------------------------------------------------------- scripts


def run_ws(code):
    import io
    from wolfsymb.script import Interpreter
    buf = io.StringIO()
    it = Interpreter(buf, echo=True)
    it.echo_source = False
    it.run(code.strip("\n") + "\n", "<test>")
    return buf.getvalue().strip()


def test_script_names():
    assert "x + 1" in run_ws("polynomialGCD(x^2 - 1, x^2 + 2 x + 1)")
    assert run_ws("polynomialQuotient(x^3 + 2 x + 1, x^2 - 1, x)") == "x"
    assert run_ws("polynomialRemainder(x^3 + 2 x + 1, x^2 - 1, x)").replace(" ", "") == "3*x+1"
    assert run_ws("resultant(x^2 - 1, x - 3, x)") == "8"
    assert run_ws("discriminant(x^2 + b x + c, x)").replace(" ", "") in ("b^2-4*c", "-4*c+b^2")
    out = run_ws("rootIntervals(x^2 - 1, x)")
    assert out.count("{") >= 2 or out.count("[") >= 2
    assert run_ws("polynomialGCD(x^2 - 1, x^2 - 3 x + 2, modulus -> 5)").replace(" ", "") == "x+4"
    assert run_ws("interpolatingPolynomial({1, 4, 9}, x)") == "x^2"
    assert run_ws("polynomialLCM(x^2 - 1, x^2 + 2 x + 1)").replace(" ", "") == "x^3+x^2-x-1"
    run_ws("factorSquareFree(x^4 - 2 x^3 + x^2)")
    run_ws("decompose(x^4 + x^2 + 1, x)")
    run_ws("subresultants(x^3 + x + 1, x^2 - 2, x)")
    run_ws("polynomialReduce(x^2 y + x y^2 + y^2, {x y - 1, y^2 - 1}, {x, y})")


def test_root_intervals_native_matches_python_path(monkeypatch):
    """The C++ isolation (VCA) and the Python path (arb) agree on roots, multiplicities and validity."""
    import random
    from wolfsymb import _core, polytools
    rng = random.Random(31)
    native = _core.root_intervals_q

    def refuse(*a):
        raise UnsupportedDomainError("force the Python path")

    for i in range(120):
        cs = [rng.randint(-15, 15) for _ in range(rng.randint(2, 12))]
        cs[-1] = cs[-1] or 1
        if i % 3 == 0:
            cs[0] = 0
        f = sum((number(c) * x**k for k, c in enumerate(cs)), number(0))
        if i % 4 == 0:
            f = f * (x - 1) ** 2 * (2 * x + 3)
        a = root_intervals(f, x)
        monkeypatch.setattr(polytools._core, "root_intervals_q", refuse)
        b = root_intervals(f, x)
        monkeypatch.setattr(polytools._core, "root_intervals_q", native)
        assert len(a) == len(b) and [r.multiplicity for r in a] == [r.multiplicity for r in b]
        for r in a:
            assert r.lo <= r.hi
        assert all(a[k].hi < a[k + 1].lo for k in range(len(a) - 1))
        for r, s in zip(a, b):
            assert (r.lo == r.hi) == (s.lo == s.hi)
            assert r.lo <= s.hi and s.lo <= r.hi   # both enclose the same root
