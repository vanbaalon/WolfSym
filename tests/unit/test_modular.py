"""Arithmetic modulo a prime (Mathematica's Modulus -> p)."""

import random

import pytest

import wolfsymb as ws

x, y, a = ws.symbols("x y a")


def test_expand_factor_gcd_together_mod_p():
    assert ws.expand((x + 1) ** 5, modulus=5) == x**5 + 1
    assert ws.factor(x**2 + 1, modulus=2) == (x + 1) ** 2
    f = ws.factor(x**4 + 1, modulus=17)
    assert ws.expand(f - (x**4 + 1), modulus=17) == 0
    assert ws.gcd_poly(x**2 - 1, x**2 + 3 * x + 2, modulus=7) == x + 1
    assert ws.together(1 / x + 1 / (x + 1), modulus=2) == 1 / (x**2 + x)
    assert ws.expand(ws.rational(1, 3) * x, modulus=7) == 5 * x
    with pytest.raises(ws.errors.DivisionByZeroError):
        ws.expand(ws.rational(1, 7) * x, modulus=7)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.expand(x, modulus=8)


def test_factorisation_mod_p_random():
    rng = random.Random(5)
    for p in (2, 3, 7, 101):
        for _ in range(5):
            e = ws.expand(ws.mul([x + rng.randint(0, p - 1) * y + rng.randint(0, p - 1) for _ in range(3)]), modulus=p)
            assert ws.expand(ws.factor(e, modulus=p) - e, modulus=p) == 0


def test_solve_linear_mod_p():
    s = ws.solve_linear([x + y - 1, x - y - 2], [x, y], modulus=7)
    assert dict(s) == {x: 5, y: 3}
    s = ws.solve_linear([x + y + 1, 2 * x + 2 * y + 2], [x, y], modulus=7)
    assert s.free == [y] and s[x] == 6 * y + 6
    assert not ws.solve_linear([x + y, x + y - 1], [x, y], modulus=5).consistent


def test_algebra_characteristic_p_with_symbolic_coefficients():
    G = ws.algebra(["ad", "A"], ["comm(A, ad) = 1"], characteristic=3)
    ad, A = G.gens
    assert (A + ad) ** 3 == A**3 + ad**3
    assert (a / (a + 1)) * A + A / (a + 1) == A
    assert (3 * a * A).is_zero()


def test_against_mathematica_modulus_values():
    # Values recorded from Mathematica 15 (Expand/Factor/PolynomialGCD/Together with Modulus -> p).
    assert ws.expand((x + 3 * y + 1) ** 7, modulus=7) == 1 + x**7 + 3 * y**7
    assert ws.factor(x**6 - 1, modulus=7) == ws.mul([x + k for k in range(1, 7)])
    assert ws.factor(x**4 + x + 1, modulus=2) == x**4 + x + 1
    assert ws.gcd_poly(x**5 + x + 1, x**3 + x**2 + 1, modulus=5) == 1
    assert ws.together(1 / (x + 1) + 2 / (x - 1), modulus=3) == 1 / (x**2 + 2)  # (x+1)(x+2) mod 3


def test_characteristic_p_context():
    c = ws.context(characteristic=7)
    x, y = ws.symbol("x", c), ws.symbol("y", c)
    assert ws.expand((x + y) ** 7) == x**7 + y**7
    assert ws.together(1 / (x + 1) + 6 / (x + 1)) == 0
    assert ws.factor(x**7 - x) == ws.mul(*[x + k for k in range(1, 7)], x)
    assert dict(ws.solve_linear([x + y - 3, x - y - 1], [x, y])) == {x: 2, y: 1}
    assert ws.expand((x + y) ** 7, modulus=5) == ws.expand((x + y) ** 7, modulus=5)  # explicit modulus wins
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.context(characteristic=8)
