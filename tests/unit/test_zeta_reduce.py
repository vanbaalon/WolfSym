"""zeta_reduce: double shuffle, Hoffman and duality relations, Data Mine basis."""

import itertools

import mpmath as mp
import pytest

import wolfsymb as ws

z = ws.zeta
pi = ws.pi


def test_classic_identities():
    assert ws.zeta_reduce(z(2, 1)) == z(3)
    assert ws.zeta_reduce(z(4)) == pi**4 / 90
    assert ws.zeta_reduce(z(3, 1)) == pi**4 / 360
    assert ws.zeta_reduce(z(4, 2)) == z(3) ** 2 - 4 * pi**6 / 2835
    assert ws.zeta_reduce(z(2, 2), even_basis="zeta") == 3 * z(2) ** 2 / 10


def test_stuffle_is_respected():
    lhs = ws.zeta_reduce(z(3) * z(5))
    rhs = ws.zeta_reduce(z(3, 5) + z(5, 3) + z(8))
    assert ws.expand(lhs - rhs) == 0


def test_dimensions_follow_zagier():
    basis = ws.zeta_basis(12)
    for w in range(2, 13):
        products = 0  # count monomials in the generators of weight w (at least two factors)
        gens = [sum(g) for g in basis]
        def count(left, start, k):
            if left == 0:
                return 1 if k >= 2 else 0
            return sum(count(left - gens[i], i, k + 1) for i in range(start, len(gens)) if gens[i] <= left)
        new = sum(1 for g in gens if g == w)
        assert count(w, 0, 0) + new == ws._core.zeta_dimension(w)


def words(w):
    for k in range(1, w):
        for c in itertools.product(range(1, w + 1), repeat=k):
            if sum(c) == w and c[0] >= 2:
                yield c


@pytest.mark.parametrize("w", [5, 6])
def test_reductions_numerically(w):
    mp.mp.dps = 40
    for c in words(w):
        d = ws.evaluate(z(*c) - ws.zeta_reduce(z(*c)), backend="arb", digits=30)
        assert abs(mp.mpf(str(d.real))) < mp.mpf(10) ** -25


def test_errors():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.zeta_reduce(z(1, 2))
    with pytest.raises(ws.errors.UnsupportedDomainError):
        ws.zeta_reduce(z(*([2] * 8)))  # weight 16 > 14
