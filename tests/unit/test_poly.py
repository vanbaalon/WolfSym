"""Catalogue section B (PLAN-V4 §8): exact polynomials and calculus."""

import pytest

import wolfsymb as ws

from wolfsymb import (
    I,
    cancel,
    coeff,
    cos,
    degree,
    diff,
    exp,
    expand,
    factor,
    fraction,
    function,
    gcd_poly,
    log,
    polynomial_ring,
    rational,
    sin,
    sqrt,
    symbols,
    together,
)
from wolfsymb.errors import UnsupportedDomainError

x, y, z = symbols("x y z")


# 017 factor
def test_factor():
    assert factor(x * x - y * y) == (x - y) * (x + y)
    assert factor(x * x - 1) == (x - 1) * (x + 1)
    assert factor(2 * x**2 - 2) == 2 * (x - 1) * (x + 1)
    assert factor((x**2 - 1) / (x**2 + 2 * x + 1)) == (x - 1) / (x + 1)
    # x^2 + I is irreducible over Q(i) (its roots involve a square root of i).
    assert factor(x**2 + I) == x**2 + I


# 019 together (canonical, V1 §5.6)
def test_together():
    assert together(1 / x + 1 / y) == (x + y) / (x * y)
    assert together(1 / (x + I) + 1 / (x - I)) == 2 * x / (x**2 + 1)
    assert together((x**2 + 1) / (x + I)) == x - I


# 020 cancel
def test_cancel():
    assert cancel((x * x - 1) / (x - 1)) == x + 1
    assert cancel((x**3 - y**3) / (x - y)) == x**2 + x * y + y**2


def test_canonical_rational_form_is_unique():
    a = together((x + 1) / (x**2 - 1))
    b = together(1 / (x - 1))
    assert a == b
    assert together(2 / (2 * x + 2)) == together(1 / (x + 1))
    assert together(-1 / (1 - x)) == together(1 / (x - 1))


# 022 fraction
def test_fraction():
    assert fraction((x + 1) / y) == (x + 1, y)
    assert fraction(x / 2) == (x, 2)
    assert fraction(rational(2, 3) * x / (y + 1)) == (2 * x, 3 * y + 3)


# 023 coeff
def test_coeff():
    assert coeff(3 * x * x + 2 * x, x * x) == 3
    assert coeff((x + y) ** 2, x) == 2 * y
    assert coeff(x**3, x**2) == 0


def test_coeff_laurent():
    e = ws.expand((x + y + 1 / x) ** 2)
    assert coeff(e, x, 0) == y**2 + 2
    assert coeff(e, x, -1) == 2 * y
    assert coeff(e, x, -2) == 1
    assert coeff(e, x, 7) == 0


def test_coefficients():
    e = ws.expand((x + y + 1 / x) ** 2)
    assert ws.coefficients(e, x) == {-2: 1, -1: 2 * y, 0: y**2 + 2, 1: 2 * y, 2: 1}
    assert ws.coefficients(0, x) == {}
    assert ws.coefficients(3, [x, y]) == {(0, 0): 3}
    L = ws.log(x)
    f = ws.expand((1 + L) ** 2 / x**2 + y * L)
    assert ws.coefficients(f, [x, L]) == {(-2, 0): 1, (-2, 1): 2, (-2, 2): 1, (0, 1): y}
    # reassembling gives the expanded expression back
    c = ws.coefficients(ws.expand((x + y) ** 3 / x), [x, y])
    assert ws.expand(sum((v * x**i * y**j for (i, j), v in c.items()), ws.number(0)) - (x + y) ** 3 / x) == 0
    for bad in (1 / (x + 1), ws.sin(x), ws.sqrt(x), x**y):
        with pytest.raises(ws.errors.UnsupportedDomainError):
            ws.coefficients(bad + x, x)


# 024 degree
def test_degree():
    assert degree(x**3 + x, x) == 3
    assert degree((x + y) ** 4, y) == 4
    assert degree(rational(0), x) == -1
    with pytest.raises(UnsupportedDomainError):
        degree(sin(x), x)


# 025 polynomial_ring
def test_polynomial_ring():
    R, (u, v) = polynomial_ring("u v")
    p = (u + v) ** 2
    assert p == u**2 + 2 * u * v + v**2
    assert p.degree(u) == 2
    assert (u - v) * (u + v) == u**2 - v**2
    with pytest.raises(UnsupportedDomainError):
        R(x)


# 026 gcd_poly
def test_gcd():
    assert gcd_poly(x * x - 1, x - 1) == x - 1
    assert gcd_poly(x**2 * y - y, x * y + y) == x * y + y  # y (x + 1)


# 029 diff
def test_diff():
    f = function("f", 1)
    assert diff(x**3, x) == 3 * x**2
    assert diff(sin(x), x) == cos(x)
    assert diff(exp(2 * x), x) == 2 * exp(2 * x)
    assert diff(log(x), x, 2) == -1 / x**2
    assert diff(f(x**2), x).kind == "mul"
    assert diff(x**x, x) == x**x * (log(x) + 1)
    assert diff(sqrt(x), x) == 1 / (2 * sqrt(x))


def test_expand_gaussian_and_laurent():
    assert expand((x + I) * (x - I)) == x**2 + 1
    assert expand((1 + I) ** 4) == -4
    assert expand((x + 1 / x) ** 2) == x**2 + 2 + x**-2
    assert expand((sqrt(2) + 1) ** 2) == 3 + 2 * sqrt(2)
    assert expand((x + y) / z) == x / z + y / z


def test_factor_and_gcd_over_gaussian_rationals():
    x, y = ws.symbols("x y")
    I = ws.I
    assert ws.factor(x**2 + 1) == x**2 + 1  # over Q by default
    assert ws.factor(x**2 + 1, gaussian=True) == (x - I) * (x + I)
    e = ws.expand((x + I * y) ** 2 * (x - 1) * (y + 2 * I))
    f = ws.factor(e)
    assert ws.expand(f - e) == 0
    assert f == (x - 1) * (x + I * y) ** 2 * (y + 2 * I)
    assert ws.gcd_poly(ws.expand((x + I) ** 2 * (x + y)), ws.expand((x + I) * (x - y))) == x + I
    assert ws.gcd_poly(ws.expand((x + I * y) * (x + 1)), ws.expand((x - I * y) * (x + 2))) == 1
