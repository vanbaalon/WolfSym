"""Definite elliptic integrals by Carlson's reduction (integration plan P3). Instances of Gradshteyn–Ryzhik
3.13–3.16 (entry numbers cited; values checked against certified quadrature)."""

import time
from decimal import Decimal

import pytest

import wolfsymb as w
from wolfsymb.calculus import integrate
from wolfsymb.elliptic import definite
from wolfsymb.integration import integrate_numeric

x, a, b, c, u, r = w.symbols("x a b c u r")
q = w.rational
oo = w.oo


def value(e, at=None):
    return complex(w.evaluate(w.substitute(e, at) if at else e, backend="arb", digits=25))


def quad(f, lo, hi, at=None):
    sub = (lambda e: w.substitute(e, at) if at and e is not oo and e is not -oo else e)
    return complex(integrate_numeric(sub(f), x, sub(lo), sub(hi), 25))


def heads(e):
    out, stack = set(), [e]
    while stack:
        n = stack.pop()
        if n.kind == "call":
            out.add(n.name)
        stack.extend(n.args)
    return out


CASES = [  # integrand, lower, upper, assumptions, sample in that region
    (1 / w.sqrt((a - x) * (b - x) * (c - x)), -oo, u, "a > b > c > u", {a: 3, b: 2, c: 1, u: q(1, 2)}),     # 3.131.1
    (1 / w.sqrt((a - x) * (b - x) * (x - c)), c, u, "a > b > u > c", {a: 3, b: 2, c: 1, u: q(3, 2)}),       # 3.131.3
    (w.sqrt((a - x) / ((b - x) * (x - c))), c, u, "a > b > u > c", {a: 3, b: 2, c: 1, u: q(3, 2)}),         # 3.132
    (x / w.sqrt((a - x) * (b - x) * (x - c)), c, u, "a > b > u > c", {a: 3, b: 2, c: 1, u: q(3, 2)}),
    (1 / ((r - x) * w.sqrt((a - x) * (b - x) * (x - c))), c, u, "r > a > b > u > c",
     {a: 3, b: 2, c: 1, u: q(3, 2), r: 5}),                                                                     # 3.137.3
    (1 / w.sqrt((a - x) ** 3 * (b - x) * (c - x)), -oo, u, "a > b > c > u", {a: 3, b: 2, c: 1, u: q(1, 2)}),  # 3.133
]


@pytest.mark.parametrize("f,lo,hi,assume,at", CASES, ids=[str(cs[0])[:40] for cs in CASES])
def test_symbolic_definite_integrals_are_verified_and_fast(f, lo, hi, assume, at):
    t0 = time.perf_counter()
    v = integrate(f, x, lo, hi, assume=assume)
    assert time.perf_counter() - t0 < 2
    assert "integral" not in heads(v) and "piecewise" not in heads(v)
    assert abs(value(v, at) - quad(f, lo, hi, at)) < 1e-18


def test_gradshteyn_ryzhik_forms():
    # 3.131.3: 2/sqrt(a - c) F(gamma, q), sin^2 gamma = (u - c)/(b - c), q^2 = (b - c)/(a - c)
    v = definite(1 / w.sqrt((a - x) * (b - x) * (x - c)), x, c, u, {a: 3, b: 2, c: 1, u: q(3, 2)}, form="legendre")
    phi = w.asin(w.sqrt((u - c) / (b - c)))
    want = 2 / w.sqrt(a - c) * w.ellipticF(phi, (b - c) / (a - c))
    assert heads(v) == heads(want) and abs(value(v - want, {a: 7, b: 4, c: 2, u: 3})) < 1e-20
    # 3.137.3: a single Pi with G&R's characteristic (b - c)/(r - c), no elementary term left
    at = {a: 3, b: 2, c: 1, u: q(3, 2), r: 5}
    v = definite(1 / ((r - x) * w.sqrt((a - x) * (b - x) * (x - c))), x, c, u, at, form="legendre")
    assert "ellipticPi" in heads(v) and not heads(v) & {"carlsonRC", "acos", "acosh", "ellipticF"}
    # the square-root quotient (3.132 type) collapses to one E term
    v = definite(w.sqrt((a - x) / ((b - x) * (x - c))), x, c, u, {a: 3, b: 2, c: 1, u: q(3, 2)}, form="legendre")
    assert "ellipticE" in heads(v) and "ellipticF" not in heads(v)


def test_carlson_form_is_kept_when_shorter():
    v = integrate(1 / w.sqrt((a - x) * (b - x) * (c - x)), x, -oo, u, assume="a > b > c > u")
    assert v == 2 * w.carlsonRF(c - u, b - u, a - u)


@pytest.mark.parametrize("f,lo,hi", [
    (1 / w.sqrt(1 - x ** 3), 0, 1),                            # one real root: manifestly real R_F
    (1 / w.sqrt(x ** 4 + x ** 2 + 1), 0, 1),                   # two complex pairs
    (1 / w.sqrt((x ** 2 + 1) * (x ** 2 + 4)), 0, oo),
    (x / w.sqrt(x ** 3 - 1), 2, 3),                            # second kind with a complex pair
    (1 / ((x ** 2 + x + 1) * w.sqrt(x ** 3 - 1)), 2, 5),       # third kind at complex poles
    (x ** 2 / w.sqrt((3 - x) * (2 - x) * (x - 1) * (x + 1)), 1, q(3, 2)),
    (1 / (x ** 2 * w.sqrt((3 - x) * (2 - x) * (x - 1) * (x + 1))), 1, q(3, 2)),
])
def test_numeric_instances_with_real_and_complex_roots(f, lo, hi):
    v = integrate(f, x, lo, hi)
    assert abs(value(v) - quad(f, lo, hi)) < 1e-18


def test_first_kind_with_complex_roots_has_no_imaginary_unit():
    for f, lo, hi in [(1 / w.sqrt(1 - x ** 3), 0, 1), (1 / w.sqrt(x ** 4 + x ** 2 + 1), 0, 1)]:
        assert "I" not in str(integrate(f, x, lo, hi))


def test_region_of_validity_without_assumptions():
    v = integrate(1 / w.sqrt((a - x) * (b - x) * (x - c)), x, c, u)
    assert v.kind == "call" and v.name == "piecewise" and "integral" in heads(v)
