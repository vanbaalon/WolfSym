"""Trigonometric identities: expansion, reduction, exponential forms and equivalence."""

import random

import pytest

import wolfsymb as ws
from wolfsymb import cos, cosh, exp, sin, sinh, tan, I, pi
from wolfsymb.trig import exp_to_trig, trig_expand, trig_identity, trig_reduce, trig_simplify, trig_to_exp

x, y = ws.symbols("x y")

IDENTITIES = [
    (sin(2 * x), 2 * sin(x) * cos(x)),
    (cos(x + y), cos(x) * cos(y) - sin(x) * sin(y)),
    (tan(x), sin(x) / cos(x)),
    (cos(3 * x), 4 * cos(x) ** 3 - 3 * cos(x)),
    (sin(x) ** 4, (3 - 4 * cos(2 * x) + cos(4 * x)) / 8),
    (cosh(x) ** 2 - sinh(x) ** 2, 1),
    (sin(x + pi / 2), cos(x)),
    (exp(I * x), cos(x) + I * sin(x)),
    (tan(2 * x), 2 * tan(x) / (1 - tan(x) ** 2)),
    (sin(x / 2) ** 2, (1 - cos(x)) / 2),
    (sin(x ** 2) * cos(x ** 2), sin(2 * x ** 2) / 2),
    (sin(x + 1), sin(x) * cos(1) + cos(x) * sin(1)),
    (sin(x) ** 2 + cos(x) ** 2, 1),
]


@pytest.mark.parametrize("lhs,rhs", IDENTITIES)
def test_identities_are_proved(lhs, rhs):
    assert trig_identity(lhs, rhs) is True
    r = ws.equivalent(lhs, rhs, evidence=True)
    assert r["value"] is True and r["trust"] == "certified"
    assert ws.simplify(lhs - rhs) == 0


def test_non_identities_are_refuted_with_a_witness():
    for lhs, rhs in [(sin(x), cos(x)), (sin(x) ** 2, sin(x)), (sin(2 * x), 2 * sin(x)), (tan(x + y), tan(x) + tan(y))]:
        assert trig_identity(lhs, rhs) is None
        r = ws.equivalent(lhs, rhs, evidence=True)
        assert r["value"] is False and r["witness"] is not None


def test_expand_reduce_and_exponential_forms():
    assert trig_expand(sin(2 * x)) == 2 * cos(x) * sin(x)
    assert trig_expand(cos(3 * x)) == 4 * cos(x) ** 3 - 3 * cos(x)
    assert trig_expand(cos(x + pi / 2)) == -sin(x)
    assert trig_reduce(sin(x) ** 2) == ws.rational(1, 2) - cos(2 * x) / 2
    assert trig_reduce(sin(x) * cos(y)) == sin(x - y) / 2 + sin(x + y) / 2
    assert trig_to_exp(cosh(x)) == (exp(x) + exp(-x)) / 2
    assert exp_to_trig(exp(I * x)) == cos(x) + I * sin(x)
    assert exp_to_trig(exp(2 * I * x) + exp(-2 * I * x) + 3) == 2 * cos(2 * x) + 3
    assert trig_simplify(cos(x) ** 4 - sin(x) ** 4) == cos(2 * x)
    assert trig_simplify(2 * sin(x) * cos(x)) == sin(2 * x)


def _value(e, point):
    b = ws.evaluate(ws.substitute(e, point), backend="arb", digits=30)
    return complex(float(b.real), float(b.imag))


@pytest.mark.parametrize("seed", range(20))
def test_random_trigonometric_polynomials(seed):
    # Random polynomials in sin and cos of small multiples of x and y: expansion, reduction and
    # the exponential round trip are identities, proved by trig_identity and checked numerically.
    rng = random.Random(seed)
    atoms = [sin(k * v) for k in (1, 2, 3) for v in (x, y)] + [cos(k * v) for k in (1, 2) for v in (x, y)] + [cos(x + y)]
    p = ws.number(0)
    for _ in range(rng.randint(2, 5)):
        term = ws.number(rng.randint(-3, 3))
        for _ in range(rng.randint(1, 3)):
            term = term * rng.choice(atoms)
        p = p + term
    pt = {x: ws.rational(rng.randint(1, 9), 7), y: ws.rational(-rng.randint(1, 9), 5)}
    v = _value(p, pt)
    for f in (trig_expand, trig_reduce, lambda e: exp_to_trig(trig_to_exp(e))):
        q = f(p)
        assert trig_identity(p, q) is True
        assert abs(_value(q, pt) - v) < 1e-20 * max(1, abs(v))
