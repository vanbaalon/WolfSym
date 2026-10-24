"""Property tests for assumptions and characteristic p (audit A8).

Assumptions: simplify keeps the value at random points of the declared domains (positive,
negative, real symbols), and a refuting witness of equivalent lies in those domains.
Characteristic p: expand and factor modulo p agree with evaluation modulo p, and Groebner
bases modulo p are idempotent and absorb their inputs.
"""

import random
from fractions import Fraction

from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st

import wolfsymb as ws
from wolfsymb.errors import WolfSymbError

P, Q = ws.symbols("p q", positive=True)
N = ws.symbol("n", negative=True)
R = ws.symbol("r", real=True)
DOMAIN = {P: (1, 9), Q: (1, 9), N: (-9, -1), R: (-9, 9)}

SETTINGS = settings(max_examples=60, deadline=None, derandomize=True,
                    suppress_health_check=[HealthCheck.too_slow, HealthCheck.filter_too_much])

leaves = st.one_of(st.sampled_from([P, Q, N, R]), st.integers(1, 4).map(ws.number),
                   st.tuples(st.integers(1, 4), st.integers(1, 3)).map(lambda t: ws.rational(*t)))


def _node(children):
    return st.one_of(
        st.tuples(st.just("add"), children, children),
        st.tuples(st.just("mul"), children, children),
        st.tuples(st.just("pow"), children, st.sampled_from([2, 3, -1, Fraction(1, 2), Fraction(1, 3), Fraction(3, 2)])),
        st.tuples(st.just("log"), children),
        st.tuples(st.just("exp"), children),
    )


def _build(t):
    if not isinstance(t, tuple):
        return t
    op = t[0]
    if op == "add":
        return _build(t[1]) + _build(t[2])
    if op == "mul":
        return _build(t[1]) * _build(t[2])
    if op == "pow":
        e = t[2]
        return _build(t[1]) ** (ws.rational(e.numerator, e.denominator) if isinstance(e, Fraction) else e)
    if op == "log":
        return ws.log(_build(t[1]))
    return ws.exp(_build(t[1]))


exprs = st.recursive(leaves, _node, max_leaves=6).map(_build)

# Positive subexpressions, and patterns that the assumption-guarded rules rewrite.
pos_leaves = st.one_of(st.sampled_from([P, Q]), st.integers(1, 4).map(ws.number))
positive = st.recursive(pos_leaves, lambda c: st.one_of(st.tuples(st.just("add"), c, c), st.tuples(st.just("mul"), c, c)),
                        max_leaves=4).map(_build)
HALF, THIRD = ws.rational(1, 2), ws.rational(1, 3)
PATTERNS = [
    lambda a, b: ws.sqrt(a**2),
    lambda a, b: (a**3) ** THIRD,
    lambda a, b: ws.log(a * b),
    lambda a, b: ws.log(a**3) - 3 * ws.log(a),
    lambda a, b: ws.exp(ws.log(a)) + b,
    lambda a, b: ws.log(ws.exp(R * a)),
    lambda a, b: ws.sqrt(N**2) + a,
    lambda a, b: (N**2) ** ws.rational(3, 2),
    lambda a, b: (a * b) ** HALF - ws.sqrt(a) * ws.sqrt(b),
    lambda a, b: ws.sin(a) ** 2 + ws.cos(a) ** 2,
]
patterned = st.tuples(st.sampled_from(PATTERNS), positive, positive).map(lambda t: t[0](t[1], t[2]))


def _points(seed, k=3):
    rng = random.Random(seed)
    for _ in range(k):
        yield {s: ws.rational(rng.randint(lo * 7, hi * 7) or 1, 7) for s, (lo, hi) in DOMAIN.items()}


def _value(e, point):
    try:
        b = ws.evaluate(ws.substitute(e, point), backend="arb", digits=30)
    except WolfSymbError:
        return None
    return complex(float(b.real), float(b.imag)) if b.radius < 1e-20 else None


@SETTINGS
@given(st.one_of(exprs, patterned), st.integers(0, 10**6))
def test_simplify_keeps_values_in_the_domain(e, seed):
    try:
        s = ws.simplify(e, max_states=30)
    except WolfSymbError:
        assume(False)
    for pt in _points(seed):
        a, b = _value(e, pt), _value(s, pt)
        if a is None or b is None:
            continue
        assert abs(a - b) <= 1e-12 * max(1.0, abs(a)), (e, s, pt)


@SETTINGS
@given(exprs, exprs)
def test_equivalence_witness_lies_in_the_domain(e, f):
    try:
        r = ws.equivalent(e, f, evidence=True)
    except WolfSymbError:
        assume(False)
    if r["value"] is False and r.get("witness"):
        for name, v in r["witness"].items():
            v = Fraction(v)
            if name in ("p", "q"):
                assert v > 0
            elif name == "n":
                assert v < 0


# ---------------------------------------------------------------- characteristic p

X, Y = ws.symbols("x y")
PRIMES = [5, 7, 11, 101, 10007, 65521]

monomials = st.tuples(st.integers(-20, 20), st.integers(0, 4), st.integers(0, 3))
polys = st.lists(monomials, min_size=1, max_size=6).map(lambda ms: ws.add(*[c * X**i * Y**j for c, i, j in ms]))


@SETTINGS
@given(polys, polys, st.sampled_from(PRIMES), st.integers(0, 10**6))
def test_expand_mod_p_matches_evaluation(f, g, p, seed):
    e = (f + 1) * (g - 2) ** 2
    rng = random.Random(seed)
    pts = [[rng.randrange(p), rng.randrange(p)] for _ in range(4)]
    assert ws.evaluate_mod(ws.expand(e, modulus=p), [X, Y], pts, p) == ws.evaluate_mod(e, [X, Y], pts, p)


@SETTINGS
@given(st.lists(st.integers(-9, 9), min_size=2, max_size=7), st.sampled_from(PRIMES))
def test_factor_mod_p_multiplies_back(cs, p):
    f = ws.add(*[c * X**k for k, c in enumerate(cs)])
    assume(any(c % p for c in cs[1:]))
    fac = ws.factor(f, modulus=p)
    assert ws.expand(fac - f, modulus=p) == 0


@SETTINGS
@given(st.lists(polys, min_size=1, max_size=3), st.sampled_from([101, 10007, 65521]))
def test_groebner_mod_p_idempotent_and_absorbing(fs, p):
    G = ws.groebner_basis(fs, [X, Y], modulus=p)
    assert ws.groebner_basis(G, [X, Y], modulus=p) == G
    assert ws.groebner_basis(list(fs) + G, [X, Y], modulus=p) == G
