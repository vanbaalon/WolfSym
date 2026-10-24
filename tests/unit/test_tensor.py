"""Indexed tensors: slot symmetries, dummies, metrics and canonical forms, checked against
numeric components of random tensors that respect the declared symmetries."""

import random
from fractions import Fraction
from itertools import product

import pytest

import wolfsymb as ws
from wolfsymb.errors import UnsupportedDomainError
from wolfsymb.tensor import (antisymmetric, canonicalize_indices, index_space, riemann_symmetry, symmetric,
                             tensor_components, tensor_head)

D = ws.symbol("D")
L = index_space("L", dim=D)
a, b, c, d, e, f, g_, h = L.indices("a b c d e f g h")
R = tensor_head("R", [L] * 4, riemann_symmetry())
S = tensor_head("S", [L] * 2, symmetric(2))
A = tensor_head("A", [L] * 2, antisymmetric(2))
T = tensor_head("T", [L] * 2)
V = tensor_head("V", [L])
W = tensor_head("W", [L] * 3, antisymmetric(3))
g = L.metric


def test_slot_symmetries_and_dummies():
    assert canonicalize_indices(R(a, b, c, d) + R(b, a, c, d)).is_zero()
    assert canonicalize_indices(R(a, b, c, d) - R(c, d, a, b)).is_zero()
    assert (A(a, b) * S(-a, -b)).is_zero()
    assert (R(a, -a, b, c)).is_zero()
    assert (W(a, b, c) + W(b, c, a) - 2 * W(c, a, b)).is_zero()
    assert not (T(a, b) - T(b, a)).is_zero()
    assert R(a, b, c, d) * R(-a, -b, -c, -d) == R(e, f, c, d) * R(-e, -f, -c, -d)
    assert R(a, b, c, d) * R(-c, -d, -a, -b) == R(a, b, c, d) * R(-a, -b, -c, -d)
    assert V(a) * V(b) * T(-b, -a) == V(c) * V(d) * T(-c, -d)  # the two V commute
    assert (V(a) * V(b) * A(-a, -b)).is_zero()


def test_metric_delta_and_typed_zero():
    assert canonicalize_indices(g(a, b) * T(-b, c)) == T(a, c)
    assert str(canonicalize_indices(g(a, -a))) == "(D)"
    assert str(canonicalize_indices(L.delta(a, -a) * L.delta(b, -b))) == "(D^2)"
    zero = R(a, b, c, d) - R(a, b, c, d)
    assert zero.is_zero() and zero.free == R(a, b, c, d).free
    with pytest.raises(UnsupportedDomainError):
        T(a, b) + T(a, c)
    with pytest.raises(UnsupportedDomainError):
        T(a, b) * V(-a) * V(-a)
    with pytest.raises(UnsupportedDomainError):
        V(a) + 1


# ---------------------------------------------------------------- numeric property test

def _random_array(head, n, rng):
    shape = len(head.slots)
    X = {}
    for idx in product(range(n), repeat=shape):
        X[idx] = Fraction(rng.randint(-5, 5))
    out = {}
    for idx in product(range(n), repeat=shape):
        out[idx] = sum(s * X[tuple(idx[p[i]] for i in range(shape))] for p, s in head.group)
    def nest(prefix):
        if len(prefix) == shape:
            return out[tuple(prefix)]
        return [nest(prefix + [v]) for v in range(n)]
    return nest([])


def _random_monomial(rng):
    heads = [R, S, A, T, V, W]
    labels = list("abcdefgh")
    for _ in range(100):
        fs = rng.sample(heads, rng.randint(2, 3)) if rng.random() < 0.5 else [rng.choice(heads) for _ in range(rng.randint(2, 3))]
        slots = sum(len(hd.slots) for hd in fs)
        if slots > 8 or slots < 2:
            continue
        pool = labels[:]
        rng.shuffle(pool)
        npairs = rng.randint(1, slots // 2)
        seq = []
        for i in range(npairs):
            seq += [(pool[i], True), (pool[i], False)]
        seq += [(pool[npairs + i], rng.random() < 0.5) for i in range(slots - 2 * npairs)]
        rng.shuffle(seq)
        idx = [L.indices(nm) if up else -L.indices(nm) for nm, up in seq]
        expr, k = None, 0
        for hd in fs:
            factor = hd(*idx[k:k + len(hd.slots)])
            k += len(hd.slots)
            expr = factor if expr is None else expr * factor
        return expr
    return None


def _equivalent_rewrite(expr, rng):
    """The same monomial with symmetries applied, factors permuted and dummies renamed."""
    (cf, fs), = expr.terms
    sign = 1
    new = []
    for hd, idx in fs:
        p, s = rng.choice(hd.group)
        # apply: hd(idx) = s * hd(idx o p) as new slot i takes old slot p[i]
        new.append((hd, tuple(idx[p[i]] for i in range(len(idx)))))
        sign *= s
    rng.shuffle(new)
    names = {i.name for _, idx in new for i in idx}
    free = {i.name for i in expr.free}
    dummies = sorted(names - free)
    fresh = [x for x in "pqrstuvw" if x not in names][:len(dummies)]
    ren = dict(zip(dummies, fresh))
    out = None
    for hd, idx in new:
        args = [(L.indices(ren.get(i.name, i.name)) if i.up else -L.indices(ren.get(i.name, i.name))) for i in idx]
        fac = hd(*args)
        out = fac if out is None else out * fac
    return sign * out


@pytest.mark.parametrize("seed", range(40))
def test_canonical_form_keeps_components_and_identifies_rewrites(seed):
    rng = random.Random(seed)
    expr = _random_monomial(rng)
    if expr is None:
        pytest.skip("no monomial")
    n = 3
    arrays = {hd.name: _random_array(hd, n, rng) for hd in (R, S, A, T, V, W)}
    eye = [[int(i == j) for j in range(n)] for i in range(n)]
    can = canonicalize_indices(expr)
    assert tensor_components(can, arrays, n, eye) == tensor_components(expr, arrays, n, eye)
    other = _equivalent_rewrite(expr, rng)
    assert canonicalize_indices(other - expr).is_zero()
    assert tensor_components(other, arrays, n, eye) == tensor_components(expr, arrays, n, eye)


def test_quadratic_riemann_invariants():
    # All 105 full contractions of R R: with the mono-term symmetries alone there are exactly four
    # distinct nonzero scalars (R^2, Ric^2, Riem^2 and R_abcd R^acbd; the cyclic identity, a
    # multi-term identity, relates the last two).
    def matchings(slots):
        if not slots:
            yield []
            return
        for i in range(1, len(slots)):
            for rest in matchings(slots[1:i] + slots[i + 1:]):
                yield [(slots[0], slots[i])] + rest
    forms, zero = set(), 0
    for m in matchings(list(range(8))):
        idx = [None] * 8
        for k, (p, q) in enumerate(m):
            x = L.indices("pqrs"[k])
            idx[p], idx[q] = x, -x
        can = canonicalize_indices(R(*idx[:4]) * R(*idx[4:]))
        if not can.terms:
            zero += 1
            continue
        (cf, fs), = can.terms
        forms.add(tuple((hd.name, tuple((i.name, i.up) for i in ix)) for hd, ix in fs))
    assert (zero, len(forms)) == (45, 4)
