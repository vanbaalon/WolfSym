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


# ---------------------------------------------------------------- multi-term identities (L2)

from wolfsymb.tensor import cyclic_identity, tensor_reduce


def _matchings(slots):
    if not slots:
        yield []
        return
    for i in range(1, len(slots)):
        for rest in _matchings(slots[1:i] + slots[i + 1:]):
            yield [(slots[0], slots[i])] + rest


def _riemann_scalars(space, head, n_factors):
    seen = {}
    for m in _matchings(list(range(4 * n_factors))):
        idx = [None] * (4 * n_factors)
        for k, (p, q) in enumerate(m):
            x = space.indices(f"i{k}")
            idx[p], idx[q] = x, -x
        expr = None
        for r in range(n_factors):
            fac = head(*idx[4 * r:4 * r + 4])
            expr = fac if expr is None else expr * fac
        can = canonicalize_indices(expr)
        if can.terms:
            seen.setdefault(str(can).lstrip("-"), can)
    return list(seen.values())


def _independent(dim, n_factors):
    space = index_space("L", dim=dim)
    head = tensor_head("R", [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
    mons = _riemann_scalars(space, head, n_factors)
    total = mons[0]
    for x in mons[1:]:
        total = total + x
    return len(mons), len(tensor_reduce(total, return_basis=True)[1])


def test_riemann_invariant_counts():
    # Fulling, King, Wybourne and Cummins (1992): 3 quadratic and 8 cubic scalars in generic
    # dimension, 6 cubic in four dimensions; the Weyl tensor vanishes in 3 dimensions.
    assert _independent(D, 2) == (4, 3)
    assert _independent(D, 3) == (13, 8)
    assert _independent(4, 2)[1] == 3 and _independent(3, 2)[1] == 2 and _independent(2, 2)[1] == 1
    assert _independent(4, 3)[1] == 6


def _lanczos(space, head):
    from fractions import Fraction
    g = space.metric
    a, b, c, d, e, f, p, q, r, s = space.indices("a b c d e f p q r s")
    ric = lambda i, j, k: head(k, i, -k, j)
    return (head(r, s, -r, -s) * ric(-a, -b, c) - 2 * ric(-a, -c, d) * ric(c, -b, e)
            - 2 * head(-a, -c, -b, -d) * ric(c, d, e) + head(-a, -c, -d, -e) * head(-b, c, d, e)
            - Fraction(1, 4) * g(-a, -b) * (head(p, q, -p, -q) * head(r, s, -r, -s)
                                             - 4 * ric(-c, -d, e) * ric(c, d, f) + head(c, d, e, f) * head(-c, -d, -e, -f)))


def _curvature(n, rng):
    """A random algebraic curvature tensor: sums of Kulkarni-Nomizu products of symmetric matrices."""
    def sym():
        m = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
        return [[m[i][j] + m[j][i] for j in range(n)] for i in range(n)]
    out = [[[[Fraction(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for _ in range(2):
        h, k = sym(), sym()
        for i, j, l, m in product(range(n), repeat=4):
            out[i][j][l][m] += h[i][l] * k[j][m] + h[j][m] * k[i][l] - h[i][m] * k[j][l] - h[j][l] * k[i][m]
    return out


def test_lanczos_tensor_vanishes_in_four_dimensions():
    for dim, zero in ((4, True), (5, False), (D, False)):
        space = index_space("L", dim=dim)
        head = tensor_head("R", [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
        assert (not tensor_reduce(_lanczos(space, head)).terms) == zero
    space = index_space("L", dim=4)
    head = tensor_head("R", [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
    rng = random.Random(3)
    eye = [[int(i == j) for j in range(4)] for i in range(4)]
    comps = tensor_components(_lanczos(space, head), {"R": _curvature(4, rng)}, 4, eye)
    assert all(v == 0 for v in comps.values())


@pytest.mark.parametrize("dim", [2, 3, 4])
def test_reduced_forms_agree_numerically(dim):
    rng = random.Random(dim)
    space = index_space("L", dim=dim)
    head = tensor_head("R", [space] * 4, riemann_symmetry(), identities=[cyclic_identity()])
    mons = _riemann_scalars(space, head, 2)
    expr = None
    for x in mons:
        term = rng.randint(-4, 4) * x
        expr = term if expr is None else expr + term
    reduced = tensor_reduce(expr)
    eye = [[int(i == j) for j in range(dim)] for i in range(dim)]
    arrays = {"R": _curvature(dim, rng)}
    assert tensor_components(reduced, arrays, dim, eye) == tensor_components(expr, arrays, dim, eye)


# ---------------------------------------------------------------- bases (FKWC) and a numeric oracle

import string

import numpy as np

from wolfsymb.errors import ConventionRequiredError
from wolfsymb.tensor import (TensorExpr, check_certificate, covariant_derivative, levi_civita, riemann_tensor,
                             tensor_basis)
from wolfsymb.tensor import _contractions, _derivative_head


def test_fkwc_riemann_bases():
    # Fulling, King, Wybourne and Cummins (1992): 3, 8, 26 scalars of degree 2, 3, 4 in generic
    # dimension; 6 cubic and 13 quartic in four dimensions (PLAN-V4 F1).
    for dim, counts in ((D, (3, 8, 26)), (4, (3, 6, 13))):
        space = index_space("L", dim=dim)
        Rm = riemann_tensor(space)
        assert tuple(len(tensor_basis([Rm] * k)) for k in (2, 3, 4)) == counts


def test_fkwc_weight_graded_bases():
    # Scalars of weight 2..6 in the curvature and its covariant derivatives (R = 2, nabla = 1):
    # 1, 0, 4, 0, 17 in generic dimension (PLAN-V4 F1b), 15 at weight 6 in four dimensions and 16
    # in five (the cubic Lovelock density vanishes below six dimensions).
    space = index_space("L", dim=D)
    Rm = riemann_tensor(space)
    assert [len(tensor_basis(Rm, weight=w)) for w in range(2, 7)] == [1, 0, 4, 0, 17]
    for dim, count in ((4, 15), (5, 16)):
        assert len(tensor_basis(riemann_tensor(index_space("L", dim=dim)), weight=6)) == count


def _kulkarni_nomizu(n, rng):
    """A random algebraic curvature tensor (integer components): sums of Kulkarni-Nomizu products."""
    out = np.zeros((n,) * 4, dtype=np.int64)
    for _ in range(3):
        h = rng.integers(-2, 3, (n, n))
        k = rng.integers(-2, 3, (n, n))
        h, k = h + h.T, k + k.T
        out += (np.einsum("il,jm->ijlm", h, k) + np.einsum("jm,il->ijlm", h, k)
                - np.einsum("im,jl->ijlm", h, k) - np.einsum("jl,im->ijlm", h, k))
    return out


def _scalar_value(fs, arr):
    letters = {}
    subs = ["".join(letters.setdefault(x.name, string.ascii_letters[len(letters)]) for x in idx) for _, idx in fs]
    return int(np.einsum(",".join(subs) + "->", *[arr] * len(fs), optimize=True))


def _rank(rows):
    m = [[Fraction(v) for v in r] for r in rows]
    rk = 0
    for col in range(len(m[0])):
        piv = next((r for r in range(rk, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for r in range(len(m)):
            if r != rk and m[r][col] != 0:
                q = m[r][col] / m[rk][col]
                m[r] = [x - q * y for x, y in zip(m[r], m[rk])]
        rk += 1
    return rk


@pytest.mark.parametrize("dim,degree,count", [(3, 3, 3), (4, 3, 6), (4, 4, 13), (8, 4, 26)])
def test_bases_match_the_rank_of_numeric_invariants(dim, degree, count):
    # Independent of the identities: the rank of all contractions evaluated on random algebraic
    # curvature tensors in dimension n equals the number of independent invariants (in dimension
    # 8 no dimension-dependent identity reaches degree 4, so this is the generic count).
    space = index_space("L", dim=dim)
    Rm = riemann_tensor(space)
    mons = _contractions([Rm] * degree, ())
    rng = np.random.default_rng(dim * 10 + degree)
    rows = []
    for _ in range(len(mons) + 8):
        arr = _kulkarni_nomizu(dim, rng)
        rows.append([_scalar_value(fs, arr) for fs in mons])
    assert _rank(rows) == count
    if (dim, degree) != (4, 4):  # computed in test_fkwc_riemann_bases
        assert len(tensor_basis([Rm] * degree)) == count


# ---------------------------------------------------------------- covariant derivatives

def _pmul(p, q, deg):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            if sum(m) <= deg:
                out[m] = out.get(m, 0) + c1 * c2
    return {m: v for m, v in out.items() if v}


def _padd(*ps):
    out = {}
    for p in ps:
        for m, v in p.items():
            out[m] = out.get(m, 0) + v
    return {m: v for m, v in out.items() if v}


def _pscale(p, s):
    return {m: v * s for m, v in p.items()}


def _pdiff(p, i):
    return {m[:i] + (m[i] - 1,) + m[i + 1:]: v * m[i] for m, v in p.items() if m[i]}


def _ptrunc(p, deg):
    return {m: v for m, v in p.items() if sum(m) <= deg}


def _metric_jets(n, rng, deg=4):
    """Components at the origin (all indices down) of R, nabla R and nabla nabla R for a random
    polynomial metric with g(0) = 1, computed from Christoffel symbols with truncated Taylor
    polynomials; the curvature convention is checked against [nabla_a, nabla_b] w_c = R_abc^d w_d."""
    zero = (0,) * n
    one = {zero: Fraction(1)}
    mons = [m for m in product(range(deg + 1), repeat=n) if 1 <= sum(m) <= deg]
    gm = {}
    for i in range(n):
        for j in range(i, n):
            p = {m: Fraction(rng.randint(-2, 2), rng.randint(1, 3)) for m in rng.sample(mons, 12)}
            gm[i, j] = gm[j, i] = _padd(p, one) if i == j else p
    hm = {k: _padd(v, _pscale(one, -1)) if k[0] == k[1] else v for k, v in gm.items()}
    ginv = {(i, j): (dict(one) if i == j else {}) for i in range(n) for j in range(n)}
    term = dict(ginv)
    for _ in range(deg):
        term = {(i, j): _padd(*[_pscale(_pmul(term[i, k], hm[k, j], deg), -1) for k in range(n)])
                for i in range(n) for j in range(n)}
        ginv = {k: _padd(ginv[k], term[k]) for k in ginv}
    dg = {(k, i, j): _pdiff(gm[i, j], k) for k in range(n) for i in range(n) for j in range(n)}
    G = {(l, i, j): _pscale(_padd(*[_pmul(ginv[l, k], _padd(dg[i, k, j], dg[j, k, i], _pscale(dg[k, i, j], -1)), deg - 1)
                                    for k in range(n)]), Fraction(1, 2))
         for l in range(n) for i in range(n) for j in range(n)}

    def cov(Tc, rank, dd):
        out = {}
        for k in range(n):
            for idx in product(range(n), repeat=rank):
                parts = [_pdiff(Tc[idx], k)]
                for s in range(rank):
                    for l in range(n):
                        parts.append(_pscale(_pmul(G[l, k, idx[s]], Tc[idx[:s] + (l,) + idx[s + 1:]], dd), -1))
                out[(k,) + idx] = _ptrunc(_padd(*parts), dd)
        return out

    Rup = {}
    for i, j, k, l in product(range(n), repeat=4):
        parts = [_pdiff(G[l, i, k], j), _pscale(_pdiff(G[l, j, k], i), -1)]
        for m in range(n):
            parts += [_pmul(G[m, i, k], G[l, j, m], deg - 2), _pscale(_pmul(G[m, j, k], G[l, i, m], deg - 2), -1)]
        Rup[i, j, k, l] = _ptrunc(_padd(*parts), deg - 2)
    Rd = {(i, j, k, l): _ptrunc(_padd(*[_pmul(Rup[i, j, k, m], gm[m, l], deg - 2) for m in range(n)]), deg - 2)
          for i, j, k, l in product(range(n), repeat=4)}
    w = {(k,): {zero: Fraction(rng.randint(-3, 3)), **{tuple(int(i == j) for j in range(n)): Fraction(rng.randint(-3, 3))
                                                       for i in range(n)}} for k in range(n)}
    ddw = cov(cov(w, 1, deg - 1), 2, deg - 2)
    for i, j, k in product(range(n), repeat=3):
        lhs = _padd(ddw[i, j, k], _pscale(ddw[j, i, k], -1)).get(zero, 0)
        assert lhs == sum(Rup[i, j, k, l].get(zero, 0) * w[(l,)].get(zero, 0) for l in range(n))
    dR = cov(Rd, 4, deg - 3)
    ddR = cov(dR, 5, deg - 4)

    def nested(Tc, rank, prefix=()):
        if len(prefix) == rank:
            return Tc[prefix].get(zero, Fraction(0))
        return [nested(Tc, rank, prefix + (i,)) for i in range(n)]
    return {"R": nested(Rd, 4), "∇R": nested(dR, 5), "∇∇R": nested(ddR, 6)}


def _negated(x):
    return [_negated(y) for y in x] if isinstance(x, list) else -x


def test_bianchi_identities_and_commutators():
    space = index_space("L", dim=D)
    Rm = riemann_tensor(space)
    p, q, r, s, t = space.indices("p q r s t")
    ric = lambda i, j, k: Rm(k, i, -k, j)
    # second Bianchi identity and its contractions
    assert not tensor_reduce(covariant_derivative(Rm(-p, -q, -r, -s), -t) + covariant_derivative(Rm(-q, -t, -r, -s), -p)
                             + covariant_derivative(Rm(-t, -p, -r, -s), -q)).terms
    contracted = covariant_derivative(ric(p, -q, r), -p) - covariant_derivative(Rm(s, r, -s, -r), -q) / 2
    assert not tensor_reduce(contracted).terms
    twice = (covariant_derivative(covariant_derivative(ric(p, q, r), -q), -p)
             - covariant_derivative(covariant_derivative(Rm(s, r, -s, -r), -t), t) / 2)
    assert not tensor_reduce(twice).terms
    # the commutator: nabla_c nabla_a R^c_b - nabla_a nabla_c R^c_b is quadratic in the curvature
    comm = (covariant_derivative(covariant_derivative(ric(r, -q, t), -s), -r)
            - covariant_derivative(covariant_derivative(ric(r, -q, t), -r), -s))
    red = tensor_reduce(comm)
    assert red.terms and all(len(fs) == 2 and all(h is Rm for h, _ in fs) for _, fs in red.terms)


@pytest.mark.parametrize("seed", range(3))
def test_derivative_normal_forms_agree_with_a_metric(seed):
    # Normal forms in the weight-4 sector with two free indices agree with the components of a
    # random metric; negating the curvature (the opposite commutator sign) breaks the explicit
    # commutator, so the convention is tested too.
    rng = random.Random(seed)
    space = index_space("L", dim=D)
    Rm = riemann_tensor(space)
    p, q, r, s = space.indices("p q r s")
    arrays = _metric_jets(3, rng)
    eye = [[int(i == j) for j in range(3)] for i in range(3)]
    mons = [fs for heads in ([Rm, Rm], [_derivative_head(_derivative_head(Rm, space), space)])
            for fs in _contractions(heads, (-p, -q))]
    expr = TensorExpr._make([(ws.number(rng.choice([-3, -2, -1, 1, 2, 3])), fs) for fs in mons])
    red = tensor_reduce(expr)
    assert len(red.terms) < len(expr.terms)
    assert tensor_components(red, arrays, 3, eye) == tensor_components(expr, arrays, 3, eye)
    comm = (covariant_derivative(covariant_derivative(Rm(s, r, -s, -q), -r), -p)
            - covariant_derivative(covariant_derivative(Rm(s, r, -s, -q), -p), -r))
    red = tensor_reduce(comm)
    assert tensor_components(red, arrays, 3, eye) == tensor_components(comm, arrays, 3, eye)
    flipped = {k: _negated(v) for k, v in arrays.items()}
    assert tensor_components(red, flipped, 3, eye) != tensor_components(comm, flipped, 3, eye)


# ---------------------------------------------------------------- certificates

def test_certificates_are_checked():
    space = index_space("L", dim=4)
    Rm = riemann_tensor(space)
    p, q, r, s = space.indices("p q r s")
    x = Rm(p, q, r, s) * Rm(-p, -r, -q, -s)
    res = tensor_reduce(x, certify=True)
    assert res["trust"] == "certified" and res["value"] == Rm(p, q, r, s) * Rm(-p, -q, -r, -s) / 2
    assert check_certificate(x, res["value"], res["certificate"])
    c0, fs0, desc0 = res["certificate"][0]
    assert not check_certificate(x, res["value"], [(2 * c0, fs0, desc0)] + res["certificate"][1:])
    assert not check_certificate(x, res["value"], [(c0, fs0, ("identity", 0, 7))] + res["certificate"][1:])
    # dimension-dependent instances are certified too: the Lanczos tensor in four dimensions
    lan = tensor_reduce(_lanczos(space, Rm), certify=True)
    assert not lan["value"].terms and any(d[0] == "dimension" for _, _, d in lan["certificate"])


# ---------------------------------------------------------------- Levi-Civita and subspaces

def test_levi_civita():
    L3 = index_space("L3", dim=3)
    p, q, r, s = L3.indices("p q r s")
    eps = levi_civita(L3, signature=1)
    S3 = tensor_head("S3", [L3] * 2, symmetric(2))
    assert canonicalize_indices(eps(p, q, r) * eps(-p, -q, -r)) == 6
    assert canonicalize_indices(eps(p, q, r) * eps(-p, -q, -s)) == 2 * L3.delta(r, -s)
    assert (eps(p, q, r) * S3(-p, -q)).is_zero()
    M = index_space("M", dim=4)
    i, j, k, l = M.indices("i j k l")
    assert canonicalize_indices(levi_civita(M, signature=-1)(i, j, k, l) * M.epsilon(-i, -j, -k, -l)) == -24
    with pytest.raises(ConventionRequiredError):
        levi_civita(L3)
    # eps^{pqr} eps_{stu} against components with a Lorentzian metric in 3 dimensions
    N = index_space("N", dim=3)
    x, y, z, u = N.indices("x y z u")
    en = levi_civita(N, signature=-1)
    V3 = tensor_head("V3", [N])
    expr = en(x, y, z) * en(-x, -y, -u) * V3(u)
    lor = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]]
    arrays = {"V3": [2, -1, 3]}
    assert tensor_components(canonicalize_indices(expr), arrays, 3, lor) == tensor_components(expr, arrays, 3, lor)
    # Schouten identity in two dimensions: antisymmetrisation over three indices vanishes
    L2 = index_space("L2", dim=2)
    x2, y2, z2 = L2.indices("x y z")
    e2 = levi_civita(L2, signature=1)
    V2 = tensor_head("V2", [L2])
    assert not tensor_reduce(e2(-x2, -y2) * V2(-z2) + e2(-y2, -z2) * V2(-x2) + e2(-z2, -x2) * V2(-y2)).terms


def test_subspaces():
    space = index_space("L", dim=D)
    occ = space.subspace("o", ws.symbol("No"))
    vir = space.subspace("v", ws.symbol("Nv"))
    i, j = occ.indices("i j")
    A, B = vir.indices("A B")
    p, q = space.indices("p q")
    fock = tensor_head("f", [space, space], symmetric(2))
    t = tensor_head("t", [occ, vir])
    assert canonicalize_indices(space.delta(i, -A)) == 0           # disjoint siblings
    assert canonicalize_indices(space.delta(i, -i)) == ws.symbol("No")
    assert canonicalize_indices(space.delta(p, -p)) == D
    # a parent label contracted with a subspace label sums over the subspace
    assert t(occ.indices("p"), B) * fock(-p, -A) == t(i, B) * fock(-i, -A)
    # a delta that would put a parent index into a subspace slot stays (a projector)
    proj = canonicalize_indices(space.delta(p, -i) * t(i, B))
    assert len(proj.terms[0][1]) == 2
    assert canonicalize_indices(space.delta(q, -p) * t(i, B) * fock(-i, p)) == canonicalize_indices(t(i, B) * fock(-i, q))
    with pytest.raises(UnsupportedDomainError):
        t(p, B)                                                     # a parent index in a subspace slot
