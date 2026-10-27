"""``galois_group``: the Galois group of an irreducible polynomial over Q of degree <= 7 (core plan C1b).

>>> from wolfsymb import parse
>>> from wolfsymb.galois import galois_group
>>> galois_group(parse("x^5 - 5*x + 12"))
TransitiveGroup(5, 3)

The result is a :class:`GaloisGroup` that names the group by its transitive-group number ``TransitiveGroup(n, k)``
(the numbering of the Butler-McKay / Hulpke tables, as used by GAP and the LMFDB), with its order, a readable name,
whether it is solvable, and generators as permutations of the roots in Mathematica's ``Root`` order. (Mathematica 15
has the symbol ``GaloisGroup`` but no implementation, so there is no reference output; the groups were checked
against the discriminant, the Frobenius cycle types and known examples, see tests/unit/test_galois.py.)

**Method.** (1) Frobenius/Chebotarev filter: for primes p with f squarefree mod p, the degrees of the irreducible
factors of f mod p (distinct-degree factorisation) give a cycle type of the group; every candidate group must
contain all the observed types, which already decides most cases; the types seen are a rigorous lower bound.
(2) Stauduhar's relative-resolvent descent, in the form of a containment test: for a candidate transitive group H
of S_n take an invariant F_H (a sum over H of a monomial x^a, with exponent vector a chosen so that the stabiliser
of F_H is exactly H); the group G of f lies in a conjugate of H iff some F_H(tau x) (tau over the cosets S_n/H) is
an integer, tested on roots computed to a precision determined from a root bound. The candidates are tried by
increasing order, so the first success is G. (3) When two values F_H(tau x) coincide (a resolvent with a repeated
root), a Tschirnhaus transformation y = g(x) with a small integer polynomial g is applied to the roots until they
are distinct (Cohen, A Course in Computational Algebraic Number Theory, GTM 138, section 6.3). A_n and S_n are
decided by the discriminant being a square. The integrality test is numerical with a margin of more than 20 digits
and is cross-checked against the Frobenius cycle types (a contradiction raises an error).

**Credits.** Stauduhar, The determination of Galois groups, Math. Comp. 27 (1973); Soicher and McKay, Computing
Galois groups over the rationals, J. Number Theory 20 (1985); Geissler and Kluners, Galois group computation for
rational polynomials, J. Symbolic Comput. 30 (2000); Cohen, GTM 138, section 6.3; Dummit, Solving solvable quintics,
Math. Comp. 57 (1991) for the F20 test. The tables of transitive groups of degree <= 7 are reconstructed from their
generators (Butler and McKay, The transitive groups of degree up to eleven, 1983; numbering as in the LMFDB).
Reimplemented from the papers; no PARI/GAP code is used. Complexity: n!/|H| resolvent values of |H| monomials each
per candidate H (at most 720 x 7 terms for n <= 7), plus O(p^2 log p) per prime for the factorisation pattern.
"""

from __future__ import annotations

import itertools
import random
from math import log10

from . import api
from .errors import UnsupportedDomainError


def _keep_mp_precision(fn):
    """The resolvent and PSLQ code sets mpmath.mp.dps; restore the caller's precision afterwards."""
    import functools
    import mpmath

    @functools.wraps(fn)
    def wrapper(*args, **kw):
        prec = mpmath.mp.prec
        try:
            return fn(*args, **kw)
        finally:
            mpmath.mp.prec = prec
    return wrapper

__all__ = ["galois_group", "GaloisGroup", "transitive_group", "SCRIPT_FUNCTIONS"]


# ------------------------------------------------------------------------------------------------ groups

def _cyc(n, *cycles):
    p = list(range(n))
    for c in cycles:
        for i, a in enumerate(c):
            p[a] = c[(i + 1) % len(c)]
    return tuple(p)


def _closure(gens):
    n = len(gens[0])
    idp = tuple(range(n))
    seen = {idp}
    frontier = [idp]
    while frontier:
        nxt = []
        for g in frontier:
            for h in gens:
                c = tuple(h[g[i]] for i in range(n))
                if c not in seen:
                    seen.add(c)
                    nxt.append(c)
        frontier = nxt
    return seen


def _affine(m, a, b):
    return tuple((a * i + b) % m for i in range(m))


def _wreath(kind):
    """Subgroups of S3 wr 2 on 0..2 | 3..5: 'all' (72), 'even' (36, sgn a sgn b = 1), 'twist' (36, sgn a sgn b = (-1)^eps)."""
    swap = (3, 4, 5, 0, 1, 2)
    base = [_cyc(6, (0, 1, 2)), _cyc(6, (3, 4, 5)), _cyc(6, (0, 1)), _cyc(6, (3, 4))]
    if kind == "all":
        return base + [swap]
    if kind == "even":
        return [base[0], base[1], _cyc(6, (0, 1), (3, 4)), swap]
    return [base[0], base[1], tuple(swap[_cyc(6, (0, 1))[i]] for i in range(6)), _cyc(6, (0, 1), (3, 4))]


def _pgl25(full):
    # points 0..4 and infinity = 5; x -> x + 1, x -> -1/x (and x -> 2x)
    def perm(f):
        return tuple(f(i) for i in range(6))
    inf = 5
    t = perm(lambda x: inf if x == inf else (x + 1) % 5)
    inv = perm(lambda x: 0 if x == inf else (inf if x == 0 else (-pow(x, -1, 5)) % 5))
    g = [t, inv]
    if full:
        g.append(perm(lambda x: inf if x == inf else (2 * x) % 5))
    return g


def _s4_edges():
    pairs = list(itertools.combinations(range(4), 2))
    idx = {p: i for i, p in enumerate(pairs)}

    def act(s):
        return tuple(idx[tuple(sorted((s[a], s[b])))] for a, b in pairs)
    return [act((1, 2, 3, 0)), act((1, 0, 2, 3))]


def _fano():
    lines = {frozenset(((i) % 7, (i + 1) % 7, (i + 3) % 7)) for i in range(7)}
    gens = []
    for p in itertools.permutations(range(7)):
        if all(frozenset(p[x] for x in ln) in lines for ln in lines):
            gens.append(p)
    return gens


def _group_gens(n, k):
    if n == 2:
        return [(1, 0)]
    if n == 3:
        return [[_cyc(3, (0, 1, 2))], [_cyc(3, (0, 1, 2)), _cyc(3, (0, 1))]][k - 1]
    if n == 4:
        return [[_cyc(4, (0, 1, 2, 3))], [_cyc(4, (0, 1), (2, 3)), _cyc(4, (0, 2), (1, 3))],
                [_cyc(4, (0, 1, 2, 3)), _cyc(4, (0, 2))], [_cyc(4, (0, 1, 2)), _cyc(4, (0, 1), (2, 3))],
                [_cyc(4, (0, 1, 2, 3)), _cyc(4, (0, 1))]][k - 1]
    if n == 5:
        return [[_affine(5, 1, 1)], [_affine(5, 1, 1), _affine(5, 4, 0)], [_affine(5, 1, 1), _affine(5, 2, 0)],
                [_cyc(5, (0, 1, 2, 3, 4)), _cyc(5, (0, 1, 2))], [_cyc(5, (0, 1, 2, 3, 4)), _cyc(5, (0, 1))]][k - 1]
    if n == 6:
        c6 = lambda *c: _cyc(6, *c)  # noqa: E731
        rot = [c6((0, 2, 1, 3)), c6((2, 4, 3, 5))]                  # octahedron vertices +-x, +-y, +-z
        return [
            [c6((0, 1, 2, 3, 4, 5))],
            [c6((0, 2, 4), (1, 3, 5)), c6((0, 3), (1, 2), (4, 5))],
            [c6((0, 3), (1, 2), (4, 5)), c6((0, 1, 2, 3, 4, 5))],
            [c6((0, 3), (1, 4)), c6((0, 2, 4), (1, 3, 5))],
            [c6((0, 3), (1, 4), (2, 5)), c6((1, 3, 5))],
            [c6((0, 2, 4), (1, 3, 5)), c6((2, 5))],
            _s4_edges(),
            rot,
            _wreath("even"),
            _wreath("twist"),
            rot + [c6((0, 1), (2, 3), (4, 5))],
            _pgl25(False),
            _wreath("all"),
            _pgl25(True),
            [c6((0, 1, 2)), c6((1, 2, 3, 4, 5))],
            [c6((0, 1, 2, 3, 4, 5)), c6((0, 1))],
        ][k - 1]
    if n == 7:
        c7 = lambda *c: _cyc(7, *c)  # noqa: E731
        return [[_affine(7, 1, 1)], [_affine(7, 1, 1), _affine(7, 6, 0)], [_affine(7, 1, 1), _affine(7, 2, 0)],
                [_affine(7, 1, 1), _affine(7, 3, 0)], _fano(),
                [c7((0, 1, 2, 3, 4, 5, 6)), c7((0, 1, 2))], [c7((0, 1, 2, 3, 4, 5, 6)), c7((0, 1))]][k - 1]
    raise UnsupportedDomainError("galois_group: degree 2 to 7 only")


# (order, readable name, solvable)
_INFO = {
    2: [(2, "C2", True)],
    3: [(3, "C3", True), (6, "S3", True)],
    4: [(4, "C4", True), (4, "V4", True), (8, "D4", True), (12, "A4", True), (24, "S4", True)],
    5: [(5, "C5", True), (10, "D5", True), (20, "F20", True), (60, "A5", False), (120, "S5", False)],
    6: [(6, "C6", True), (6, "S3 (regular)", True), (12, "D6 = S3 x C2", True), (12, "A4", True),
        (18, "S3 x C3", True), (24, "A4 x C2", True), (24, "S4 (6d, edges of a tetrahedron)", True),
        (24, "S4 (6c, rotations of the cube)", True), (36, "S3 x S3", True), (36, "3^2:4", True),
        (48, "S4 x C2", True), (60, "A5 = PSL(2,5)", False), (72, "S3 wr C2 = 3^2:D4", True),
        (120, "S5 = PGL(2,5)", False), (360, "A6", False), (720, "S6", False)],
    7: [(7, "C7", True), (14, "D7", True), (21, "F21", True), (42, "F42", True), (168, "PSL(3,2)", False),
        (2520, "A7", False), (5040, "S7", False)],
}
_COUNT = {2: 1, 3: 2, 4: 5, 5: 5, 6: 16, 7: 7}

_elements: dict = {}
_cycle_types: dict = {}


def _elems(n, k):
    key = (n, k)
    if key not in _elements:
        if (n, k) in ((7, 6), (7, 7)) or (n, k) in ((6, 15), (6, 16)):
            pass
        _elements[key] = _closure(_group_gens(n, k))
    return _elements[key]


def _perm_cycle_type(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen:
            c, j = 0, i
            while j not in seen:
                seen.add(j)
                j = p[j]
                c += 1
            out.append(c)
    return tuple(sorted(out, reverse=True))


def _types(n, k):
    if (n, k) not in _cycle_types:
        _cycle_types[(n, k)] = {_perm_cycle_type(p) for p in _elems(n, k)}
    return _cycle_types[(n, k)]


def _is_even_type(t):
    return (sum(t) - len(t)) % 2 == 0


class GaloisGroup:
    """A transitive group ``TransitiveGroup(degree, index)`` as the Galois group of a polynomial."""

    def __init__(self, degree, index, cycle_types=(), tschirnhaus=False):
        self.degree = degree
        self.index = index
        self.order, self.name, self.solvable = _INFO[degree][index - 1]
        self.observed_cycle_types = tuple(sorted(cycle_types, reverse=True))
        self.used_tschirnhaus = tschirnhaus

    def generators(self):
        """Generators as permutations of 1..n (images of 1..n), roots in Mathematica's Root order."""
        return [tuple(i + 1 for i in g) for g in _group_gens(self.degree, self.index)]

    def is_solvable(self):
        return self.solvable

    def is_abelian(self):
        gens = _group_gens(self.degree, self.index)
        return all(tuple(a[b[i]] for i in range(self.degree)) == tuple(b[a[i]] for i in range(self.degree))
                   for a in gens for b in gens)

    def __repr__(self):
        return f"TransitiveGroup({self.degree}, {self.index})"

    __str__ = __repr__

    def __eq__(self, o):
        return isinstance(o, GaloisGroup) and (self.degree, self.index) == (o.degree, o.index)

    def __hash__(self):
        return hash((self.degree, self.index))


def transitive_group(n: int, k: int) -> GaloisGroup:
    """The transitive group ``TransitiveGroup(n, k)`` (n <= 7)."""
    if n not in _COUNT or not 1 <= k <= _COUNT[n]:
        raise UnsupportedDomainError(f"no transitive group ({n}, {k}) in the tables (degree <= 7)")
    return GaloisGroup(n, k)


# ------------------------------------------------------------------------------------------------ mod p

def _pmul(a, b, f, p):
    """a b mod (f, p); f monic, low-to-high lists."""
    n = len(f) - 1
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    for i in range(len(r) - 1, n - 1, -1):
        c = r[i]
        if c:
            for j in range(n + 1):
                r[i - n + j] = (r[i - n + j] - c * f[j]) % p
    r = r[:n]
    return r + [0] * (n - len(r))


def _pgcd(a, b, p):
    a, b = _trim(a), _trim(b)
    while b:
        inv = pow(b[-1], -1, p)
        b = [(c * inv) % p for c in b]
        while len(a) >= len(b) and a:
            c = a[-1]
            sh = len(a) - len(b)
            for j, y in enumerate(b):
                a[sh + j] = (a[sh + j] - c * y) % p
            a = _trim(a)
        a, b = b, a
    return a


def _trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def _frobenius_type(cs, p):
    """Degrees of the irreducible factors of cs mod p (distinct-degree factorisation); None if not squarefree."""
    f = [c % p for c in cs]
    if f[-1] == 0:
        return None
    inv = pow(f[-1], -1, p)
    f = [(c * inv) % p for c in f]
    n = len(f) - 1
    df = _trim([(i * f[i]) % p for i in range(1, n + 1)])
    if not df or len(_pgcd(f, df, p)) > 1:
        return None
    x = [0, 1] + [0] * (n - 2) if n > 1 else [(-f[0]) % p]
    xp = x
    types = []
    rest = f
    for d in range(1, n + 1):
        if len(rest) - 1 < 2 * d:
            if len(rest) > 1:
                types.append(len(rest) - 1)
            break
        # xp = x^(p^d) mod f
        xp = _powmod(xp, p, f, p)
        diff = [(xp[i] - (x[i] if i < len(x) else 0)) % p for i in range(n)]
        g = _pgcd(list(f), diff, p) if any(diff) else list(f)
        g = _pgcd(rest, g, p) if len(g) > 1 else [1]
        k = (len(g) - 1) // d
        if k:
            types += [d] * k
            q, r = _pdivmod(rest, g, p)
            rest = q
    return tuple(sorted(types, reverse=True))


def _powmod(a, e, f, p):
    r = [1] + [0] * (len(f) - 2)
    base = a
    while e:
        if e & 1:
            r = _pmul(r, base, f, p)
        base = _pmul(base, base, f, p)
        e >>= 1
    return r


def _pdivmod(a, b, p):
    a = list(a)
    inv = pow(b[-1], -1, p)
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(_trim(a)) >= len(b):
        a = _trim(a)
        sh = len(a) - len(b)
        c = (a[-1] * inv) % p
        q[sh] = c
        for j, y in enumerate(b):
            a[sh + j] = (a[sh + j] - c * y) % p
    return _trim(q), _trim(a)


def _primes(limit):
    out = []
    for m in range(2, limit):
        if all(m % q for q in range(2, int(m ** 0.5) + 1)):
            out.append(m)
    return out


def frobenius_cycle_types(cs, count: int = 60):
    """The set of cycle types of Frobenius elements seen for the first primes (a subset of the cycle types of the group)."""
    types = set()
    seen = 0
    for p in _primes(2000):
        t = _frobenius_type(cs, p)
        if t is None:
            continue
        types.add(t)
        seen += 1
        if seen >= count:
            break
    return types


# ------------------------------------------------------------------------------------------------ resolvents

def _poly_int(poly, x=None):
    """Integer coefficients, low to high, of an irreducible polynomial (primitive part)."""
    from fractions import Fraction
    from math import lcm
    from .algebraic import _poly_coeffs
    qs = [Fraction(c) for c in _poly_coeffs(poly, x)]
    den = 1
    for q in qs:
        den = lcm(den, q.denominator)
    cs = [int(q * den) for q in qs]
    from math import gcd
    g = 0
    for c in cs:
        g = gcd(g, abs(c))
    return [c // g for c in cs] if g > 1 else cs


def _disc_is_square(cs):
    from .toradicals import _disc
    d = _disc(cs)
    if d == 0:
        raise UnsupportedDomainError("galois_group: the polynomial has a repeated root")
    if d < 0:
        return False
    from math import isqrt
    return isqrt(d) ** 2 == d


def _cosets(n, k):
    """(exponent vector a, list of coset-representative permutations): Stab(F_H) = H exactly."""
    key = ("cos", n, k)
    if key in _elements:
        return _elements[key]
    H = _elems(n, k)
    allp = list(itertools.permutations(range(n)))
    nco = len(allp) // len(H)
    rng = random.Random(1234 + 10 * n + k)
    for attempt in range(400):
        a = tuple(rng.sample(range(n + 2), n)) if attempt % 2 == 0 else tuple(rng.randrange(0, n) for _ in range(n))

        def mono(s):
            sinv = [0] * n
            for i, v in enumerate(s):
                sinv[v] = i
            return tuple(a[sinv[j]] for j in range(n))
        seen, reps, keys = set(), [], set()
        for s in allp:
            if s in seen:
                continue
            reps.append(s)
            for h in H:
                seen.add(tuple(s[h[i]] for i in range(n)))
            keys.add(frozenset(mono(tuple(s[h[i]] for i in range(n))) for h in H))
        if len(keys) == len(reps) == nco:
            _elements[key] = (a, reps)
            return _elements[key]
    raise UnsupportedDomainError("galois_group: no exponent vector with the exact stabiliser")


def _roots_mp(cs, dps):
    import mpmath
    from .algebraic import AlgNum
    mpmath.mp.dps = dps + 10
    bits = int(dps * 3.33) + 40
    out = []
    for a in AlgNum.all_roots([str(c) for c in cs]):
        en = a.enclosure(bits)
        out.append(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) if len(en) == 2
                   else mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])))
    return out


def _resolvent_values(cs, n, k, y, dps):
    """F_H(tau y) for the coset representatives tau (mpmath complex values), y the (integral) roots."""
    import mpmath
    a, reps = _cosets(n, k)
    H = list(_elems(n, k))
    amax = max(a)
    pw = [[mpmath.mpc(1)] for _ in range(n)]
    for j in range(n):
        for _ in range(amax):
            pw[j].append(pw[j][-1] * y[j])
    vals = []
    for s in reps:
        tot = mpmath.mpc(0)
        for h in H:
            t = mpmath.mpc(1)
            for i in range(n):
                if a[i]:
                    t *= pw[s[h[i]]][a[i]]
            tot += t
        vals.append(tot)
    return vals


def _distinct(vals, tol):
    order = sorted(range(len(vals)), key=lambda i: vals[i].real)
    for ii, i in enumerate(order):
        for j in order[ii + 1:]:
            if vals[j].real - vals[i].real > tol:
                break
            if abs(vals[j] - vals[i]) <= tol:
                return False
    return True


def _contains_conjugate(cs, n, k, rng):
    """(found, used_tschirnhaus): does the group of cs lie in a conjugate of TransitiveGroup(n, k)?"""
    import mpmath
    lead = cs[-1]
    a, reps = _cosets(n, k)
    nroots_bound = 1 + max(abs(c) for c in cs[:-1]) / abs(lead)
    used = False
    tcoef = None
    for attempt in range(60):
        # y = g(lead x) with g an integer polynomial; attempt 0 is the identity
        if attempt == 0:
            g = [0, 1]
        else:
            used = True
            deg = min(n - 1, 2 + attempt // 8)
            g = [rng.randint(-3, 3) for _ in range(deg)] + [rng.choice([1, 2])]
            if deg >= 1 and g[1] == 0:
                g[1] = 1
        ymax = sum(abs(c) * (abs(lead) * nroots_bound) ** i for i, c in enumerate(g))
        size = len(_elems(n, k)) * ymax ** sum(a)
        dps = int(log10(size + 1) * 2) + 40
        mpmath.mp.dps = dps + 10
        xs = _roots_mp(cs, dps)
        y = []
        for r in xs:
            lr = r * lead
            y.append(sum((c * lr ** i for i, c in enumerate(g)), mpmath.mpc(0)))
        mpmath.mp.dps = dps + 10
        if not _distinct(y, mpmath.mpf(10) ** (-dps // 3)):
            continue
        vals = _resolvent_values(cs, n, k, y, dps)
        if not _distinct(vals, mpmath.mpf(10) ** (-dps // 3)):
            continue
        tcoef = g
        tol = mpmath.mpf(10) ** (-dps // 2)
        for v in vals:
            r = mpmath.nint(v.real)
            if abs(v.real - r) < tol and abs(v.imag) < tol:
                return True, used
        return False, used
    raise UnsupportedDomainError("galois_group: no Tschirnhaus transformation separated the resolvent")


@_keep_mp_precision
def galois_group(poly, x=None) -> GaloisGroup:
    """The Galois group of an irreducible polynomial over Q of degree 2 to 7 (see the module docstring).

    >>> from wolfsymb import parse
    >>> galois_group(parse("x^5 - 2"))
    TransitiveGroup(5, 3)"""
    cs = _poly_int(poly, x)
    n = len(cs) - 1
    if n < 2 or n > 7:
        raise UnsupportedDomainError("galois_group: degree 2 to 7 only")
    x_ = api.symbol("wsGaloisVar")
    ex = api.number(0)
    for i, c in enumerate(cs):
        ex = ex + api.number(c) * x_ ** i
    fac = api.factor(ex)
    parts = list(fac.args) if fac.kind == "mul" else [fac]
    if sum(1 for t in parts if t.kind != "number") != 1 or any(t.kind == "pow" for t in parts):
        raise UnsupportedDomainError("galois_group: the polynomial must be irreducible over Q")
    if n == 2:
        return GaloisGroup(2, 1)
    types = frobenius_cycle_types(cs)
    even = _disc_is_square(cs)
    cands = []
    for k in range(1, _COUNT[n] + 1):
        if types <= _types(n, k) and (not even or all(_is_even_type(t) for t in _types(n, k))):
            cands.append(k)
    if not cands:
        raise UnsupportedDomainError("galois_group: inconsistent Frobenius data (reducible input?)")
    cands.sort(key=lambda k: _INFO[n][k - 1][0])
    rng = random.Random(7)
    top = _COUNT[n]
    alt = {2: 1, 3: 1, 4: 4, 5: 4, 6: 15, 7: 6}[n]
    for k in cands:
        if k == top:
            return GaloisGroup(n, k, types)
        if k == alt:
            if even:
                return GaloisGroup(n, k, types)
            continue
        if len(cands) == 1:
            return GaloisGroup(n, k, types)
        ok, used = _contains_conjugate(cs, n, k, rng)
        if ok:
            return GaloisGroup(n, k, types, used)
    return GaloisGroup(n, top, types)


def _s_galois_group(p, x=None, *opts):
    return galois_group(p, x)


def _s_transitive_group(n, k):
    return transitive_group(int(str(n)), int(str(k)))


SCRIPT_FUNCTIONS = {
    "galoisGroup": _s_galois_group,
    "transitiveGroup": _s_transitive_group,
}
