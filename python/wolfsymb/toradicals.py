"""``to_radicals``: write ``root`` objects in radicals when possible (core plan C1b; Mathematica ``ToRadicals``).

>>> from wolfsymb import parse
>>> from wolfsymb.algebraic import root
>>> from wolfsymb.toradicals import to_radicals
>>> to_radicals(root([-2, 0, 0, 1], 1))
2^(1/3)

Every ``root(k, c0, ..., cn)`` in the expression is replaced by an expression in radicals that is **proved equal**
to the indexed root; a root without a verified radical form, or whose form has more than ``budget`` distinct
subexpressions (its size as the hash-consed DAG the kernel stores; ``leaf_count`` counts the expanded tree), is
left as it is. The methods, tried in this order on the minimal polynomial f:

1. degree 1 and 2: rationals and square roots;
2. f cyclotomic: the root of unity ``exp(2 pi i j/n)``, as ``(-1)^(2j/n)`` (``unity="power"``, Mathematica's form) or
   in nested radicals of rational numbers (``unity="radicals"``, item 6);
3. a binomial ``x^n - a``: ``|a|^(1/n)`` times a root of unity, the branch read from the root's argument;
4. degree 3 (real radicals ``u + v`` when there is one real root, Cardano with complex cube roots otherwise, as
   Mathematica does) and degree 4 (biquadratic ``+-sqrt((-p +- sqrt(d))/2)``, else Ferrari with a rational root of the
   resolvent cubic when there is one, so that abelian quartics need square roots only); only the candidate
   closest to the root in double precision is built and checked;
5. ``f(x) = g(x^k)``: ``alpha^k`` is a root of g, recursively; palindromic f: ``alpha + 1/alpha`` has half the
   degree and alpha solves a quadratic over it;
6. an element of a cyclotomic field ``Q(zeta_n)`` (Kronecker-Weber; found by an integer-relation search and verified
   exactly): with ``unity="power"`` a sum of powers ``(-1)^(2k/n)`` (2 cos(2 pi/23) is
   ``(-1)^(2/23) + (-1)^(-2/23)``); with ``unity="radicals"`` nested radicals of rationals built prime by prime
   (:func:`cyclotomic_element_expr`): for the largest prime p || n the element is invariant under a subgroup of
   index d of (Z/p)^*; one Kummer step of prime degree q | d takes it down to index d/q: either with the fixed
   Lagrange resolvent of the Gauss period (q <= 3; its radicand needs only zeta_q, its inverse is precomputed once
   per level, so every element of the field shares the same radical) or with Gauss sums tau(psi), whose powers are
   products of Jacobi sums (q >= 5, one radical with coefficients in a smaller field, or one radical per Gauss
   sum when d is prime); the coefficients are written by the same procedure (smaller primes);
7. quintics with a solvable Galois group (C5, D5, F20): Lagrange resolvents r_j along the cyclic order given by
   the rational root of Dummit's resolvent sextic; R_1 = r_1^5, mu_j = r_j / r_1^j have degree <= 4 and are
   written by items 1-6; the five roots are (1/5)(-a_4 + sum_j zeta^(-jk) mu_j rho^j), rho^5 = R_1, or the same with
   r_j = zeta^e R_j^(1/5) when shorter.

8. solvable polynomials of degree 6 to 10 with an imprimitive Galois group (a block system with blocks of size
   a <= 4 and b <= 5 blocks; every solvable sextic and every solvable octic except AGL(1, 8), AGammaL(1, 8)): the
   Galois group with the root labelling comes from :func:`wolfsymb.galois.galois_group`; for each block system
   containing the root (Atkinson's algorithm) a symmetric function beta of the block (e_1, ..., e_a, a power sum)
   with distinct values on the b blocks generates the subfield Q(beta) of degree b; the coefficients of
   g(x) = prod_(i in block) (x - y_i) are written in the basis 1, beta, ..., beta^(b-1) by interpolation over the
   conjugate blocks (denominators dividing disc(m_beta)), g | f is checked by exact division in Q[t]/(m_beta)[x],
   beta is written by items 1-7 and the root by the quadratic, Cardano or Ferrari formula over Q(beta) (Ferrari's
   resolvent root taken in Q(beta) when it has one, found by interpolation over the embeddings and checked); the
   shortest form over the block systems is kept, and for 2-power towers it also competes with item 5.

Afterwards exact, branch-safe clean-ups are applied (``_polish``): rational content out of radicands, denesting of
sqrt(a + b sqrt(c)) when a^2 - b^2 c is a square, sqrt(c) sqrt(A) = sqrt(c A) for c > 0, and a square root of an
exactly negative number is always written ``I sqrt(-A)`` so that every result evaluates in ball arithmetic.

**Verification.** Degrees 1-4, binomials, decompositions and cyclotomic elements: exact FLINT ``qqbar`` equality
with the indexed root (Johansson, Calcium, ISSAC 2021). Nested cyclotomic radicals: every identity used is
checked exactly in Q(zeta_p) (x) Q(zeta_m) (Jacobi-sum relations tau(psi) tau(psi^k) = J tau(psi^(k+1)), J conj(J) =
p, the Fourier inversion, beta * beta^-1 = 1), and each root of unity omega in tau = omega B^(1/q) is fixed
numerically with separation |tau| |zeta_M - 1|. Quintics: the identity f((-a_4 + sum mu_j t^j)/5) = 0 is checked in
K[t]/(t^5 - R_1), K = Q(zeta_5, R_1, mu_2, mu_3, mu_4) built from a primitive element (exact); the Root index of each
of the five values follows from rho = zeta^c r_1 (c from enclosures of R_1). Subfield towers (item 8): g | f exactly
over Q(beta), and every branch choice of the formula gives a root of g (dependent radicals are written through the
independent ones: v = -p/(3u), the Ferrari term q/m with the same sqrt(2m)), so the expression is a root of f; it is
identified with the indexed root by a principal-branch evaluation in mpmath (radicands on the real axis to
10^(-dps/3) put on it) closer than a quarter of the root separation. A qqbar check of a whole quintic or nested
expression is out of reach (degree up to 5^4 4^k), hence these certificates.

**Algorithms and credits.** Cardano and Ferrari (Ars Magna, 1545), Lagrange resolvents (Lagrange, Reflexions sur la
resolution algebrique des equations, 1771), Gauss periods (Gauss, Disquisitiones Arithmeticae, 1801, section VII),
Gauss and Jacobi sums and tau(chi)^n = chi(-1) p J(chi,chi) ... J(chi,chi^(n-2)) (Jacobi 1837; B. C. Berndt, R. J.
Evans, K. S. Williams, Gauss and Jacobi Sums, Wiley 1998, ch. 2; K. Ireland, M. Rosen, A Classical Introduction to
Modern Number Theory, ch. 8), the radical tower for roots of unity (H. Weber, Lehrbuch der Algebra, 1895; the
Jacobi-sum formulation of the cyclotomic radicals follows the survey idea in Weber's improved Gauss algorithm, Maple
Application 7067, 2008, reimplemented from the mathematics), Kronecker-Weber, integer relations (H. R. P. Ferguson,
D. H. Bailey, PSLQ, 1992, via mpmath), solvable quintics (D. S. Dummit, Solving solvable quintics, Math. Comp. 57
(1991) 387-401: the F20 resolvent and the Lagrange-resolvent structure; Galois groups by Stauduhar's resolvents,
Math. Comp. 27 (1973), see :mod:`wolfsymb.galois`), primitive elements (R. Loos, 1983, :mod:`wolfsymb.numberfield`),
block systems (M. D. Atkinson, An algorithm for finding the blocks of a permutation group, Math. Comp. 29 (1975)),
the subfield towers of solvable groups (Galois correspondence; Fieker and Kluners, LMS J. Comput. Math. 17 (2014),
for the labelled Galois group).
Complexity: the nested form of an element of Q(zeta_p) costs O(d (p + phi(m))^2) for the exact checks per Kummer step
with one dense product per coefficient; zeta_p and 2 cos(2 pi/p) take under 1 s for p <= 31 (zeta_23 0.6 s).
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

from . import _core, api
from .algebraic import AlgNum, _ferrari, _frac, _fr, from_algnum, is_root, to_algnum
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

__all__ = ["to_radicals", "zeta_expr", "zeta_power_expr", "cyclotomic_element_expr", "is_solvable_quintic",
           "dag_size", "SCRIPT_FUNCTIONS"]

_BUDGET = 4000
_cache: dict = {}


# ------------------------------------------------------------------------------------------------ helpers

def _eq(expr, a) -> bool:
    """expr (radicals) equals the algebraic number a, exactly."""
    try:
        return to_algnum(expr, 4096).equals(a)
    except (UnsupportedDomainError, ValueError, ArithmeticError, MemoryError):
        return False


def _min_coeffs(a):
    return [int(c) for c in a.minimal_polynomial()]


def _tidy(e):
    """Canonical form of a numeric radical expression when the field arithmetic of denest applies."""
    try:
        from . import denest
        t = denest.to_expr(denest.from_expr(e))
        return t if api.leaf_count(t) <= api.leaf_count(e) else e
    except Exception:  # noqa: BLE001 - keep the expression as built
        return e


def _num(e, dps=60):
    """Principal-branch mpmath value of a numeric radical expression (memoised over the shared subexpressions)."""
    import mpmath
    mpmath.mp.dps = dps
    memo: dict = {}

    def go(t):
        r = memo.get(t)
        if r is not None:
            return r
        k = t.kind
        if k == "number":
            q = _frac(api.re(t))
            v = mpmath.mpf(q.numerator) / q.denominator
            im = _frac(api.im(t))
            r = mpmath.mpc(v, mpmath.mpf(im.numerator) / im.denominator) if im != 0 else mpmath.mpc(v)
        elif k == "add":
            r = mpmath.mpc(0)
            for x in t.args:
                r += go(x)
        elif k == "mul":
            r = mpmath.mpc(1)
            for x in t.args:
                r *= go(x)
        elif k == "pow":
            q = _frac(t.args[1])
            b = go(t.args[0])
            r = b ** int(q) if q.denominator == 1 else mpmath.power(b, mpmath.mpf(q.numerator) / q.denominator)
        else:
            raise UnsupportedDomainError(f"cannot evaluate {t}")
        memo[t] = r
        return r
    return go(e)


def _num_cut(e, dps=60):
    """Like _num, with radicands within 10^(-dps/3) of the real axis put on it: an exactly real negative radicand
    then gets the principal value exp(i pi/q) |b|^(1/q) instead of a branch decided by rounding noise (the
    expressions here are algebraic numbers of small height, far from the axis unless exactly on it)."""
    import mpmath
    memo: dict = {}

    def go(t):
        r = memo.get(t)
        if r is not None:
            return r
        k = t.kind
        if k == "number":
            q = _frac(api.re(t))
            v = mpmath.mpf(q.numerator) / q.denominator
            im = _frac(api.im(t))
            r = mpmath.mpc(v, mpmath.mpf(im.numerator) / im.denominator) if im != 0 else mpmath.mpc(v)
        elif k == "add":
            r = mpmath.mpc(0)
            for x in t.args:
                r += go(x)
        elif k == "mul":
            r = mpmath.mpc(1)
            for x in t.args:
                r *= go(x)
        elif k == "pow":
            q = _frac(t.args[1])
            b = go(t.args[0])
            if q.denominator == 1:
                r = b ** int(q)
            else:
                if abs(b.imag) <= mpmath.mpf(10) ** (-(dps // 3)) * abs(b):
                    b = mpmath.mpc(b.real, 0)
                r = mpmath.power(b, mpmath.mpf(q.numerator) / q.denominator)
        else:
            raise UnsupportedDomainError(f"cannot evaluate {t}")
        memo[t] = r
        return r
    with mpmath.workdps(dps):
        return go(e)


def _fnum(e) -> complex:
    """Double-precision principal value of a numeric radical expression (only to order candidates)."""
    memo: dict = {}

    def go(t):
        r = memo.get(t)
        if r is not None:
            return r
        k = t.kind
        if k == "number":
            r = complex(float(_frac(api.re(t))), float(_frac(api.im(t))))
        elif k == "add":
            r = sum((go(x) for x in t.args), 0j)
        elif k == "mul":
            r = 1 + 0j
            for x in t.args:
                r *= go(x)
        elif k == "pow":
            q = _frac(t.args[1])
            b = go(t.args[0])
            r = b ** int(q) if q.denominator == 1 else b ** (q.numerator / q.denominator)
        else:
            raise UnsupportedDomainError(f"cannot evaluate {t}")
        memo[t] = r
        return r
    return go(e)


def _by_closeness(cands, a):
    """The candidates ordered by their double-precision distance to a."""
    en = a.enclosure(64)
    target = complex(en[2], en[3])
    keyed = []
    for i, c in enumerate(cands):
        try:
            keyed.append((abs(_fnum(c) - target), i, c))
        except (UnsupportedDomainError, ZeroDivisionError, OverflowError, ValueError):
            keyed.append((float("inf"), i, c))
    return [c for _, _, c in sorted(keyed, key=lambda t: (t[0], t[1]))]


def dag_size(e) -> int:
    """The number of distinct subexpressions of e (its size as the hash-consed DAG the kernel stores), as
    opposed to ``leaf_count``, which counts the expanded tree."""
    seen = set()
    stack = [api._as_expr(e)]
    while stack:
        t = stack.pop()
        if t in seen:
            continue
        seen.add(t)
        if t.kind not in ("number", "symbol", "constant"):
            stack.extend(t.args)
    return len(seen)


def _fits(e, budget) -> bool:
    return e is not None and dag_size(e) <= budget


def _pick(cands, a, budget):
    """The shortest candidate equal to a, or None."""
    best = None
    for c in (_by_closeness(cands, a) if len(cands) > 1 else cands):
        if best is not None and api.leaf_count(c) >= api.leaf_count(best):
            continue
        if _fits(c, budget) and _eq(c, a):
            best = c
    return best


def _phi(n: int) -> int:
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r


def _factorint(n: int) -> dict:
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


# ------------------------------------------------------------------------------------------------ roots of unity

def _cyclotomic(n: int):
    """Integer coefficients (low to high) of the n-th cyclotomic polynomial."""
    num = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            den = _cyclotomic_cached(d)
            q = [0] * (len(num) - len(den) + 1)
            r = list(num)
            for i in range(len(q) - 1, -1, -1):
                q[i] = r[i + len(den) - 1] // den[-1]
                for j, c in enumerate(den):
                    r[i + j] -= q[i] * c
            num = q
    return num


def _cyclotomic_cached(n):
    key = ("phi", n)
    if key not in _cache:
        _cache[key] = _cyclotomic(n)
    return _cache[key]


def _zeta_true(n: int):
    """The algebraic number exp(2 pi i / n) (the root of the cyclotomic polynomial with that argument)."""
    key = ("zt", n)
    if key in _cache:
        return _cache[key]
    import cmath
    import math
    if n == 1:
        r = AlgNum.integer(1)
    elif n == 2:
        r = AlgNum.integer(-1)
    else:
        target = cmath.exp(2j * math.pi / n)
        best = None
        for a in AlgNum.all_roots([str(c) for c in _cyclotomic_cached(n)]):
            en = a.enclosure(20)
            v = complex(en[2], en[3])
            if best is None or abs(v - target) < best[0]:
                best = (abs(v - target), a)
        r = best[1]
    _cache[key] = r
    return r


def _primitive_root(p: int) -> int:
    fs = list(_factorint(p - 1))
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in fs):
            return g
    return 1


def _unity_small(n: int):
    sq3 = api.sqrt(api.number(3))
    return {1: api.number(1), 2: api.number(-1), 3: (api.number(-1) + api.I * sq3) / 2, 4: api.I,
            6: (api.number(1) + api.I * sq3) / 2, 8: (api.number(1) + api.I) / api.sqrt(api.number(2)),
            12: (sq3 + api.I) / 2}.get(n)


def unity_power(n: int, j: int):
    """exp(2 pi i j / n) as a power of -1, the compact radical form Mathematica prints: (-1)^(a/b) with
    a/b in (-1, 1] (principal branch, exp(i pi a / b))."""
    num, den = 2 * j, n
    num %= 2 * den
    if num > den:
        num -= 2 * den
    g = gcd(abs(num), den) if num else den
    num, den = num // g, den // g
    if num == 0:
        return api.number(1)
    if den == 1:
        return api.number(-1)
    return api.number(-1) ** api.rational(num, den)


def _unity(n: int, j: int, unity: str):
    """exp(2 pi i j / n) in the requested form: ``(-1)^(a/b)`` (``unity="power"``) or nested radicals of rationals
    (``unity="radicals"``, Gauss-Jacobi sums, see :func:`zeta_power_expr`)."""
    if unity == "radicals":
        e = zeta_power_expr(n, j)
        if e is not None:
            return e
    return unity_power(n, j)


@_keep_mp_precision
def zeta_expr(n: int):
    """exp(2 pi i / n) in nested radicals of rational numbers (Gauss and Jacobi sums, see the module docstring),
    proved equal to it; None when n is out of range."""
    return zeta_power_expr(n, 1)


@_keep_mp_precision
def zeta_power_expr(n: int, j: int):
    """exp(2 pi i j / n) in nested radicals (each power built directly, not as a power of a long expression)."""
    if n < 1 or max(_factorint(n), default=1) > _MAX_PRIME:
        return None
    return cyclotomic_element_expr(n, {j % n: 1}, "radicals")


_MAX_PRIME = 61            # largest prime p for which zeta_p is written with Gauss sums (order p - 1 characters)


# ------------------------------------------------------------------------------------------------ cyclotomic fields
#
# An element of Q(zeta_n) is a dict {k: c} meaning sum c zeta_n^k (k mod n, c rational); _cf_canon reduces it modulo
# the n-th cyclotomic polynomial to a canonical tuple ((k, c), ...), k < phi(n). In the tensor product
# Q(zeta_p) (x) Q(zeta_m) (p prime, p not dividing m) elements are dicts {(b, j): c}; since 1, zeta_p, ..., zeta_p^(p-2)
# is a basis over Q(zeta_m), such an element is zero iff its components u_b (b = 0..p-1) in Q(zeta_m) are all equal.

def _lcm(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def _scaled(items):
    """(integer items, D) with the values multiplied by their common denominator D."""
    items = list(items)
    D = 1
    for _, v in items:
        if type(v) is not int:
            D = _lcm(D, Fraction(v).denominator)
    if D == 1:
        return [(k, int(v)) for k, v in items], 1
    return [(k, int(v * D)) for k, v in items], D


def _unscale(v: int, D: int):
    return v if D == 1 else Fraction(v, D)


def _cf_canon(x, n: int) -> tuple:
    phi = _cyclotomic_cached(n)
    d = len(phi) - 1
    items, D = _scaled(x.items() if isinstance(x, dict) else x)
    v = [0] * n
    for k, c in items:
        v[k % n] += c
    nz = [(j, y) for j, y in enumerate(phi) if y]
    for i in range(n - 1, d - 1, -1):
        c = v[i]
        if c:
            base = i - d
            for j, y in nz:
                v[base + j] -= c * y
    return tuple((k, _unscale(v[k], D)) for k in range(d) if v[k])


def _cf_mul(x, y, n: int) -> dict:
    xi, D1 = _scaled(x.items() if isinstance(x, dict) else x)
    yi, D2 = _scaled(y.items() if isinstance(y, dict) else y)
    out: dict = {}
    for k1, c1 in xi:
        for k2, c2 in yi:
            k = (k1 + k2) % n
            out[k] = out.get(k, 0) + c1 * c2
    D = D1 * D2
    return {k: _unscale(v, D) for k, v in out.items() if v}


def _cf_lift(x, n: int, m: int) -> dict:
    """Q(zeta_n) -> Q(zeta_m) for n | m."""
    s = m // n
    out: dict = {}
    for k, c in (x.items() if isinstance(x, dict) else x):
        out[k * s % m] = out.get(k * s % m, 0) + c
    return out


def _cf_conj(x, n: int) -> dict:
    return {(-k) % n: c for k, c in (x.items() if isinstance(x, dict) else x)}


def _cf_num(x, n: int):
    import mpmath
    return sum((mpmath.mpf(Fraction(c).numerator) / Fraction(c).denominator * mpmath.expjpi(mpmath.mpf(2 * k) / n)
                for k, c in (x.items() if isinstance(x, dict) else x)), mpmath.mpc(0))


def _bi_mul(x: dict, y: dict, p: int, m: int) -> dict:
    xi, D1 = _scaled(x.items())
    yi, D2 = _scaled(y.items())
    out: dict = {}
    for (b1, j1), c1 in xi:
        for (b2, j2), c2 in yi:
            k = ((b1 + b2) % p, (j1 + j2) % m)
            out[k] = out.get(k, 0) + c1 * c2
    D = D1 * D2
    return {k: _unscale(v, D) for k, v in out.items() if v}


def _bi_zero(x: dict, p: int, m: int) -> bool:
    parts: dict = {}
    for (b, j), c in x.items():
        if c:
            parts.setdefault(b, {})
            parts[b][j] = parts[b].get(j, 0) + c
    canon = {_cf_canon(parts.get(b, {}), m) for b in range(p)}
    return len(canon) == 1


def _gauss_data(p: int, d: int):
    """Jacobi-sum data of a character psi of order d mod p (psi(g) = zeta_d, g the least primitive root), with the
    identities used checked exactly in Q(zeta_p) (x) Q(zeta_d):

    - tau(psi)^k = J_k tau(psi^k), J_k = J(psi, psi) J(psi, psi^2) ... J(psi, psi^(k-1)), for k < d (checked as
      tau(psi) tau(psi^(k-1)) = J(psi, psi^(k-1)) tau(psi^k));
    - tau(psi) tau(psi^(d-1)) = psi(-1) p, hence A = tau(psi)^d = psi(-1) p J_(d-1) lies in Z[zeta_d];
    - J(psi, psi^j) times its conjugate is p (so 1/J_k = conj(J_k) / p^(k-1)).

    Returns a dict with ind (discrete logarithms), Jk {k: canonical J_k}, A (canonical), or None if a check fails."""
    key = ("gauss", p, d)
    if key in _cache:
        return _cache[key]
    g = _primitive_root(p)
    ind = [0] * p
    x = 1
    for c in range(p - 1):
        ind[x] = c
        x = x * g % p
    J = {}
    for j in range(1, d - 1):
        acc: dict = {}
        for y in range(2, p):
            e = (ind[y] + j * ind[(1 - y) % p]) % d
            acc[e] = acc.get(e, 0) + 1
        J[j] = _cf_canon(acc, d)
    Jk = {1: ((0, 1),)}
    for k in range(2, d):
        Jk[k] = _cf_canon(_cf_mul(Jk[k - 1], J[k - 1], d), d)
    sgn = 1 if ((p - 1) // 2) % d == 0 else -1          # psi(-1) = zeta_d^((p-1)/2) = +-1
    A = _cf_canon({k: sgn * p * c for k, c in Jk[d - 1]}, d)
    ok = all(_cf_canon(_cf_mul(J[j], _cf_conj(J[j], d), d), d) == ((0, p),) for j in J)

    def tau(k):
        return {(b, k * ind[b] % d): 1 for b in range(1, p)}

    t1 = tau(1)
    for k in range(2, d):
        if not ok:
            break
        lhs = _bi_mul(t1, tau(k - 1), p, d)
        rhs = _bi_mul({(0, j): c for j, c in J[k - 1]}, tau(k), p, d)
        for kk, c in rhs.items():
            lhs[kk] = lhs.get(kk, 0) - c
        ok = _bi_zero(lhs, p, d)
    if ok:
        last = _bi_mul(t1, tau(d - 1), p, d)
        last[(0, 0)] = last.get((0, 0), 0) - sgn * p
        ok = _bi_zero(last, p, d)
    out = {"ind": ind, "g": g, "Jk": Jk, "A": A} if ok else None
    _cache[key] = out
    return out


@_keep_mp_precision
def cyclotomic_element_expr(n: int, x, unity: str = "radicals"):
    """The element sum c_k zeta_n^k (x a dict {k: c}) of Q(zeta_n) as an expression: with ``unity="power"`` a sum of
    powers ``(-1)^(2k/n)`` (sparsest representation found), with ``unity="radicals"`` nested radicals of rational
    numbers built from Gauss and Jacobi sums (exact checks, see :func:`_gauss_data`). None if out of range."""
    xc = _cf_canon(x, n)
    if unity == "power":
        return _power_form(n, xc)
    return _nest(n, xc)


def _power_form(n: int, xc: tuple):
    """sum c_k (-1)^(2k/n), after removing the relations sum_j zeta_n^(r + j n/q) = 0 (q | n prime) greedily."""
    from collections import Counter
    v = [Fraction(0)] * n
    for k, c in xc:
        v[k] = Fraction(c)
    for _ in range(3):
        changed = False
        for q in _factorint(n):
            s = n // q
            for r in range(s):
                idx = [r + j * s for j in range(q)]
                cnt = Counter(v[i] for i in idx)
                t, m = max(((c, m) for c, m in cnt.items() if c != 0), key=lambda cm: cm[1], default=(0, 0))
                if t != 0 and m > cnt.get(Fraction(0), 0):
                    for i in idx:
                        v[i] -= t
                    changed = True
        if not changed:
            break
    e = api.number(0)
    for k in range(n):
        if v[k]:
            e = e + _fr(v[k]) * unity_power(n, k)
    return e


def _nest(n: int, xc: tuple):
    key = ("nest", n, xc)
    if key not in _cache:
        _cache[key] = _nest_build(n, xc)
    return _cache[key]


def _small_root(n: int, k: int):
    """zeta_n^k for n | 24 in square roots."""
    k %= n
    g = gcd(n, k) if k else n
    n, k = n // g, k // g
    key = ("zsmall", n, k)
    if key not in _cache:
        if k == 0:
            r = api.number(1)
        elif n == 24:
            r = _tidy(_unity_small(8) * _unity_small(12) ** api.number(-1)) if k == 1 else _tidy(_small_root(24, 1) ** api.number(k))
        else:
            s = _unity_small(n)
            r = s if k == 1 else _tidy(s ** api.number(k))
        _cache[key] = r
    return _cache[key]


def _nest_build(n: int, xc: tuple):
    if not xc:
        return api.number(0)
    if all(k == 0 for k, _ in xc):
        return _fr(Fraction(xc[0][1]))
    if n % 4 == 2:                                   # zeta_2m = -zeta_m^((m+1)/2), m odd
        m = n // 2
        y: dict = {}
        for k, c in xc:
            kk = k * ((m + 1) // 2) % m
            y[kk] = y.get(kk, 0) + (c if k % 2 == 0 else -c)
        return _nest(m, _cf_canon(y, m))
    if 24 % n == 0:
        e = api.number(0)
        for k, c in xc:
            e = e + _fr(Fraction(c)) * _small_root(n, k)
        return _tidy(e)
    f = _factorint(n)
    p = max(f)
    if f[p] >= 2:
        return _nest_prime_power(n, p, xc)
    if p <= 3:
        return _nest_prime_power(n, 2 if f.get(2, 0) >= 2 else 3, xc)
    if p > _MAX_PRIME:
        return None
    return _nest_gauss(n, p, xc)


def _nest_prime_power(n: int, q: int, xc: tuple):
    """q^2 | n: Q(zeta_n) has the basis 1, zeta_n, ..., zeta_n^(q-1) over Q(zeta_m), m = n/q, and zeta_n is the
    principal q-th root of zeta_m."""
    m = n // q
    parts: dict = {}
    for k, c in xc:
        i = k % q
        parts.setdefault(i, {})[(k - i) // q] = c
    zm = _nest(m, _cf_canon({1: 1}, m))
    if zm is None:
        return None
    e = api.number(0)
    for i, part in sorted(parts.items()):
        coef = _nest(m, _cf_canon(part, m))
        if coef is None:
            return None
        e = e + (coef * zm ** api.rational(i, q) if i else coef)
    return e


def _nest_gauss(n: int, p: int, xc: tuple):
    """p || n, p >= 5 the largest prime factor, n = p a: x = sum_b x_b zeta_p^b (b = 1..p-1, x_b in Q(zeta_a))."""
    a = n // p
    al = pow(a, -1, p) if a > 1 else 1
    be = (1 - al * a) // p                             # 1/n = al/p + be/a
    bi: dict = {}
    for k, c in xc:
        kk = ((k * al) % p, (k * be) % a if a > 1 else 0)
        bi[kk] = bi.get(kk, 0) + c
    return _nest_bi(p, a, bi)


def _bi_split(p: int, a: int, x: dict) -> tuple:
    """Canonical key of an element of Q(zeta_p) (x) Q(zeta_a): the coordinates x_b = u_b - u_0 (b = 1..p-1)."""
    parts: dict = {}
    for (b, j), c in x.items():
        if c:
            parts.setdefault(b % p, {})
            parts[b % p][j % a] = parts[b % p].get(j % a, 0) + c
    u0 = parts.get(0, {})
    out = []
    for b in range(1, p):
        d0 = dict(parts.get(b, {}))
        for j, c in u0.items():
            d0[j] = d0.get(j, 0) - c
        out.append(_cf_canon(d0, a))
    return tuple(out)


def _jacobi(p: int, d: int, r: int, s: int):
    """J(psi^r, psi^s) = sum_y psi^r(y) psi^s(1 - y) in Z[zeta_d] (canonical), psi of order d."""
    key = ("jac", p, d, r % d, s % d)
    if key not in _cache:
        ind = _gauss_data(p, d)["ind"] if _gauss_data(p, d) else None
        acc: dict = {}
        for y in range(2, p):
            e = (r * ind[y] + s * ind[(1 - y) % p]) % d
            acc[e] = acc.get(e, 0) + 1
        J = _cf_canon(acc, d)
        _cache[key] = J if _cf_canon(_cf_mul(J, _cf_conj(J, d), d), d) == ((0, p),) else None
    return _cache[key]


def _nest_bi(p: int, a: int, x: dict):
    key = ("nestbi", p, a, _bi_split(p, a, x))
    if key not in _cache:
        _cache[key] = _nest_bi_build(p, a, key[3])
    return _cache[key]


def _nest_bi_build(p: int, a: int, xs: tuple):
    """One Kummer step of prime degree q over the Gauss periods.  If x_b is constant on the cosets of the subgroup H
    of index d of (Z/p)^* (psi a character of order d), the Fourier inversion gives
        x = sum_(k<d) e_k tau(psi^k),   e_k = (1/d) sum_(c<d) x_(g^c) zeta_d^(-k c),   tau(psi^0) = -1.
    With q the largest prime factor of d and k = q k' + r, tau(psi^(qk'+r)) = tau(psi)^r tau(psi^(qk')) /
    (J_r J(psi^r, psi^(qk'))), so x = C_0 + sum_(r=1)^(q-1) C_r tau(psi)^r with C_r in the field of index d/q (adjoined
    zeta_d), and tau(psi)^q = B = J_q tau(psi^q) lies in that field too: x = C_0 + sum_r (C_r omega^r) B^(r/q) with omega a
    root of unity, and C_r, B are written by the same procedure (recursively; d = p - 1 for zeta_p, d = (p-1)/2 for
    2 cos(2 pi/p)). The identity x = C_0 + sum_r C_r J_r tau(psi^r) is checked exactly, the Jacobi-sum identities in
    _gauss_data/_jacobi, and omega is fixed numerically with separation |tau| |zeta_M - 1| = 2 sqrt(p) sin(pi/M).
    For q <= 3 the fixed Lagrange resolvent of the Gauss period is used instead (_kummer_step): its radicand needs
    only zeta_q, which measured smaller (zeta_17: 213 leaves against 648)."""
    xb = {b: xs[b - 1] for b in range(1, p)}
    g = _primitive_root(p)
    gp = [pow(g, c, p) for c in range(p - 1)]
    d = next(d for d in range(1, p) if (p - 1) % d == 0
             and all(xb[gp[c]] == xb[gp[(c + d) % (p - 1)]] for c in range(p - 1)))
    if d == 1:
        return _nest(a, _cf_canon({j: -c for j, c in xb[1]}, a))
    q = max(_factorint(d))
    if q <= 3:                                         # measured: the fixed Lagrange generator is smaller for q <= 3
        r = _kummer_step(p, a, xb, d, q, gp)
        if r is not None:
            return r
    return _gauss_step(p, a, xb, d, q, gp)


def _gauss_step(p, a, xb, d, q, gp):
    """The Kummer step by Gauss sums (see _nest_bi_build)."""
    import mpmath
    G = _gauss_data(p, d)
    if G is None:
        return None
    ind, Jk = G["ind"], G["Jk"]
    dd = _lcm(d, a)
    sa, sd = dd // a, dd // d
    e = []
    for k in range(d):
        acc: dict = {}
        for c in range(d):
            for j, v in xb[gp[c]]:
                kk = (j * sa - k * c * sd) % dd
                acc[kk] = acc.get(kk, 0) + Fraction(v) / d
        e.append(_cf_canon(acc, dd))

    def tau(k):
        return {(b, k * ind[b] * sd % dd): 1 for b in range(1, p)}

    def scal(c, t):                                   # element of Q(zeta_dd) times a bi-element
        return _bi_mul({(0, j): v for j, v in c}, t, p, dd)

    def lift(z):                                      # Q(zeta_d) -> Q(zeta_dd)
        return _cf_canon(_cf_lift(z, d, dd), dd)

    def addto(acc, t, s=1):
        for kk, v in t.items():
            acc[kk] = acc.get(kk, 0) + s * v

    C = [dict() for _ in range(q)]
    addto(C[0], {(0, j): -v for j, v in e[0]})
    for k1 in range(1, d // q):
        if e[q * k1]:
            addto(C[0], scal(e[q * k1], tau(q * k1)))
    for r in range(1, q):
        inv_jr = _cf_canon({j: Fraction(v, p ** (r - 1)) for j, v in _cf_canon(_cf_conj(Jk[r], d), d)}, d)
        acc: dict = {}
        if e[r]:
            addto(acc, {(0, j): v for j, v in _cf_canon(_cf_mul(e[r], lift(inv_jr), dd), dd)})
        for k1 in range(1, d // q):
            if not e[q * k1 + r]:
                continue
            J = _jacobi(p, d, r, q * k1)
            if J is None:
                return None
            co = _cf_mul(_cf_mul(e[q * k1 + r], lift(_cf_conj(J, d)), dd), lift(inv_jr), dd)
            co = _cf_canon({j: Fraction(v) / p for j, v in co.items()}, dd)
            addto(acc, scal(co, tau(q * k1)))
        C[r] = acc
    # exact check: x = C_0 + sum_r C_r J_r tau(psi^r)  (tau(psi)^r = J_r tau(psi^r) is checked in _gauss_data)
    diff = dict(C[0])
    for r in range(1, q):
        if C[r]:
            addto(diff, _bi_mul(C[r], scal(lift(Jk[r]), tau(r)), p, dd))
    for b in range(1, p):
        for j, v in xb[b]:
            addto(diff, {(b, j * sa % dd): v}, -1)
    if not _bi_zero(diff, p, dd):
        return None
    B = scal(lift(Jk[q]), tau(q)) if q < d else {(0, j * sd % dd): v for j, v in G["A"]}
    # the root of unity omega with tau(psi) = omega * B^(1/q), B taken positive when it is real
    mpmath.mp.dps = 50
    zp = [mpmath.expjpi(mpmath.mpf(2 * b) / p) for b in range(p)]
    zd = [mpmath.expjpi(mpmath.mpf(2 * j) / dd) for j in range(dd)]

    def bnum(t):
        return sum((mpmath.mpf(Fraction(v).numerator) / Fraction(v).denominator * zp[b] * zd[j]
                    for (b, j), v in t.items()), mpmath.mpc(0))

    Tn = bnum(tau(1))
    Bn = bnum(B)
    conjB = {((-b) % p, (-j) % dd): v for (b, j), v in B.items()}
    dB = dict(B)
    addto(dB, conjB, -1)
    if _bi_zero(dB, p, dd):
        s = 1 if Bn.real > 0 else -1
        R = {kk: s * v for kk, v in B.items()}
        M = q if s > 0 else 2 * q
        rho = mpmath.root(abs(Bn.real), q)
    else:
        R, M = B, q
        rho = mpmath.power(Bn, mpmath.mpf(1) / q)
    w = Tn / rho
    m = int(mpmath.nint(mpmath.arg(w) * M / (2 * mpmath.pi))) % M
    if abs(w - mpmath.expjpi(mpmath.mpf(2 * m) / M)) > mpmath.mpf(10) ** -30:
        return None
    D2 = _lcm(dd, M)
    s2 = D2 // dd
    Rexpr = _nest_bi(p, dd, R)
    if Rexpr is None:
        return None
    Rexpr = _content_root(Rexpr, q)
    out = _nest_bi(p, dd, C[0]) if C[0] else api.number(0)
    if out is None:
        return None
    for r in range(1, q):
        if not C[r]:
            continue
        cr = {(b, (j * s2 + m * r * (D2 // M)) % D2): v for (b, j), v in C[r].items()}
        ce = _nest_bi(p, D2, cr)
        if ce is None:
            return None
        out = out + ce * _rpow(Rexpr, r, q)
    # guard against a coding error or a branch-changing rewrite by the kernel (the proof is the exact checks above)
    xn = sum((zp[b] * _cf_num(xb[b], a) for b in range(1, p)), mpmath.mpc(0))
    if abs(_num(out) - xn) > mpmath.mpf(10) ** -25 * (1 + abs(xn)):
        return None
    if d == q:
        alt = _gauss_multi(p, a, d, e, G, xn)
        if alt is not None and api.leaf_count(alt) < api.leaf_count(out):
            return alt
    return out


def _gauss_multi(p: int, a: int, d: int, e: list, G: dict, xn):
    """d prime: x = -e_0 + sum_s e_s tau(psi^s) with each Gauss sum its own radical, tau(psi^s) = omega_s
    A_s^(1/d), A_s = sigma_s(A) the conjugate zeta_d -> zeta_d^s of A = tau(psi)^d (sigma_s fixes zeta_p and maps
    tau(psi) to tau(psi^s)); omega_s is fixed numerically as in the single-radical form."""
    import mpmath
    ind, A = G["ind"], G["A"]
    dd = _lcm(d, a)
    e0a: dict = {}
    for j, v in e[0]:
        e0a[j] = v                                    # e_0 lies in Q(zeta_a) lifted to dd
    out = -_nest_bi(p, dd, {(0, j): v for j, v in e[0]}) if e[0] else api.number(0)
    if out is None:
        return None
    for s in range(1, d):
        if not e[s]:
            continue
        As = _cf_canon({(k * s) % d: c for k, c in A}, d)
        Tn = sum((mpmath.expjpi(2 * (mpmath.mpf(s * ind[b] % d) / d + mpmath.mpf(b) / p)) for b in range(1, p)),
                 mpmath.mpc(0))
        An = _cf_num(As, d)
        if _cf_canon(_cf_conj(As, d), d) == As:
            sg = 1 if An.real > 0 else -1
            R = _cf_canon({k: sg * c for k, c in As}, d)
            M = d if sg > 0 else 2 * d
            rho = mpmath.root(abs(An.real), d)
        else:
            R, M, rho = As, d, mpmath.power(An, mpmath.mpf(1) / d)
        w = Tn / rho
        k = int(mpmath.nint(mpmath.arg(w) * M / (2 * mpmath.pi))) % M
        if abs(w - mpmath.expjpi(mpmath.mpf(2 * k) / M)) > mpmath.mpf(10) ** -30:
            return None
        D2 = _lcm(dd, M)
        cs = _cf_mul(_cf_lift(e[s], dd, D2), {k * (D2 // M) % D2: 1}, D2)
        ce = _nest_bi(p, D2, {(0, j): v for j, v in cs.items()})
        Rexpr = _nest_bi(p, d, {(0, j): v for j, v in R})
        if ce is None or Rexpr is None:
            return None
        out = out + ce * _rpow(_content_root(Rexpr, d), 1, d)
    if abs(_num(out) - xn) > mpmath.mpf(10) ** -25 * (1 + abs(xn)):
        return None
    return out


def _bi_num(t: dict, p: int, m: int):
    import mpmath
    zp = _cache.setdefault(("zpnum", p), [mpmath.expjpi(mpmath.mpf(2 * b) / p) for b in range(p)])
    zm = _cache.setdefault(("zpnum", m), [mpmath.expjpi(mpmath.mpf(2 * j) / m) for j in range(m)])
    return sum((mpmath.mpf(Fraction(v).numerator) / Fraction(v).denominator * zp[b] * zm[j]
                for (b, j), v in t.items()), mpmath.mpc(0))


def _bi_add(acc: dict, t: dict, s=1) -> dict:
    for kk, v in t.items():
        acc[kk] = acc.get(kk, 0) + s * v
    return acc


def _kummer_level(p: int, d: int, q: int):
    """The fixed Kummer generator of the step from the periods of index d/q to those of index d (q prime, q | d):
    w = sum_t zeta_q^(-t) sigma^t(eta), eta = sum_(h in H) zeta_p^h the Gauss period of the subgroup H of index d,
    sigma(zeta_p) = zeta_p^h, h = g^(d/q). Then beta = w^q lies in the field of index d/q with zeta_q adjoined,
    w = omega R^(1/q) with R = beta (or |beta| when beta is real, so the radicand is never on the branch cut) and
    omega a root of unity of order M = q or 2q (numerical, separation |w| |zeta_M - 1|). The inverse of beta is
    conj-product / norm, the product over the other conjugates (b -> b g^i, zeta_q -> zeta_q^u), checked exactly."""
    key = ("kum", p, d, q)
    if key in _cache:
        return _cache[key]
    import mpmath
    out = None
    g = _primitive_root(p)
    gp = [pow(g, c, p) for c in range(p - 1)]
    dp = d // q
    h = gp[dp]
    eta = {(gp[i], 0): 1 for i in range(0, p - 1, d)}
    w: dict = {}
    cur = eta
    for t in range(q):
        _bi_add(w, {(b, (j - t) % q): v for (b, j), v in cur.items()})
        cur = {((b * h) % p, j): v for (b, j), v in cur.items()}
    if not _bi_zero(w, p, q):
        beta = w
        for _ in range(q - 1):
            beta = _bi_mul(beta, w, p, q)
        mpmath.mp.dps = 50
        wn, bn = _bi_num(w, p, q), _bi_num(beta, p, q)
        dB = _bi_add(dict(beta), {((-b) % p, (-j) % q): v for (b, j), v in beta.items()}, -1)
        if _bi_zero(dB, p, q):
            sg = 1 if bn.real > 0 else -1
            R = {kk: sg * v for kk, v in beta.items()}
            M = q if sg > 0 else 2 * q
            rho = mpmath.root(abs(bn.real), q)
        else:
            R, M, rho = beta, q, mpmath.power(bn, mpmath.mpf(1) / q)
        om = wn / rho
        k = int(mpmath.nint(mpmath.arg(om) * M / (2 * mpmath.pi))) % M
        if abs(om - mpmath.expjpi(mpmath.mpf(2 * k) / M)) < mpmath.mpf(10) ** -30:
            # inverse of beta through its norm over Q
            P = {(0, 0): 1}
            for i in range(dp):
                gi = gp[i]
                for u in range(1, q):
                    if i == 0 and u == 1:
                        continue
                    P = _bi_mul(P, {((b * gi) % p, (j * u) % q): v for (b, j), v in beta.items()}, p, q)
            N = _bi_split(p, q, _bi_mul(P, beta, p, q))
            if all(t == N[0] for t in N) and (not N[0] or all(kk == 0 for kk, _ in N[0])) and N[0]:
                nval = -Fraction(N[0][0][1])            # x = sum_b x_b zeta_p^b with all x_b = c is -c
                binv = {kk: Fraction(v) / nval for kk, v in P.items()}
                wpow = [{(0, 0): 1}]
                for _ in range(q - 1):
                    wpow.append(_bi_mul(wpow[-1], w, p, q))
                out = {"h": h, "R": R, "M": M, "k": k, "binv": binv, "wpow": wpow}
    _cache[key] = out
    return out


def _kummer_step(p: int, a: int, xb: dict, d: int, q: int, gp: list):
    """x = sum_r L_r with L_r = (1/q) sum_t zeta_q^(-r t) sigma^t(x) = v_r w^r, v_r = L_r w^(q-r) / beta in the
    field of index d/q (with roots of unity adjoined): x = v_0 + sum_r (v_r omega^r) R^(r/q), w = omega R^(1/q) the
    fixed generator of :func:`_kummer_level` (shared by all elements of the field)."""
    import mpmath
    K = _kummer_level(p, d, q)
    if K is None:
        return None
    M = K["M"]
    m = _lcm(a, M)
    sa, sq, sM = m // a, m // q, m // M
    X = {}
    for b in range(1, p):
        for j, v in xb[b]:
            X[(b, j * sa % m)] = v
    conj_t = [X]
    for t in range(1, q):
        conj_t.append({((b * K["h"]) % p, j): v for (b, j), v in conj_t[-1].items()})

    def lift(t):
        return {(b, j * sq % m): v for (b, j), v in t.items()}

    binv = lift(K["binv"])
    out = None
    terms = []
    for r in range(q):
        acc: dict = {}
        for t in range(q):
            sh = (-r * t * sq) % m
            for (b, j), v in conj_t[t].items():
                kk = (b, (j + sh) % m)
                acc[kk] = acc.get(kk, 0) + Fraction(v) / q
        if _bi_zero(acc, p, m):
            continue
        if r == 0:
            out = _nest_bi(p, m, acc)
            if out is None:
                return None
            continue
        v = _bi_mul(_bi_mul(acc, lift(K["wpow"][q - r]), p, m), binv, p, m)
        v = {(b, (j + K["k"] * r * sM) % m): c for (b, j), c in v.items()}
        terms.append((r, v))
    Rexpr = _nest_bi(p, q, K["R"])
    if Rexpr is None:
        return None
    Rc = _content_root(Rexpr, q)
    out = out if out is not None else api.number(0)
    for r, v in terms:
        ce = _nest_bi(p, m, v)
        if ce is None:
            return None
        out = out + ce * _rpow(Rc, r, q)
    mpmath.mp.dps = 50
    xn = sum((mpmath.expjpi(mpmath.mpf(2 * b) / p) * _cf_num(xb[b], a) for b in range(1, p)), mpmath.mpc(0))
    if abs(_num(out) - xn) > mpmath.mpf(10) ** -25 * (1 + abs(xn)):
        return None
    return out


def _content_root(e, q: int):
    """(c, r) with e = c^q r, c a positive rational (the q-th powers in the rational content of the sum e), so that
    the principal root e^(1/q) = c r^(1/q)."""
    terms = list(e.args) if e.kind == "add" else [e]
    split = []
    for t in terms:
        if t.kind == "number" and api.im(t) == 0:
            split.append((_frac(t), api.number(1)))
        elif t.kind == "mul" and t.args[0].kind == "number" and api.im(t.args[0]) == 0:
            rest = api.number(1)
            for f in t.args[1:]:
                rest = rest * f
            split.append((_frac(t.args[0]), rest))
        else:
            split.append((Fraction(1), t))
    g = 0
    for v, _ in split:
        g = gcd(g, abs(v.numerator))
    c = 1
    if g > 1:
        for pr, ex in _factorint(g).items():
            c *= pr ** (ex // q)
    if c == 1:
        return (Fraction(1), e)
    out = api.number(0)
    for v, rest in split:
        out = out + _fr(v / c ** q) * rest
    return (Fraction(c), out)


def _qsqrt_parts(A):
    """(a, b, c) with A = a + b sqrt(c), a, b rational, c a positive non-square integer, or None."""
    terms = list(A.args) if A.kind == "add" else [A]
    a, b, c = Fraction(0), None, None
    for t in terms:
        if t.kind == "number":
            if api.im(t) != 0:
                return None
            a += _frac(t)
            continue
        coef, rest = Fraction(1), t
        if t.kind == "mul" and len(t.args) == 2 and t.args[0].kind == "number" and api.im(t.args[0]) == 0:
            coef, rest = _frac(t.args[0]), t.args[1]
        if rest.kind != "pow" or rest.args[0].kind != "number" or rest.args[1] != api.rational(1, 2) or b is not None:
            return None
        cc = _frac(rest.args[0])
        if cc.denominator != 1 or cc <= 0:
            return None
        b, c = coef, int(cc)
    return (a, b, c) if b is not None else None


def _rat_sqrt(q: Fraction):
    from math import isqrt
    if q < 0:
        return None
    n, d = isqrt(q.numerator), isqrt(q.denominator)
    return Fraction(n, d) if n * n == q.numerator and d * d == q.denominator else None


def _on_negative_axis(b) -> bool:
    """b is exactly a negative real number (checked with qqbar when its double value is near the negative axis)."""
    try:
        v = _fnum(b)
    except (UnsupportedDomainError, ZeroDivisionError, OverflowError, ValueError):
        return False
    if not (v.real < 0 and abs(v.imag) <= 1e-9 * abs(v)):
        return False
    try:
        bv = to_algnum(b, 128)
    except (UnsupportedDomainError, ValueError, ArithmeticError):
        return False
    return bv.is_real() and bv.sign() < 0


def _merge_sqrts(m):
    """In a product: sqrt(c) sqrt(A) = sqrt(c A) and r sqrt(A) = sqrt(r^2 A) (c, r > 0 rational), sign kept outside."""
    if m.kind != "mul":
        return m
    coef = Fraction(1)
    rads, other = [], []
    for f in m.args:
        if f.kind == "number" and api.im(f) == 0:
            coef *= _frac(f)
        elif f.kind == "pow" and f.args[1] == api.rational(1, 2) and (
                f.args[0].kind == "add" or (f.args[0].kind == "number" and api.im(f.args[0]) == 0
                                            and _frac(f.args[0]) > 0)):
            rads.append(f.args[0])
        else:
            other.append(f)
    if not rads or not any(r.kind == "add" for r in rads):
        return m
    small = max(abs(coef.numerator), coef.denominator) <= 4      # big coefficients stay outside (readability)
    keep = Fraction(1) if small else abs(coef)
    if not small:
        coef = Fraction(1 if coef > 0 else -1)
    inner = _fr(coef * coef)
    for r in rads:
        inner = inner * r
    out = api.sqrt(api.expand(inner)) * (api.number(-1) if coef < 0 else api.number(1)) * _fr(keep)
    for f in other:
        out = out * f
    return out


def _polish(e):
    """Exact, branch-safe clean-up of a radical expression: radicands c (A) and -(A) are expanded, q-th powers in
    the rational content of a radicand are taken out ((c^q r)^(k/q) = c^k r^(k/q) for c > 0), positive square roots
    sqrt(a + b sqrt(c)) are denested when a^2 - b^2 c is a square (sqrt(x) + sign(b) sqrt(y), x + y = a), and a
    numerical coefficient is multiplied into a sum factor when that is shorter."""
    memo: dict = {}

    def shortest(*cs):
        return min(cs, key=api.leaf_count)

    def go(t):
        if t in memo:
            return memo[t]
        k = t.kind
        if k == "add":
            r = api.number(0)
            for x in t.args:
                r = r + go(x)
        elif k == "mul":
            r = api.number(1)
            for x in t.args:
                r = r * go(x)
            r = shortest(r, _merge_sqrts(r))
            if r.kind == "mul" and r.args[0].kind == "number":
                c = r.args[0]
                for i, f in enumerate(r.args[1:], 1):
                    if f.kind == "add" and api.leaf_count(f) <= 60:
                        alt = api.expand(c * f)
                        for j, g in enumerate(r.args[1:], 1):
                            if j != i:
                                alt = alt * g
                        r = shortest(r, alt)
                        break
        elif k == "pow":
            b, ex = go(t.args[0]), t.args[1]
            q = _frac(ex) if ex.kind == "number" and api.im(ex) == 0 else None
            if q is not None and q.denominator > 1:
                if b.kind == "mul" and all(f.kind == "number" for f in b.args[:-1]) and b.args[-1].kind == "add":
                    b = api.expand(b)
                c, rest = _content_root(b, q.denominator)
                r = (_fr(c ** q.numerator) * rest ** _fr(q)) if c != 1 else b ** ex
                if q.denominator == 2 and b.kind in ("add", "mul") and _on_negative_axis(b):
                    # always: an exactly negative radicand sits on the branch cut, where ball arithmetic fails
                    nb = api.add(*[-t for t in b.args]) if b.kind == "add" else -b
                    r = api.I ** api.number(q.numerator) * _polish(nb ** _fr(q))
                if q.denominator == 2:
                    parts = _qsqrt_parts(b)
                    if parts is not None and parts[0] > 0 and parts[0] ** 2 > parts[1] ** 2 * parts[2]:
                        a, bb, cc = parts
                        s = _rat_sqrt(a * a - bb * bb * cc)
                        if s is not None:
                            x, y = (a + s) / 2, (a - s) / 2
                            den = api.sqrt(_fr(x)) + (1 if bb > 0 else -1) * api.sqrt(_fr(y))
                            r = den ** api.number(q.numerator) if q.numerator != 1 else den
            else:
                r = b ** ex
        else:
            r = t
        memo[t] = r
        return r
    return go(e)


def _rpow(cr, r: int, q: int):
    c, e = cr
    t = e ** api.rational(r, q)
    return _fr(c ** r) * t if c != 1 else t


# ------------------------------------------------------------------------------------------------ small degrees

def _real_cbrt(x_expr, sign):
    """The real cube root of a real expression with known sign (+1 / -1)."""
    if sign > 0:
        return x_expr ** api.rational(1, 3)
    return -((-x_expr) ** api.rational(1, 3))


def _cubic_cands(a0: Fraction, a1: Fraction, a2: Fraction):
    """Candidate expressions for the roots of the monic x^3 + a2 x^2 + a1 x + a0: real cube roots when the
    discriminant is negative (one real root); the three Cardano forms otherwise."""
    from .algebraic import _cardano
    from .solve import _sqrt
    b, c, d = a2, a1, a0
    p = c - b * b / 3
    q = 2 * b ** 3 / 27 - b * c / 3 + d
    s = _fr(b / 3)
    disc = q * q / 4 + p ** 3 / 27
    if disc <= 0:
        return _cardano(a0, a1, a2)
    r3 = api.sqrt(api.number(3))
    om1 = api.rational(-1, 2) + api.rational(1, 2) * api.I * r3
    om2 = api.rational(-1, 2) - api.rational(1, 2) * api.I * r3
    if p == 0:
        u = _real_cbrt(_fr(-q), 1 if -q > 0 else -1)
        return [u - s, om1 * u - s, om2 * u - s]
    sd = _sqrt(_fr(disc))
    w1 = _fr(-q / 2) + sd
    w2 = _fr(-q / 2) - sd
    sg1 = 1 if (-q / 2 + 0) > 0 or (-q / 2 == 0) else 1
    # signs of the two radicands: w1 w2 = -p^3/27, w1 + w2 = -q
    s1 = to_algnum(w1).sign()
    s2 = to_algnum(w2).sign()
    del sg1
    n1 = _fr(q / 2) - sd                            # -w1 and -w2 written out, so no negated sum appears
    n2 = _fr(q / 2) + sd
    u = w1 ** api.rational(1, 3) if s1 > 0 else -(n1 ** api.rational(1, 3))
    v = w2 ** api.rational(1, 3) if s2 > 0 else -(n2 ** api.rational(1, 3))
    return [u + v - s, om1 * u + om2 * v - s, om2 * u + om1 * v - s]


def _resolvent_cands(a0: Fraction, a1: Fraction, a2: Fraction):
    """Roots of Ferrari's resolvent cubic y^3 + a2 y^2 + a1 y + a0, a rational root first when there is one (the
    quartic then needs square roots only; preferred: 2y a square), then the Cardano forms."""
    from math import isqrt
    den = 1
    for c in (a0, a1, a2):
        den = _lcm(den, c.denominator)
    ints = [int(a0 * den), int(a1 * den), int(a2 * den), den]
    rat = []

    def is_root_(q):
        return q != 0 and q * (q * (q * ints[3] + ints[2]) + ints[1]) + ints[0] == 0 and q not in rat

    if max(abs(c) for c in ints).bit_length() <= 40:
        # float guesses, then an exact test; a rational root is n/den (den = ints[3], monic cubic scaled by den),
        # and below 2^40 the double values locate n exactly (the resolvent of an irreducible quartic is squarefree)
        import numpy as np
        for z in np.roots([float(c) for c in reversed(ints)]):
            if abs(z.imag) < 1e-6 * (1 + abs(z)):
                q = Fraction(round(z.real * den), den)
                if is_root_(q):
                    rat.append(q)
    else:
        for r in AlgNum.all_roots([str(c) for c in ints]):
            if r.is_rational():
                n, dd = r.rational_value()
                q = Fraction(int(n), int(dd))
                if is_root_(q):
                    rat.append(q)

    def square(q):
        return q >= 0 and isqrt(q.numerator) ** 2 == q.numerator and isqrt(q.denominator) ** 2 == q.denominator

    rat.sort(key=lambda r: (not square(2 * r), abs(r.numerator) + r.denominator))
    if rat:
        return [_fr(r) for r in rat]
    return _cubic_first(a0, a1, a2)


def _cubic_first(a0: Fraction, a1: Fraction, a2: Fraction):
    """[the first Cardano form of _cubic_cands] (the real root when there is one) without building the others."""
    b, c, d = a2, a1, a0
    p = c - b * b / 3
    q = 2 * b ** 3 / 27 - b * c / 3 + d
    if q * q / 4 + p ** 3 / 27 <= 0 or p == 0:
        return _cubic_cands(a0, a1, a2)[:1]
    from .solve import _sqrt
    sd = _sqrt(_fr(q * q / 4 + p ** 3 / 27))
    w1, w2 = _fr(-q / 2) + sd, _fr(-q / 2) - sd
    u = w1 ** api.rational(1, 3) if to_algnum(w1).sign() > 0 else -((_fr(q / 2) - sd) ** api.rational(1, 3))
    v = w2 ** api.rational(1, 3) if to_algnum(w2).sign() > 0 else -((_fr(q / 2) + sd) ** api.rational(1, 3))
    return [u + v - _fr(b / 3)]


def _biquadratic(mon, a, budget):
    """x^4 + p x^2 + r: the root is +-sqrt((-p +- sqrt(p^2 - 4 r)) / 2); both signs from double-precision values."""
    import cmath
    from .solve import _sqrt
    p, r = mon[2], mon[0]
    en = a.enclosure(64)
    t = complex(en[2], en[3])
    import math
    disc = p * p - 4 * r

    def negative(s1):
        """z = (-p + s1 sqrt(disc))/2 is exactly negative iff s1 sqrt(disc) < p (decided with rationals)."""
        return disc >= 0 and ((s1 > 0 and p > 0 and disc < p * p) or (s1 < 0 and (p > 0 or disc > p * p)))

    best = None
    for s1 in (1, -1):
        if disc >= 0:
            zr = (-float(p) + s1 * math.sqrt(float(disc))) / 2
            rz = 1j * math.sqrt(-zr) if negative(s1) else complex(math.sqrt(max(zr, 0.0)))
        else:
            rz = cmath.sqrt((-float(p) + s1 * 1j * math.sqrt(-float(disc))) / 2)
        for s2 in (1, -1):
            d = abs(s2 * rz - t)
            if best is None or d < best[0]:
                best = (d, s1, s2)
    _, s1, s2 = best
    z = (_fr(-p) + s1 * _sqrt(_fr(disc))) / 2
    # an exactly negative z is written I sqrt(-z), keeping the radicand off the branch cut
    neg = negative(s1)
    root_z = api.I * api.sqrt(api.add(*[-t for t in z.args]) if z.kind == "add" else -z) if neg else api.sqrt(z)
    cand = root_z if s2 > 0 else -root_z
    return cand if _fits(cand, budget) and _eq(cand, a) else None


def _ferrari_one(mon, a, budget):
    """Ferrari (Cardano's Ars Magna, 1545) for the one root a: with y = x + a3/4, y^4 + p y^2 + q y + r, m a root of
    the resolvent cubic (rational when there is one), S = sqrt(2m), the roots are (eps S + t sqrt(-(2p + 2m +
    eps S q/m))) / 2 - a3/4; the signs eps, t are chosen from double-precision values and the result is checked."""
    import cmath
    a0, a1, a2, a3 = mon[:4]
    p = a2 - 3 * a3 * a3 / 8
    q = a1 - a3 * a2 / 2 + a3 ** 3 / 8
    r = a0 - a3 * a1 / 4 + a3 * a3 * a2 / 16 - 3 * a3 ** 4 / 256
    if q == 0:
        return None
    ms = _resolvent_cands(-q * q / 8, p * p / 4 - r, p)
    m = ms[0]
    try:
        mf = _fnum(m)
    except (UnsupportedDomainError, ZeroDivisionError, OverflowError, ValueError):
        return None
    if mf == 0:
        return None
    en = a.enclosure(64)
    t0 = complex(en[2], en[3])
    Sf = cmath.sqrt(2 * mf)
    best = None
    for eps in (1, -1):
        ddf = -(2 * float(p) + 2 * mf + eps * Sf * float(q) / mf)
        for t in (1, -1):
            v = (eps * Sf + t * cmath.sqrt(ddf)) / 2 - float(a3) / 4
            if best is None or abs(v - t0) < best[0]:
                best = (abs(v - t0), eps, t)
    _, eps, t = best
    S = api.sqrt(2 * m)
    dd = -(_fr(2 * p) + 2 * m + eps * S * _fr(q) / m)
    cand = (eps * S + t * api.sqrt(dd)) / 2 - _fr(a3 / 4)
    return cand if _fits(cand, budget) and _eq(cand, a) else None


def _by_formula(a, budget):
    d = a.degree()
    cs = [Fraction(c) for c in _min_coeffs(a)]
    mon = [c / cs[-1] for c in cs]
    if d == 4 and mon[1] == 0 and mon[3] == 0:
        e = _biquadratic(mon, a, budget)
        if e is not None:
            return e
    if d == 4:
        e = _ferrari_one(mon, a, budget)
        if e is not None:
            return e
    try:
        cands = _cubic_cands(*mon[:3]) if d == 3 else _ferrari(*mon[:4], cubic=_resolvent_cands)
    except Exception:  # noqa: BLE001 - a failure of the formula: no radical form
        return None
    for cand in _by_closeness(cands, a):
        if _fits(cand, budget) and _eq(cand, a):
            return cand
    return None


# ------------------------------------------------------------------------------------------------ structure

def _binomial(a, budget, unity="power"):
    cs = _min_coeffs(a)
    n = len(cs) - 1
    if any(cs[i] for i in range(1, n)):
        return None
    base = Fraction(-cs[0], cs[-1])
    r = _fr(abs(base)) ** api.rational(1, n)
    # the branch from the argument of a (double precision), then one exact check
    import cmath
    import math
    en = a.enclosure(64)
    th = cmath.phase(complex(en[2], en[3]))
    if a.is_real() and n % 2 == 1:
        cand = r if base > 0 else -r
    else:
        N = n if base > 0 else 2 * n
        j = round(th * N / (2 * math.pi)) % N
        cand = r * _unity(N, j, unity) if j else r
    if _fits(cand, budget) and _eq(cand, a):
        return cand
    cands = []
    if base > 0:
        opts = [(n, 1)]
    else:
        opts = [(2 * n, 1)] + ([(n, -1)] if n % 2 else [])
    for N, sg in opts:
        for j in range(N):
            if N == 2 * n and j % 2 == 0:
                continue
            w = _unity(N, j, unity)
            e = r * w if j else r
            cands.append(sg * e if sg < 0 else e)
    return _pick(cands, a, budget)


def _kth_candidates(bexpr, k, beta, unity="power"):
    """Candidate k-th roots of a radical expression bexpr whose value is beta (an AlgNum)."""
    out = []
    real = beta.is_real()
    for j in range(k):
        out.append(bexpr ** api.rational(1, k) * _unity(k, j, unity))
    if real and k % 2 == 1 and beta.sign() < 0:
        out.append(-((-bexpr) ** api.rational(1, k)))
    return out


def _decomposed(a, budget, depth, unity="power"):
    cs = _min_coeffs(a)
    d = len(cs) - 1
    for k in range(2, d + 1):
        if d % k:
            continue
        if any(cs[i] for i in range(d + 1) if i % k):
            continue
        g = [cs[i] for i in range(0, d + 1, k)]
        beta = a.pow_integer(k)
        e = _expr(beta, budget, depth + 1, unity)
        if e is None:
            continue
        best = _pick(_kth_candidates(e, k, beta, unity), a, budget)
        if best is not None:
            return best
        del g
    # palindromic: alpha + 1/alpha has degree d/2
    if d % 2 == 0 and d >= 4 and all(cs[i] == cs[d - i] for i in range(d + 1)):
        beta = a.add(a.inv())
        e = _expr(beta, budget, depth + 1, unity)
        if e is not None:
            sq = api.sqrt(e * e - 4)
            return _pick([(e + sq) / 2, (e - sq) / 2], a, budget)
    return None


def _is_unity_order(a):
    """n with a a primitive n-th root of unity, or None."""
    d = a.degree()
    if d == 1:
        return None
    cs = _min_coeffs(a)
    if cs[-1] != 1 or abs(cs[0]) != 1 or any(cs[i] != cs[0] * cs[d - i] for i in range(d + 1)):
        return None                                   # cyclotomic polynomials are monic and reciprocal
    for n in range(d + 1, 12 * d + 30):
        if _phi(n) == d and a.pow_integer(n).equals(AlgNum.integer(1)):
            return n
    return None


def _cyclotomic_root(a, budget, unity="power"):
    n = _is_unity_order(a)
    if n is None:
        return None
    zt = _zeta_true(n)
    for j in range(1, n):
        if gcd(j, n) == 1 and zt.pow_integer(j).equals(a):
            e = _unity(n, j, unity)
            return e if _fits(e, budget) else None
    return None


def _in_cyclotomic_field(a, budget, unity="power"):
    """a in Q(zeta_n) for some small n: a polynomial in zeta_n (or in 2 cos(2 pi/n) when a is real)."""
    import mpmath
    d = a.degree()
    cs = _min_coeffs(a)
    disc = int(abs(_disc(cs)))
    if disc == 0:
        return None
    # the ramified primes of Q(zeta_n) divide disc; large prime factors may be index divisors, so only the small
    # ones are candidates (no factorisation of disc is needed)
    primes = [p for p in _primes_upto(64) if disc % p == 0]
    if not primes or not _maybe_abelian(cs):
        return None
    real = a.is_real()
    ns = []
    for n in range(3, 130):
        f = _factorint(n)
        if not all(p in primes or (p == 2 and f[2] <= 3) for p in f):
            continue
        if (_phi(n) // (2 if real else 1)) % d or _phi(n) > 48:
            continue
        if real and n < 5:
            continue
        ns.append(n)
    mpmath.mp.dps = 160
    for n in ns:
        zt = _zeta_true(n)
        if real:
            m = _phi(n) // 2
            theta = zt.add(zt.inv(), 4096)
            basis = [theta.pow_integer(j) for j in range(m)]
            tmul = 0
        else:
            m = _phi(n)
            basis = [zt.pow_integer(j) for j in range(m)]
            tmul = mpmath.pi
        if m < d:
            continue

        def num(x):
            en = x.enclosure(170)
            return mpmath.mpf(en[0]) + tmul * mpmath.mpf(en[1])

        try:
            rel = mpmath.pslq([num(a)] + [num(b) for b in basis], maxcoeff=10 ** 12, maxsteps=100000)
        except Exception:  # noqa: BLE001
            rel = None
        if not rel or rel[0] == 0:
            continue
        co = [Fraction(-c, rel[0]) for c in rel[1:]]
        acc = AlgNum.integer(0)
        for c, b in zip(co, basis):
            acc = acc.add(b.mul(AlgNum.rational(str(c.numerator), str(c.denominator))))
        if not acc.equals(a):
            continue
        # the identity a = sum co_j basis_j was proved above with exact algebraic numbers; write it in Q(zeta_n)
        x: dict = {}
        from math import comb
        for j, c in enumerate(co):
            if not c:
                continue
            if real:                                   # (zeta + 1/zeta)^j
                for i in range(j + 1):
                    k = (j - 2 * i) % n
                    x[k] = x.get(k, 0) + c * comb(j, i)
            else:
                x[j % n] = x.get(j % n, 0) + c
        e = cyclotomic_element_expr(n, x, unity)
        if _fits(e, budget):
            return e
    return None


def _primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def _maybe_abelian(cs) -> bool:
    """False when Q(a) is provably not an abelian field, hence not inside any Q(zeta_n) (Kronecker-Weber): a
    Frobenius cycle type with unequal parts means Q(a) is not normal; for degree <= 7 the Galois group decides."""
    from . import galois
    d = len(cs) - 1
    if any(len(set(t)) > 1 for t in galois.frobenius_cycle_types(cs, 12)):
        return False
    if d <= 7:
        try:
            return galois.galois_group(cs).is_abelian()
        except UnsupportedDomainError:
            return True
    return True


def _disc(cs):
    """Discriminant of the integer polynomial (low to high) via the resultant with its derivative."""
    x = api.symbol("wsDiscVar")
    p = api.number(0)
    for k, c in enumerate(cs):
        p = p + api.number(c) * x ** k
    return int(str(api.discriminant(p, x)))


@_keep_mp_precision
def is_solvable_quintic(poly):
    """Decide whether an irreducible rational quintic (coefficients low to high) has a solvable Galois group:
    Dummit's sextic resolvent below, and :func:`wolfsymb.galois.galois_group` when the resolvent has a repeated
    root (it needs a Tschirnhaus transformation, which galois_group applies). Returns True or False."""
    r = _dummit_solvable(poly)
    if r is None:
        from .galois import galois_group
        r = galois_group([int(c) for c in poly]).solvable
    return r


def _dummit_solvable(poly):
    """Decide whether an irreducible rational quintic (coefficients low to high) has a solvable Galois group.

    The group is solvable iff it lies in the Frobenius group F20 (up to conjugacy), iff the sextic resolvent
    ``prod (y - T_i)`` of the F20-invariant ``T = (x1x2 + x2x3 + x3x4 + x4x5 + x5x1 - x1x3 - x3x5 - x5x2 - x2x4 -
    x4x1)^2`` has a rational root (Dummit 1991; the resolvent method is Stauduhar 1973, Soicher-McKay 1985).
    The six conjugates of T are formed from 60-digit roots, the sextic is rounded to integers (monic after the
    substitution x -> x/lead) and its integer roots are tested exactly. Returns True or False, or None when
    the sextic has a repeated root (a Tschirnhaus transformation would be needed) or the rounding is unsafe."""
    import itertools
    import mpmath
    cs = [int(c) for c in poly]
    if len(cs) != 6:
        raise UnsupportedDomainError("is_solvable_quintic: a quintic is required")
    ints = [str(c) for c in cs]
    mpmath.mp.dps = 80
    lead = cs[-1]
    rts = []
    for a in AlgNum.all_roots(ints):
        en = a.enclosure(90)
        rts.append((mpmath.mpf(en[0]) + 1j * mpmath.mpf(en[1])) * lead)

    def theta(p):
        x = [rts[i] for i in p]
        u = x[0] * x[1] + x[1] * x[2] + x[2] * x[3] + x[3] * x[4] + x[4] * x[0]
        v = x[0] * x[2] + x[2] * x[4] + x[4] * x[1] + x[1] * x[3] + x[3] * x[0]
        return (u - v) ** 2

    vals = []
    for perm in itertools.permutations(range(5)):
        t = theta(perm)
        if not any(abs(t - w) < mpmath.mpf(10) ** -40 for w in vals):
            vals.append(t)
        if len(vals) == 6:
            break
    if len(vals) != 6:
        return None
    # elementary symmetric functions of the six values
    e = [mpmath.mpc(1)] + [mpmath.mpc(0)] * 6
    for t in vals:
        for k in range(6, 0, -1):
            e[k] = e[k] - t * e[k - 1]
    sext = []
    for c in e:
        r = mpmath.nint(c.real)
        if abs(c.real - r) > mpmath.mpf(10) ** -30 or abs(c.imag) > mpmath.mpf(10) ** -30:
            return None
        sext.append(int(r))                       # high to low: y^6 + e1 y^5 + ...
    f = [str(c) for c in reversed(sext)]
    # repeated roots: gcd with the derivative via the discriminant
    if _disc([int(c) for c in f]) == 0:
        return None
    c0 = sext[-1]
    divisors = [d for d in range(1, abs(c0) + 1) if c0 % d == 0] if c0 and abs(c0) < 10 ** 7 else None
    if divisors is None:
        return None if c0 else True
    for d in divisors:
        for y in (d, -d):
            if sum(c * y ** (6 - i) for i, c in enumerate(sext)) == 0:
                return True
    return False


# ------------------------------------------------------------------------------------------------ solvable quintics

def _quintic(a, budget, depth, unity):
    """The root a of an irreducible quintic with a solvable Galois group (C5, D5, F20), see _quintic_roots."""
    cs = _min_coeffs(a)
    if len(cs) != 6:
        return None
    L = cs[5]
    h = tuple(cs[i] * L ** (4 - i) for i in range(5)) + (1,)       # monic integer polynomial of y = L x
    key = ("quintic", h, budget, unity)
    if key not in _cache:
        _cache[key] = _quintic_roots(h, budget, depth, unity)
    exprs = _cache[key]
    if exprs is None:
        return None
    e = exprs.get(a.index() if hasattr(a, "index") else -1)
    if e is None:
        refs = [AlgNum.root([str(c) for c in cs], k) for k in range(1, 6)]
        idx = next((k + 1 for k, r in enumerate(refs) if r.equals(a)), None)
        e = exprs.get(idx)
    if e is None:
        return None
    return e if L == 1 else e / api.number(L)


def _cyclic_order(ys):
    """A cyclic order (y_0, ..., y_4) of the roots such that the Galois group lies in the Frobenius group F20
    generated by k -> k + 1 and k -> 2k (indices mod 5), or None. The F20-invariant of Dummit (1991),
    theta = (sum y_k y_(k+1) - sum y_k y_(k+2))^2, is an integer exactly for that order when the group is solvable
    (its six values are the roots of the resolvent sextic); repeated values are separated by a Tschirnhaus
    transformation z = y^2 + c y, which does not change the Galois action."""
    import itertools
    import mpmath
    reps = []
    seen = set()
    for perm in itertools.permutations(range(5)):
        if perm[0] != 0:
            continue
        cyc = tuple(perm)
        if cyc in seen:
            continue
        for u in range(1, 5):                           # the F20 coset: k -> u k + s gives the same theta
            for s in range(5):
                seen.add(tuple(cyc[(u * k + s) % 5] for k in range(5)))
        reps.append(cyc)
    for c in range(0, 8):
        zs = [y * y + c * y if c else y for y in ys]
        vals = []
        for cyc in reps:
            z = [zs[i] for i in cyc]
            u = sum(z[k] * z[(k + 1) % 5] for k in range(5))
            v = sum(z[k] * z[(k + 2) % 5] for k in range(5))
            vals.append((u - v) ** 2)
        tol = mpmath.mpf(10) ** (-mpmath.mp.dps // 3)
        if any(abs(vals[i] - vals[j]) < tol * (1 + abs(vals[i])) for i in range(6) for j in range(i)):
            continue
        hits = [i for i, t in enumerate(vals) if abs(t.imag) < tol * (1 + abs(t))
                and abs(t.real - mpmath.nint(t.real)) < tol * (1 + abs(t))]
        return reps[hits[0]] if len(hits) == 1 else None
    return None


def _int_poly_from_roots(vals, tol):
    """The integer polynomial prod (Y - v) (coefficients low to high), or None when rounding is unsafe."""
    import mpmath
    e = [mpmath.mpc(1)]
    for v in vals:
        e = [mpmath.mpc(0)] + e
        for k in range(len(e) - 1):
            e[k] -= v * e[k + 1]
    out = []
    for c in e:
        r = mpmath.nint(c.real)
        if abs(c.imag) > tol * (1 + abs(c)) or abs(c.real - r) > tol * (1 + abs(c)):
            return None
        out.append(int(r))
    return out


def _alg_near(coeffs, target):
    """The root of the integer polynomial closest to the mpmath number target (exact AlgNum)."""
    import mpmath
    if all(c == 0 for c in coeffs[:-1]):
        return AlgNum.integer(0)
    best = None
    for r in AlgNum.all_roots([str(c) for c in coeffs]):
        en = r.enclosure(200)
        d = abs(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) - target)
        if best is None or d < best[0]:
            best = (d, r)
    return best[1]


def _quintic_roots(h, budget, depth, unity):
    """Radicals for the five roots of the monic integer quintic h with a solvable Galois group, as {Root index:
    expression}. Lagrange resolvents (Lagrange 1771) along the cyclic order of :func:`_cyclic_order` give
    r_j = sum_k zeta^(jk) y_k (zeta = exp(2 pi i/5)); the numbers R_1 = r_1^5 and P_j = r_j r_1^(5-j) are fixed by
    the 5-cycle, their Galois orbits are {r_c^5}, {r_(cj) r_c^(5-j)} (c = 1..4), so they are roots of integer quartics
    and are written in radicals by the quartic formula (or as cyclotomic numbers); with mu_j = P_j / R_1,
        y = (1/5) (-h_4 + sum_(j=1)^4 zeta^(-jk) mu_j rho^j),   rho^5 = R_1
    (Dummit, Solving solvable quintics, Math. Comp. 57 (1991), gives these quantities in closed form; here they are
    computed and certified). Exact certificate: in Q(zeta, R_1, mu_2, mu_3, mu_4)[t]/(t^5 - R_1), with the field built
    from a primitive element (numberfield.primitive_element, Loos), h((-h_4 + sum mu_j t^j)/5) = 0; hence for every
    fifth root rho of R_1 the five values are roots of h, and each is matched to its Root index numerically (the
    roots of h are separated)."""
    import mpmath
    from .galois import galois_group
    from .numberfield import primitive_element, _Field
    try:
        if not galois_group(list(h)).solvable:
            return None
    except UnsupportedDomainError:
        return None
    roots = [AlgNum.root([str(c) for c in h], k) for k in range(1, 6)]      # Root (Mathematica) order
    big = max(abs(c) for c in h) + 2
    dps = 60 + int(30 * mpmath.log10(5 * big))
    mpmath.mp.dps = dps
    ys = []
    for r in roots:
        en = r.enclosure(int(dps * 3.4) + 20)
        ys.append(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])))
    cyc = _cyclic_order(ys)
    if cyc is None:
        return None
    z = mpmath.expjpi(mpmath.mpf(2) / 5)
    tol = mpmath.mpf(10) ** (-dps // 3)
    for u in range(1, 5):                              # an orientation with r_1 != 0
        order = [cyc[(u * k) % 5] for k in range(5)]
        y = [ys[i] for i in order]
        r = [sum(z ** (j * k) * y[k] for k in range(5)) for j in range(5)]
        if abs(r[1]) > tol * (1 + max(abs(v) for v in y)):
            break
    else:
        return None
    QR = _int_poly_from_roots([r[c] ** 5 for c in range(1, 5)], tol)
    if QR is None:
        return None
    R1 = _alg_near(QR, r[1] ** 5)
    P = {}
    for j in range(2, 5):
        Qj = _int_poly_from_roots([r[(c * j) % 5] * r[c] ** (5 - j) for c in range(1, 5)], tol)
        if Qj is None:
            return None
        P[j] = _alg_near(Qj, r[j] * r[1] ** (5 - j))
    zeta = _zeta_true(5)
    mu = {j: (P[j].div(R1) if not P[j].is_zero() else AlgNum.integer(0)) for j in P}
    mu[1] = AlgNum.integer(1)
    # exact certificate in K[t]/(t^5 - R1), K = Q(zeta, R1, mu_2, mu_3, mu_4)
    gens = [zeta, R1] + [mu[j] for j in (2, 3, 4)]
    pe = primitive_element(gens)
    F = _Field([Fraction(c) for c in pe.poly])
    rep = {id(g): r for g, r in zip(gens, pe.reps)}
    Rk = rep[id(R1)]
    mk = {1: F.one, 2: rep[id(gens[2])], 3: rep[id(gens[3])], 4: rep[id(gens[4])]}

    def tmul(f, g):                                    # polynomials in t (lists of field elements), t^5 = R1
        out = [F.zero] * 5
        for i, x in enumerate(f):
            if not F.is_zero(x):
                for k, w in enumerate(g):
                    if not F.is_zero(w):
                        t = F.mul(x, w)
                        if i + k >= 5:
                            t = F.mul(t, Rk)
                        out[(i + k) % 5] = F.add(out[(i + k) % 5], t)
        return out

    E = [F.conv(Fraction(-h[4], 5))] + [F.scale(mk[j], Fraction(1, 5)) for j in range(1, 5)]
    acc = [F.conv(h[0])] + [F.zero] * 4
    pw = [F.one] + [F.zero] * 4
    for i in range(1, 6):
        pw = tmul(pw, E)
        for k in range(5):
            acc[k] = F.add(acc[k], F.scale(pw[k], Fraction(h[i])))
    if any(not F.is_zero(c) for c in acc):
        return None
    # radicals for R1 and mu_j (degree <= 4, each verified by _expr), then the five roots. rho is the principal
    # fifth root of R1, or the real one when R1 is real (no branch-cut ambiguity); rho = zeta^c r_1 exactly, and
    # E_k = (1/5)(-h_4 + sum_j zeta^(-jk) mu_j rho^j) = E_0(zeta^(c-k) r_1) = y_(k-c) (Lagrange inversion).
    if R1.is_real() and R1.sign() < 0:
        Rex = _expr(R1.neg(), budget, depth + 1, unity)
        sgn = -1
    else:
        Rex = _expr(R1, budget, depth + 1, unity)
        sgn = 1
    if Rex is None:
        return None
    Rc = _content_root(Rex, 5)
    en = R1.enclosure(int(dps * 3.4) + 20)
    Rn = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1]))
    rho_n = -mpmath.root(-Rn.real, 5) if sgn < 0 else mpmath.power(Rn, mpmath.mpf(1) / 5)
    w = rho_n / r[1]
    c = int(mpmath.nint(mpmath.arg(w) * 5 / (2 * mpmath.pi))) % 5
    if abs(w - z ** c) > tol:
        return None
    mex = {1: api.number(1)}
    for j in (2, 3, 4):
        if mu[j].is_zero():
            mex[j] = None
            continue
        mex[j] = _expr(mu[j], budget, depth + 1, unity)
        if mex[j] is None:
            return None
    rho = _rpow(Rc, 1, 5)
    rho = -rho if sgn < 0 else rho
    # the term V_j = mu_j rho^j of E_0 in one of two forms: mu_j rho^j, or zeta^(e_j) R_j^(1/5) with R_j = V_j^5 =
    # mu_j^5 R1^j a root of the same quartic (checked with qqbar), e_j fixed numerically (separation |V_j| |zeta - 1|)
    terms = {}
    for j in range(1, 5):
        if mex[j] is None:
            continue
        t1 = mex[j] * (rho ** api.number(j) if j > 1 else rho)
        terms[j] = (t1, 0)
        Rj = mu[j].pow_integer(5).mul(R1.pow_integer(j))
        if j == 1 or Rj.degree() > 4:
            continue
        en = mu[j].enclosure(int(dps * 3.4) + 20)
        Vn = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) * rho_n ** j
        en = Rj.enclosure(int(dps * 3.4) + 20)
        Rjn = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1]))
        neg = Rj.is_real() and Rj.sign() < 0
        Rje = _expr(Rj.neg() if neg else Rj, budget, depth + 1, unity)
        if Rje is None:
            continue
        base_n = -mpmath.root(-Rjn.real, 5) if neg else mpmath.power(Rjn, mpmath.mpf(1) / 5)
        w2 = Vn / base_n
        ej = int(mpmath.nint(mpmath.arg(w2) * 5 / (2 * mpmath.pi))) % 5
        if abs(w2 - z ** ej) > tol * (1 + abs(w2)):
            continue
        base = _rpow(_content_root(Rje, 5), 1, 5)
        t2 = -base if neg else base
        if api.leaf_count(t2) < api.leaf_count(t1):
            terms[j] = (t2, ej)
    out = {}
    for k in range(5):
        e = api.number(-h[4])
        for j, (t, ej) in terms.items():
            e = e + _unity(5, ej - j * k, unity) * t
        e = e / api.number(5)
        idx = order[(k - c) % 5] + 1
        if _fits(e, budget):
            out[idx] = e
    return out


# ------------------------------------------------------------------------------------------------ solvable towers

def _block_systems(gens, n, i0):
    """The block systems of the transitive permutation group <gens> (as lists of blocks), one for every minimal
    block containing i0 and another point (Atkinson's algorithm: join two points, close under the generators)."""
    out = {}
    for j in range(n):
        if j == i0:
            continue
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        queue = [(i0, j)]
        parent[find(j)] = find(i0)
        while queue:
            x, y = queue.pop()
            for g in gens:
                a, b = find(g[x]), find(g[y])
                if a != b:
                    parent[b] = a
                    queue.append((g[x], g[y]))
        cls = {}
        for x in range(n):
            cls.setdefault(find(x), []).append(x)
        blocks = sorted(tuple(c) for c in cls.values())
        if 1 < len(blocks) < n:
            out[tuple(blocks)] = None
    return list(out)


def _vandermonde_rational(betas, vals, D, dps):
    """The rational coefficients q (denominators dividing D) with sum_l q_l beta_j^l = vals_j for every j, or None."""
    import mpmath
    b = len(betas)
    V = mpmath.matrix([[betas[j] ** l for l in range(b)] for j in range(b)])
    try:
        sol = mpmath.lu_solve(V, mpmath.matrix(vals))
    except ZeroDivisionError:
        return None
    tol = mpmath.mpf(10) ** (-(dps // 3))
    out = []
    for l in range(b):
        x = sol[l] * D
        r = mpmath.nint(x.real)
        if abs(x.imag) > tol * (1 + abs(x)) or abs(x.real - r) > tol * (1 + abs(x)):
            return None
        out.append(Fraction(int(r), D))
    return tuple(out)


def _int_disc(cs):
    """|disc| of the monic integer polynomial cs (low to high), at least 1."""
    d = _disc(cs)
    return abs(d) or 1


class _Tower:
    """Radicals for the roots of a monic integer polynomial h of degree n = a b whose Galois group G is solvable
    and imprimitive: a block system of G with b blocks of size a <= 4 gives the subfield Q(beta) of degree b
    (beta a symmetric function of the roots of one block, with distinct values on the b blocks), the roots of one
    block are the roots of g(x) = prod_(i in block) (x - y_i), a polynomial of degree a over Q(beta) (its
    coefficients are written in the basis 1, beta, ..., beta^(b-1) by interpolation over the conjugate blocks with
    denominators dividing disc(m_beta)), and the root is written by the quadratic, Cardano or Ferrari formula over
    Q(beta) with beta in radicals (degree b <= 5, recursively). Exact certificate: g divides h in Q(beta)[x]
    (division in Q[t]/(m_beta)); every formula used yields a root of g for every choice of the radical branches
    (the dependent radicals are written through the independent ones), so the expression is a root of h, and it is
    identified with the indexed root numerically (the roots of h are separated)."""

    def __init__(self, h, budget, depth, unity):
        import mpmath
        from .galois import galois_group
        self.h = h
        self.n = n = len(h) - 1
        self.budget, self.depth, self.unity = budget, depth, unity
        self.ok = False
        G = galois_group(list(h))
        if not G.solvable:
            return
        self.gens = [tuple(i - 1 for i in g) for g in G.generators()]
        big = max(abs(c) for c in h) + 2
        self.dps = dps = 60 + int(n * 4 * mpmath.log10(big))
        roots = AlgNum.all_roots([str(c) for c in h])
        self.roots = roots
        with mpmath.workdps(dps + 10):
            ys = []
            for r in roots:
                en = r.enclosure(int(dps * 3.4) + 40)
                ys.append(mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])))
            self.ys = ys
            self.sep = min(abs(ys[i] - ys[j]) for i in range(n) for j in range(i))
        self.ok = True
        self.memo = {}

    # -- one block system --------------------------------------------------------------------------------

    def _subfield(self, blocks, kind):
        """(m_beta, K, betas, g-coefficients as K elements per block) or None."""
        import mpmath
        from .numberfield import _Field
        ys = self.ys
        dps = self.dps
        with mpmath.workdps(dps):
            def inv_(blk):
                # kind 0..a-1: the elementary symmetric function e_(kind+1) of the block; kind a: the sum of
                # squares; then e_1 + 2 e_2 + 3 e_3 + ...
                e = [mpmath.mpc(1)]
                for i in blk:
                    e = [mpmath.mpc(0)] + e
                    for t in range(len(e) - 1):
                        e[t] -= ys[i] * e[t + 1]
                a_ = len(blk)
                el = [(-1) ** k * e[a_ - k] for k in range(a_ + 1)]          # el[k] = e_k
                if kind < a_:
                    return el[kind + 1]
                if kind == a_:
                    return el[1] ** 2 - 2 * el[2]
                return sum((k * el[k] for k in range(1, a_ + 1)), mpmath.mpc(0))
            betas = [inv_(b) for b in blocks]
            tol = mpmath.mpf(10) ** (-(dps // 3))
            if any(abs(betas[i] - betas[j]) < tol * (1 + abs(betas[i])) for i in range(len(betas)) for j in range(i)):
                return None
            mb = _int_poly_from_roots(betas, tol)
            if mb is None:
                return None
            K = _Field([Fraction(c) for c in mb])
            D = _int_disc(mb)
            a = len(blocks[0])
            coeffs = []                                  # coefficient of x^k (k < a) of g, as a K element
            for k in range(a):
                vals = []
                for blk in blocks:
                    e = [mpmath.mpc(1)]                  # prod (x - y): coefficients low to high
                    for i in blk:
                        e = [mpmath.mpc(0)] + e
                        for t in range(len(e) - 1):
                            e[t] -= ys[i] * e[t + 1]
                    vals.append(e[k])
                q = _vandermonde_rational(betas, vals, D, dps)
                if q is None:
                    return None
                coeffs.append(q)
        # exact certificate: g | h over K
        rem = [K.conv(c) for c in self.h]
        g = coeffs + [K.one]
        for top in range(len(rem) - 1, a - 1, -1):
            c = rem[top]
            if K.is_zero(c):
                continue
            for k in range(a + 1):
                rem[top - a + k] = K.sub(rem[top - a + k], K.mul(c, g[k]))
        if any(not K.is_zero(c) for c in rem[:a]):
            return None
        return mb, K, betas, coeffs

    def expr(self, i0):
        if i0 in self.memo:
            return self.memo[i0]
        best = None
        for blocks in _block_systems(self.gens, self.n, i0):
            a, b = len(blocks[0]), len(blocks)
            if a > 4 or b > 5:
                continue
            for kind in range(a + 2):
                sub = self._subfield(blocks, kind)
                if sub is None:
                    continue
                e = self._build(blocks, sub, i0)
                if e is not None and (best is None or dag_size(e) < dag_size(best)):
                    best = e
                break
        self.memo[i0] = best
        return best

    # -- the formula over K ------------------------------------------------------------------------------

    def _build(self, blocks, sub, i0):
        import mpmath
        mb, K, betas, coeffs = sub
        j0 = next(j for j, blk in enumerate(blocks) if i0 in blk)
        beta = _alg_near(mb, betas[j0])
        B = _expr(beta, self.budget, self.depth + 1, self.unity)
        if B is None:
            return None
        Bpows = [api.number(1), B] + [B ** api.number(k) for k in range(2, K.d)]

        def kx(q):
            e = api.number(0)
            for l, c in enumerate(q):
                if c:
                    e = e + _fr(c) * Bpows[l]
            return e

        def kv(q):                                    # numeric value at beta_j0
            return sum((mpmath.mpf(c.numerator) / c.denominator * betas[j0] ** l for l, c in enumerate(q) if c),
                       mpmath.mpc(0))
        a = len(blocks[0])
        cs = [tuple(c) for c in coeffs]
        cands = _k_formula(K, cs, a, kx, kv, self.unity, self.dps)
        if not cands:
            return None
        target = self.ys[i0]
        best = None
        for c in cands:
            try:
                v = _num_cut(c, self.dps)
            except (UnsupportedDomainError, ZeroDivisionError, ValueError, OverflowError):
                continue
            d = abs(v - target)
            if best is None or d < best[0]:
                best = (d, c)
        if best is None or best[0] > self.sep / 4:
            return None
        e = best[1]
        return e if _fits(e, self.budget) else None


def _k_formula(K, cs, a, kx, kv, unity, dps):
    """Candidate expressions (each a root of x^a + sum cs[k] x^k over K for every branch of its radicals) for all
    the roots: quadratic formula, Cardano, Ferrari; cs are K elements, kx(K element) its expression, kv its value."""
    import mpmath
    if a == 2:
        c0, c1 = cs
        disc = K.sub(K.mul(c1, c1), K.scale(c0, Fraction(4)))
        sd = api.sqrt(kx(disc))
        return [(-kx(c1) + sd) / 2, (-kx(c1) - sd) / 2]
    if a == 3:
        c0, c1, c2 = cs
        s = K.scale(c2, Fraction(1, 3))
        p = K.sub(c1, K.scale(K.mul(c2, c2), Fraction(1, 3)))
        q = K.add(K.sub(K.scale(K.power(c2, 3), Fraction(2, 27)), K.scale(K.mul(c2, c1), Fraction(1, 3))), c0)
        return [t - kx(s) for t in _k_depressed_cubic(K, p, q, kx, kv, unity, dps)]
    if a == 4:
        c0, c1, c2, c3 = cs
        A = c3
        p = K.sub(c2, K.scale(K.mul(A, A), Fraction(3, 8)))
        q = K.add(K.sub(c1, K.scale(K.mul(A, c2), Fraction(1, 2))), K.scale(K.power(A, 3), Fraction(1, 8)))
        r = K.add(K.sub(c0, K.scale(K.mul(A, c1), Fraction(1, 4))),
                  K.sub(K.scale(K.mul(K.mul(A, A), c2), Fraction(1, 16)), K.scale(K.power(A, 4), Fraction(3, 256))))
        sh = kx(K.scale(A, Fraction(1, 4)))
        out = []
        if K.is_zero(q):
            sd = api.sqrt(kx(K.sub(K.mul(p, p), K.scale(r, Fraction(4)))))
            for sg in (1, -1):
                z = (-kx(p) + sg * sd) / 2
                for t in (1, -1):
                    out.append(t * api.sqrt(z) - sh)
            return out
        # resolvent m^3 + p m^2 + (p^2/4 - r) m - q^2/8: a root in K (exact) when there is one, else Cardano
        r1 = K.sub(K.scale(K.mul(p, p), Fraction(1, 4)), r)
        r0 = K.scale(K.mul(q, q), Fraction(-1, 8))
        m_expr = None
        m_k = _k_cubic_root(K, r0, r1, p)
        if m_k is not None:
            if K.is_zero(m_k):
                return []
            m_expr = kx(m_k)
            qm = kx(K.div(q, m_k))
        else:
            s3 = K.scale(p, Fraction(1, 3))
            pp = K.sub(r1, K.scale(K.mul(p, p), Fraction(1, 3)))
            qq = K.add(K.sub(K.scale(K.power(p, 3), Fraction(2, 27)), K.scale(K.mul(p, r1), Fraction(1, 3))), r0)
            for t in _k_depressed_cubic(K, pp, qq, kx, kv, unity, dps):
                m_expr = t - kx(s3)
                try:
                    if abs(_num_cut(m_expr, 30)) > mpmath.mpf(10) ** -20:
                        break
                except (UnsupportedDomainError, ZeroDivisionError):
                    continue
            else:
                return []
            qm = kx(q) / m_expr
        S = api.sqrt(2 * m_expr)
        for eps in (1, -1):
            dd = -(2 * kx(p) + 2 * m_expr + eps * S * qm)
            for t in (1, -1):
                out.append((eps * S + t * api.sqrt(dd)) / 2 - sh)
        return out
    return []


def _k_depressed_cubic(K, p, q, kx, kv, unity, dps):
    """The three Cardano expressions for the roots of t^3 + p t + q over K: u - p/(3u), u = w^k A^(1/3),
    A = -q/2 + sqrt(q^2/4 + p^3/27) (the other square root when A = 0); each is a root for every branch."""
    import mpmath
    third = api.rational(1, 3)
    if K.is_zero(p):
        base = (-kx(q)) ** third
        return [_unity(3, k, unity) * base if k else base for k in range(3)]
    disc = K.add(K.scale(K.mul(q, q), Fraction(1, 4)), K.scale(K.power(p, 3), Fraction(1, 27)))
    sd = api.sqrt(kx(disc)) if not K.is_zero(disc) else api.number(0)
    A = -kx(q) / 2 + sd
    try:
        if abs(_num_cut(A, 30)) < mpmath.mpf(10) ** -20:
            A = -kx(q) / 2 - sd
    except (UnsupportedDomainError, ZeroDivisionError):
        pass
    base = A ** third
    out = []
    for k in range(3):
        u = _unity(3, k, unity) * base if k else base
        out.append(u - kx(p) / (3 * u))
    return out


def _k_cubic_root(K, r0, r1, r2):
    """A root in K of m^3 + r2 m^2 + r1 m + r0 (coefficients in K), or None: candidate values from the conjugate
    cubics (over every embedding of K) are interpolated and checked exactly."""
    import itertools
    import mpmath
    d = K.d
    with mpmath.workdps(60):
        hb = [mpmath.mpf(c.numerator) / c.denominator for c in K.h]
        emb = mpmath.polyroots(list(reversed(hb)), maxsteps=200, extraprec=200) if d > 1 else [mpmath.mpf(-hb[0])]

        def ev(q, t):
            return sum((mpmath.mpf(c.numerator) / c.denominator * t ** l for l, c in enumerate(q)), mpmath.mpc(0))
        rootsets = []
        for t in emb:
            co = [ev(r2, t), ev(r1, t), ev(r0, t)]
            rootsets.append(mpmath.polyroots([1, co[0], co[1], co[2]], maxsteps=200, extraprec=200))
        D = abs(_disc([int(c * _den(K.h)) for c in K.h])) or 1
        for choice in itertools.product(*rootsets):
            if d == 1:
                cand = [mpmath.mpc(choice[0])]
            else:
                V = mpmath.matrix([[t ** l for l in range(d)] for t in emb])
                try:
                    sol = mpmath.lu_solve(V, mpmath.matrix(list(choice)))
                except ZeroDivisionError:
                    continue
                cand = [sol[l] for l in range(d)]
            q = []
            okc = True
            for x in cand:
                for den in (1, D, D * D):
                    y = x * den
                    if abs(y.imag) < 1e-25 * (1 + abs(y)) and abs(y.real - mpmath.nint(y.real)) < 1e-25 * (1 + abs(y)):
                        q.append(Fraction(int(mpmath.nint(y.real)), den))
                        break
                else:
                    okc = False
                    break
            if not okc:
                continue
            m = tuple(q)
            val = K.add(K.add(K.mul(K.mul(m, m), K.add(m, r2)), K.mul(r1, m)), r0)
            if K.is_zero(val):
                return m
    return None


def _den(cs):
    from math import lcm
    d = 1
    for c in cs:
        d = lcm(d, Fraction(c).denominator)
    return d


def _only_2power_radicals(e) -> bool:
    """Every radical of e is a 2^k-th root (and no root of unity of odd order)."""
    stack = [e]
    seen = set()
    while stack:
        t = stack.pop()
        if t in seen:
            continue
        seen.add(t)
        if t.kind == "pow":
            ex = t.args[1]
            if ex.kind == "number":
                q = _frac(ex)
                if q.denominator & (q.denominator - 1):
                    return False
        if t.kind not in ("number", "symbol", "constant"):
            stack.extend(t.args)
    return True


def _tower_root(a, budget, depth, unity):
    """A root of an irreducible polynomial of degree 6 to 10 with a solvable imprimitive Galois group, see _Tower."""
    cs = _min_coeffs(a)
    n = len(cs) - 1
    if n < 6 or n > 10:
        return None
    L = cs[-1]
    h = tuple(cs[i] * L ** (n - 1 - i) for i in range(n)) + (1,)
    key = ("tower", h, budget, unity)
    T = _cache.get(key)
    if T is None:
        try:
            T = _Tower(list(h), budget, depth, unity)
        except UnsupportedDomainError:
            T = False
        _cache[key] = T
    if not T or not T.ok:
        return None
    en = a.enclosure(200)
    import mpmath
    with mpmath.workdps(60):
        tgt = mpmath.mpc(mpmath.mpf(en[0]), mpmath.mpf(en[1])) * L
        i0 = min(range(n), key=lambda i: abs(T.ys[i] - tgt))
    e = T.expr(i0)
    if e is None:
        return None
    return e if L == 1 else e / api.number(L)


# ------------------------------------------------------------------------------------------------ driver

def _expr(a, budget, depth=0, unity="power"):
    d = a.degree()
    if depth > 6:
        return None
    if d <= 2:
        return from_algnum(a, None, degree_two_radicals=True)
    for fn in (_cyclotomic_root, _binomial):
        e = fn(a, budget, unity)
        if e is not None:
            return e
    if d in (3, 4):
        e = _by_formula(a, budget)
        if e is not None:
            return e
    e = _decomposed(a, budget, depth, unity)
    if e is not None and 6 <= d <= 10 and depth == 0 and _only_2power_radicals(e) and api.leaf_count(e) >= 15:
        # a 2-power tower (square roots only): another subfield can give a shorter form than the functional
        # decomposition (sqrt(2) + sqrt(3) + sqrt(5) instead of sqrt(10 + 2 sqrt(6) + ...))
        t = _tower_root(a, budget, depth, unity)
        if t is not None and api.leaf_count(_polish(t)) < api.leaf_count(_polish(e)):
            return t
    if e is not None:
        return e
    if d >= 3:
        e = _in_cyclotomic_field(a, budget, unity)
        if e is not None:
            return e
    if d == 5:
        e = _quintic(a, budget, depth, unity)
        if e is not None:
            return e
    if 6 <= d <= 10:
        e = _tower_root(a, budget, depth, unity)
        if e is not None:
            return e
    return None


@_keep_mp_precision
def to_radicals(expr, budget: int = _BUDGET, unity: str = "power"):
    """Replace every ``root`` object of expr by a proved-equal expression in radicals when one is found
    (see the module docstring); the others are left unchanged. ``budget`` bounds the size of each result (distinct
    subexpressions, :func:`dag_size`); ``unity="radicals"`` writes roots of unity and cyclotomic numbers in nested
    radicals of rational numbers instead of powers ``(-1)^(a/b)``.

    >>> from wolfsymb.algebraic import root
    >>> to_radicals(root([-2, 0, 0, 1], 1))
    2^(1/3)"""
    if unity not in ("power", "radicals"):
        raise UnsupportedDomainError('to_radicals: unity must be "power" or "radicals"')
    expr = api._as_expr(expr)
    if "root" not in _core.function_names(expr):
        return expr
    found: dict = {}

    def walk(t):
        if t.kind in ("number", "symbol", "constant"):
            return
        if is_root(t):
            found[t] = None
            return
        for x in t.args:
            walk(x)

    walk(expr)
    for call in found:
        a = to_algnum(call)
        e = _expr(a, budget, 0, unity)
        if e is not None:
            expr = api.replace(expr, call, _shorter(e, a))
    return expr


def _shorter(e, a):
    """The exact clean-up of e (_polish: its optional rewrites are taken only when shorter; a square root of an
    exactly negative number is always written I sqrt(-A))."""
    return _polish(e)


def _s_to_radicals(e, *opts):
    """toRadicals(e, budget -> n, unity -> "radicals")."""
    kw = {}
    for o in opts:
        if isinstance(o, tuple) and len(o) == 2:
            key = str(o[0]).strip('"').lower()
            val = str(o[1]).strip('"')
            if key == "budget":
                kw["budget"] = int(val)
                continue
            if key == "unity":
                if val not in ("power", "radicals"):
                    raise UnsupportedDomainError('toRadicals: unity must be "power" or "radicals"')
                kw["unity"] = val
                continue
        raise UnsupportedDomainError(f"toRadicals: unsupported option {o}")
    return to_radicals(e, **kw)


SCRIPT_FUNCTIONS = {
    "toRadicals": _s_to_radicals,
}
