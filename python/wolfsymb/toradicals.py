"""``to_radicals``: write ``root`` objects in radicals when possible (core plan C1b; Mathematica ``ToRadicals``).

>>> from wolfsymb import parse
>>> from wolfsymb.algebraic import root
>>> from wolfsymb.toradicals import to_radicals
>>> to_radicals(root([-2, 0, 0, 1], 1))
2^(1/3)

Every ``root(k, c0, ..., cn)`` in the expression is replaced by an expression in radicals that is **proved equal**
to it (FLINT ``qqbar`` equality, so the branch is the indexed one); a root without a verified radical form (or one
larger than ``budget`` leaves) is left as it is. The methods, tried in this order on the minimal polynomial f:

1. degree 1 and 2: rationals and square roots;
2. f a cyclotomic polynomial: the root of unity ``exp(2 pi i j / n)`` from Gauss periods (Lagrange resolvents
   along a chain of prime-index subgroups of ``(Z/p)^*``; ``zeta_expr(n)``);
3. a binomial ``x^n - a``: ``|a|^(1/n)`` times a root of unity;
4. degree 3 (real radicals ``u + v`` when there is one real root, Cardano with complex cube roots otherwise,
   as Mathematica does) and degree 4 (Ferrari, the resolvent cubic in its real form when possible), reusing the
   formulas of :mod:`wolfsymb.algebraic`;
5. ``f(x) = g(x^k)``: ``alpha^k`` is a root of g, recursively; palindromic f: ``alpha + 1/alpha`` has half the
   degree and alpha solves a quadratic over it;
6. an element of a cyclotomic field ``Q(zeta_n)`` (found by an integer-relation search and then verified
   exactly): a polynomial in the radical form of ``zeta_n``. This covers ``2 cos(2 pi/11)`` and ``cos(2 pi/17)``;
7. quintics with a solvable group: the root stays a ``root`` object. :func:`is_solvable_quintic` decides
   solvability by the F20 resolvent (Dummit's test); the radical formulas of Dummit (1991) are not implemented.

**Algorithms and credits.** Cubic and quartic formulas: Cardano and Ferrari, with the real-radical form of the
cubic (casus irreducibilis keeps the complex cube roots, as Mathematica does). Roots of unity: Gauss periods and
Gauss-Lagrange resolvents (Gauss, Disquisitiones Arithmeticae 1801; the tower of prime-index subgroups follows
Weber's Lehrbuch der Algebra and Keckeisen's treatment of Gauss periods); each resolvent power ``R^q`` is computed
exactly as a formal sum over the periods of the previous level, and every branch is fixed by exact ``qqbar``
equality (Johansson, Calcium/FLINT, 2018-2021). Cyclotomic-field elements: integer-relation search (Ferguson-
Bailey PSLQ, 1992, via mpmath) followed by exact verification. Solvable quintics: Dummit, Solving solvable
quintics, Math. Comp. 57 (1991); Galois group decided by resolvents (Stauduhar 1973; Soicher-McKay 1985), see
:func:`is_solvable_quintic`. Complexity: the tower for zeta_p does O(p) formal products of length O(p q) per
level, with number of levels the number of prime factors of p-1; the radical expression grows by a factor of
about q per level.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

from . import _core, api
from .algebraic import AlgNum, _clear, _ferrari, _frac, _fr, from_algnum, is_root, to_algnum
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

__all__ = ["to_radicals", "zeta_expr", "is_solvable_quintic", "SCRIPT_FUNCTIONS"]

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
    """Principal-branch mpmath value of a numeric radical expression."""
    import mpmath
    mpmath.mp.dps = dps

    def go(t):
        k = t.kind
        if k == "number":
            q = _frac(api.re(t))
            v = mpmath.mpf(q.numerator) / q.denominator
            im = _frac(api.im(t))
            return mpmath.mpc(v, mpmath.mpf(im.numerator) / im.denominator) if im != 0 else mpmath.mpc(v)
        if k == "add":
            return sum((go(x) for x in t.args), mpmath.mpc(0))
        if k == "mul":
            r = mpmath.mpc(1)
            for x in t.args:
                r *= go(x)
            return r
        if k == "pow":
            q = _frac(t.args[1])
            b = go(t.args[0])
            return b ** int(q) if q.denominator == 1 else mpmath.power(b, mpmath.mpf(q.numerator) / q.denominator)
        raise UnsupportedDomainError(f"cannot evaluate {t}")
    return go(e)


def _pick_num(cands, target, dps=60):
    """The candidate numerically closest to target (an mpmath complex)."""
    best, bd = None, None
    for c in cands:
        try:
            d = abs(_num(c, dps) - target)
        except (UnsupportedDomainError, ZeroDivisionError, ValueError):
            continue
        if bd is None or d < bd:
            best, bd = c, d
    return best


def _pick(cands, a, budget):
    """The shortest candidate equal to a, or None."""
    best = None
    for c in cands:
        if best is not None and api.leaf_count(c) >= api.leaf_count(best):
            continue
        if api.leaf_count(c) <= budget and _eq(c, a):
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
            den = _cyclotomic(d)
            q = [0] * (len(num) - len(den) + 1)
            r = list(num)
            for i in range(len(q) - 1, -1, -1):
                q[i] = r[i + len(den) - 1] // den[-1]
                for j, c in enumerate(den):
                    r[i + j] -= q[i] * c
            num = q
    return num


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
        for a in AlgNum.all_roots([str(c) for c in _cyclotomic(n)]):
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


@_keep_mp_precision
def zeta_expr(n: int):
    """An expression in radicals for exp(2 pi i / n), proved equal to it (None when it is too large or n is
    out of the supported range)."""
    return zeta_power_expr(n, 1)


def zeta_power_expr(n: int, j: int):
    """exp(2 pi i j / n) in radicals (each power built directly, so it is not a power of a long expression)."""
    j %= n
    key = ("zp", n, j)
    if key not in _cache:
        _cache[key] = _zeta_pow(n, j)
    return _cache[key]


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


_SMALL = (1, 2, 3, 4, 6, 8, 12)


def _zeta_pow(n: int, j: int):
    if j == 0:
        return api.number(1)
    g = gcd(n, j)
    n, j = n // g, j // g
    if n in _SMALL:
        s = _unity_small(n)
        return _tidy(s ** api.number(j)) if j != 1 else s
    f = _factorint(n)
    if len(f) > 1:                                  # coprime parts: zeta_n = zeta_a^u zeta_b^v, u b + v a = 1
        p, e = next(iter(f.items()))
        a = p ** e
        b = n // a
        u = pow(b, -1, a)
        v = (1 - u * b) // a
        za, zb = zeta_power_expr(a, j * u), zeta_power_expr(b, j * v)
        if za is None or zb is None:
            return None
        return za * zb
    (p, e), = f.items()
    if e > 1:                                       # root of order p of zeta_{p^(e-1)}
        base = zeta_power_expr(p ** (e - 1), j)
        if base is None:
            return None
        cands = [base ** api.rational(1, p) * zeta_power_expr(p, k) for k in range(p)]
        import mpmath
        return _pick_num(cands, mpmath.expjpi(mpmath.mpf(2 * j) / n))
    eta = _zeta_prime(p)
    if eta is None:
        return None
    g0 = _primitive_root(p)
    c = next(i for i in range(p - 1) if pow(g0, i, p) == j)
    return eta[c]


def _zeta_prime(p: int):
    key = ("zprime", p)
    if key not in _cache:
        _cache[key] = _zeta_prime_build(p)
    return _cache[key]


_MAX_PRIME = 31            # the exact check is the identity R^q = T in Q(zeta_pq) (see _resolvent_power_identity)


def _zeta_prime_build(p: int):
    """{c: exp(2 pi i g^c / p)} (g the least primitive root): exp(2 pi i / p) from Gauss periods: along p - 1 = q1 q2 ... the periods of index m q are found from those of
    index m by Lagrange resolvents (R_s^q lies in Q(zeta_q)[periods of index m])."""
    if p > _MAX_PRIME:
        return None
    g = _primitive_root(p)
    zt = _zeta_true(p)
    import mpmath
    mpmath.mp.dps = 60
    zp = [mpmath.expjpi(mpmath.mpf(2 * k) / p) for k in range(p)]
    gp = [pow(g, i, p) for i in range(p - 1)]

    def period_true(M, c):
        return sum((zp[gp[i]] for i in range(c % M, p - 1, M)), mpmath.mpc(0))

    fac = []
    for q, e in sorted(_factorint(p - 1).items()):
        fac += [q] * e
    m = 1
    eta = {0: api.number(-1)}
    for q in fac:
        mq = m * q
        omp = [zeta_power_expr(q, w) for w in range(q)]
        om = None
        omt = mpmath.expjpi(mpmath.mpf(2) / q)
        new = {}
        for t in range(m):
            true = [period_true(mq, t + j * m) for j in range(q)]
            res = [eta[t]]
            for s in range(1, q):
                # R_s^q as a formal sum over exponents k of zeta_p with coefficients in Z[omega]
                cur = {}
                for j in range(q):
                    for i in range(t + j * m, p - 1, mq):
                        cur[(gp[i], (s * j) % q)] = cur.get((gp[i], (s * j) % q), 0) + 1
                pw = cur
                for _ in range(q - 1):
                    nxt = {}
                    for (k1, w1), c1 in pw.items():
                        for (k2, w2), c2 in cur.items():
                            key = ((k1 + k2) % p, (w1 + w2) % q)
                            nxt[key] = nxt.get(key, 0) + c1 * c2
                    pw = nxt
                # fold the exponent 0 (zeta^0 = 1 = -sum of the others) and read the coefficients by coset
                const = {}
                for (k, w), c in pw.items():
                    if k == 0:
                        const[w] = const.get(w, 0) + c
                coef = {}                              # class t' -> {w: c}
                for i in range(p - 1):
                    cl = i % m
                    d = {}
                    for w in range(q):
                        d[w] = pw.get((gp[i], w), 0) - const.get(w, 0)
                    if cl in coef:
                        if {w: c for w, c in coef[cl].items() if c} != {w: c for w, c in d.items() if c}:
                            # not constant on a coset: only possible if the chain is wrong
                            return None
                    else:
                        coef[cl] = d
                # reduce omega^w with the relation omega^(q-1) + ... + 1 = 0 left implicit: omega powers as expressions
                total = api.number(0)
                for cl, d in coef.items():
                    cz = api.number(0)
                    for w, c in d.items():
                        if c:
                            cz = cz + api.number(c) * omp[w]
                    total = total + _tidy(cz) * eta[cl]
                rs_true = sum((omt ** (s * j) * true[j] for j in range(q)), mpmath.mpc(0))
                if not _resolvent_power_identity(p, q, m, mq, t, s, gp, coef):
                    return None                         # R_s^q = T_s fails in Q(zeta_pq): cannot happen
                root_q = total ** api.rational(1, q)
                cands = [root_q * omp[b] for b in range(q)]
                hit = _pick_num(cands, rs_true)
                # res / R_s^true is a q-th root of unity (equal q-th powers); the candidates differ by at least
                # |omega - 1| >= 0.6 in relative size, so closeness to 1e-25 proves the branch
                if hit is None or abs(_num(hit) - rs_true) > mpmath.mpf(10) ** -25 * (1 + abs(rs_true)):
                    return None
                res.append(hit)
            for j in range(q):
                acc = res[0]
                for s in range(1, q):
                    acc = acc + res[s] * omp[(-s * j) % q]
                new[t + j * m] = acc / api.number(q)
        eta = new
        m = mq
    # exact check in Q(zeta_p) is the identity R_s^q = T_s at every step plus the branch margins above; the final
    # value is also compared numerically (it is zeta_p by the induction, this guards against a coding error)
    if abs(_num(eta[0]) - mpmath.expjpi(mpmath.mpf(2) / p)) > mpmath.mpf(10) ** -25:
        return None
    return {i: eta[i] for i in range(p - 1)}


def _cyc_mul(a, b, n):
    r = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[(i + j) % n] += x * y
    return r


def _cyc_reduce(a, n):
    """a (a vector mod x^n - 1) reduced modulo the n-th cyclotomic polynomial, as a list of ints."""
    phi = _cyclotomic_cached(n)
    a = list(a)
    d = len(phi) - 1
    for i in range(len(a) - 1, d - 1, -1):
        c = a[i]
        if c:
            for j, y in enumerate(phi):
                a[i - d + j] -= c * y
    return a[:d]


def _cyclotomic_cached(n):
    key = ("phi", n)
    if key not in _cache:
        _cache[key] = _cyclotomic(n)
    return _cache[key]


def _resolvent_power_identity(p, q, m, mq, t, s, gp, coef) -> bool:
    """Exact check in Q(zeta_N), N = p q: with omega = zeta_N^p, zeta_p = zeta_N^q, the Lagrange resolvent
    R_s = sum_j omega^(s j) eta_{t + j m} (periods of index mq) satisfies R_s^q = T_s = sum over cosets cl and
    w of coef[cl][w] omega^w eta_cl (periods of index m)."""
    N = p * q
    R = [0] * N
    for j in range(q):
        for i in range(t + j * m, p - 1, mq):
            R[(p * s * j + q * gp[i]) % N] += 1
    pw = R
    for _ in range(q - 1):
        pw = _cyc_mul(pw, R, N)
    T = [0] * N
    for cl, d in coef.items():
        for w, c in d.items():
            if c:
                for i in range(cl, p - 1, m):
                    T[(p * w + q * gp[i]) % N] += c
    diff = [a - b for a, b in zip(pw, T)]
    return not any(_cyc_reduce(diff, N))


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


def _cands_to_roots(cands, ints, d, budget):
    refs = [AlgNum.root(ints, k) for k in range(1, d + 1)]
    out = {}
    for cand in cands:
        if api.leaf_count(cand) > budget:
            continue
        try:
            v = to_algnum(cand, 1024)
        except (UnsupportedDomainError, ValueError, ArithmeticError):
            continue
        for k, rf in enumerate(refs):
            if (k + 1) not in out and rf.equals(v):
                out[k + 1] = cand
                break
    return out


def _by_formula(a, budget):
    d = a.degree()
    cs = [Fraction(c) for c in _min_coeffs(a)]
    mon = [c / cs[-1] for c in cs]
    try:
        cands = _cubic_cands(*mon[:3]) if d == 3 else _ferrari(*mon[:4], cubic=_cubic_cands)
    except Exception:  # noqa: BLE001 - a failure of the formula: no radical form
        return None
    ints = [str(int(c)) for c in cs]
    for cand in cands:
        if api.leaf_count(cand) <= budget and _eq(cand, a):
            return cand
    del ints
    return None


# ------------------------------------------------------------------------------------------------ structure

def _binomial(a, budget):
    cs = _min_coeffs(a)
    n = len(cs) - 1
    if any(cs[i] for i in range(1, n)):
        return None
    base = Fraction(-cs[0], cs[-1])
    r = _fr(abs(base)) ** api.rational(1, n)
    cands = []
    if base > 0:
        opts = [(n, 1)]
    else:
        opts = [(2 * n, 1)] + ([(n, -1)] if n % 2 else [])
    for N, sg in opts:
        for j in range(N):
            if N == 2 * n and j % 2 == 0:
                continue
            w = unity_power(N, j)
            e = r * w if j else r
            cands.append(sg * e if sg < 0 else e)
    return _pick(cands, a, budget)


def _kth_candidates(bexpr, k, beta):
    """Candidate k-th roots of a radical expression bexpr whose value is beta (an AlgNum)."""
    out = []
    real = beta.is_real()
    for j in range(k):
        out.append(bexpr ** api.rational(1, k) * unity_power(k, j))
    if real and k % 2 == 1 and beta.sign() < 0:
        out.append(-((-bexpr) ** api.rational(1, k)))
    return out


def _decomposed(a, budget, depth):
    cs = _min_coeffs(a)
    d = len(cs) - 1
    for k in range(2, d + 1):
        if d % k:
            continue
        if any(cs[i] for i in range(d + 1) if i % k):
            continue
        g = [cs[i] for i in range(0, d + 1, k)]
        beta = a.pow_integer(k)
        e = _expr(beta, budget, depth + 1)
        if e is None:
            continue
        best = _pick(_kth_candidates(e, k, beta), a, budget)
        if best is not None:
            return best
        del g
    # palindromic: alpha + 1/alpha has degree d/2
    if d % 2 == 0 and d >= 4 and all(cs[i] == cs[d - i] for i in range(d + 1)):
        beta = a.add(a.inv())
        e = _expr(beta, budget, depth + 1)
        if e is not None:
            sq = api.sqrt(e * e - 4)
            return _pick([(e + sq) / 2, (e - sq) / 2], a, budget)
    return None


def _is_unity_order(a):
    """n with a a primitive n-th root of unity, or None."""
    d = a.degree()
    if d == 1:
        return None
    for n in range(d + 1, 12 * d + 30):
        if _phi(n) == d and a.pow_integer(n).equals(AlgNum.integer(1)):
            return n
    return None


def _cyclotomic_root(a, budget):
    n = _is_unity_order(a)
    if n is None:
        return None
    zt = _zeta_true(n)
    for j in range(1, n):
        if gcd(j, n) == 1 and zt.pow_integer(j).equals(a):
            e = unity_power(n, j)
            return e if api.leaf_count(e) <= budget else None
    return None


def _in_cyclotomic_field(a, budget):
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
        z = zeta_expr(n)
        if z is None:
            continue
        zz = z + zeta_power_expr(n, -1) if real else z
        e = api.number(0)
        for j, c in enumerate(co):
            if c:
                e = e + _fr(c) * (zz ** api.number(j) if j else api.number(1))
        if api.leaf_count(e) <= budget:       # the identity e = a was proved above with exact algebraic numbers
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


# ------------------------------------------------------------------------------------------------ driver

def _expr(a, budget, depth=0):
    key = ("x", tuple(a.minimal_polynomial()), a.index() if hasattr(a, "index") else 0, budget, id(a) if False else 0)
    d = a.degree()
    if depth > 6:
        return None
    if d <= 2:
        return from_algnum(a, None, degree_two_radicals=True)
    del key
    for fn in (_cyclotomic_root, _binomial):
        e = fn(a, budget)
        if e is not None:
            return e
    if d in (3, 4):
        e = _by_formula(a, budget)
        if e is not None:
            return e
    e = _decomposed(a, budget, depth)
    if e is not None:
        return e
    if d >= 3:
        e = _in_cyclotomic_field(a, budget)
        if e is not None:
            return e
    return None


@_keep_mp_precision
def to_radicals(expr, budget: int = _BUDGET):
    """Replace every ``root`` object of expr by a proved-equal expression in radicals when one is found
    (see the module docstring); the others are left unchanged.

    >>> from wolfsymb.algebraic import root
    >>> to_radicals(root([-2, 0, 0, 1], 1))
    2^(1/3)"""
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
        e = _expr(a, budget)
        if e is not None:
            expr = api.replace(expr, call, e)
    return expr


SCRIPT_FUNCTIONS = {
    "toRadicals": lambda e, *opts: to_radicals(e),
}
