"""Weight-2 and weight-3 normal forms of polylogarithm combinations through symbols (core plan C3, waves 7 and 9).

``polylog_normal_form(e, facts)`` rewrites a sum of dilogarithms Li2(z_i(x)) and products of logarithms of rational
functions of one real variable x (with rational coefficients) into the shortest equivalent combination it finds, or
returns None. The method is the symbol calculus of Duhr, Gangl and Rhodes ("From polygons and symbols to
polylogarithmic functions", JHEP 10 (2012) 075, arXiv:1110.0458), after Goncharov, Spradlin, Vergu, Volovich
("Classical polylogarithms for amplitudes and Wilson loops", PRL 105 (2010) 151605): functional equations become
linear algebra over Q.

1. **Alphabet.** Every argument (z, 1 - z for Li2(z); a for log(a)) is factored over Q; its irreducible polynomial
   factors (sign-normalised to a positive leading coefficient) and the primes of its numeric content are the letters.
2. **Symbol.** S(Li2 z) = -(1 - z) (x) z and S(log a log b) = a (x) b + b (x) a, written as a matrix over the letters
   (signs are torsion and drop out). Products of logarithms are exactly the symmetric symbols, so the antisymmetric
   part of S(e) must be produced by dilogarithms.
3. **Dilogarithm basis.** Candidate arguments are the images of each input argument z under the six Moebius maps
   z, 1 - z, 1/z, 1/(1 - z), z/(z - 1), (z - 1)/z (one orbit has one antisymmetric symbol up to sign), of z^2
   (duplication) and of -z. Per orbit the cheapest representative that is < 1 on the whole domain is used (Li2 is real
   analytic there). The smallest set of orbits (then the smallest leaf count) whose antisymmetric symbols span that of
   e gives the dilogarithm part, by exact Gaussian elimination over Q; the symmetric remainder gives the products of
   logarithms of the letters.
4. **Checks.** The domain is the interval of x given by the facts; every letter is proved to have no real root inside
   it (exact root isolation, ``root_intervals``), so every argument has a constant sign there. Every input and output
   logarithm argument is proved > 0 and every dilogarithm argument < 1 on the domain; then all logarithms in the
   derivative d/dx Li2(z) = -log(1 - z) z'/z split exactly into logarithms of the letters, and equal symbols give
   equal derivatives: the difference D of e and the new form is constant on the domain (exact). The constant is
   D at an interior point where every dilogarithm has a closed form in the special-value registry (Li2 at 1, 1/2,
   -1), so it is exact; an integer relation (PSLQ, Ferguson-Bailey-Arno 1999) between D at 60 digits and pi^2 and
   the products log p log q of the prime letters only cross-checks it. Without such a point nothing is returned:
   numerics never validate a step.

Weight 3 (``polylog3_normal_form``, W9-5): Li3, Li2 times a logarithm and products of three logarithms; the Li3 part
from the projector Pi_3 that kills products (Duhr-Gangl-Rhodes, section 4), candidates the Moebius images, -z, z^2 and
+-sqrt(z) of the input arguments; the products by exact linear algebra; the constant proved exactly through the
derivative (each coefficient of dlog(letter) is a weight-2 constant, proved as above) and a special point where Li3
closes (1, -1, 1/2). See the section "weight 3" below.

Not handled (None): several variables, Li_n with n >= 4, arguments that are not rational functions, a domain on which
some letter changes sign (a branch point inside the domain), coefficients that are not rational numbers, a domain
without a point where every polylogarithm closes exactly.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

from . import api

__all__ = ["polylog_normal_form", "polylog3_normal_form"]

_DIGITS = 60


# ------------------------------------------------------------------------------------------ letters

class _Alphabet:
    """Letters of one variable x: ('p', polynomial Expr with positive leading coefficient) or ('q', prime)."""

    def __init__(self, x, domain):
        self.x, self.domain = x, domain
        self.keys: dict = {}       # key -> index
        self.letters: list = []    # (kind, value)
        self.signs: list = []      # sign of the letter on the domain
        self.cache: dict = {}

    def _index(self, kind, value):
        k = (kind, value)
        i = self.keys.get(k)
        if i is None:
            sign = 1 if kind == "q" else _constant_sign(value, self.x, self.domain)
            if sign is None:
                raise _Unsupported("a letter changes sign on the domain")
            i = self.keys[k] = len(self.letters)
            self.letters.append(k)
            self.signs.append(sign)
        return i

    def vector(self, r):
        """(exponent vector {letter: n}, sign of r on the domain) of a rational function r of x."""
        got = self.cache.get(r)
        if got is not None:
            return got
        vec: dict = {}
        sign = 1
        f = api.factor(r)
        parts = f.args if f.kind == "mul" else [f]
        for part in parts:
            base, n = (part.args[0], part.args[1]) if part.kind == "pow" else (part, None)
            n = 1 if n is None else n.to_python()
            if not isinstance(n, int):
                raise _Unsupported("a fractional power")
            if base.kind == "number":
                v = Fraction(base.to_python()) ** n
                if v < 0:
                    sign, v = -sign, -v
                for p, m in _prime_powers(v):
                    i = self._index("q", p)
                    vec[i] = vec.get(i, 0) + m
                continue
            if not _is_polynomial_in(base, self.x):
                raise _Unsupported("not a rational function of the variable")
            lead = _leading_sign(base, self.x)
            if lead < 0:
                base = api.expand(-base)
                if n % 2:
                    sign = -sign
            i = self._index("p", base)
            vec[i] = vec.get(i, 0) + n
            if n % 2 and self.signs[i] < 0:
                sign = -sign
        vec = {k: v for k, v in vec.items() if v}
        self.cache[r] = (vec, sign)
        return vec, sign

    def log(self, i):
        """log of the letter i written as a logarithm of a positive quantity on the domain."""
        kind, value = self.letters[i]
        if kind == "q":
            return api.log(api.rational(value, 1))
        return api.log(value if self.signs[i] > 0 else api.expand(-value))


class _Unsupported(Exception):
    pass


def _prime_powers(v: Fraction):
    out = []
    for n, s in ((v.numerator, 1), (v.denominator, -1)):
        if n > 1:
            if n > 10**12:
                raise _Unsupported("a large numeric content")
            from .numbertheory import factor_integer
            for p, m in factor_integer(n):
                out.append((int(p), s * int(m)))
    return out


def _is_polynomial_in(p, x):
    try:
        cs = api.coefficients(p, x)
    except Exception:  # noqa: BLE001 -- not a polynomial in x
        return False
    return all(k >= 0 and c.kind == "number" for k, c in cs.items())


def _leading_sign(p, x):
    cs = api.coefficients(p, x)
    return 1 if Fraction(cs[max(cs)].to_python()) > 0 else -1


def _coeffs(p, x):
    cs = api.coefficients(p, x)
    return {k: Fraction(c.to_python()) for k, c in cs.items()}


def _eval_poly(cs, t):
    return sum(c * t**k for k, c in cs.items())


def _constant_sign(p, x, domain):
    """Sign of the polynomial p on the open interval domain, or None when p has a real root inside it."""
    lo, hi = domain
    from .polytools import root_intervals
    roots = root_intervals(p, x)
    for r in roots:
        a, b = Fraction(r.lo), Fraction(r.hi)
        for _ in range(60):
            if a == b:
                if lo < a < hi:
                    return None
                break
            if b <= lo or a >= hi:
                break
            if lo < a and b < hi:
                return None     # a root strictly inside
            # the isolating interval straddles an endpoint: halve it towards an exact decision
            cs = _coeffs(p, x)
            m = (a + b) / 2
            vm, va = _eval_poly(cs, m), _eval_poly(cs, a)
            if vm == 0:
                a = b = m
            elif (vm > 0) != (va > 0):
                b = m
            else:
                a = m
        else:
            return None
    t = _interior_point(domain)
    v = _eval_poly(_coeffs(p, x), t)
    return 1 if v > 0 else -1 if v < 0 else None


def _interior_point(domain, k=0):
    lo, hi = domain
    fr = (Fraction(3, 7), Fraction(5, 11), Fraction(2, 9), Fraction(7, 10))[k % 4]
    if math.isinf(lo) and math.isinf(hi):
        return Fraction(13, 10) * (k + 1) * (1 if k % 2 == 0 else -1) + fr
    if math.isinf(lo):
        return Fraction(hi) - 1 - fr - k
    if math.isinf(hi):
        return Fraction(lo) + 1 + fr + k
    return Fraction(lo) + (Fraction(hi) - Fraction(lo)) * fr


# ------------------------------------------------------------------------------------------ symbols

def _sym_li2(alpha, z):
    """Symbol matrix {(i, j): n} of Li2(z) = -(1 - z) (x) z, and whether z < 1 on the domain."""
    vz, _ = alpha.vector(z)
    v1, s1 = alpha.vector(api.together(1 - z))
    m: dict = {}
    for i, a in v1.items():
        for j, b in vz.items():
            m[(i, j)] = m.get((i, j), 0) - a * b
    return m, s1 > 0


def _sym_loglog(alpha, a, b):
    va, sa = alpha.vector(a)
    vb, sb = alpha.vector(b)
    m: dict = {}
    for i, p in va.items():
        for j, q in vb.items():
            m[(i, j)] = m.get((i, j), 0) + p * q
            m[(j, i)] = m.get((j, i), 0) + p * q
    return m, sa > 0 and sb > 0


def _add_into(acc, m, c):
    for k, v in m.items():
        acc[k] = acc.get(k, 0) + c * v


def _antisym(m):
    return {(i, j): Fraction(m.get((i, j), 0) - m.get((j, i), 0)) for (i, j) in set(m) | {(j, i) for i, j in m} if i < j}


def _solve(columns, target):
    """Exact solution y of sum_c y_c columns[c] = target (dict vectors), or None when inconsistent."""
    keys = sorted(set(target).union(*[set(c) for c in columns]))
    rows = [[Fraction(c.get(k, 0)) for c in columns] + [Fraction(target.get(k, 0))] for k in keys]
    n = len(columns)
    piv_cols = []
    r = 0
    for col in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = 1 / rows[r][col]
        rows[r] = [v * inv for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv_cols.append(col)
        r += 1
    if any(all(v == 0 for v in row[:n]) and row[n] != 0 for row in rows):
        return None
    y = [Fraction(0)] * n
    for i, col in enumerate(piv_cols):
        y[col] = rows[i][n]
    return y


# ------------------------------------------------------------------------------------------ the normal form

def _moebius(z):
    one = api.number(1, z.context)
    t = api.together
    return [z, t(one - z), t(one / z), t(one / (one - z)), t(z / (z - one)), t((z - one) / z)]


def _split(e, x):
    """(Li2 terms [(c, z)], log products [(c, a, b)], rest terms) of the sum e, or None if it does not fit."""
    terms = e.args if e.kind == "add" else [e]
    li2, logs, rest = [], [], []
    for t in terms:
        c, core = Fraction(1), t
        if t.kind == "mul" and t.args[0].kind == "number":
            try:
                c = Fraction(t.args[0].to_python())
            except (TypeError, ValueError):
                return None
            core = api.mul(*t.args[1:])
        if core.kind == "call" and core.head.name == "polyLog" and len(core.args) == 2:
            s, z = core.args
            if s.kind == "number" and s.to_python() == 2 and x in api.free_symbols(z):
                li2.append((c, z))
                continue
        if not api.free_symbols(core) or x not in api.free_symbols(core):
            rest.append(t)
            continue
        fs = core.args if core.kind == "mul" else [core]
        if core.kind == "pow" and core.args[0].kind == "call" and core.args[0].head.name == "log" and \
                core.args[1].kind == "number" and core.args[1].to_python() == 2:
            a = core.args[0].args[0]
            logs.append((c, a, a))
            continue
        if len(fs) == 2 and all(f.kind == "call" and f.head.name == "log" for f in fs):
            logs.append((c, fs[0].args[0], fs[1].args[0]))
            continue
        if any(_has_polylog(f) for f in fs):
            return None
        rest.append(t)
    return li2, logs, rest


def _calls(e):
    stack, out = [e], []
    while stack:
        y = stack.pop()
        if y.kind == "call":
            out.append(y)
        if y.args:
            stack.extend(y.args)
    return out


def _has_polylog(e):
    stack = [e]
    while stack:
        y = stack.pop()
        if y.kind == "call" and y.head.name == "polyLog":
            return True
        if y.args:
            stack.extend(y.args)
    return False


def _number(expr):
    import mpmath
    b = api.evaluate(expr, backend="arb", digits=_DIGITS)
    if b.radius > 1e-50:
        raise _Unsupported("not enough precision")
    with mpmath.workdps(_DIGITS + 10):
        im = mpmath.mpf(b.imag)
        if abs(im) > mpmath.mpf(10) ** -45:
            raise _Unsupported("not real")
        return mpmath.mpf(b.real)


def polylog_normal_form(e, facts):
    """A combination of Li2 and products of logarithms equal to ``e`` on the domain of its variable, or None.

    ``e`` must be a sum whose variable parts are rational multiples of Li2(rational function of x) and of products of
    two logarithms of rational functions of x; other terms are kept as they are. ``facts`` (Assumptions) give the
    interval of x. The result is not guaranteed to be smaller: the caller compares. Sums with trilogarithms go to
    ``polylog3_normal_form`` (weight 3)."""
    if any(n.kind == "call" and n.head.name == "polyLog" and n.args[0] == 3 for n in _calls(e)):
        return polylog3_normal_form(e, facts)
    syms = set()
    for t in (e.args if e.kind == "add" else [e]):
        if _has_polylog(t):
            syms |= set(api.free_symbols(t))
    if len(syms) != 1:
        return None
    (x,) = syms
    iv = facts.interval(x) if facts is not None else None
    if iv is None:
        return None
    domain = (iv[0], iv[1])
    if domain[0] >= domain[1]:
        return None
    parts = _split(e, x)
    if parts is None or not parts[0]:
        return None
    li2, logs, rest = parts
    try:
        return _normal_form(e, x, domain, li2, logs, rest)
    except (_Unsupported, ValueError, TypeError, ArithmeticError, KeyError):
        return None


def _normal_form(e, x, domain, li2, logs, rest):
    alpha = _Alphabet(x, domain)
    total: dict = {}
    for c, z in li2:
        m, ok = _sym_li2(alpha, z)
        if not ok:
            return None         # Li2 not real analytic on the domain
        _add_into(total, m, c)
    for c, a, b in logs:
        m, ok = _sym_loglog(alpha, a, b)
        if not ok:
            return None         # a logarithm of a quantity that is not positive on the domain
        _add_into(total, m, c)
    target = _antisym(total)
    # dilogarithm candidates: one representative (< 1 on the domain, cheapest) per Moebius orbit
    seen_orbits, cands = set(), []
    pool = []
    for _, z in li2:
        pool += [z, api.together(z * z), api.together(-z)]
    for z in pool:
        orbit = _moebius(z)
        key = frozenset(orbit)
        if key in seen_orbits:
            continue
        seen_orbits.add(key)
        best = None
        for r in sorted(orbit, key=lambda r: (api.leaf_count(r), str(r))):
            try:
                m, ok = _sym_li2(alpha, r)
            except _Unsupported:
                continue
            if ok:
                best = (r, m)
                break
        if best is not None:
            cands.append(best)
    # the smallest set of orbits whose antisymmetric symbols give the target
    solution = None
    if all(v == 0 for v in target.values()):
        solution = []
    else:
        cols = [_antisym(m) for _, m in cands]
        order = sorted(range(len(cands)), key=lambda i: api.leaf_count(cands[i][0]))
        for size in range(1, min(3, len(cands)) + 1):
            found = []
            for idx in itertools.combinations(order, size):
                y = _solve([cols[i] for i in idx], target)
                if y is not None and all(v != 0 for v in y):
                    found.append((sum(api.leaf_count(cands[i][0]) for i in idx), idx, y))
            if found:
                _, idx, y = min(found, key=lambda f: f[0])
                solution = list(zip(idx, y))
                break
    if solution is None:
        return None
    # symmetric remainder: products of logarithms of the letters
    sym = dict(total)
    for i, y in solution:
        _add_into(sym, cands[i][1], -y)
    sym = {k: Fraction(v) for k, v in sym.items() if v}
    for (i, j), v in sym.items():
        if sym.get((j, i), 0) != v:
            return None
    pieces = []
    for i, y in solution:
        pieces.append(api.mul(api.rational(y.numerator, y.denominator), api.polyLog(2, cands[i][0])))
    for (i, j), v in sorted(sym.items()):
        if i < j:
            pieces.append(api.mul(api.rational(v.numerator, v.denominator), alpha.log(i), alpha.log(j)))
        elif i == j:
            h = v / 2
            pieces.append(api.mul(api.rational(h.numerator, h.denominator), alpha.log(i) ** 2))
    g = api.add(*pieces) if pieces else api.number(0, e.context)
    # the constant: D = (weight-2 part of e) - g is constant on the domain (equal symbols, real branches)
    wt2 = api.add(*[api.mul(api.rational(c.numerator, c.denominator), api.polyLog(2, z)) for c, z in li2],
                  *[api.mul(api.rational(c.numerator, c.denominator), api.log(a), api.log(b)) for c, a, b in logs])
    d = api.add(wt2, -g)
    const = _fit_constant(d, x, domain, alpha)
    if const is None:
        return None
    return api.add(g, const, *rest)


def _fit_constant(d, x, domain, alpha):
    import mpmath
    primes = sorted(v for k, v in alpha.letters if k == "q")
    basis_exprs = [api.pi ** 2]
    for p, q in itertools.combinations_with_replacement(primes, 2):
        basis_exprs.append(api.mul(api.log(api.rational(p, 1)), api.log(api.rational(q, 1))))
    values = []
    for k in range(3):
        t = _interior_point(domain, k)
        values.append(_number(api.substitute(d, {x: api.rational(t.numerator, t.denominator)})))
    with mpmath.workdps(_DIGITS):
        basis = [_number(b) for b in basis_exprs]
        if abs(values[0]) < mpmath.mpf(10) ** -50:
            coeffs = [Fraction(0)] * len(basis)
        else:
            rel = mpmath.pslq([values[0]] + basis, maxcoeff=10**6, maxsteps=10**5)
            if rel is None or rel[0] == 0:
                return None
            coeffs = [Fraction(-r, rel[0]) for r in rel[1:]]
        guess = sum((mpmath.mpf(c.numerator) / c.denominator) * b for c, b in zip(coeffs, basis))
        if any(abs(v - guess) > mpmath.mpf(10) ** -48 for v in values):
            return None
    terms = [api.mul(api.rational(c.numerator, c.denominator), b) for c, b in zip(coeffs, basis_exprs) if c]
    const = api.add(*terms) if terms else api.number(0, d.context)
    # numerics never validate a simplification step: D is proved constant on the domain, so its exact value at one
    # interior point where every dilogarithm has a known closed form (Li2 at 1/2, -1, 1: specialvalues) proves the
    # constant; the integer relation only cross-checks it, and without such a point nothing is returned
    exact = _exact_constant(d, x, domain)
    if exact is None:
        return None
    with mpmath.workdps(_DIGITS):
        if abs(_number(exact) - _number(const)) > mpmath.mpf(10) ** -40:
            return None
    return exact


_SPECIAL_POINTS = (Fraction(1), Fraction(1, 2), Fraction(-1), Fraction(2), Fraction(1, 3), Fraction(-1, 2), Fraction(3), Fraction(-2))


def _exact_constant(d, x, domain):
    """D at a point of the domain where the special-value registry closes every polylogarithm, or None. A finite end
    of the domain counts when every term of D is finite there (D is then continuous up to it, so its value there is
    the constant): the evaluated value must be a closed real number (no polylog, no infinity, no complex part)."""
    from .specialvalues import special_values
    lo, hi = domain
    ends = [Fraction(v) for v in (lo, hi) if not math.isinf(v)]
    extra = sorted({Fraction(p, q) for q in range(1, 7) for p in range(-6 * q, 6 * q + 1)} - set(_SPECIAL_POINTS),
                   key=lambda t: (t.denominator, abs(t)))
    for t in ends + [t for t in _SPECIAL_POINTS if lo < t < hi] + [t for t in extra if lo < t < hi][:40]:
        try:
            v = special_values(api.substitute(d, {x: api.rational(t.numerator, t.denominator)}))
        except Exception:  # noqa: BLE001  (a pole of an argument at an end: not usable)
            continue
        text = str(v)
        if "polyLog" in text or api.free_symbols(v) or any(h in text for h in ("oo", "infinity", "zoo", "Indeterminate")):
            continue
        try:
            _number(v)                       # finite and real at 60 digits (raises otherwise)
        except Exception:  # noqa: BLE001
            continue
        return api.expand(v)
    return None


# ------------------------------------------------------------------------------------------ weight 3
#
# Trilogarithms (W9-5). The symbol of a weight-3 combination is a rank-3 tensor over the letters:
#   S(Li3 z) = -(1 - z) (x) z (x) z,
#   S(Li2(z) log a) = sh(-(1 - z) (x) z, a) = -(1 - z)(x)z(x)a - (1 - z)(x)a(x)z - a(x)(1 - z)(x)z,
#   S(log a log b log c) = the sum of the six permutations of a (x) b (x) c.
# Products are killed by the projector Pi_3 (Duhr, Gangl, Rhodes 2012, eq. (4.4); Pi_1 = id,
# Pi_n(a1..an) = (n-1)/n [Pi_{n-1}(a1..a_{n-1}) (x) a_n - Pi_{n-1}(a2..an) (x) a1]), so the Li3 part is fixed by
# linear algebra on Pi_3(S); the remainder is a shuffle and is matched by Li2(w) log(letter) and products of three
# logarithms of letters. Equal symbols leave D = (input) - (new form) with zero symbol. D' = sum_j (log l_j)' F_j with
# weight-2 functions F_j read off the last symbol entry (dLi3(z) = Li2(z) dlog z, dLi2(z) = -log(1 - z) dlog z); each
# F_j has zero symbol, so it is a constant c_j, proved exactly by the weight-2 machinery; then
# D - sum_j c_j log|l_j| is constant and is evaluated exactly at a special point (Li3 at 1, -1, 1/2).


def _vec3(alpha, r, need_positive):
    v, s = alpha.vector(r)
    if need_positive and s < 0:
        raise _Unsupported("a logarithm of a negative quantity")
    return v


def _t3(a, b, c, coef=1):
    out: dict = {}
    for i, p in a.items():
        for j, q in b.items():
            for k, r in c.items():
                out[(i, j, k)] = out.get((i, j, k), 0) + coef * p * q * r
    return out


def _sym3_li3(alpha, z):
    vz = _vec3(alpha, z, False)
    v1 = _vec3(alpha, api.together(1 - z), True)        # z < 1 on the domain: Li3 is real analytic
    return _t3(v1, vz, vz, -1)


def _sym3_li2log(alpha, z, a):
    vz = _vec3(alpha, z, False)
    v1 = _vec3(alpha, api.together(1 - z), True)
    va = _vec3(alpha, a, True)
    out: dict = {}
    for m in (_t3(v1, vz, va, -1), _t3(v1, va, vz, -1), _t3(va, v1, vz, -1)):
        _add_into(out, m, 1)
    return out


def _sym3_log3(alpha, a, b, c):
    vs = [_vec3(alpha, t, True) for t in (a, b, c)]
    out: dict = {}
    for p in itertools.permutations(range(3)):
        _add_into(out, _t3(vs[p[0]], vs[p[1]], vs[p[2]]), 1)
    return out


def _proj3(m):
    """Pi_3: a(x)b(x)c -> (a(x)b(x)c - b(x)a(x)c - b(x)c(x)a + c(x)b(x)a)/3 (kills shuffle products)."""
    out: dict = {}
    for (i, j, k), v in m.items():
        if not v:
            continue
        for key, s in (((i, j, k), 1), ((j, i, k), -1), ((j, k, i), -1), ((k, j, i), 1)):
            out[key] = out.get(key, 0) + Fraction(s * v, 3)
    return {k: v for k, v in out.items() if v}


def _split3(e, x):
    """(Li3 terms [(c, z)], Li2*log terms [(c, z, a)], log^3 terms [(c, a, b, c)], rest) of the sum e, or None."""
    terms = e.args if e.kind == "add" else [e]
    li3, li2log, log3, rest = [], [], [], []
    for t in terms:
        c, core = Fraction(1), t
        if t.kind == "mul" and t.args[0].kind == "number":
            try:
                c = Fraction(t.args[0].to_python())
            except (TypeError, ValueError):
                return None
            core = api.mul(*t.args[1:])
        if x not in api.free_symbols(core):
            rest.append(t)
            continue
        fs = list(core.args) if core.kind == "mul" else [core]
        logs, li2s, li3s, other = [], [], [], []
        for f in fs:
            base, n = (f.args[0], f.args[1]) if f.kind == "pow" else (f, None)
            k = 1
            if n is not None:
                if n.kind != "number" or not isinstance(n.to_python(), int) or n.to_python() < 1:
                    other.append(f)
                    continue
                k = n.to_python()
            if base.kind == "call" and base.head.name == "log" and len(base.args) == 1:
                logs += [base.args[0]] * k
            elif base.kind == "call" and base.head.name == "polyLog" and len(base.args) == 2 and k == 1 and \
                    base.args[0].kind == "number" and base.args[0].to_python() in (2, 3):
                (li2s if base.args[0].to_python() == 2 else li3s).append(base.args[1])
            else:
                other.append(f)
        if other:
            if any(_has_polylog(f) for f in other):
                return None
            rest.append(t)
            continue
        if li3s and not li2s and not logs and len(li3s) == 1:
            li3.append((c, li3s[0]))
        elif li2s and len(li2s) == 1 and len(logs) == 1 and not li3s:
            li2log.append((c, li2s[0], logs[0]))
        elif not li2s and not li3s and len(logs) == 3:
            log3.append((c, *logs))
        elif li3s:
            return None
        else:
            rest.append(t)          # weight <= 2 terms (Li2, log products) are kept as they are
    return li3, li2log, log3, rest


def _weight3_terms_expr(li3, li2log, log3):
    q = lambda c: api.rational(c.numerator, c.denominator)
    return api.add(*[q(c) * api.polyLog(3, z) for c, z in li3],
                   *[q(c) * api.polyLog(2, z) * api.log(a) for c, z, a in li2log],
                   *[q(c) * api.log(a) * api.log(b) * api.log(d) for c, a, b, d in log3])


def _square_root(z):
    """w with w^2 = z for a rational function z that is a perfect square (all factor exponents even), else None."""
    f = api.factor(z)
    parts = f.args if f.kind == "mul" else [f]
    out = api.number(1, z.context)
    for part in parts:
        base, n = (part.args[0], part.args[1].to_python()) if part.kind == "pow" else (part, 1)
        if not isinstance(n, int):
            return None
        if base.kind == "number":
            v = Fraction(base.to_python()) ** n
            if v < 0:
                return None
            a, b = math.isqrt(v.numerator), math.isqrt(v.denominator)
            if a * a != v.numerator or b * b != v.denominator:
                return None
            out = out * api.rational(a, b)
        elif n % 2:
            return None
        else:
            out = out * base ** (n // 2)
    return out


def _li3_candidates(alpha, args):
    seen, out = set(), []
    pool = []
    for z in args:
        r = _square_root(z)
        extra = [r, api.together(-r)] if r is not None else []
        for w in _moebius(z) + [api.together(-z), api.together(z * z)] + extra:
            pool.append(w)
    for w in pool:
        if w in seen:
            continue
        seen.add(w)
        try:
            m = _sym3_li3(alpha, w)
        except _Unsupported:
            continue
        out.append((w, m))
    return out


def _li2_orbit_candidates(alpha, args):
    seen_orbits, out = set(), []
    pool = []
    for z in args:
        pool += [z, api.together(z * z), api.together(-z)]
    for z in pool:
        orbit = _moebius(z)
        key = frozenset(orbit)
        if key in seen_orbits:
            continue
        seen_orbits.add(key)
        for r in sorted(orbit, key=lambda r: (api.leaf_count(r), str(r))):
            try:
                _sym_li2(alpha, r)
                if alpha.vector(api.together(1 - r))[1] > 0:
                    out.append(r)
                    break
            except _Unsupported:
                continue
    return out


def polylog3_normal_form(e, facts):
    """A combination of Li3, Li2*log and products of three logarithms equal to the weight-3 part of ``e`` on the
    domain of its single variable (other terms are kept), or None. Constants are proved exactly (see above)."""
    syms = set()
    for t in (e.args if e.kind == "add" else [e]):
        if _has_polylog(t):
            syms |= set(api.free_symbols(t))
    if len(syms) != 1:
        return None
    (x,) = syms
    iv = facts.interval(x) if facts is not None else None
    if iv is None or not iv[0] < iv[1]:
        return None
    parts = _split3(e, x)
    if parts is None or not parts[0]:
        return None
    try:
        return _normal_form3(e, x, (iv[0], iv[1]), *parts)
    except (_Unsupported, ValueError, TypeError, ArithmeticError, KeyError):
        return None


def _normal_form3(e, x, domain, li3, li2log, log3, rest):
    alpha = _Alphabet(x, domain)
    total: dict = {}
    for c, z in li3:
        _add_into(total, _sym3_li3(alpha, z), c)
    for c, z, a in li2log:
        _add_into(total, _sym3_li2log(alpha, z, a), c)
    for c, a, b, d in log3:
        _add_into(total, _sym3_log3(alpha, a, b, d), c)
    # 1. the Li3 part: Pi_3 of the symbol, smallest set of candidates
    target = _proj3(total)
    cands = _li3_candidates(alpha, [z for _, z in li3])
    chosen = []
    if target:
        cols = [_proj3(m) for _, m in cands]
        order = sorted(range(len(cands)), key=lambda i: (api.leaf_count(cands[i][0]), str(cands[i][0])))
        for size in range(1, min(3, len(cands)) + 1):
            found = []
            for idx in itertools.combinations(order, size):
                y = _solve([cols[i] for i in idx], target)
                if y is not None and all(v != 0 for v in y):
                    found.append((sum(api.leaf_count(cands[i][0]) for i in idx), idx, y))
            if found:
                _, idx, y = min(found, key=lambda f: f[0])
                chosen = [(cands[i][0], cands[i][1], yi) for i, yi in zip(idx, y)]
                break
        if not chosen:
            return None
    rem = dict(total)
    for _, m, y in chosen:
        _add_into(rem, m, -y)
    rem = {k: Fraction(v) for k, v in rem.items() if v}
    # 2. the products: Li2(w) log(letter) and log^3 of letters
    nlet = len(alpha.letters)
    mono = list(itertools.combinations_with_replacement(range(nlet), 3))
    one_letter = lambda i: {i: 1}
    mono_cols = [_t3_perm_sum(one_letter(a), one_letter(b), one_letter(c)) for a, b, c in mono]
    li2_cands = _li2_orbit_candidates(alpha, [z for _, z, _ in li2log] + [z for _, z in li3] + [w for w, _, _ in chosen])
    sol = None
    if rem:
        for size in range(0, min(2, len(li2_cands)) + 1):
            best = None
            for idx in itertools.combinations(range(len(li2_cands)), size):
                cols, labels = [], []
                for k in idx:
                    w = li2_cands[k]
                    vz = _vec3(alpha, w, False)
                    v1 = _vec3(alpha, api.together(1 - w), True)
                    for j in range(nlet):
                        if alpha.signs[j] == 0:
                            continue
                        va = {j: 1}
                        m: dict = {}
                        for mm in (_t3(v1, vz, va, -1), _t3(v1, va, vz, -1), _t3(va, v1, vz, -1)):
                            _add_into(m, mm, 1)
                        cols.append(m)
                        labels.append(("li2", w, j))
                cols += mono_cols
                labels += [("log3", t) for t in mono]
                y = _solve(cols, rem)
                if y is not None:
                    cost = sum(1 for v in y if v) + 2 * size
                    if best is None or cost < best[0]:
                        best = (cost, list(zip(labels, y)))
            if best is not None:
                sol = [(lab, v) for lab, v in best[1] if v]
                break
        if sol is None:
            return None
    else:
        sol = []
    # 3. the new weight-3 form G
    q = lambda c: api.rational(c.numerator, c.denominator)
    g_li3 = [(y, w) for w, _, y in chosen]
    g_li2log, g_log3 = [], []
    for lab, v in sol:
        if lab[0] == "li2":
            g_li2log.append((v, lab[1], alpha.log(lab[2]).args[0]))
        else:
            a, b, c = lab[1]
            g_log3.append((v, alpha.log(a).args[0], alpha.log(b).args[0], alpha.log(c).args[0]))
    # 4. D = E3 - G has zero symbol: D' = sum_j dlog(l_j) F_j, each F_j a weight-2 constant c_j
    F = {}

    def addF(j, kind, c, *args):
        F.setdefault(j, ([], []))[0 if kind == "li2" else 1].append((c, *args))

    for sgn, l3, l2l, l3g in ((1, li3, li2log, log3), (-1, g_li3, g_li2log, g_log3)):
        for c, z in l3:
            for j, n in _vec3(alpha, z, False).items():
                addF(j, "li2", sgn * c * n, z)
        for c, z, a in l2l:
            for j, n in _vec3(alpha, z, False).items():
                addF(j, "log", -sgn * c * n, api.together(1 - z), a)
            for j, n in _vec3(alpha, a, True).items():
                addF(j, "li2", sgn * c * n, z)
        for c, a, b, d in l3g:
            for (p, r1, r2) in ((a, b, d), (b, a, d), (d, a, b)):
                for j, n in _vec3(alpha, p, True).items():
                    addF(j, "log", sgn * c * n, r1, r2)
    log_terms = []
    for j, (l2, lg) in F.items():
        if alpha.letters[j][0] == "q":
            continue                      # a prime letter has zero derivative: its F_j does not enter D'
        l2 = [(c, z) for c, z in l2 if c]
        lg = [(c, a, b) for c, a, b in lg if c]
        if not l2 and not lg:
            continue
        expr_j = api.add(*[q(c) * api.polyLog(2, z) for c, z in l2], *[q(c) * api.log(a) * api.log(b) for c, a, b in lg])
        cj = _normal_form(expr_j, x, domain, l2, lg, [])
        if cj is None or x in api.free_symbols(cj):
            return None
        if cj != 0:
            log_terms.append(api.mul(cj, alpha.log(j)))
    g = api.add(_weight3_terms_expr(g_li3, g_li2log, g_log3), *log_terms) if (g_li3 or g_li2log or g_log3 or log_terms) \
        else api.number(0, e.context)
    d = api.add(_weight3_terms_expr(li3, li2log, log3), -g)
    const = _exact_constant(d, x, domain)
    if const is None:
        return None
    out = api.add(g, const, *rest)
    # cross-check only (the value is proved above): the input and the result agree at two interior points
    import mpmath
    for k in range(2):
        t = _interior_point(domain, k)
        sub = {x: api.rational(t.numerator, t.denominator)}
        with mpmath.workdps(_DIGITS):
            if abs(_number(api.substitute(e, sub)) - _number(api.substitute(out, sub))) > mpmath.mpf(10) ** -40:
                return None
    return out


def _t3_perm_sum(a, b, c):
    out: dict = {}
    vs = [a, b, c]
    for p in itertools.permutations(range(3)):
        _add_into(out, _t3(vs[p[0]], vs[p[1]], vs[p[2]]), 1)
    return out
