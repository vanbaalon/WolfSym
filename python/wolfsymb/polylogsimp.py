"""Weight-2 normal form of dilogarithm combinations through symbols (core plan C3, wave 7).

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

Not handled (None): several variables, Li_n with n >= 3, arguments that are not rational functions, a domain on which
some letter changes sign (a branch point inside the domain), coefficients that are not rational numbers.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

from . import api

__all__ = ["polylog_normal_form"]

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
    interval of x. The result is not guaranteed to be smaller: the caller compares."""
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
    for t in ends + [t for t in _SPECIAL_POINTS if lo < t < hi]:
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
