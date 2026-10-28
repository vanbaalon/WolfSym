"""Trigonometric identities: expansion, reduction, exponential forms and a decision
procedure for equivalence.

>>> x, y = symbols("x y")
>>> trig_expand(sin(2*x))
2 * cos(x) * sin(x)
>>> trig_reduce(sin(x)**2)
1/2 - cos(2 * x) / 2
>>> equivalent(cos(x + y), cos(x)*cos(y) - sin(x)*sin(y))
True

The decision procedure (``trig_identity``, used by ``equivalent``) writes every sin, cos, tan,
sinh, cosh, tanh and exp through exponentials of the atoms of their arguments: an argument is a
Q(i)-linear combination of monomials (x, y, x^2, log(x), ...) plus a constant, and each monomial m
gets variables w = exp(m/L) and z = exp(i m/L) (L making every exponent an integer). The
expression becomes a rational function of these variables; when it is zero, the identity holds
(the substitution respects every operation, so this proof needs no independence assumption).
Constant parts that are multiples of i*pi/2 take their exact values (+-1, +-i).

Constants built from sin, cos, tan, ... at rational multiples of pi (``_pi_constant_value``) lie in a cyclotomic
field Q(zeta_n); a rational or rational-times-square-root value is found from a 70-digit evaluation and then
proved by the cyclotomic reduction above, so the result is exact. Background: L. Watkins and Y. Zeitlin, "The
minimal polynomial of cos(2 pi/n)", Amer. Math. Monthly 100 (1993) (degrees phi(n)/2 explain the candidate
degrees 1 and 2 searched); J. H. Conway and A. J. Jones, "Trigonometric diophantine equations (On vanishing sums
of roots of unity)", Acta Arith. 30 (1976) (rational combinations of few cos(q pi) are rare, so a failed search is
final in practice, never claimed as a proof of non-existence). Cost: one mpmath evaluation plus one cyclotomic
reduction, O(phi(n)^2) in the common denominator n.

Cheap decisions first (W6-11): a polynomial in sin and cos of Q-linear arguments has a unique Fourier form (sums of sin
and cos of multiple angles, ``_core.trig_reduce_fourier``), so it is identically zero or constant exactly when that form
is 0 or a number (``fourier_constant``, also for quotients through proportional forms); and an identity cannot hold
when the expression is nonzero at one point of the domain (``zerotest.point_nonzero``, an Arb ball), so those inputs skip
the exponential substitution.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import lcm

from . import _core
from ._core import Expr
from ._native import ON as _NATIVE, Fallback as _Fallback
from .api import I, _as_expr, cos, exp, expand, free_symbols, number, pi, rebuild, sin, symbol, together
from .simprules import heads as _heads_memo
from .zerotest import point_nonconstant, point_nonzero

__all__ = ["trig_expand", "trig_reduce", "trig_to_exp", "exp_to_trig", "trig_simplify", "trig_identity"]

_TRIG = ("sin", "cos", "tan", "sinh", "cosh", "tanh", "exp", "sec", "csc", "cot", "sech", "csch", "coth")
_CIRCULAR = ("sin", "cos", "tan", "sec", "csc", "cot")


_CIRCULAR_EXP = {"sin": lambda ep, em: (ep - em) / (2 * I), "cos": lambda ep, em: (ep + em) / 2,
                 "tan": lambda ep, em: (ep - em) / (I * (ep + em)), "sec": lambda ep, em: 2 / (ep + em),
                 "csc": lambda ep, em: 2 * I / (ep - em), "cot": lambda ep, em: I * (ep + em) / (ep - em)}
_HYPERBOLIC_EXP = {"sinh": lambda ep, em: (ep - em) / 2, "cosh": lambda ep, em: (ep + em) / 2,
                   "tanh": lambda ep, em: (ep - em) / (ep + em), "sech": lambda ep, em: 2 / (ep + em),
                   "csch": lambda ep, em: 2 / (ep - em), "coth": lambda ep, em: (ep + em) / (ep - em)}


def _circular_exp(name, ep, em):
    """sin, cos, tan, sec, csc, cot through ep = exp(i a), em = exp(-i a) (only the requested form is built)."""
    return _CIRCULAR_EXP[name](ep, em)


def _hyperbolic_exp(name, ep, em):
    """sinh, cosh, tanh, sech, csch, coth through ep = exp(a), em = exp(-a)."""
    return _HYPERBOLIC_EXP[name](ep, em)


# ---------------------------------------------------------------- numbers and linear arguments

def _gauss(n: Expr):
    """(re, im) as Fractions of a Gaussian rational number."""
    return _gauss_text(str(n))


@lru_cache(maxsize=4096)
def _gauss_text(s: str):
    s = s.replace(" ", "")
    if "I" not in s:
        return Fraction(s), Fraction(0)
    re_part, im_part = Fraction(0), None
    body = s
    # split "a+b*I" / "a-b*I" at the last sign that is not at the start
    cut = max(body.rfind("+", 1), body.rfind("-", 1))
    if cut > 0 and "I" in body[cut:] and "I" not in body[:cut]:
        re_part = Fraction(body[:cut])
        body = body[cut:]
    body = body.replace("*I", "").replace("I", "1" if body.endswith("I") and not body.endswith("*I") else "")
    if body in ("", "+"):
        body = "1"
    elif body == "-":
        body = "-1"
    im_part = Fraction(body)
    return re_part, im_part


def _split_term(t: Expr):
    """(numeric coefficient, rest or None) of a product term."""
    if t.is_number():
        return t, None
    if t.kind == "mul":
        coef, rest = number(1), []
        for f in t.args:
            if f.is_number():
                coef = coef * f
            else:
                rest.append(f)
        r = rest[0]
        for f in rest[1:]:
            r = r * f
        return coef, r
    return number(1), t


def _linear(arg: Expr):
    """({monomial: coefficient}, constant, pi coefficient) of a Q(i)-linear argument."""
    parts, const, pic = {}, number(0), number(0)
    arg = expand(arg)  # i*(x + y) stays a product until expanded
    for t in (arg.args if arg.kind == "add" else [arg]):
        c, m = _split_term(t)
        if m is None:
            const = const + c
        elif m == pi:
            pic = pic + c
        else:
            parts[m] = parts.get(m, number(0)) + c
    return {m: c for m, c in parts.items() if c != 0}, const, pic


# ---------------------------------------------------------------- expansion

def _chebyshev(c, s, n):
    """(cos(n t), sin(n t)) from c = cos t, s = sin t, n >= 0."""
    cp, sp = number(1), number(0)     # k = 0
    if n == 0:
        return cp, sp
    ck, sk = c, s                     # k = 1
    for _ in range(n - 1):
        ck, cp = _expand_capped(2 * c * ck - cp), ck
        sk, sp = _expand_capped(2 * c * sk - sp), sk
    return ck, sk


def _exact_pi(q: Fraction):
    """(cos(q pi), sin(q pi)) when q is a multiple of 1/2, else None."""
    if (2 * q).denominator != 1:
        return None
    k = int(2 * q) % 4
    return [(number(1), number(0)), (number(0), number(1)), (number(-1), number(0)), (number(0), number(-1))][k]


def _cos_sin(arg: Expr):
    """(cos(arg), sin(arg)) expanded by the addition formulas and integer multiples."""
    parts, const, pic = _linear(arg)
    C, S = number(1), number(0)

    def add(c2, s2):
        nonlocal C, S
        C, S = _expand_capped(C * c2 - S * s2), _expand_capped(S * c2 + C * s2)

    for m, q in sorted(parts.items(), key=lambda kv: str(kv[0])):
        re_q, im_q = _gauss(q)
        if im_q or re_q.denominator != 1:
            add(cos(q * m), sin(q * m))
            continue
        n = int(re_q)
        c1, s1 = _chebyshev(cos(m), sin(m), abs(n))
        add(c1, s1 if n >= 0 else expand(-s1))
    if pic != 0:
        re_p, im_p = _gauss(pic)
        ex = _exact_pi(re_p) if not im_p else None
        add(*(ex if ex is not None else (cos(pic * pi), sin(pic * pi))))
    if const != 0:
        add(cos(const), sin(const))
    return C, S


_EXPANDED = {"sin": lambda c, s: s, "cos": lambda c, s: c, "tan": lambda c, s: s / c, "sec": lambda c, s: 1 / c,
             "csc": lambda c, s: 1 / s, "cot": lambda c, s: c / s}


# Term budget of the expansions of trig_expand (the addition formulas, the Chebyshev recurrence and the final
# expand); None (unbounded) except inside simplify's trigonometric stage (api._trig_stage), where a nested
# sin(sin(..)) expansion reached 1.5 GB (W10-18).
_TERM_CAP = [None]


def _expand_capped(e):
    return expand(e, max_terms=_TERM_CAP[0])


def trig_expand(expr):
    """sin, cos and tan of sums and integer multiples written through sin and cos of the
    atoms (Mathematica: TrigExpand); tan = sin/cos. Rational non-integer multiples stay."""
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in _CIRCULAR and len(x.args) == 1:
            arg = walk(x.args[0])
            c, s = _cos_sin(arg)
            out = _EXPANDED[x.head.name](c, s)      # only the requested form is built
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return _expand_capped(walk(e))


# ---------------------------------------------------------------- exponential forms

def trig_to_exp(expr):
    """sin, cos, tan, sec, csc, cot (and the hyperbolic functions) written through exp (Mathematica: TrigToExp)."""
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in _TRIG and x.head.name != "exp" and len(x.args) == 1:
            a = walk(x.args[0])
            name = x.head.name
            if name in _CIRCULAR:
                out = _circular_exp(name, exp(I * a), exp(-I * a))
            else:
                out = _hyperbolic_exp(name, exp(a), exp(-a))
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return walk(e)


def exp_to_trig(expr):
    """Sums of exponentials exp(i phi) combined into cos and sin (Mathematica: ExpToTrig, for
    purely imaginary exponents): c+ exp(i phi) + c- exp(-i phi) = (c+ + c-) cos(phi) + i (c+ - c-) sin(phi),
    phi oriented so that its first monomial has a positive coefficient (cpp/tools/trig.cpp)."""
    return _core.exp_to_trig(_as_expr(expr))



def trig_reduce(expr):
    """Products and powers of sin and cos written as sums of sin and cos of multiple angles
    (Mathematica: TrigReduce)."""
    e = _as_expr(expr)
    fast = _core.trig_reduce_fourier(e)  # polynomials in sin, cos of Q-linear arguments (cpp/tools/trig.cpp)
    if fast is not None:
        return fast
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x.kind == "call" and x.head.name in ("sin", "cos") and len(x.args) == 1:
            a = walk(x.args[0])
            ep, em = exp(I * a), exp(-I * a)
            out = (ep - em) / (2 * I) if x.head.name == "sin" else (ep + em) / 2
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return exp_to_trig(walk(e))


# ---------------------------------------------------------------- decision procedure

_BINDERS = frozenset({"rootSum", "sum", "product", "integrate", "limit", "lam", "function"})


def _trig_under_binder(x, inside=False) -> bool:
    """True when a sin/cos/.../exp call occurs inside a construct that binds a variable."""
    if x.kind == "call":
        if inside and x.head.name in _TRIG:
            return True
        inside = inside or x.head.name in _BINDERS
    return any(_trig_under_binder(a, inside) for a in (x.args if x.kind in ("add", "mul", "pow", "call") else ()))


def _exp_variables(expr, info=None):
    """The expression with every sin, cos, tan, sinh, cosh, tanh and exp of a Q(i)-linear argument
    written as a rational function of variables w_m = exp(m/L), z_m = exp(i m/L); None when
    there is nothing to substitute. info (a dict) receives "pi": (z, L) when z = exp(i pi/L) occurs (a
    primitive 2L-th root of unity)."""
    e = _as_expr(expr)
    args = []
    hs = _heads_memo(e)
    if (hs is None or not hs.isdisjoint(_BINDERS)) and _trig_under_binder(e):
        return None  # exp(t z) under rootSum(f, g, z) depends on the bound z: a fresh variable would be wrong
    lin_memo = {}

    def lin(a):     # _linear of each argument once per call (a pure function)
        r = lin_memo.get(a)
        if r is None:
            r = lin_memo[a] = _linear(a)
        return r
    visited = set()

    def collect(x):
        # a repeated subtree adds the same (name, argument) pairs again; dens below is an lcm per key, so they change
        # neither its values nor its key order
        if x in visited:
            return
        visited.add(x)
        if x.kind == "call" and x.head.name in _TRIG and len(x.args) == 1:
            args.append((x.head.name, x.args[0]))
        for a in x.args if x.kind in ("add", "mul", "pow", "call") else ():
            collect(a)

    collect(e)
    if not args:
        return None
    # Denominators per monomial and direction (real for exp/sinh..., imaginary for sin...).
    dens = {}
    def note(m, kind, q: Fraction):
        dens[(m, kind)] = lcm(dens.get((m, kind), 1), q.denominator)
    for name, arg in args:
        parts, const, pic = lin(arg)
        trig = name in _CIRCULAR
        for m, c in list(parts.items()) + ([(number(1), const)] if const != 0 else []):
            re_c, im_c = _gauss(c)
            # exponent of exp is i*arg (trig) or arg (hyperbolic, exp)
            er, ei = (-im_c, re_c) if trig else (re_c, im_c)
            if er:
                note(m, "w", er)
            if ei:
                note(m, "z", ei)
        if pic != 0:
            re_p, im_p = _gauss(pic)
            er, ei = (-im_p, re_p) if trig else (re_p, im_p)
            if er:
                note(pi, "w", er)
            if ei and (2 * ei).denominator != 1:
                note(pi, "z", ei)
    # square roots of 2, 3, 5 next to constants cos(q pi): written through roots of unity as well
    # (sqrt 2 = 2 cos(pi/4), sqrt 3 = 2 cos(pi/6), sqrt 5 = 4 cos(pi/5) - 1), so identities mixing them reduce
    rads = {}
    if (pi, "z") in dens:
        def scan(x):
            if x.kind == "pow" and x.args[0].is_number() and x.args[1].is_number():
                b, q = str(x.args[0]), str(x.args[1])
                if b in ("2", "3", "5", "6", "10", "15", "30") and q.endswith("/2"):    # kernel merges sqrt(2) sqrt(3)
                    rads[x] = (int(b), Fraction(q))
            for a in x.args if x.kind in ("add", "mul", "pow", "call") else ():
                scan(a)
        scan(e)
        for b, _ in rads.values():
            for p_ in (2, 3, 5):
                if b % p_ == 0:
                    note(pi, "z", Fraction(1, {2: 4, 3: 6, 5: 5}[p_]))
    taken = {str(s) for s in free_symbols(e)}
    names, var = {}, {}
    k = 0
    for key in dens:
        while f"tz{k}" in taken:
            k += 1
        var[key] = symbol(f"tz{k}")
        k += 1
    if info is not None and (pi, "z") in var:
        info["pi"] = (var[(pi, "z")], dens[(pi, "z")])

    def E(beta: Expr) -> Expr:
        """exp(beta) as a product of the variables (beta Q(i)-linear)."""
        parts, const, pic = lin(beta)
        out = number(1)
        for m, c in list(parts.items()) + ([(number(1), const)] if const != 0 else []):
            re_c, im_c = _gauss(c)
            for kind, q in (("w", re_c), ("z", im_c)):
                if q:
                    L = dens[(m, kind)]
                    out = out * var[(m, kind)] ** int(q * L)
        if pic != 0:
            re_p, im_p = _gauss(pic)
            if re_p:
                out = out * var[(pi, "w")] ** int(re_p * dens[(pi, "w")])
            if im_p:
                if (2 * im_p).denominator == 1:
                    out = out * [number(1), I, number(-1), -I][int(2 * im_p) % 4]
                else:
                    out = out * var[(pi, "z")] ** int(im_p * dens[(pi, "z")])
        return out

    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        if x in rads:
            b, q = rads[x]
            root = number(1)
            for p_ in (2, 3, 5):
                if b % p_ == 0:
                    c = {2: pi / 4, 3: pi / 6, 5: pi / 5}[p_]
                    r_ = E(I * c) + E(-I * c)           # 2 cos(c)
                    root = root * (r_ if p_ != 5 else 2 * r_ - 1)
            k = int(q * 2)                               # b^(k/2) = b^((k - 1)/2) sqrt(b)
            out = number(b) ** ((k - 1) // 2) * root
        elif x.kind == "call" and x.head.name in _TRIG and len(x.args) == 1:
            a = x.args[0]
            name = x.head.name
            if name in _CIRCULAR:
                out = _circular_exp(name, E(I * a), E(-I * a))
            elif name == "exp":
                out = E(a)
            else:
                out = _hyperbolic_exp(name, E(a), E(-a))
        elif x.args and x.kind in ("add", "mul", "pow", "call"):
            out = rebuild(x, [walk(a) for a in x.args])
        else:
            out = x
        memo[x] = out
        return out

    return walk(e)


def trig_identity(lhs, rhs=0):
    """True when lhs = rhs follows from the exponential forms (see the module docstring),
    else None (undecided here: not a proof of inequality)."""
    d = _as_expr(lhs) - _as_expr(rhs)
    if d == 0:
        return True
    if _NATIVE[0]:              # the same decision in C++ (cpp/zerotest/trig_identity.cpp, wave 10)
        try:
            return _core.zt_trig_identity(d)
        except _Fallback:
            pass
    if point_nonzero(d):        # nonzero at a point of the domain: no identity to find (cheap necessary test)
        return None
    f = _core.trig_reduce_fourier(d)    # a polynomial in sin, cos of Q-linear arguments: Fourier form 0 is a proof
    if f is not None and f == 0:
        return True
    if together(d) == 0:
        return True
    info = {}
    r = _exp_variables(d, info)
    if r is None:
        return None
    try:
        t = together(r)
        if t == 0:
            return True
        if "pi" in info:
            # constants cos(q pi), sin(q pi): z = exp(i pi/L) is a primitive 2L-th root of unity, so the
            # identity holds iff the numerator vanishes modulo the cyclotomic polynomial Phi_2L(z)
            z, L = info["pi"]
            return True if _cyclotomic_zero(_numerator(t), z, 2 * L) else None
        return None
    except Exception:
        return None


def _numerator(e: Expr) -> Expr:
    from .api import numerator
    return numerator(e)


@lru_cache(maxsize=64)
def _cyclotomic_coeffs(m: int):
    """Integer coefficients [c_0, ..., c_d] of the cyclotomic polynomial Phi_m."""
    def div(a, b):                      # exact division of integer coefficient lists (low degree first)
        a = list(a)
        q = [0] * (len(a) - len(b) + 1)
        for i in range(len(q) - 1, -1, -1):
            q[i] = a[i + len(b) - 1] // b[-1]
            for j, c in enumerate(b):
                a[i + j] -= q[i] * c
        return q
    num = [-1] + [0] * (m - 1) + [1]   # t^m - 1
    for dd in range(1, m):
        if m % dd == 0:
            num = div(num, list(_cyclotomic_coeffs(dd)))
    return tuple(num)


def _cyclotomic_zero(N: Expr, z: Expr, m: int) -> bool:
    """N (a polynomial in z with other symbols in its coefficients) vanishes modulo Phi_m(z)."""
    from .api import coefficients, substitute
    if _core.has_imaginary(N):
        # I is a power of z as well: I = z^(m/4) (after z = w^2 when 4 does not divide m)
        from .risch import _split_ri
        if m % 4:
            w = symbol("wsCycloW")
            N = substitute(N, {z: w ** 2})
            z, m = w, 2 * m
        re_, im_ = _split_ri(expand(N))
        N = expand(re_ + z ** (m // 4) * im_)
    phi = _cyclotomic_coeffs(m)
    D = len(phi) - 1
    cs = coefficients(expand(N), z) if z in free_symbols(N) else {0: N}
    top = max(cs)
    acc = {k: v for k, v in cs.items()}
    for k in range(top, D - 1, -1):         # z^k = z^(k-D) z^D, z^D = -sum_{j<D} phi_j z^j
        c = acc.pop(k, None)
        if c is None:
            continue
        for j in range(D):
            if phi[j]:
                acc[k - D + j] = acc.get(k - D + j, number(0)) - phi[j] * c
    return all(together(v) == 0 for v in acc.values())


_SIN_COS = frozenset(("sin", "cos"))
_CONSTANTS: dict = {}      # e -> fourier_constant(e) for one top-level simplify call (simplifyext.top_call)
NOT_CONSTANT = object()


def fourier_constant(e):
    """For ``e`` a polynomial in sin and cos of Q-linear arguments, or a quotient N/D of two: the rational number r when
    e = r identically, NOT_CONSTANT when e is not constant, else None (not of that form, or no rational value).

    ``_core.trig_reduce_fourier`` writes such a polynomial in its canonical Fourier form (sums of sin and cos of
    multiple angles, cpp/tools/trig.cpp), so e is constant exactly when that form is a number; for a quotient,
    N = r D exactly when the two canonical forms are proportional, which ``together`` of their quotient decides."""
    h = _heads_memo(e)
    if h is None or not h or not h <= _SIN_COS:
        return None
    got = _CONSTANTS.get(e, _UNSET)
    if got is _UNSET:
        if len(_CONSTANTS) > 4096:
            _CONSTANTS.clear()
        got = _CONSTANTS[e] = _fourier_constant(e)
    return got


def _fourier_constant(e):
    if _NATIVE[0]:
        try:
            kind, value = _core.zt_fourier_constant(e)
            return value if kind == 1 else NOT_CONSTANT if kind == 2 else None
        except _Fallback:
            pass
    four = _core.trig_reduce_fourier
    f = four(e)
    if f is None:
        num, den = _core.fraction(e)
        if den.kind == "number":
            return None
        fn, fd = four(num), four(den)
        if fn is None or fd is None or fd == 0:
            return None
        f = together(fn / fd)
    if f.kind == "number":
        return f if isinstance(f.to_python(), (int, Fraction)) else None
    return NOT_CONSTANT if free_symbols(f) else None


def _constant_value(e: Expr):
    """The value of e when e is a constant function of its symbols (shown by trig_identity against its value at
    a point), else None."""
    from .api import rational, substitute
    if _NATIVE[0]:
        try:
            return _core.zt_constant_value(e)
        except _Fallback:
            pass
    syms = list(free_symbols(e))
    if not syms:
        return None
    if fourier_constant(e) is NOT_CONSTANT or point_nonconstant(e):
        return None             # different values at two points, or a non-constant Fourier form: not a constant
    for pt in (pi / 3, pi / 4, rational(1, 3)):
        try:
            c = together(substitute(e, {s: pt for s in syms}))
        except Exception:  # noqa: BLE001 - a pole at the point: try another
            continue
        if free_symbols(c) or any(n.kind == "call" for n in _calls(c)):
            continue                    # no exact algebraic value at this point
        return c if trig_identity(e, c) is True else None
    return None


def _calls(e):
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call":
            yield x
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)


_CIRCULAR = frozenset(("sin", "cos", "tan", "sec", "csc", "cot"))


def _pi_constant_float(e, mp):
    """mpmath value of a constant built from rationals, +, *, integer powers and circular functions at rational
    multiples of pi; None when e has another shape."""
    k = e.kind
    if k == "number":
        q = Fraction(e.to_python()) if not isinstance(e.to_python(), complex) else None
        return None if q is None else mp.mpf(q.numerator) / q.denominator
    if k in ("add", "mul"):
        vals = [_pi_constant_float(a, mp) for a in e.args]
        if any(v is None for v in vals):
            return None
        return mp.fsum(vals) if k == "add" else mp.fprod(vals)
    if k == "pow":
        b, x = e.args
        if x.kind != "number":
            return None
        q = Fraction(x.to_python())
        v = _pi_constant_float(b, mp)
        return v ** int(q) if v is not None and q.denominator == 1 else None
    if k == "call" and e.name in _CIRCULAR and len(e.args) == 1:
        q = _pi_fraction(e.args[0])
        if q is None:
            return None
        t = mp.pi * q.numerator / q.denominator
        f = {"sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "sec": mp.sec, "csc": mp.csc, "cot": mp.cot}[e.name]
        return f(t)
    return None


def _pi_constant_value(e):
    """The exact value of a constant combination of circular functions at rational multiples of pi when it is a
    rational number or a rational multiple of the square root of one (cos(pi/9)cos(2pi/9)cos(4pi/9) = 1/8,
    sin(pi/7)sin(2pi/7)sin(3pi/7) = sqrt(7)/8); None otherwise. The candidate comes from a 60-digit evaluation and
    is accepted only after ``trig_identity`` proves it (cyclotomic reduction), so the result is exact."""
    from .api import rational, sqrt
    if free_symbols(e) or not any(c.name in _CIRCULAR for c in _calls(e)):
        return None
    try:
        import mpmath
    except ImportError:
        return None
    mp = mpmath.mp.clone() if hasattr(mpmath.mp, "clone") else mpmath.mp
    old = mp.dps
    mp.dps = 70
    try:
        v = _pi_constant_float(e, mp)
        if v is None or abs(v) > 1e12:
            return None
        cands = []
        for w, root in ((v, False), (v * v, True)):
            q = Fraction(str(mp.nstr(w, 50))).limit_denominator(10 ** 8)
            if q.denominator <= 10 ** 8 and abs(w - mp.mpf(q.numerator) / q.denominator) < mp.mpf(10) ** -45:
                cands.append((q, root))
    except (ValueError, ZeroDivisionError, TypeError, ArithmeticError):
        return None
    finally:
        mp.dps = old
    for q, root in cands:
        r = rational(q.numerator, q.denominator)
        if not root:
            if trig_identity(e, r) is True:
                return r
        elif q > 0 and trig_identity(e ** 2, r) is True:
            val = sqrt(r)
            return val if v > 0 else -val
    return None


def trig_simplify(expr):
    """The smallest of the expression, its expansion and its reduction (by leaf count);
    0 when the expression is an identity."""
    from .api import leaf_count
    e = _as_expr(expr)
    if trig_identity(e) is True:
        return number(0)
    c = _pi_constant_value(e)
    if c is not None:
        return c
    c = _constant_value(e)
    if c is not None:
        return c
    cands = [e]
    for f in (_trig_expand_fast, trig_reduce):
        try:
            cands.append(f(e))
        except Exception:
            pass
    return min(cands, key=lambda c: (leaf_count(c), str(c)))


def _sin_cos_of_symbols(e) -> bool:
    """True when every circular call in e is sin or cos of a symbol (trig_expand maps each to itself)."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k == "call":
            name = x.head.name
            if name in _CIRCULAR and (name not in ("sin", "cos") or len(x.args) != 1 or x.args[0].kind != "symbol"):
                return False
            stack.extend(x.args)
        elif k in ("add", "mul", "pow"):
            stack.extend(x.args)
    return True


def _trig_expand_fast(e):
    """trig_expand(e); when the circular calls are sin and cos of symbols the walk changes nothing, so it is expand(e)."""
    return _expand_capped(e) if _sin_cos_of_symbols(e) else trig_expand(e)


# ---------------------------------------------------------------- exact values (simplify level)
#
# L0 (the constructors) folds sin, cos, tan, sec, csc, cot at rational multiples of pi with denominators 1, 2, 3, 4
# and 6, and asin, acos, atan at the corresponding values (0, 1/2, sqrt(2)/2, sqrt(3)/2, 1; sqrt(3)/3, 1, sqrt(3)):
# a cheap structural match. The values with denominators 5, 8, 10 and 12 involve nested radicals (sqrt(2 - sqrt(2)),
# sqrt(10 - 2 sqrt(5))): they are produced here, by ``exact_values`` (called by ``simplify``), together with the
# inverse functions at these values (atan(2 - sqrt(3)) = pi/12), polygamma(1, 1/4) = pi^2 + 8 Catalan and
# polygamma(1, 3/4) = pi^2 - 8 Catalan.

def _sin_table():
    """{j: sin(j pi/120)} for the first-quadrant angles with denominators 1, 2, 3, 4, 5, 6, 8, 10, 12."""
    from .api import sqrt
    s2, s3, s5, s6 = sqrt(2), sqrt(3), sqrt(5), sqrt(6)
    return {0: number(0), 10: (s6 - s2) / 4, 12: (s5 - 1) / 4, 15: sqrt(2 - s2) / 2, 20: number(1) / 2,
            24: sqrt(10 - 2 * s5) / 4, 30: s2 / 2, 36: (1 + s5) / 4, 40: s3 / 2, 45: sqrt(2 + s2) / 2,
            48: sqrt(10 + 2 * s5) / 4, 50: (s6 + s2) / 4, 60: number(1)}


def _tan_table():
    """{j: tan(j pi/120)} for 0 <= j < 60 (same angles)."""
    from .api import sqrt
    s2, s3, s5 = sqrt(2), sqrt(3), sqrt(5)
    return {0: number(0), 10: 2 - s3, 12: sqrt(25 - 10 * s5) / 5, 15: s2 - 1, 20: s3 / 3, 24: sqrt(5 - 2 * s5),
            30: number(1), 36: sqrt(25 + 10 * s5) / 5, 40: s3, 45: s2 + 1, 48: sqrt(5 + 2 * s5), 50: 2 + s3}


_TABLES: dict = {}


def _tables():
    if not _TABLES:
        _TABLES["sin"] = _sin_table()
        _TABLES["tan"] = _tan_table()
        _TABLES["asin"] = {expand(v): j for j, v in _TABLES["sin"].items()}
        _TABLES["atan"] = {expand(v): j for j, v in _TABLES["tan"].items()}
    return _TABLES


def _has_pi(e) -> bool:
    stack = [e]
    while stack:
        x = stack.pop()
        k = x.kind
        if k == "constant":
            if x == pi:
                return True
        elif k in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


_PI_FRACTIONS: dict = {}     # arg -> _pi_fraction(arg) for one top-level simplify call (simplifyext.top_call)
_UNSET = object()


def _pi_fraction(arg: Expr):
    """q with arg = q pi (q rational), else None."""
    if arg.kind == "symbol":
        return None
    got = _PI_FRACTIONS.get(arg, _UNSET)
    if got is _UNSET:
        got = _pi_fraction_of(arg)
        if len(_PI_FRACTIONS) > 4096:
            _PI_FRACTIONS.clear()
        _PI_FRACTIONS[arg] = got
    return got


def _pi_fraction_of(arg: Expr):
    if not _has_pi(arg):        # no pi coefficient: only an argument that expands to 0 is a multiple (0) of pi
        return Fraction(0) if expand(arg) == 0 else None
    parts, const, pic = _linear(arg)
    if parts or const != 0:
        return None
    try:
        re_p, im_p = _gauss(pic)
    except (ValueError, ZeroDivisionError):
        return None
    return re_p if im_p == 0 else None


def _circular_value(name: str, q: Fraction):
    """sin, cos, tan, sec, csc, cot at q pi from the tables (None when q pi is not a tabulated angle or a pole)."""
    t = _tables()
    j = q * 120
    if j.denominator != 1:
        return None
    j = int(j) % 240

    def sin_j(m):                      # sin(m pi/120), m in [0, 240)
        sign = 1
        if m >= 120:
            sign, m = -1, m - 120
        if m > 60:
            m = 120 - m
        v = t["sin"].get(m)
        return None if v is None else sign * v
    s, c = sin_j(j), sin_j((j + 60) % 240)
    if s is None or c is None:
        return None
    if name in ("tan", "cot"):
        m = j % 120                     # tan has period pi
        if m == 60:
            return None if name == "tan" else number(0)
        if m == 0:
            return number(0) if name == "tan" else None
        if name == "cot":                # cot(m) = tan(60 - m)
            m = (60 - m) % 120
        tv = t["tan"].get(m) if m < 60 else (None if 120 - m not in t["tan"] else -t["tan"][120 - m])
        return tv
    if name == "sin":
        return s
    if name == "cos":
        return c
    if name == "sec":
        return None if c == 0 else together(1 / c)
    if name == "csc":
        return None if s == 0 else together(1 / s)
    return None


def _inverse_value(name: str, v: Expr):
    """asin, acos, atan of a tabulated value (as a rational multiple of pi), else None."""
    t = _tables()["atan" if name == "atan" else "asin"]
    w = expand(v)
    j, neg = t.get(w), False
    if j is None:
        j, neg = t.get(expand(-w)), True
    if j is None:
        return None
    angle = Fraction(-j if neg else j, 120)
    if name == "acos":
        angle = Fraction(1, 2) - angle
    from .api import rational
    return rational(angle.numerator, angle.denominator) * pi if angle else number(0)


def exact_values(expr):
    """expr with the exact values of sin, cos, tan, sec, csc, cot at rational multiples of pi with denominators
    5, 8, 10, 12 (nested radicals; the denominators 1, 2, 3, 4, 6 are folded when built), asin, acos and atan of
    these values (atan(2 - sqrt(3)) = pi/12, asin((sqrt(5) - 1)/4) = pi/10), and polygamma(1, 1/4) =
    pi^2 + 8 Catalan, polygamma(1, 3/4) = pi^2 - 8 Catalan (the simplify level of exact values; see
    docs_external/semantics.md section 4)."""
    from .api import Catalan
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind == "call" and len(out.args) == 1:
            name = out.head.name
            if name in _CIRCULAR:
                q = _pi_fraction(out.args[0])
                if q is not None:
                    v = _circular_value(name, q)
                    if v is not None:
                        out = v
            elif name in ("asin", "acos", "atan") and out.args[0].kind != "symbol":
                v = _inverse_value(name, out.args[0])
                if v is not None:
                    out = v
        elif out.kind == "call" and out.head.name == "polygamma" and len(out.args) == 2 and out.args[0] == 1:
            from .api import rational
            if out.args[1] == rational(1, 4):
                out = pi ** 2 + 8 * Catalan
            elif out.args[1] == rational(3, 4):
                out = pi ** 2 - 8 * Catalan
        memo[x] = out
        return out

    return walk(e)


# ---------------------------------------------------------------- shifts by multiples of pi/2 (simplify level)
#
# sin(x + n pi) = (-1)^n sin(x) for an integer n, sin(x + pi/2) = cos(x), tan(x + pi) = tan(x): the pi-terms of the
# argument are split into a rational part, reduced to [0, pi/2) plus h quarter turns, and an integer-valued symbolic part
# (a period or antiperiod). Used by ``simprules.apply_rules`` (so ``simplify``) and public as ``shift_reduce``.
# The table of quarter-turn shifts is the reduction TR (angle reduction) of Fu, Zhong, Zeng (2006).

_QUARTER = {      # f(y + h pi/2), h = 0..3: (sign, function)
    "sin": ((1, "sin"), (1, "cos"), (-1, "sin"), (-1, "cos")),
    "cos": ((1, "cos"), (-1, "sin"), (-1, "cos"), (1, "sin")),
    "tan": ((1, "tan"), (-1, "cot"), (1, "tan"), (-1, "cot")),
    "cot": ((1, "cot"), (-1, "tan"), (1, "cot"), (-1, "tan")),
    "sec": ((1, "sec"), (-1, "csc"), (-1, "sec"), (1, "csc")),
    "csc": ((1, "csc"), (1, "sec"), (-1, "csc"), (-1, "sec")),
}
_ANTIPERIODIC = ("sin", "cos", "sec", "csc")


def _rational_of(e):
    if e.kind != "number":
        return None
    try:
        return Fraction(e.to_python())
    except (TypeError, ValueError):
        return None


def _pi_coefficient(t):
    """The coefficient c of a term c*pi (an Expr), or None when the term is not a multiple of pi."""
    if t == pi:
        return number(1)
    if t.kind == "mul" and sum(1 for a in t.args if a == pi) == 1:
        rest = [a for a in t.args if a != pi]
        return rest[0] if len(rest) == 1 else _core_mul(rest)
    return None


def _core_mul(parts):
    r = parts[0]
    for p in parts[1:]:
        r = r * p
    return r


def _integer_valued(c, facts):
    """True when c is an integer for sure: integer literals, symbols the facts put in the integers, and sums,
    products and nonnegative integer powers of those."""
    q = _rational_of(c)
    if q is not None:
        return q.denominator == 1
    if c.kind in ("add", "mul"):
        return all(_integer_valued(a, facts) for a in c.args)
    if c.kind == "pow":
        k = _rational_of(c.args[1])
        return k is not None and k.denominator == 1 and k >= 0 and _integer_valued(c.args[0], facts)
    if facts is None or c.kind != "symbol":
        return False
    from .api import function
    try:
        return facts.ask(function("element", 2)(c, symbol("integers"))) is True
    except Exception:  # noqa: BLE001
        return False


def _minus_one_to(z):
    """(-1)^z for an integer-valued sum z, with even multiples dropped."""
    out = number(1)
    for t in (z.args if z.kind == "add" else (z,)):
        c, rest = (t, None) if t.kind == "number" else _split_term(t)
        q = _rational_of(c)
        if q is not None and q.denominator == 1:
            if q % 2 == 0:
                continue
            if rest is None:
                out = -out
                continue
            out = out * (number(-1) ** rest)
        else:
            out = out * (number(-1) ** t)
    return out


def _shift_call(e, facts):
    name = e.name
    if name not in _QUARTER or len(e.args) != 1:
        return e
    a = e.args[0]
    terms = list(a.args) if a.kind == "add" else [a]
    rat, integer, rest = Fraction(0), [], []
    for t in terms:
        c = _pi_coefficient(t)
        if c is None:
            rest.append(t)
            continue
        q = _rational_of(c)
        if q is not None:
            rat += q
        elif _integer_valued(c, facts):
            integer.append(c)
        else:
            rest.append(t)
    if rat == 0 and not integer:
        return e
    h = int((rat * 2) // 1)              # quarter turns
    rem = rat - Fraction(h, 2)           # in [0, 1/2)
    y_terms = rest + ([number(rem) * pi] if rem != 0 else [])
    y = y_terms[0] if len(y_terms) == 1 else (_core_mul_add(y_terms) if y_terms else number(0))
    sign, fn = _QUARTER[name][h % 4]
    from .api import function
    out = function(fn, 1)(y)
    if sign < 0:
        out = -out
    if integer and name in _ANTIPERIODIC:
        z = integer[0]
        for c in integer[1:]:
            z = z + c
        out = out * _minus_one_to(z)
    from .api import leaf_count
    return out if leaf_count(out) <= leaf_count(e) else e


def _core_mul_add(parts):
    r = parts[0]
    for p in parts[1:]:
        r = r + p
    return r


def shift_reduce(expr, facts=None):
    """``expr`` with the multiples of pi/2 in the arguments of sin, cos, tan, cot, sec, csc removed.

    A rational part of the pi-terms is reduced modulo pi/2 (``sin(x + pi/2)`` -> ``cos(x)``, ``tan(x + pi)`` ->
    ``tan(x)``); a part that is an integer multiple of pi under ``facts`` (an ``Assumptions``) gives the sign
    ``(-1)^n`` (``cos(n pi)`` -> ``(-1)^n``, ``cos(2 n pi + x)`` -> ``cos(x)``). A result larger than the input is not used.

    >>> from wolfsymb import parse
    >>> shift_reduce(parse('tan(x + pi)'))
    tan(x)
    """
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        got = memo.get(x)
        if got is not None:
            return got
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind == "call" and out.name in _QUARTER:
            out = _shift_call(out, facts)
        memo[x] = out
        return out
    return walk(e)



# ---------------------------------------------------------------- factoring (TrigFactor)
#
# ``trig_factor`` writes a sum of trigonometric terms as a product. Strategy, after Fu, Zhong, Zeng (2006) whose TR9 and
# TR10 rules turn a sum of two sines or cosines into a product (and TR5/TR6 treat the squares): the polynomial
# factorisation of the kernel (trigonometric calls are atoms) splits off the algebraic structure, then every remaining sum
# is attacked pair by pair with the sum-to-product table of ``_pair_product``, and a product is accepted when the
# result factors further. The hyperbolic table follows by Osborn's rule. Complexity: O(k^2) pair trials per sum of k
# terms (each a table lookup) plus one polynomial factorisation per successful trial.

def _tf_term(t):
    """(coefficient Fraction, kind, argument) of c*f(a) or c*f(a)^2 with kind in sin, cos, sinh, cosh, tan, tanh, cot,
    coth, sin2, cos2, sinh2, cosh2, or (c, 'one', None) for a rational number; None for anything else."""
    c = Fraction(1)
    if t.kind == "mul":
        rest = []
        for f in t.args:
            q = _rational_of(f)
            if q is not None:
                c *= q
            else:
                rest.append(f)
        if len(rest) != 1:
            return None
        t = rest[0]
    q = _rational_of(t)
    if q is not None:
        return c * q, "one", None
    square = False
    if t.kind == "pow":
        k = _rational_of(t.args[1])
        if k != 2:
            return None
        square, t = True, t.args[0]
    if t.kind == "call" and len(t.args) == 1 and t.name in ("sin", "cos", "sinh", "cosh", "tan", "tanh", "cot", "coth"):
        if square and t.name not in ("sin", "cos", "sinh", "cosh"):
            return None
        return c, t.name + ("2" if square else ""), t.args[0]
    return None


def _pair_product(ka, u, kb, v, s):
    """A product equal to f_a(u) + s*f_b(v) (s = +1 or -1) from the sum-to-product table, or None."""
    f = _fn1
    half = number(Fraction(1, 2))
    sm = df = None
    if u is not None and v is not None:
        sm, df = expand((u + v) * half), expand((u - v) * half)
    if ka == kb == "sin":
        return 2 * f("sin", sm) * f("cos", df) if s > 0 else 2 * f("cos", sm) * f("sin", df)
    if ka == kb == "cos":
        return 2 * f("cos", sm) * f("cos", df) if s > 0 else -2 * f("sin", sm) * f("sin", df)
    if ka == kb == "sinh":
        return 2 * f("sinh", sm) * f("cosh", df) if s > 0 else 2 * f("cosh", sm) * f("sinh", df)
    if ka == kb == "cosh":
        return 2 * f("cosh", sm) * f("cosh", df) if s > 0 else 2 * f("sinh", sm) * f("sinh", df)
    if ka == "sin" and kb == "cos":              # sin u + s cos v = sin u + s sin(pi/2 - v)
        return _pair_product("sin", u, "sin", pi / 2 - v, s)
    if ka == kb == "sin2":
        return f("sin", expand(u + v)) * f("sin", expand(u - v)) if s < 0 else None
    if ka == kb == "cos2":
        return -f("sin", expand(u + v)) * f("sin", expand(u - v)) if s < 0 else None
    if ka == "cos2" and kb == "sin2":
        return f("cos", expand(u + v)) * f("cos", expand(u - v)) if s < 0 else None
    if ka == kb == "sinh2":
        return f("sinh", expand(u + v)) * f("sinh", expand(u - v)) if s < 0 else None
    if ka == kb == "cosh2":
        return f("sinh", expand(u + v)) * f("sinh", expand(u - v)) if s < 0 else None
    if ka == "cosh2" and kb == "sinh2":
        return f("cosh", expand(u + v)) * f("cosh", expand(u - v)) if s > 0 else None
    if ka == kb == "tan":
        return f("sin", u + s * v) / (f("cos", u) * f("cos", v))
    if ka == kb == "tanh":
        return f("sinh", u + s * v) / (f("cosh", u) * f("cosh", v))
    if ka == kb == "cot":
        return (f("sin", u + v) if s > 0 else f("sin", v - u)) / (f("sin", u) * f("sin", v))
    return None


def _fn1(name, arg):
    from .api import function
    return function(name, 1)(arg)


def _one_product(kind, u, s):
    """1 + s*f(u) as a product for f in sin, cos, cosh, or None."""
    f = _fn1
    half = number(Fraction(1, 2))
    if kind == "sin":                      # sin u = cos(pi/2 - u)
        kind, u = "cos", pi / 2 - u
    if kind == "cos":
        return 2 * f("cos", u * half) ** 2 if s > 0 else 2 * f("sin", u * half) ** 2
    if kind == "cosh":
        return 2 * f("cosh", u * half) ** 2 if s > 0 else -2 * f("sinh", u * half) ** 2
    return None


def _tf_two(ta, tb):
    """A product equal to the sum of the two terms ta + tb, or None."""
    a, b = _tf_term(ta), _tf_term(tb)
    if a is None or b is None or a[1] == b[1] == "one":
        return None
    (ca, ka, ua), (cb, kb, ub) = a, b
    if abs(ca) != abs(cb):
        return None
    k, s = abs(ca), (1 if ca * cb > 0 else -1)
    sign = 1 if ca > 0 else -1
    if ka == "one" or kb == "one":
        kf, uf = (kb, ub) if ka == "one" else (ka, ua)
        r = _one_product(kf, uf, s)
        sign = 1 if (ca if ka == "one" else cb) > 0 else -1
    else:
        r = _pair_product(ka, ua, kb, ub, s)
        if r is None:
            r = _pair_product(kb, ub, ka, ua, s)
            if r is not None and s < 0:
                r = -r
    if r is None:
        return None
    r = r if k == 1 else number(k) * r
    return r if sign > 0 else -r


def _sum_terms(e):
    return list(e.args) if e.kind == "add" else [e]


def _tf_sum(node, depth=0):
    """``node`` (a sum) as a product when the table and factorisation allow, else node."""
    from .api import factor, leaf_count
    terms = _sum_terms(node)
    from .simprules import apply_rules
    t = apply_rules(node)                    # Pythagorean forms first: 1 - sin^2 -> cos^2
    if t != node and leaf_count(t) < leaf_count(node):
        return _tf_factors(t, depth + 1) if t.kind != "add" else _tf_sum(t, depth + 1)
    if len(terms) == 2:
        r = _tf_two(*terms)
        if r is not None:
            return r
    try:
        f = factor(node)
    except Exception:  # noqa: BLE001
        f = node
    if f != node and depth < 4:
        return _tf_factors(f, depth + 1)
    if len(terms) >= 3 and depth < 4:
        for i in range(len(terms)):
            for j in range(i + 1, len(terms)):
                r = _tf_two(terms[i], terms[j])
                if r is None:
                    continue
                rest = [t for m, t in enumerate(terms) if m not in (i, j)]
                cand = _core_mul_add(rest + [r])
                try:
                    g = factor(cand)
                except Exception:  # noqa: BLE001
                    continue
                if g.kind == "mul" or (g.kind == "pow" and g != cand):
                    return _tf_factors(g, depth + 1)
    return node


def _tf_factors(f, depth):
    if f.kind == "mul":
        return _core_mul([_tf_factors(a, depth) for a in f.args])
    if f.kind == "pow" and _rational_of(f.args[1]) is not None:
        return _tf_factors(f.args[0], depth) ** f.args[1]
    if f.kind == "add":
        return _tf_sum(f, depth)
    return f


def trig_factor(expr):
    """``expr`` with its sums of trigonometric and hyperbolic terms written as products (Mathematica ``TrigFactor``).

    Sums of two sines, cosines, tangents or cotangents (and the hyperbolic ones) become products of functions of the
    half sum and half difference, ``1 +- cos`` becomes twice a squared half angle, differences of squares become
    ``sin(u + v) sin(u - v)``, and the kernel's polynomial factorisation handles the rest. Every step is an identity,
    so the result is equal to the input where both are defined.

    >>> from wolfsymb import parse
    >>> trig_factor(parse('sin(x) + sin(y)'))
    2 * cos(x / 2 - y / 2) * sin(x / 2 + y / 2)
    >>> trig_factor(parse('sin(x)^2 - sin(y)^2'))
    sin(x - y) * sin(x + y)
    """
    e = _as_expr(expr)
    memo = {}

    def walk(x):
        got = memo.get(x)
        if got is not None:
            return got
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind == "add":
            out = _tf_sum(out)
        memo[x] = out
        return out
    return walk(e)
