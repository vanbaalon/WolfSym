"""Gruntz's algorithm for limits at +infinity with nested exp/log (core plan, track C6b).

The C++ limit engine (cpp/series/) decides power-log-exp towers of small height; this module is the fallback
for ``api.limit`` when that engine answers Unknown. It follows

* D. Gruntz, "On computing limits in a symbolic manipulation system", PhD thesis, ETH Zurich 1996: the set
  of most rapidly varying subexpressions (MRV set), its comparability classes (f ~ g when log f / log g has
  a finite nonzero limit), the rewriting of an expression in w = exp(-A) with A the argument of one
  representative of the maximal class, and the recursion on the leading coefficient of the w-expansion;
* B. Salvy and J. Shackell, "Symbolic asymptotics: multiseries of inverse functions", J. Symbolic Comput. 27
  (1999): the same expansion in a scale of exp-log functions; here the w-series comes from the series engine
  of the kernel, whose coefficients are free expressions of x (the "multiseries" of the thesis);
* J. van der Hoeven, "Transseries and real differential algebra", LNM 1888 (2006): why the recursion
  terminates (the coefficient of the leading term has strictly smaller exp-log height);
* oscillating factors sin(g), cos(g) with g -> infinity are replaced by parameters s with |s| <= 1; the leading
  term then decides the limit only if it is independent of those parameters (so sin(x) exp(-x) -> 0, while
  x sin(x) stays Unknown).

Every internal doubt raises ``_Fail`` and the caller returns Unknown; a wrong value is never produced from a
step that could not be justified (constants are signed through certified Arb enclosures or the zero test).
Complexity: one kernel series call per rewriting level; the depth is the exp-log height of the expression.
"""
from __future__ import annotations

from fractions import Fraction

import mpmath

from . import api as _api
from .api import Expr
from .errors import UnsupportedDomainError

GRUNTZ_CREDITS = [
    "Gruntz: On computing limits in a symbolic manipulation system (PhD thesis, ETH Zurich, 1996)",
    "Salvy and Shackell: Symbolic asymptotics: multiseries of inverse functions (J. Symbolic Comput. 27, 1999)",
    "van der Hoeven: Transseries and real differential algebra (LNM 1888, Springer 2006)",
]

_PLUS, _MINUS = "+oo", "-oo"


class _Fail(Exception):
    """The algorithm cannot justify an answer."""


def _core():
    return _api._core


def _depends(e, x):
    return _core().depends_on(e, x)


def _is_num(e):
    return e.kind == "number"


# ----------------------------------------------------------------------------------------- constants


def _ball_sign(c):
    """Sign of a closed-form real constant by a certified enclosure, else by the zero test; _Fail if unknown."""
    if c.kind == "number":
        v = c.to_python() if hasattr(c, "to_python") else None
        try:
            f = Fraction(v)
            return (f > 0) - (f < 0)
        except Exception:
            pass
    try:
        for digits in (30, 120):
            b = _api.evaluate(c, None, backend="arb", digits=digits)
            re = abs(mpmath.mpf(b.real)) if b.real not in ("nan", "inf", "-inf") else None
            if re is None:
                break
            rad = mpmath.mpf(b.radius) if b.radius != float("inf") else None
            if rad is None:
                break
            im = abs(mpmath.mpf(b.imag))
            if im > rad:
                raise _Fail("complex constant")
            if re > rad:
                return 1 if mpmath.mpf(b.real) > 0 else -1
    except _Fail:
        raise
    except Exception:
        pass
    from .calculus import is_zero
    if is_zero(c, True):
        return 0
    raise _Fail("sign of a constant")


def _const_nonzero(c):
    """True when the closed constant c is provably nonzero (exact number, or a certified enclosure / zero test)."""
    if c.kind == "number":
        return c != 0
    try:
        z = _core().constant_is_zero(c)
    except Exception:  # noqa: BLE001
        return None
    return None if z is None else not z


def _const_free(c, x, osc):
    """No x and no oscillation parameter."""
    return not _depends(c, x) and not (osc and any(s in _core().free_symbols(c) for s in osc))


# --------------------------------------------------------------------------------------- normal forms


class _Ctx:
    """State of one limit computation: the variable and the oscillation parameters."""

    def __init__(self, x):
        self.x = x
        self.osc = {}      # parameter symbol -> the oscillating expression it stands for
        self.vanish = False    # the last _prep left a negative integer power of a base that may vanish
        self.depth = 0
        self.memo = {}
        self.active = set()
        self.count = 0

    def fresh(self, base):
        self.count += 1
        name = f"{base}{self.count}"
        return _api.symbol(name, self.x.context)


def _walk(e, fn):
    """Bottom-up rebuild: fn(node_with_new_children) -> node."""
    if e.kind in ("number", "symbol", "constant"):
        return fn(e)
    new = [_walk(a, fn) for a in e.args]
    if not all(a is b or a == b for a, b in zip(e.args, new)):
        e = _core().rebuild(e, new)
    return fn(e)


def _log(a):
    return _api.log(a)


def _exp(a):
    return _api.exp(a)


def _terms(e):
    return list(e.args) if e.kind == "add" else [e]


def _split_logs(h):
    """exp(h) -> product of g^k for terms k*log(g) of h (k a rational) times exp(rest)."""
    out, rest = _api.number(1), []
    for t in _terms(h):
        k, g = None, None
        if t.kind == "call" and t.name == "log":
            k, g = Fraction(1), t.args[0]
        elif t.kind == "mul" and len(t.args) == 2 and t.args[0].kind == "number" and t.args[1].kind == "call" \
                and t.args[1].name == "log":
            try:
                k = Fraction(t.args[0].to_python())
                g = t.args[1].args[0]
            except Exception:
                k = None
        if k is not None:
            out = out * g ** _api.rational(k.numerator, k.denominator)
        else:
            rest.append(t)
    if out == 1:
        return None
    r = _api.number(0)
    for t in rest:
        r = r + t
    return out * (_exp(r) if rest else _api.number(1))


def _cancel_explog(n):
    if n.kind == "call" and n.args and n.name in ("log", "exp"):
        a = n.args[0]
        if n.name == "log" and a.kind == "call" and a.name == "exp":
            return a.args[0]
        if n.name == "exp" and a.kind == "call" and a.name == "log":
            return a.args[0]
    return n


def _prep(e, ctx):
    """exp-log normal form: powers with a variable exponent, hyperbolic functions and inverse hyperbolic
    functions become exp and log; log(exp(h)) = h; exp(k log g) = g^k; oscillating sin/cos get parameters."""
    x = ctx.x
    one = _api.number(1)

    def f(n):
        if n.kind == "pow":
            b, p = n.args
            if _depends(p, x):
                if not _depends(b, x) and _const_nonzero(b) is not True:
                    raise _Fail("variable power of zero or of an undecided constant")   # 0^(1/x) = 0, not 1
                if b.kind == "call" and b.name == "exp":
                    # exp(h)^p = exp(p h): h is real here (callers check); exp(k log g + r) = g^k exp(r) as below
                    a = _api.expand(p * b.args[0])
                    r = _split_logs(a)
                    return r if r is not None else _exp(a)
                return _exp(p * _log(b))
            return n
        if n.kind != "call" or not _depends(n, x):
            return n
        name, a = n.name, n.args[0] if n.args else None
        if name == "exp":
            if a.kind == "call" and a.name == "log":
                return a.args[0]
            r = _split_logs(a)
            return r if r is not None else n
        if name == "log":
            if a.kind == "call" and a.name == "exp":
                return a.args[0]
            return n
        if name == "sinh":
            return (_exp(a) - _exp(-a)) / 2
        if name == "cosh":
            return (_exp(a) + _exp(-a)) / 2
        if name == "tanh":
            return (_exp(a) - _exp(-a)) / (_exp(a) + _exp(-a))
        if name == "coth":
            return (_exp(a) + _exp(-a)) / (_exp(a) - _exp(-a))
        if name == "asinh":
            return _log(a + (a ** 2 + 1) ** _api.rational(1, 2))
        if name == "acosh":
            return _log(a + (a ** 2 - 1) ** _api.rational(1, 2))
        if name == "atanh":
            return _log((1 + a) / (1 - a)) / 2
        return n

    e = _walk(e, f)
    return _osc_params(e, ctx)


def _osc_params(e, ctx):
    """Replace sin(g), cos(g) whose argument does not tend to a finite limit by parameters s, |s| <= 1."""
    x = ctx.x

    def f(n):
        if n.kind == "call" and n.name in ("sin", "cos") and _depends(n, x):
            a = n.args[0]
            try:
                v, _ = _lim(a, ctx)
            except _Fail:
                v = None
            if v is None or v in (_PLUS, _MINUS):
                # sin(g + c) = sin(g) cos(c) + cos(g) sin(c) for a constant c: one oscillating argument g for
                # sin(x + 1) - sin(x - 1) (wolfsymb.gruntz_complex proves Indeterminate on one argument)
                if a.kind == "add":
                    c = _api.add(*[t for t in a.args if not _depends(t, x)]) if any(
                        not _depends(t, x) for t in a.args) else None
                    if c is not None and c != 0:
                        g = _api.expand(a - c)
                        sg, cg = param(_api.sin(g)), param(_api.cos(g))
                        if n.name == "sin":
                            return sg * _api.cos(c) + cg * _api.sin(c)
                        return cg * _api.cos(c) - sg * _api.sin(c)
                return param(n)
        return n

    def param(n):
        for s, orig in ctx.osc.items():
            if orig == n:
                return s
        s = ctx.fresh("wsOsc")
        ctx.osc[s] = n
        return s
    out = _walk(e, f)
    _check_osc_vanishing(out, ctx)
    return out


_OSC_SAFE = ("exp", "sin", "cos", "atan", "tanh", "sinh", "cosh", "abs")


def _check_osc_vanishing(e, ctx):
    """A factor that depends on an oscillation parameter and may vanish (1/(sin x - 1/2), log(cos x)) makes the
    expansion non-uniform in the parameter: exp(-x)/(sin(x) - 1/2) is unbounded near infinity, not 0. Every base of a
    negative or fractional power and every log argument that depends on a parameter needs a proved sign (interval
    arithmetic with the parameters in [-1, 1]; _box_sign), and parameters sit only inside bounded calls.

    A negative integer power 1/g^k of a base that may vanish is not an error by itself: the expression is then
    unbounded near the zeros of g, so a limit 0 or a finite limit read off the leading coefficient is unsound
    (``ctx.vanish`` makes _lim_core refuse the limit 0), while an unbounded or oscillating leading coefficient that
    takes both signs (x/sin(x)) is still Indeterminate (_indeterminate samples angles where g does not vanish)."""
    vanish = False
    ctx.vanish = False
    if not ctx.osc:
        return
    syms = set(ctx.osc)

    def has(n):
        return any(s in syms for s in _core().free_symbols(n))

    seen, stack = set(), [e]
    while stack:
        n = stack.pop()
        if n.kind in ("number", "symbol", "constant") or n in seen:
            continue
        seen.add(n)
        if not has(n):
            continue
        b = None
        integer = False
        if n.kind == "pow":
            p = n.args[1]
            if not (p.kind == "number" and Fraction(p.to_python()).denominator == 1 and Fraction(p.to_python()) >= 0):
                b = n.args[0]
                integer = p.kind == "number" and Fraction(p.to_python()).denominator == 1
        elif n.kind == "call":
            if n.name == "log" and n.head.is_builtin and len(n.args) == 1:
                b = n.args[0]
            elif n.name not in _OSC_SAFE or not n.head.is_builtin:
                raise _Fail("oscillation parameter inside a singular function")
        if b is not None and has(b):
            try:
                ok = _lim(b, ctx)[1]
                ok = ok is not None and ok != 0
            except _Fail:
                ok = False
            if not ok:
                if not integer:
                    raise _Fail("a factor that depends on an oscillation may vanish")
                vanish = True
        stack.extend(n.args)
    ctx.vanish = vanish      # after the nested _lim calls (their _prep overwrote it)


# ------------------------------------------------------------------------------------------- MRV set


def _linear_in_x(h, x):
    """h = c x^k with a nonzero constant c (free of x) and k >= 1 a number."""
    if h == x:
        return True
    if h.kind == "pow" and h.args[0] == x and h.args[1].kind == "number":
        return _ball_sign(h.args[1] - 1) >= 0
    if h.kind == "mul":
        rest = [a for a in h.args if _depends(a, x)]
        return len(rest) == 1 and _linear_in_x(rest[0], x) and not any(
            a.kind == "call" and _depends(a, x) for a in h.args)
    return False


def _compare(f, g, ctx):
    """'>' , '<' or '~' for two members of an MRV set (exp(...) or x itself)."""
    x = ctx.x
    if f == g:
        return "~"
    if g == x and f != x and _linear_in_x(f.args[0], x):
        return ">"      # exp(c x) against x: the base case that stops the x -> exp(x) shifting
    if f == x and g != x and _linear_in_x(g.args[0], x):
        return "<"
    a = _log(x) if f == x else f.args[0]       # x = exp(log x)
    b = _log(x) if g == x else g.args[0]
    v, _ = _lim(a / b, ctx)
    if v in (_PLUS, _MINUS):
        return ">"
    s = _ball_sign(v)
    return "<" if s == 0 else "~"


def _max(S, T, ctx):
    if not S:
        return T
    if not T:
        return S
    c = _compare(S[0], T[0], ctx)
    if c == ">":
        return S
    if c == "<":
        return T
    out = list(S)
    for t in T:
        if not any(t == s for s in out):
            out.append(t)
    return out


def _mrv(e, ctx):
    x = ctx.x
    if not _depends(e, x):
        return []
    if e == x:
        return [x]
    if e.kind in ("add", "mul"):
        out = []
        for a in e.args:
            out = _max(out, _mrv(a, ctx), ctx)
        return out
    if e.kind == "pow":
        b, p = e.args
        if _depends(p, x):
            raise _Fail("variable exponent after normalisation")
        return _mrv(b, ctx)
    if e.kind == "call":
        if e.name == "exp":
            h = e.args[0]
            v, _ = _lim(h, ctx)
            m = _mrv(h, ctx)
            if v in (_PLUS, _MINUS):
                return _max([e], m, ctx)
            return m
        out = []
        for a in e.args:
            out = _max(out, _mrv(a, ctx), ctx)
        return out
    raise _Fail("unsupported node " + e.kind)


# ----------------------------------------------------------------------------------------- rewriting


def _size(e):
    return _core().leaf_count(e)


def _w_exponent(pref, w, A, ctx):
    """pref = w^alpha * rest with rest free of w: (alpha, rest). An exponent beta(x) that depends on x
    (it comes from exp(log(w) / x)-like terms) is split as beta0 + (beta - beta0) with beta0 its limit; the second
    part is a lower-class factor exp(-(beta - beta0) A), since w^t = exp(-t A)."""
    alpha, rest = _api.number(0), _api.number(1)
    fs = list(pref.args) if pref.kind == "mul" else [pref]
    for f in fs:
        if f == w:
            alpha = alpha + 1
        elif f.kind == "pow" and f.args[0] == w and not _depends(f.args[1], w):
            beta = f.args[1]
            if _depends(beta, ctx.x):
                b0, _ = _lim(beta, ctx)
                if b0 in (_PLUS, _MINUS):
                    raise _Fail("exponent of w tends to infinity")
                alpha = alpha + b0
                rest = rest * _exp(-(beta - b0) * A)
            else:
                alpha = alpha + beta
        elif _depends(f, w):
            raise _Fail("prefactor depends on w")
        else:
            rest = rest * f
    return alpha, rest


def _leading(E, w, A, Lw, ctx):
    """(exponent constant, coefficient expression in x) of the lowest term of the w-expansion of E."""
    x = ctx.x
    logw = -A
    # The lowest term alone first: the order-2 expansion also computes the next coefficient, which can be huge
    # (log(tanh(x^(x + I)))/(x - 1/2) at 1/2: a 1 MB second coefficient for a 500 character leading one). The
    # lowest term of a single-prefactor expansion is the lowest term of the order-2 one when it lies within order 2.
    quick = _leading_first(E, w, A, Lw, ctx)
    if quick is not None:
        return quick
    for order in (2, 4, 7, 12):
        s = _api.series(E, w, 0, order)
        parts = list(s.parts) if hasattr(s, "parts") else [s]
        cands, unresolved = [], False
        for p in parts:
            alpha, rest = _w_exponent(p.prefactor, w, A, ctx)
            ts = list(p.terms())
            if not ts:
                unresolved = True
                continue
            for pw, co in ts:
                co = co * rest
                cands.append((alpha + _api.rational(pw.numerator, pw.denominator), co))
        if not cands:
            continue
        # order the candidates by exponent
        keyed = []
        for ex, co in cands:
            co = _api.replace(co, _log(w), logw) if _depends(co, w) else co
            co = _api.replace(co, Lw, logw)
            if _depends(co, w):
                raise _Fail("coefficient depends on w")
            keyed.append([ex, co, float(_ball_real(ex))])
        keyed.sort(key=lambda t: t[2])
        # merge equal exponents
        merged = []
        for ex, co, fv in keyed:
            if merged and _same_exponent(merged[-1][0], ex, merged[-1][2], fv):
                merged[-1][1] = merged[-1][1] + co
            else:
                merged.append([ex, co, fv])
        # drop zero coefficients from the front; an undecided zero test fails
        for ex, co, fv in merged:
            if _is_zero_coef(co, ctx):
                continue
            # a part with no visible terms (pure O) starts at >= `order`; the lowest candidate must lie below
            return ex, co
        # everything cancelled at this order: try a higher one
    raise _Fail("leading term not found")


def _leading_first(E, w, A, Lw, ctx):
    """(exponent, coefficient) of the first nonzero term of a one-prefactor expansion when it lies at or below
    order 2 and is certainly nonzero; None when the order loop of _leading has to decide."""
    if "Gamma" in _api._core.function_names(E):
        return None
    try:
        s = _api.series(E, w, 0, terms=1)
    except (UnsupportedDomainError, ArithmeticError, ValueError, TypeError):
        return None
    if hasattr(s, "parts"):
        return None
    alpha, rest = _w_exponent(s.prefactor, w, A, ctx)
    ts = list(s.terms())
    if not ts or ts[0][0] > 2:
        return None
    pw, co = ts[0]
    co = co * rest
    co = _api.replace(co, _log(w), -A) if _depends(co, w) else co
    co = _api.replace(co, Lw, -A)
    if _depends(co, w) or not _is_zero_coef_false(co, ctx):
        return None
    return alpha + _api.rational(pw.numerator, pw.denominator), co


def _is_zero_coef_false(co, ctx):
    """True when co is decided nonzero (an undecided or zero test sends _leading to its order loop)."""
    try:
        return not _is_zero_coef(co, ctx)
    except _Fail:
        return False


def _same_exponent(e1, e2, f1, f2):
    if abs(f1 - f2) > 1e-9:
        return False
    return _ball_sign(e1 - e2) == 0


def _ball_real(e):
    if e.kind == "number":
        return Fraction(e.to_python())
    b = _api.evaluate(e, None, backend="arb", digits=30)
    return mpmath.mpf(b.real)


def _is_zero_coef(co, ctx):
    from .calculus import zero_test
    if co == 0:
        return True
    decided, _trust = zero_test(co, True)
    if decided is True:
        return True
    if decided is False:
        return False
    # numeric screening: a certified enclosure excluding 0 at a sample point proves the coefficient nonzero
    syms = _core().free_symbols(co)
    for xv, sv in ((7, 3), (31, 5), (101, 7)):
        sub = {s: _api.rational(1, sv) for s in syms if s != ctx.x}
        sub[ctx.x] = _api.number(xv)
        try:
            b = _api.evaluate(co, sub, backend="arb", digits=40)
            mag = max(abs(mpmath.mpf(b.real)), abs(mpmath.mpf(b.imag)))
            if mag > mpmath.mpf(b.radius):
                return False
        except Exception:
            continue
    raise _Fail("zero test of a coefficient undecided")


def _w_valuation(a, w, A, ctx):
    """The rational exponent k of the leading term c w^k of a (a w-free factor c), or None."""
    try:
        s = _api.series(a, w, 0, terms=1)
        if hasattr(s, "parts"):
            return None
        alpha, _rest = _w_exponent(s.prefactor, w, A, ctx)
        ts = list(s.terms())
        if not ts or alpha.kind != "number":
            return None
        k = alpha + _api.rational(ts[0][0].numerator, ts[0][0].denominator)
        return k if k.kind == "number" and Fraction(k.to_python()).denominator < 10 ** 6 else None
    except (_Fail, UnsupportedDomainError, ArithmeticError, ValueError, TypeError):
        return None


def _rewrite(e, Omega, ctx):
    """e in terms of w = exp(-A); returns (E, w, A)."""
    x = ctx.x
    g = min(Omega, key=_size)      # the simplest representative of the maximal class
    ag = g.args[0]
    v, _ = _lim(ag, ctx)
    A = ag if v == _PLUS else -ag
    w = ctx.fresh("wsGW")
    members = sorted(Omega, key=_size)
    table = {}

    def sub(node):
        for k, val in table.items():
            if node == k:
                return val
        if node.kind in ("number", "symbol", "constant"):
            return node
        new = [sub(a) for a in node.args]
        if not all(a is b or a == b for a, b in zip(node.args, new)):
            return _core().rebuild(node, new)
        return node

    for f in members:
        h = f.args[0]
        c, _ = _lim(h / A, ctx)
        if c in (_PLUS, _MINUS) or _ball_sign(c) == 0:
            raise _Fail("members of one class must have a finite nonzero ratio")
        rem = _api.expand(h - c * A)
        table[f] = _exp(sub(rem)) * w ** (-c)
    Lw = ctx.fresh("wsGL")       # stands for log(w) = -A: constant for the w-series, replaced afterwards

    def split_log(n):
        if n.kind == "call" and n.name == "log":
            a = n.args[0]
            fs = list(a.args) if a.kind == "mul" else [a]
            c, rest = _api.number(0), _api.number(1)
            for f in fs:
                if f == w:
                    c = c + 1
                elif f.kind == "pow" and f.args[0] == w and not _depends(f.args[1], w):
                    c = c + f.args[1]
                else:
                    rest = rest * f
            # log(a) with a ~ c w^k (a sum such as 1/w + 1): k log w + log(a w^-k). Without this the series
            # engine turns exp(-log(1/w + 1)) into w (its own log t), while compensating terms of the same class
            # stay in the coefficient (exp(-x) for w = exp(-x)): the w-exponent of the leading term is then wrong
            # (limit(exp(x log(x + 1) - x)^(1/x)/x, x, oo) was oo, the value is 1/e). log(w^k u) = k log w + log u
            # holds for every real k (w > 0), so a misjudged k costs effectiveness, never correctness.
            if _depends(rest, w):
                k = _w_valuation(rest, w, A, ctx)
                if k is not None and k != 0:
                    c = c + k
                    rest = rest * w ** (-k)
            if c != 0:
                return c * Lw + (_log(rest) if rest != 1 else 0)
        return n

    E = _walk(_walk(sub(e), _cancel_explog), split_log)
    return E, w, A, Lw


# ------------------------------------------------------------------------------------------- the limit


def _lim(e, ctx):
    """(value, sign): value an Expr (finite, free of x), _PLUS or _MINUS; sign the eventual sign of e (or None)."""
    x = ctx.x
    key = e
    if key in ctx.memo:
        r = ctx.memo[key]
        if isinstance(r, _Fail):
            raise r
        return r
    if key in ctx.active:
        raise _Fail("cyclic comparison")
    ctx.active.add(key)
    ctx.depth += 1
    try:
        if ctx.depth > 40:
            raise _Fail("too deep")
        r = _lim_core(e, ctx)
    except _Fail as ex:
        ctx.memo[key] = ex
        raise
    finally:
        ctx.depth -= 1
        ctx.active.discard(key)
    ctx.memo[key] = r
    return r


_REAL_OF_REAL = frozenset(("exp", "sin", "cos", "atan", "tanh", "sinh", "cosh", "coth", "asinh", "abs"))


def _real_number(e):
    try:
        e.to_python()
        return True
    except (TypeError, ValueError):
        return False


def is_eventually_real(e, x, ctx=None, positive=None):
    """True when e is provably real for all large real x (False: not proved). Gruntz's algorithm and the rewrites it
    relies on (log(exp(h)) = h, exp(h)^p = exp(p h), sin(g) bounded by 1) hold for real functions only: with
    log(x + 2) at x -> -oo, exp(x log(x + 2))^(1/x) is |x + 2| e^(i theta / x), not x + 2. Positivity of a log
    argument or of the base of a non-integer power is structural (exp, x, positive constants) or, with ``ctx``, the
    eventual sign of the limit."""
    memo = {}

    def pos(b):
        if b.kind == "number":
            try:
                return Fraction(b.to_python()) > 0
            except (TypeError, ValueError):
                return False
        if b.kind == "constant":
            return str(b) in ("pi", "EulerGamma", "catalan", "e")
        if b == x:
            return True
        if positive is not None and b in positive:
            return True
        if b.kind == "call" and b.name == "exp":
            return real(b.args[0])
        if b.kind in ("mul", "add") and all(pos(a) for a in b.args):
            return True
        if b.kind == "pow" and pos(b.args[0]) and real(b.args[1]):
            return True
        if ctx is None or not real(b):
            return False
        try:
            if not _depends(b, x):
                return _ball_sign(b) > 0
            return _lim(b, ctx)[1] == 1
        except (_Fail, RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
            return False

    def inside(nm, a):
        """The argument tends to a point inside the real domain: (1, oo] for acosh, (-1, 1) for the others."""
        try:
            v = _lim(a, ctx)[0] if _depends(a, x) else a
            if v == _PLUS:
                return nm == "acosh"
            if v == _MINUS:
                return False
            if nm == "acosh":
                return _ball_sign(v - 1) > 0
            return _ball_sign(1 - v) > 0 and _ball_sign(v + 1) > 0
        except (_Fail, RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
            return False

    def real(e):
        if e in memo:
            return memo[e]
        k = e.kind
        if k == "number":
            r = _real_number(e)
        elif k == "constant":
            r = True
        elif k == "symbol":
            r = e == x or (ctx is not None and e in ctx.osc)
        elif k in ("add", "mul"):
            r = all(real(a) for a in e.args)
        elif k == "pow":
            b, p = e.args
            if not (real(b) and real(p)):
                r = False
            elif p.kind == "number" and Fraction(p.to_python()).denominator == 1:
                r = True
            else:
                r = pos(b)
        elif k == "call":
            nm = e.name
            if len(e.args) != 1 or not e.head.is_builtin or not real(e.args[0]):
                r = False
            elif nm in _REAL_OF_REAL:
                r = True
            elif nm == "log":
                r = pos(e.args[0])
            elif nm == "tan":
                r = True
            elif nm in ("acosh", "atanh", "asin", "acos") and ctx is not None:
                r = inside(nm, e.args[0])
            else:
                r = False
        else:
            r = False
        memo[e] = r
        return r

    return real(e)


def _check_lower(co, Omega, ctx):
    """Gruntz's invariant: the leading coefficient of the w-expansion lies in a strictly lower comparability class
    than w. If the rewriting left a factor of w's class in it (exp(-x) for w = exp(-x)), the w-exponent found is not
    the true order of the expression, so the step is not justified."""
    if not _depends(co, ctx.x):
        return
    m = _mrv(_prep(co, ctx), ctx)
    if m and _compare(m[0], Omega[0], ctx) != "<":
        raise _Fail("leading coefficient in the class of w")


def _const_result(c, ctx):
    if any(s in _core().free_symbols(c) for s in ctx.osc):
        return c, _box_sign(c, ctx)
    return c, _ball_sign(c)


def _box_sign(c, ctx):
    """Sign of a value V(s) that depends on oscillation parameters, when interval arithmetic with every parameter in
    [-1, 1] keeps it away from 0 (the function is V(s(x)) + o(1), so it then has that sign eventually); else None.
    (sin(x + 1) + 2)^(1/x) -> 1 needs the base to be positive."""
    syms = [s for s in _core().free_symbols(c)]
    if any(s not in ctx.osc for s in syms):
        return None
    iv = mpmath.iv
    box = iv.mpf([-1, 1])

    def ev(e):
        k = e.kind
        if k == "symbol":
            return box
        if k == "number":
            if not _real_number(e):
                raise ValueError
            f = Fraction(e.to_python())
            return iv.mpf(f.numerator) / f.denominator
        if k == "constant":
            if str(e) == "pi":
                return iv.pi
            raise ValueError
        if k == "add":
            r = iv.mpf(0)
            for a in e.args:
                r = r + ev(a)
            return r
        if k == "mul":
            r = iv.mpf(1)
            for a in e.args:
                r = r * ev(a)
            return r
        if k == "pow":
            b, p = e.args
            if p.kind == "number" and _real_number(p):
                f = Fraction(p.to_python())
                vb = ev(b)
                if f.denominator == 1:
                    n = f.numerator
                    if n >= 0:
                        r = iv.mpf(1)
                        for _ in range(n):
                            r = r * vb
                        return r if n % 2 or vb.a >= 0 or vb.b <= 0 else iv.mpf([0, max(abs(vb.a), abs(vb.b)) ** n])
                    if vb.a > 0 or vb.b < 0:
                        return 1 / ev(b ** (-p))
                    raise ValueError
                if vb.a > 0:
                    return iv.exp(iv.log(vb) * (iv.mpf(f.numerator) / f.denominator))
            raise ValueError
        if k == "call" and len(e.args) == 1 and e.head.is_builtin:
            fn = {"sin": iv.sin, "cos": iv.cos, "exp": iv.exp, "log": iv.log}.get(e.name)
            if fn is None:
                raise ValueError
            a = ev(e.args[0])
            if e.name == "log" and not a.a > 0:
                raise ValueError
            return fn(a)
        raise ValueError

    try:
        with mpmath.workdps(30):
            r = ev(c)
            if r.a > 0:
                return 1
            if r.b < 0:
                return -1
    except (ValueError, ZeroDivisionError, TypeError, ArithmeticError):
        pass
    return _circle_sign(c, ctx)


def _circle_sign(c, ctx):
    """Sign of V = a + sum_g (b_g sin g + c_g cos g) (rational a, b_g, c_g; the parameters of the same argument g
    lie on the unit circle, not in the box): |b sin g + c cos g| <= sqrt(b^2 + c^2) with equality attained, so
    V has the sign of a when |a| > sum_g sqrt(b_g^2 + c_g^2). The square roots are bounded above by integer
    square roots at scale 2^-40 (exact integer arithmetic; a tie or a miss within 2^-40 is not decided). Gives
    exp(-x)/(sin(x) + cos(x) + 2) -> 0 although the box [-1, 1]^2 contains 0. None when V is not of this form."""
    def rat(e):
        if e.kind == "number":
            try:
                v = e.to_python()
            except (TypeError, ValueError):
                raise ValueError
            if isinstance(v, (int, Fraction)):
                return Fraction(v)
        raise ValueError

    def lin(e):                         # (constant, {parameter: coefficient})
        k = e.kind
        if k == "number":
            return rat(e), {}
        if k == "symbol" and e in ctx.osc:
            return Fraction(0), {e: Fraction(1)}
        if k == "add":
            a, d = Fraction(0), {}
            for t in e.args:
                a1, d1 = lin(t)
                a += a1
                for s_, v in d1.items():
                    d[s_] = d.get(s_, 0) + v
            return a, d
        if k == "mul":
            f, var = Fraction(1), None
            for t in e.args:
                a1, d1 = lin(t)
                if d1:
                    if var is not None:
                        raise ValueError
                    var = (a1, d1)
                else:
                    f *= a1
            if var is None:
                return f, {}
            return f * var[0], {s_: f * v for s_, v in var[1].items()}
        raise ValueError

    try:
        a, d = lin(c)
    except ValueError:
        return None
    if not d:
        return None
    groups = {}
    for s_, v in d.items():
        orig = ctx.osc[s_]
        g = groups.setdefault(orig.args[0], [Fraction(0), Fraction(0)])
        g[0 if orig.name == "sin" else 1] += v
    from math import isqrt
    total = Fraction(0)
    for bs, cs in groups.values():
        q = (bs * bs + cs * cs) * (1 << 80)
        total += Fraction(isqrt(q.numerator // q.denominator) + 1, 1 << 40)
    if abs(a) > total:
        return 1 if a > 0 else -1
    return None


def _lim_core(e, ctx):
    x = ctx.x
    if not _depends(e, x):
        return _const_result(e, ctx)
    if e == x:
        return _PLUS, 1
    e = _prep(e, ctx)
    van = ctx.vanish
    if not _depends(e, x):
        return _const_result(e, ctx)
    if e == x:
        return _PLUS, 1
    Omega = _mrv(e, ctx)
    if not Omega:
        raise _Fail("empty MRV set")
    if any(m == x for m in Omega):
        e2 = _api.substitute(e, {x: _exp(x)})   # no log(exp) cancellation: exp(x) must stay visible
        Omega = _mrv(e2, ctx)
        if not Omega or any(m == x for m in Omega):
            raise _Fail("x did not leave the MRV set")
        e = e2
    E, w, A, Lw = _rewrite(e, Omega, ctx)
    ex, co = _leading(E, w, A, Lw, ctx)
    _check_lower(co, Omega, ctx)
    s = _ball_sign(ex)
    if s > 0:
        if van:
            raise _Fail("a factor that depends on an oscillation may vanish")
        try:    # the limit is 0 whatever the oscillation parameters in co; its sign may be unknown
            sg = _lim(co, ctx)[1]
        except _Fail:
            sg = None
        return _api.number(0), sg
    if s < 0:
        v, sg = _lim(co, ctx)
        if sg is None or sg == 0:
            ex = _Fail("sign of the leading coefficient")
            if ctx.depth == 1 and isinstance(v, Expr):
                ex.unbounded_value = v      # |f| ~ |V(s)| w^ex: _one may prove Indeterminate (V takes both signs)
            raise ex
        return (_PLUS if sg > 0 else _MINUS), sg
    r = _lim(co, ctx)
    if van and not (isinstance(r[0], Expr) and any(s_ in _core().free_symbols(r[0]) for s_ in ctx.osc)):
        # the terms dropped after co are unbounded near the zeros of the vanishing base (1 + exp(-x)/sin(x)): a value
        # that does not depend on the oscillation is not the limit; one that does is (_indeterminate)
        raise _Fail("a factor that depends on an oscillation may vanish")
    return r


# ---------------------------------------------------------------------------------------- entry point


def _finish(v, ctx):
    if v == _PLUS:
        return _api.oo
    if v == _MINUS:
        return _api._minus_oo
    if any(s in _core().free_symbols(v) for s in ctx.osc):
        raise _Fail("limit depends on an oscillating factor")
    return v


def gruntz_limit(expr, x, point, side=0):
    """Limit of ``expr`` as x -> point (oo, -oo or a finite point) by Gruntz's algorithm; ``side`` is 1 (from
    above), -1 (from below) or 0 (two sided: both must agree, else Indeterminate when both are finite).
    Returns an Expr / oo / -oo / Indeterminate, or None when the algorithm cannot decide (caller: Unknown)."""
    expr = _api._as_expr(expr, x.context)
    try:
        if point is _api.oo:
            return _one(expr, x)
        if point is _api._minus_oo:
            return _one(_api.substitute(expr, {x: -x}), x)
        pt = _api._as_expr(point, x.context)
        up = dn = None
        if side >= 0:
            up = _one(_api.substitute(expr, {x: pt + 1 / x}), x)
            if side > 0:
                return up
        if side <= 0:
            dn = _one(_api.substitute(expr, {x: pt - 1 / x}), x)
            if side < 0:
                return dn
        return _two_sided(up, dn)
    except (_Fail, RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
        return None


def _two_sided(up, dn):
    """The two-sided limit from the one-sided ones (Mathematica's convention: Indeterminate when they differ)."""
    if up is None or dn is None or up is _api.Unknown or dn is _api.Unknown:
        return None
    if up is dn:
        return up
    D = _api.DirectedInfinity
    if isinstance(up, Expr) and isinstance(dn, Expr):
        eq = _api.equivalent(up, dn)
        return up if eq is True else _api.Indeterminate if eq is False else None
    if up is _api.Indeterminate or dn is _api.Indeterminate:
        return _api.Indeterminate
    infinite = (lambda r: r is _api.oo or r is _api._minus_oo or isinstance(r, D))
    if up is _api.zoo or dn is _api.zoo:
        # |f| -> oo on one side; the other side: also infinite gives |f| -> oo, a finite value differs
        other = dn if up is _api.zoo else up
        return _api.zoo if (infinite(other) or other is _api.zoo) else _api.Indeterminate
    if isinstance(up, D) and isinstance(dn, D):
        eq = _api.equivalent(up.direction, dn.direction)
        return up if eq is True else _api.Indeterminate if eq is False else None
    if infinite(up) or infinite(dn):
        # one side infinite, the other finite or infinite in another (decided) direction
        if isinstance(up, D) and (dn is _api.oo or dn is _api._minus_oo) or \
                isinstance(dn, D) and (up is _api.oo or up is _api._minus_oo):
            a, b = (up, dn) if isinstance(up, D) else (dn, up)
            eq = _api.equivalent(a.direction, 1 if b is _api.oo else -1)
            return b if eq is True else _api.Indeterminate if eq is False else None
        return _api.Indeterminate
    return None


_SCALE_FUNCTIONS = frozenset(("exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh", "coth", "asinh", "acosh",
                              "atanh", "atan", "asin", "acos", "abs"))


def _builtin_calls_only(e):
    """Every call head is a kernel built-in: a user function that shares a name (acot, gamma) is opaque."""
    if e.kind in ("number", "symbol", "constant"):
        return True
    if e.kind == "call" and not e.head.is_builtin:
        return False
    return all(_builtin_calls_only(a) for a in e.args)


def _gn():
    from . import gruntz_native
    return gruntz_native


def _native_on():
    """The C++ driver is used unless WOLFSYMB_PY_REFERENCE / gruntz_native.set_enabled / _native.set_enabled select
    the Python reference."""
    from . import _native, gruntz_native
    return gruntz_native.ON[0] and _native.ON[0]


def _one(expr, x):
    if _native_on():
        return _gn().one(expr, x)      # the C++ port (cpp/series/gruntz), same results
    ctx = _Ctx(x)
    try:
        # A function outside the exp-log scale (gamma, factorial, binomial, ...) is not an MRV candidate: the
        # multiseries would treat it as opaque and drop it (limit(gamma(n+1)/(sqrt(2 pi n)(n/e)^n) - 1) was -1,
        # the true value is 0). Those go to the Stirling rewrite of wolfsymb.limitprep instead.
        if any(nm not in _SCALE_FUNCTIONS for nm in _core().function_names(expr)) or not _builtin_calls_only(expr):
            raise _Fail("a function outside the exp-log scale")
        if not is_eventually_real(expr, x, ctx):
            # complex values: real and imaginary parts with tracked branches (wolfsymb.gruntz_complex)
            from .gruntz_complex import complex_limit
            return complex_limit(expr, x)
        try:
            v, _ = _lim(expr, ctx)
        except _Fail as ex:
            if getattr(ex, "unbounded_value", None) is None:
                raise
            from .gruntz_complex import _indeterminate
            return _indeterminate(ex.unbounded_value, None, ctx, signs=True)
        try:
            return _finish(v, ctx)
        except _Fail:
            # the value depends on oscillation parameters: Indeterminate when that is proved (one argument)
            from .gruntz_complex import _indeterminate
            return _indeterminate(v, None, ctx)
    except (_Fail, RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
        from .limitprep import rewrite_limit      # sums of exponentials, Stirling for gamma/factorial/binomial
        return rewrite_limit(expr, x)


# ----------------------------------------------------------------------------------- leading terms


def _tidy(e):
    """exp(k log g) = g^k and log(exp h) = h, bottom-up."""
    def f(n):
        if n.kind == "call" and n.name == "exp":
            a = n.args[0]
            if a.kind == "call" and a.name == "log":
                return a.args[0]
            r = _split_logs(a)
            return r if r is not None else n
        return _cancel_explog(n)
    return _walk(e, f)


def _leadterm(e, ctx):
    """The leading term of e at x -> +oo in the exp-log scale: a product of a constant, powers of x and
    log-iterates, and exponentials (the leading coefficient of the w-expansion, recursively, times w^e0)."""
    x = ctx.x
    if not _depends(e, x):
        return e
    if e == x:
        return e
    e = _prep(e, ctx)
    if not _depends(e, x):
        return e
    if e == x:
        return e
    Omega = _mrv(e, ctx)
    if not Omega:
        raise _Fail("empty MRV set")
    if any(m == x for m in Omega):
        e2 = _api.substitute(e, {x: _exp(x)})
        t = _leadterm(e2, ctx)
        return _tidy(_api.substitute(t, {x: _log(x)}))
    E, w, A, Lw = _rewrite(e, Omega, ctx)
    ex, co = _leading(E, w, A, Lw, ctx)
    _check_lower(co, Omega, ctx)
    t = _leadterm(co, ctx)
    if _ball_sign(ex) != 0:
        t = t * _exp(-ex * A)
    return _tidy(t)


def gruntz_asymptotic(expr, x, n=1):
    """First n terms of the expansion of ``expr`` at x -> +oo in the exp-log scale (list of Expr), or None."""
    expr = _api._as_expr(expr, x.context)
    if _native_on():
        return _gn().asymptotic_terms(expr, x, n)
    ctx = _Ctx(x)
    terms, r = [], expr
    try:
        for _ in range(n):
            t = _leadterm(r, ctx)
            if any(s in _core().free_symbols(t) for s in ctx.osc):
                return None
            terms.append(t)
            r = _api.expand(r - t) if False else r - t
            if r == 0:
                break
            ctx.memo.clear()
        return terms
    except (_Fail, RecursionError, UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
        return terms or None
