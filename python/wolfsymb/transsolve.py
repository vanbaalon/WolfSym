"""Equation solving beyond polynomials (core plan C5a): inversion of invertible heads, polynomial substitution,
Lambert W, radicals.

``solve_transcendental(equation, x, domain="complexes", principal=False)`` solves one equation in one unknown
and returns a :class:`TranscendentalSolutions`. ``solve`` dispatches here when an equation is not polynomial in
its unknowns (and, with ``domain=``, also for polynomials).

Strategies, tried per irreducible factor of the numerator, in this order:

1. **Inversion.** The unknown occurs once: the equation is peeled from the outside (sums, products, powers, exp,
   log, circular and hyperbolic functions and their inverses). Periodic inversions generate integer constants
   ``C1, C2, ...`` (Mathematica's ``C[1]``), each solution carrying the condition ``C_k in Z``.
2. **Polynomial in f(x).** exp / circular / hyperbolic atoms of one argument are replaced by ``u``; the
   polynomial in ``u`` is solved exactly and each root inverted (a root outside the range of f is discarded: for
   ``domain="reals"`` this uses ``|sin| <= 1``, ``exp > 0``, ... certified by exact or Arb arithmetic).
3. **Lambert W.** ``(q0+q1 x) a^(c x+d) = rho``, ``a^(c x+d) = g x + h`` and ``x^x = rho`` give ``productLog``;
   over the complexes the branch is a generated integer ``C1`` (all branches), over the reals only the real
   branches k = 0 and k = -1 are kept.
4. **Radicals.** Radicals are replaced by symbols with their defining polynomials, the polynomial system is
   eliminated, and every candidate is verified exactly in the original equation (principal branches).

Nothing is returned that is not known to be a solution. A result that may miss solutions has
``complete == False`` and a message; a case that no strategy covers raises :class:`UnsupportedDomainError`.
"""

from __future__ import annotations

from fractions import Fraction

from . import _core, api
from ._core import Expr
from .errors import UnsupportedDomainError, UsageError

__all__ = ["solve_transcendental", "TranscendentalSolutions", "product_log", "product_log_numeric",
           "product_log_derivative", "numeric_value", "verify_solution", "is_nonpolynomial", "SCRIPT_FUNCTIONS"]

_DOMAINS = ("reals", "complexes", "positives", "integers")
_CIRC = {"sin", "cos", "tan", "cot", "sec", "csc"}
_HYP = {"sinh", "cosh", "tanh", "coth", "sech", "csch"}
_ELEMENTARY_HEADS = _CIRC | _HYP | {"exp", "log"}


def _safe_pred(name):
    def f(*a):
        try:
            return getattr(api, name)(*a)
        except Exception:
            return api.false
    return f


_gt, _ge, _lt, _le = (_safe_pred(n) for n in ("gt", "ge", "lt", "le"))


def _unsupported(msg):
    return UnsupportedDomainError("solve: " + msg)


# ---------------------------------------------------------------------------------------------- Lambert W

_W1 = None


def _w1(ctx=None):
    global _W1
    if _W1 is None:
        _W1 = api.function("productLog", 1)
    return _W1


def _w2():
    return api.function("productLog", 2)


def _is_int_expr(k):
    q = _frac(k)
    return q is not None and q.denominator == 1


def product_log(k, z=None):
    """The Lambert W function W_k(z): the solution w of w exp(w) = z on branch k (Mathematica ProductLog[k, z]).

    ``product_log(z)`` is the principal branch k = 0. The head is the declared function ``productLog``: with one
    argument for k = 0, with two otherwise. A few exact values are evaluated: W_0(0) = 0, W_0(e) = 1,
    W_0(-1/e) = W_-1(-1/e) = -1, W_0(-pi/2) = i pi/2, W_0(2 log 2) = log 2. Numeric values:
    :func:`product_log_numeric`; derivative: :func:`product_log_derivative`.

    >>> product_log(0, 1)
    productLog(1)
    """
    if z is None:
        k, z = 0, k
    k, z = api._as_expr(k), api._as_expr(z)
    if _is_int_expr(k):
        kq = _frac(k)
        e = api.exp(1)
        if kq == 0:
            if z == 0:
                return api.number(0)
            if z == e:
                return api.number(1)
            if z == -api.pi / 2:
                return api.I * api.pi / 2
            if z == 2 * api.log(2):
                return api.log(2)
        if kq in (0, -1) and z == -1 / e:
            return api.number(-1)
        if kq == 0:
            return _w1()(z)
    return _w2()(k, z)


def product_log_derivative(k, z):
    """d/dz W_k(z) = W_k(z) / (z (1 + W_k(z))) as an expression (declared functions carry no kernel derivative
    rule, so this is provided as a helper)."""
    w = product_log(k, z)
    return w / (api._as_expr(z) * (1 + w))


def _frac(e):
    try:
        if isinstance(e, (int, Fraction)):
            return Fraction(e)
        if e.kind == "number":
            return Fraction(e.to_python())
    except Exception:
        pass
    return None


def product_log_numeric(k, z=None, digits: int = 30):
    """W_k(z) as a ball with ``digits`` digits (Arb ``acb_lambertw``); z may be an int, a Fraction, a complex
    number with rational parts, or a closed exact expression."""
    if z is None:
        k, z = 0, k
    kk = api._as_expr(k) if not isinstance(k, int) else k
    kq = Fraction(kk) if isinstance(kk, int) else _frac(kk)
    if kq is None or kq.denominator != 1:
        raise UsageError("product_log_numeric: the branch k must be an integer")
    re, im = _re_im_fractions(z, digits + 15)
    r = _core.lambertw_arb(str(int(kq)), _qs(re), _qs(im), digits)
    return api.Ball(r[0], r[1], r[2] if r[2] >= 0 else float("inf"), r[3], r[4], r[2] >= 0)


def _qs(q):
    return f"{q.numerator}/{q.denominator}"


def _re_im_fractions(z, digits):
    if isinstance(z, (int, Fraction)):
        return Fraction(z), Fraction(0)
    if isinstance(z, complex):
        return Fraction(z.real), Fraction(z.imag)
    z = api._as_expr(z)
    q = _frac(z)
    if q is not None:
        return q, Fraction(0)
    b = numeric_value(z, digits)
    return Fraction(b.real), Fraction(b.imag)


def numeric_value(expr, digits: int = 30):
    """A ball for a closed expression that may contain ``productLog`` (evaluated with Arb's Lambert W, the
    rest by the kernel evaluator). The Lambert values enter the rest as exact rationals of ``digits + 15``
    digits, so the radius covers the kernel's rounding but not those of the Lambert values (about 10^-(digits+15))."""
    e = api._as_expr(expr)

    def go(t):
        if t.kind in ("add", "mul", "pow", "call") and t.args:
            args = [go(a) for a in t.args]
            if t.kind == "call" and t.head.name == "productLog":
                k, z = (api.number(0), args[0]) if len(args) == 1 else (args[0], args[1])
                b = product_log_numeric(k, z, digits + 15)
                v = api.rational(Fraction(b.real).numerator, Fraction(b.real).denominator)
                if Fraction(b.imag) != 0:
                    v = v + api.I * api.rational(Fraction(b.imag).numerator, Fraction(b.imag).denominator)
                return v
            return api.rebuild(t, args)
        return t

    return api.evaluate(go(e), backend="arb", digits=digits)


# ---------------------------------------------------------------------------------------------- results

class TranscendentalSolutions:
    """Solutions of one equation: a sequence of ``{unknown: value}`` dicts.

    ``conditions[k]`` are the predicates under which solution k holds (parameter conditions such as ``a > 0``);
    ``constants[k]`` names the generated integer constants of solution k (each is in Z).
    ``complete`` is False when the list may omit solutions; ``messages`` explains. ``domain`` and ``principal`` are
    the options used. ``at(C1=3)`` substitutes values for the constants."""

    def __init__(self, unknown, rows, conditions, constants, complete=True, messages=(), domain="complexes",
                 principal=False):
        self.unknown = unknown
        self._rows = list(rows)
        self.conditions = tuple(tuple(c) for c in conditions)
        self.constants = tuple(tuple(c) for c in constants)
        self.complete = complete
        self.messages = tuple(messages)
        self.domain = domain
        self.principal = principal

    def exact(self):
        return [dict(r) for r in self._rows]

    def at(self, **values):
        """Solutions with the named constants replaced by integers: ``S.at(C1=2)``."""
        m = {api.symbol(k): api.number(v) for k, v in values.items()}
        out = []
        for r in self._rows:
            out.append({k: api.substitute(v, m) if m else v for k, v in r.items()})
        return out

    def numeric(self, digits: int = 30, **constants):
        """Balls for each solution (constants given as ``C1=2``; a missing constant is an error)."""
        return [numeric_value(v[self.unknown], digits) for v in self.at(**constants)]

    def __len__(self):
        return len(self._rows)

    def __iter__(self):
        return iter(self.exact())

    def __getitem__(self, k):
        return dict(self._rows[k])

    def __repr__(self):
        body = "; ".join(f"{self.unknown} = {r[self.unknown]}"
                         + (f" [{', '.join(map(str, c))}]" if c else "")
                         + (f" for {', '.join(n + ' in Z' for n in cs)}" if cs else "")
                         for r, c, cs in zip(self._rows, self.conditions, self.constants))
        tag = "" if self.complete else " (partial: " + "; ".join(self.messages) + ")"
        return f"TranscendentalSolutions({body or 'no solutions'}){tag}"


# ---------------------------------------------------------------------------------------------- helpers

class _Ctx:
    def __init__(self, x, domain, principal, facts):
        self.x, self.domain, self.principal, self.facts = x, domain, principal, facts
        self.real = domain in ("reals", "positives", "integers")
        self.messages = []
        self.complete = True
        self.verify = False
        self._dep = {}
        self.uid = 0
        self.certified_real = []

    def dep(self, e):
        d = self._dep.get(e)
        if d is None:
            d = self._dep[e] = self.x in api.free_symbols(e)
        return d

    def partial(self, msg):
        self.complete = False
        if msg not in self.messages:
            self.messages.append(msg)

    def const(self, k):
        """The k-th generated integer constant (0 when only principal solutions are wanted)."""
        return api.number(0) if self.principal else api.symbol(f"C{k}")

    def fresh(self, name="wsU"):
        self.uid += 1
        return api.symbol(f"{name}{self.uid}")


def _count(e, x, memo=None):
    memo = {} if memo is None else memo
    if e == x:
        return 1
    if e in memo:
        return memo[e]
    n = sum(_count(a, x, memo) for a in e.args) if e.kind in ("add", "mul", "pow", "call") else 0
    memo[e] = n
    return n


def _walk(e, fn, memo=None):
    """Bottom-up rebuild: fn(node) returns a replacement or None (then the children are rebuilt)."""
    memo = {} if memo is None else memo
    if e in memo:
        return memo[e]
    r = fn(e)
    if r is None:
        if e.kind in ("add", "mul", "pow", "call") and e.args:
            r = api.rebuild(e, [_walk(a, fn, memo) for a in e.args])
        else:
            r = e
    memo[e] = r
    return r


def _ball(e, digits=30):
    try:
        return numeric_value(e, digits)
    except Exception:
        return None


_REAL_ENTIRE = {"exp", "sin", "cos", "sinh", "cosh", "tanh", "atan", "asinh", "sech", "abs"}


def _struct_real(e, ctx):
    """True when e is structurally real (a closed expression built from real pieces with certified domains)."""
    if _frac(e) is not None:
        return True
    if e.kind == "constant":
        return str(e) in ("pi", "E", "EulerGamma", "Catalan")
    if e.kind in ("add", "mul"):
        return all(_struct_real(a, ctx) for a in e.args)
    if e.kind == "pow":
        b, p = e.args
        if not _struct_real(p, ctx) or not _struct_real(b, ctx):
            return False
        q = _frac(p)
        if q is not None and q.denominator == 1:
            return True
        return _classify(b, ctx)[1] is not None and _classify(b, ctx)[1] >= 0
    if e.kind == "call" and len(e.args) == 1:
        n, a = e.head.name, e.args[0]
        if not _struct_real(a, ctx):
            return False
        if n in _REAL_ENTIRE:
            return True
        s_ = _classify(a, ctx)[1]
        if n == "log":
            return s_ is not None and s_ > 0
        if n in ("asin", "acos"):
            return _tri_and(_ge0(1 - a, ctx), _ge0(1 + a, ctx)) is True
        if n == "acosh":
            return _ge0(a - 1, ctx) is True
        if n == "atanh":
            return _tri_and(_gt0(1 - a, ctx), _gt0(1 + a, ctx)) is True
    return False


def _classify(e, ctx):
    """(real, sign): real is True/False/None, sign is -1/0/1/None (certified; None = undecided)."""
    q = _frac(e)
    if q is not None:
        return True, (q > 0) - (q < 0)
    if not api.free_symbols(e) and _struct_real(e, ctx):
        for digits in (30, 120):
            b = _ball(e, digits)
            if b is not None and abs(b._re) > b.radius * 1.0000001:
                return True, (1 if b._re > 0 else -1)
        try:
            if api.simplify(e) == 0:
                return True, 0
        except Exception:
            pass
        return True, None
    if api.free_symbols(e):
        if ctx.facts is not None:
            for sgn, pred in ((1, _gt(e, 0)), (-1, _lt(e, 0))):
                try:
                    if ctx.facts.ask(pred) is True:
                        return True, sgn
                except Exception:
                    pass
        return (True if ctx.real else None), None
    for digits in (30, 120):
        b = _ball(e, digits)
        if b is None:
            break
        rad = b.radius
        if abs(b._im) > rad * 1.0000001 + 1e-300 and abs(b._im) > 0:
            return False, None
        real = None
        try:
            if api.simplify(api.im(e)) == 0:
                real = True
        except Exception:
            pass
        if real is None:
            real = True if (b._im == 0 and rad == 0) else None
        if real is None and abs(b._im) <= rad:
            real = None
        if abs(b._re) > rad * 1.0000001:
            return real, (1 if b._re > 0 else -1)
    try:
        if api.simplify(e) == 0:
            return True, 0
    except Exception:
        pass
    return None, None


def _tri_and(*vals):
    if any(v is False for v in vals):
        return False
    if all(v is True for v in vals):
        return True
    return None


def _ge0(e, ctx):
    real, s = _classify(e, ctx)
    if real is False:
        return False
    if s is None:
        return None
    return s >= 0 if real else None


def _gt0(e, ctx):
    real, s = _classify(e, ctx)
    if real is False:
        return False
    if s is None:
        return None
    return s > 0 if real else None


def _nonzero(e, ctx):
    real, s = _classify(e, ctx)
    if s is not None:
        return s != 0
    if real is False:
        return True
    b = _ball(e) if not api.free_symbols(e) else None
    if b is not None and abs(complex(b._re, b._im)) > b.radius * 1.0000001:
        return True
    return None


def _need(decision, pred, conds):
    """Applies a three-valued decision: False -> None (no solution), True -> unchanged conditions, undecided ->
    the predicate becomes a condition."""
    if decision is False:
        return None
    if decision is True:
        return conds
    return conds + (pred,)


def _two_pi_i_c(C):
    return 2 * api.pi * api.I * C


def _log_powers(e):
    """log(8) -> 3 log(2): logarithms of integer perfect powers (and 1/n)."""
    def fn(t):
        if t.kind == "call" and t.head.name == "log" and len(t.args) == 1:
            b, m = _perfect_power_base(t.args[0])
            if m != 1:
                return m * api.log(b)
        return None
    return _walk(e, fn)


def _simp(e):
    try:
        return api.simplify(_log_powers(e))
    except Exception:
        return e


# ---------------------------------------------------------------------------------------------- inversion

def _iso(g, r, conds, k, ctx):
    """Solutions x of g = r where x occurs exactly once in g: list of (value, conditions, constants used)."""
    x = ctx.x
    if g == x:
        return [(r, conds, k)]
    kind = g.kind
    if kind == "add":
        dep = [a for a in g.args if ctx.dep(a)]
        rest = [a for a in g.args if not ctx.dep(a)]
        return _iso(dep[0], r - api.add(*rest) if len(rest) > 1 else r - rest[0], conds, k, ctx)
    if kind == "mul":
        dep = [a for a in g.args if ctx.dep(a)]
        rest = [a for a in g.args if not ctx.dep(a)]
        c = rest[0] if len(rest) == 1 else api.mul(*rest)
        conds2 = _need(_nonzero(c, ctx), api.ne(c, 0), conds)
        if conds2 is None:
            return []
        return _iso(dep[0], r / c, conds2, k, ctx)
    if kind == "pow":
        return _iso_pow(g, r, conds, k, ctx)
    if kind == "call":
        return _iso_call(g, r, conds, k, ctx)
    raise _unsupported(f"cannot isolate the unknown inside {g}")


def _root_of_unity(j, n):
    return api.number(-1) ** api.rational(2 * j, n)


def _iso_pow(g, r, conds, k, ctx):
    b, e = g.args
    x = ctx.x
    if ctx.dep(b) and not ctx.dep(e):
        q = _frac(e)
        if q is None:
            # x^a = r with symbolic a: the principal solution r^(1/a)
            c = _need(_nonzero(e, ctx), api.ne(e, 0), conds)
            if c is None:
                return []
            c = _need(_nonzero(r, ctx), api.ne(r, 0), c)
            if c is None:
                return []
            if ctx.domain == "complexes":
                ctx.partial("symbolic power: only the principal solution r^(1/a) (other branches exist for special a)")
            else:
                c = _need(_gt0(r, ctx), _gt(r, 0), c)
                if c is None:
                    return []
            return _iso(b, r ** (1 / e), c, k, ctx)
        if q.denominator == 1:
            n = int(q)
            if n == 0:
                raise _unsupported("zero exponent")
            if n < 0:
                c = _need(_nonzero(r, ctx), api.ne(r, 0), conds)
                if c is None:
                    return []
                return _iso(b ** (-n), 1 / r, c, k, ctx)
            if n == 1:
                return _iso(b, r, conds, k, ctx)
            if r == 0:
                return _iso(b, api.number(0), conds, k, ctx)
            out = []
            if not ctx.real:
                if n > 16:
                    raise _unsupported("integer power above 16: roots of unity not enumerated")
                for j in range(n):
                    v = r ** api.rational(1, n) if j == 0 else _root_of_unity(j, n) * r ** api.rational(1, n)
                    out += _iso(b, v, conds, k, ctx)
                return out
            if n % 2 == 0:
                c = _need(_ge0(r, ctx), _ge(r, 0), conds)
                if c is None:
                    return []
                root = r ** api.rational(1, n)
                return _iso(b, root, c, k, ctx) + _iso(b, -root, c, k, ctx)
            real, s = _classify(r, ctx)
            if real is False:
                return []
            if s is None:
                raise _unsupported("odd power with a right-hand side of unknown sign")
            return _iso(b, r ** api.rational(1, n) if s > 0 else -((-r) ** api.rational(1, n)), conds, k, ctx)
        # rational exponent p/q: g^p = r^q, candidates verified at the end
        ctx.verify = True
        p, qq = q.numerator, q.denominator
        return _iso(b ** p, r ** qq, conds, k, ctx)
    if ctx.dep(e) and not ctx.dep(b):
        la = api.log(b)
        if ctx.real:
            c = _need(_gt0(b, ctx), _gt(b, 0), conds)
            if c is None:
                return []
            c = _need(_gt0(r, ctx), _gt(r, 0), c)
            if c is None:
                return []
            c = _need(_nonzero(api.log(b), ctx), api.ne(b, 1), c)
            if c is None:
                return []
            return _iso(e, api.log(r) / la, c, k, ctx)
        c = _need(_nonzero(r, ctx), api.ne(r, 0), conds)
        if c is None:
            return []
        c = _need(_nonzero(la, ctx), api.ne(b, 1), c)
        if c is None:
            return []
        kk = k if ctx.principal else k + 1
        return _iso(e, (api.log(r) + _two_pi_i_c(ctx.const(kk))) / la, c, kk, ctx)
    raise _unsupported(f"cannot isolate the unknown inside {g}")


def _plus_minus(base, sign_extra, ctx):
    return base


def _iso_call(g, r, conds, k, ctx):
    name = g.head.name
    if len(g.args) != 1:
        raise _unsupported(f"cannot invert {name}")
    a = g.args[0]
    kk = k if ctx.principal else k + 1

    def sub(v, c=conds, kn=k):
        return _iso(a, v, c, kn, ctx)

    pi, I = api.pi, api.I
    if name == "exp":
        if ctx.real:
            c = _need(_gt0(r, ctx), _gt(r, 0), conds)
            return [] if c is None else sub(api.log(r), c)
        c = _need(_nonzero(r, ctx), api.ne(r, 0), conds)
        return [] if c is None else sub(api.log(r) + _two_pi_i_c(ctx.const(kk)), c, kk)
    if name == "log":
        if ctx.real:
            real, _ = _classify(r, ctx)
            return [] if real is False else sub(api.exp(r))
        im = api.im(r)
        d = _tri_and(_ge0(pi - im, ctx), _gt0(im + pi, ctx))
        if d is None and not api.free_symbols(r):
            raise _unsupported("cannot decide the principal strip of log")
        c = _need(d, api.and_(_le(im, pi), _gt(im, -pi)), conds)
        return [] if c is None else sub(api.exp(r), c)
    if name in ("sin", "cos"):
        if ctx.real:
            d = _tri_and(_ge0(1 - r, ctx), _ge0(1 + r, ctx))
            c = _need(d, api.and_(_le(r, 1), _ge(r, -1)), conds)
            if c is None:
                return []
        else:
            c = conds
        C = ctx.const(kk)
        if name == "sin":
            A = api.asin(r)
            fams = [A + 2 * pi * C]
            if r not in (api.number(1), api.number(-1)):
                fams.append(pi - A + 2 * pi * C)
        else:
            A = api.acos(r)
            fams = [-A + 2 * pi * C]
            if r not in (api.number(1), api.number(-1)):
                fams.append(A + 2 * pi * C)
            else:
                fams = [A + 2 * pi * C]
        out = []
        for v in fams:
            out += sub(v, c, kk)
        return out
    if name in ("tan", "cot"):
        if name == "cot":
            if r == 0:
                return sub(pi / 2 + pi * ctx.const(kk), conds, kk)
            c = _need(_nonzero(r, ctx), api.ne(r, 0), conds)
            return [] if c is None else _iso(api.tan(a), 1 / r, c, k, ctx)
        if r in (I, -I):
            return []
        c = conds if ctx.real else _need(_nonzero(r * r + 1, ctx), api.ne(r * r, -1), conds)
        if c is None:
            return []
        return sub(api.atan(r) + pi * ctx.const(kk), c, kk)
    if name in ("sec", "csc"):
        c = _need(_nonzero(r, ctx), api.ne(r, 0), conds)
        if c is None:
            return []
        return _iso(api.cos(a) if name == "sec" else api.sin(a), 1 / r, c, k, ctx)
    if name in ("sinh", "cosh", "tanh"):
        if ctx.real:
            real, _ = _classify(r, ctx)
            if real is False:
                return []
            if name == "sinh":
                return sub(api.asinh(r))
            if name == "cosh":
                c = _need(_ge0(r - 1, ctx), _ge(r, 1), conds)
                if c is None:
                    return []
                A = api.acosh(r)
                return sub(A, c) if r == 1 else sub(A, c) + sub(-A, c)
            d = _tri_and(_gt0(1 - r, ctx), _gt0(1 + r, ctx))
            c = _need(d, api.and_(_lt(r, 1), _gt(r, -1)), conds)
            return [] if c is None else sub(api.atanh(r), c)
        C = ctx.const(kk)
        if name == "sinh":
            A = api.asinh(r)
            fams = [A + _two_pi_i_c(C)]
            if r not in (I, -I):
                fams.append(I * pi - A + _two_pi_i_c(C))
            c = conds
        elif name == "cosh":
            A = api.acosh(r)
            fams = [A + _two_pi_i_c(C)] if r in (api.number(1), api.number(-1)) else [-A + _two_pi_i_c(C), A + _two_pi_i_c(C)]
            c = conds
        else:
            if r in (api.number(1), api.number(-1)):
                return []
            c = _need(_nonzero(r * r - 1, ctx), api.ne(r * r, 1), conds)
            if c is None:
                return []
            fams = [api.atanh(r) + I * pi * C]
        out = []
        for v in fams:
            out += sub(v, c, kk)
        return out
    if name in ("sech", "csch", "coth"):
        c = _need(_nonzero(r, ctx), api.ne(r, 0), conds) if name != "coth" else conds
        if c is None:
            return []
        if name == "coth":
            if r == 0:
                return sub(I * pi / 2 + I * pi * ctx.const(kk), conds, kk) if not ctx.real else []
            return _iso(api.tanh(a), 1 / r, c, k, ctx)
        return _iso(api.cosh(a) if name == "sech" else api.sinh(a), 1 / r, c, k, ctx)
    inverse = {"asin": api.sin, "acos": api.cos, "atan": api.tan, "asinh": api.sinh, "acosh": api.cosh,
               "atanh": api.tanh}
    if name in inverse:
        if api.free_symbols(r):
            raise _unsupported(f"{name}(g) = r with a symbolic r (range conditions not decided)")
        cand = inverse[name](r)
        # g = f(r) is a solution exactly when f^-1(f(r)) = r on the principal branch: certified numerically
        residual = g.head(cand) - r
        d = _zero_test(residual, numeric_ok=True)
        if d is False:
            return []
        if d is None:
            raise _unsupported(f"cannot decide the principal range of {name}")
        return sub(cand)
    raise _unsupported(f"{name} is not an invertible head known to solve")


def _zero_test(e, numeric_ok=False):
    """True if e simplifies to 0 exactly (or, with ``numeric_ok``, if a 120-digit ball contains 0), False if a ball
    excludes 0, None otherwise."""
    e = _unwrap(e)
    try:
        s = api.simplify(e)
        if s == 0:
            return True
    except Exception:
        pass
    for digits in (30, 120):
        b = _ball(e, digits)
        if b is None:
            return None
        if abs(complex(b._re, b._im)) > b.radius * 1.0000001 and abs(complex(b._re, b._im)) > 0:
            return False
    return True if numeric_ok else None


_INVERSE_RANGE = {"asin": ("sin", (-0.5, 0.5)), "acos": ("cos", (0.0, 1.0)), "atan": ("tan", (-0.5, 0.5))}
_RECIPROCAL = {("cot", "atan"), ("sec", "acos"), ("csc", "asin"), ("coth", "atanh"), ("sech", "acosh"),
               ("csch", "asinh")}
_COMPOSE = {("sin", "asin"), ("cos", "acos"), ("tan", "atan"), ("sinh", "asinh"), ("cosh", "acosh"),
            ("tanh", "atanh"), ("exp", "log")}


def _w_parts(t):
    return t.kind == "call" and t.head.name == "productLog"


def _exp_of(arg):
    """exp(arg) with integer multiples of W_k(z) removed: exp(n W) = (z / W)^n."""
    arg = api.expand(arg)
    terms = list(arg.args) if arg.kind == "add" else [arg]
    out, rest = api.number(1), api.number(0)
    for t in terms:
        coef, w = None, None
        if _w_parts(t):
            coef, w = 1, t
        elif t.kind == "mul":
            ws = [a for a in t.args if _w_parts(a)]
            q = [a for a in t.args if not _w_parts(a)]
            if len(ws) == 1 and len(q) == 1 and _frac(q[0]) is not None and _frac(q[0]).denominator == 1:
                coef, w = int(_frac(q[0])), ws[0]
        if w is not None:
            z = w.args[0] if len(w.args) == 1 else w.args[1]
            out = out * (z / w) ** coef
        else:
            rest = rest + t
    return out * api.exp(rest) if rest != 0 else out


def _reduce_period(name, arg):
    """Remove whole periods (pi for tan/cot, 2 pi for the others; times i for hyperbolic functions) from a sum."""
    period = 1 if name in ("tan", "cot", "tanh", "coth") else 2
    unit = api.pi if name in _CIRC else api.I * api.pi
    ex = api.expand(arg)
    terms = list(ex.args) if ex.kind == "add" else [ex]
    kept, changed = [], False
    for t in terms:
        k = None
        if t.kind in ("mul", "constant") and "pi" in str(t):
            q = _frac(api.simplify(t / unit))
            if q is not None and q.denominator == 1:
                k = int(q)
        if k is None:
            kept.append(t)
            continue
        r = k % period
        if r != k:
            changed = True
        if r:
            kept.append(r * unit)
    if not changed:
        return arg
    return api.add(*kept) if len(kept) > 1 else (kept[0] if kept else api.number(0))


def _unwrap(e):
    """Inverse compositions sin(asin u) = u, cos(asin u) = sqrt(1 - u^2), exp(log u) = u, exp(W(z)) = z/W(z)
    (exact)."""
    def fn(t):
        if t.kind == "pow" and _frac(t.args[0]) is not None and _frac(t.args[0]) > 0 and "productLog" in str(t.args[1]):
            return _exp_of(_walk(t.args[1], fn) * api.log(t.args[0]))
        if t.kind == "call" and len(t.args) == 1:
            inner = _walk(t.args[0], fn)
            if t.head.name in _CIRC or t.head.name in _HYP:
                inner = _reduce_period(t.head.name, inner)
            if t.head.name == "exp" and "productLog" in str(inner):
                return _exp_of(inner)
            if t.head.name in _INVERSE_RANGE and inner.kind == "call" and inner.head.name == _INVERSE_RANGE[t.head.name][0]:
                u = inner.args[0]
                lo, hi = _INVERSE_RANGE[t.head.name][1]
                if not api.free_symbols(u):
                    b = _ball(u, 40)
                    if b is not None and abs(b._im) < 1e-30 and b.radius < 1e-30 and lo < b._re / 3.14159265358979323846 * 2 ** 0 < hi:
                        return u
            if inner.kind == "call" and len(inner.args) == 1:
                pair = (t.head.name, inner.head.name)
                u = inner.args[0]
                if pair in _COMPOSE:
                    return u
                if pair in _RECIPROCAL:
                    return 1 / u
                if pair == ("cos", "atan"):
                    return 1 / api.sqrt(1 + u * u)
                if pair == ("sin", "atan"):
                    return u / api.sqrt(1 + u * u)
                if pair == ("cos", "asin") or pair == ("sin", "acos"):
                    return api.sqrt(1 - u * u)
                if pair == ("cosh", "asinh"):
                    return api.sqrt(1 + u * u)
            return t.head(inner)
        return None
    return _walk(e, fn)


# ---------------------------------------------------------------------------------------------- polynomials in u

def _poly_roots(N, u):
    """Distinct roots of the polynomial N in u: (list of Expr). Rational coefficients: exact roots; otherwise
    degree <= 2 by the quadratic formula."""
    cs = api.coefficients(N, u)
    deg = max(cs)
    if min(cs) < 0:
        raise _unsupported("not a polynomial")
    nonzero_low = min(cs)
    cs = {k - nonzero_low: v for k, v in cs.items()}      # drop the root u = 0
    deg = max(cs)
    if deg == 0:
        return []
    from .algebraic import roots as _roots
    try:
        return [r for r, _m in _roots(N / u ** nonzero_low if nonzero_low else N, u)]
    except UnsupportedDomainError:
        pass
    a = [cs.get(i, api.number(0)) for i in range(deg + 1)]
    if deg == 1:
        return [-a[0] / a[1]]
    if deg == 2:
        d = _simp(a[1] * a[1] - 4 * a[2] * a[0])
        if d == 0:
            return [_simp(-a[1] / (2 * a[2]))]
        s = api.sqrt(d)
        return [_simp((-a[1] + s) / (2 * a[2])), _simp((-a[1] - s) / (2 * a[2]))]
    raise _unsupported("polynomial of degree > 2 in the substituted function with non-rational coefficients")


def _linear_in_x(arg, ctx):
    """(c, d) with arg = c x + d, or None."""
    try:
        cs = api.coefficients(arg, ctx.x)
    except UnsupportedDomainError:
        return None
    if set(cs) - {0, 1} or 1 not in cs:
        return None
    return cs[1], cs.get(0, api.number(0))


def _perfect_power_base(a):
    q = _frac(a)
    if q is None or q <= 0 or q == 1:
        return a, 1
    inv = q < 1
    n = q.denominator if inv else q.numerator
    if (inv and q.numerator != 1) or (not inv and q.denominator != 1):
        return a, 1
    for m in range(n.bit_length(), 1, -1):
        b = round(n ** (1.0 / m))
        for bb in (b - 1, b, b + 1):
            if bb >= 2 and bb ** m == n:
                return api.number(bb), (-m if inv else m)
    return a, 1


def _exp_atoms(f, ctx):
    """The exponential atoms of f that depend on x: exp(arg) and a^arg (x-free base a). None when some other x
    dependence remains outside atoms is checked by the caller."""
    found = {}

    def fn(t):
        if t.kind == "call" and t.head.name == "exp" and ctx.dep(t):
            found[t] = None
            return api.number(0)
        if t.kind == "pow" and ctx.dep(t.args[1]) and not ctx.dep(t.args[0]):
            found[t] = None
            return api.number(0)
        return None
    _walk(f, fn)
    return list(found)


def _exp_decompose(atoms, ctx):
    """Atoms as (B, c, d): atom = B^(c x + d) (B None for exp). Common base with perfect-power reduction."""
    rows = []
    for t in atoms:
        if t.kind == "call":
            B, arg = None, t.args[0]
        else:
            B, arg = t.args[0], t.args[1]
        cd = _linear_in_x(arg, ctx)
        if cd is None:
            return None
        rows.append((B, cd[0], cd[1]))
    bases = [B for B, _, _ in rows if B is not None]
    if bases and any(B is None for B, _, _ in rows):
        return None
    if bases:
        red = [_perfect_power_base(B) for B in bases]
        b0 = red[0][0]
        if any(r[0] != b0 for r in red):
            return None
        rows = [(b0, c * m, d * m) if False else (b0, c * m, d) for (B, c, d), (_, m) in zip(rows, red)]
        # a^(c x + d) = b0^(m (c x + d)): the constant d scales too
        rows = []
        for t, (_, m) in zip(atoms, red):
            B, arg = t.args
            c, d = _linear_in_x(arg, ctx)
            rows.append((b0, c * m, d * m))
        return rows
    return rows


def _exp_substitution(f, ctx, original):
    """Polynomial in u = B^(g x): returns branches or None when not applicable."""
    atoms = _exp_atoms(f, ctx)
    if not atoms:
        return None
    rows = _exp_decompose(atoms, ctx)
    if rows is None:
        return None
    cs = [c for _, c, _ in rows]
    ref = cs[0]
    ratios = []
    for c in cs:
        q = _frac(_simp(c / ref))
        if q is None:
            return None
        ratios.append(q)
    from math import gcd
    num_g = 0
    den_l = 1
    for q in ratios:
        num_g = gcd(num_g, q.numerator)
        den_l = den_l * q.denominator // gcd(den_l, q.denominator)
    G = Fraction(num_g, den_l)
    g = ref * api.rational(G.numerator, G.denominator)
    B = rows[0][0]
    u = ctx.fresh()
    repl = {}
    for t, (_, c, d), q in zip(atoms, rows, ratios):
        n = q / G
        assert n.denominator == 1
        base_d = api.exp(d) if B is None else B ** d
        repl[t] = base_d * u ** int(n)
    h = _walk(f, lambda t: repl.get(t))
    if ctx.dep(h):
        return None
    N = api.numerator(api.together(h))
    try:
        us = _poly_roots(N, u)
    except UnsupportedDomainError:
        raise
    gx = g * ctx.x
    carrier = api.exp(gx) if B is None else B ** gx
    out = []
    if ctx.real and _classify(g, ctx)[0] is False:
        # u = exp(i g' x): x is real exactly when |u| = 1; invert on the complex branch, then keep real x
        import wolfsymb
        keep = []
        for r in us:
            real, sgn = _classify(wolfsymb.abs(r) - 1, ctx)
            if sgn is None:
                raise _unsupported(f"cannot decide |{r}| = 1")
            if sgn == 0:
                keep.append(r)
        ctx.real = False
        try:
            for r in keep:
                out += _iso(carrier, r, (), 0, ctx)
        finally:
            ctx.real = True
        return out
    for r in us:
        out += _iso(carrier, r, (), 0, ctx)
    return out


def _circ_single(f, ctx):
    """Polynomial in one circular/hyperbolic function of a common argument: sin, cos, tan (and reciprocals),
    sinh, cosh, tanh; sin/cos mixtures with a one-sided parity. None when not applicable."""
    from .trig import trig_expand
    f2 = trig_expand(f)
    names = set()
    atoms = {}

    def collect(t):
        if t.kind == "call" and t.head.name in (_CIRC | _HYP) and ctx.dep(t):
            atoms[t] = None
            return api.number(0)
        return None
    _walk(f2, collect)
    if not atoms:
        return None
    args = {t.args[0] for t in atoms}
    if len(args) != 1:
        return None
    theta = next(iter(args))
    if _linear_in_x(theta, ctx) is None:
        return None
    heads = {t.head.name for t in atoms}
    circ = heads & _CIRC
    hyp = heads & _HYP
    if circ and hyp:
        return None
    S = ctx.fresh("wsS")
    Cc = ctx.fresh("wsK")

    if circ:
        sin_, cos_, tan_ = api.sin(theta), api.cos(theta), api.tan(theta)
        rep = {sin_: S, cos_: Cc, tan_: S / Cc, api.cot(theta): Cc / S, api.sec(theta): 1 / Cc, api.csc(theta): 1 / S}
        inv = {"S": sin_, "C": cos_}
    else:
        sh, ch = api.sinh(theta), api.cosh(theta)
        rep = {sh: S, ch: Cc, api.tanh(theta): S / Cc, api.coth(theta): Cc / S, api.sech(theta): 1 / Cc,
               api.csch(theta): 1 / S}
        inv = {"S": sh, "C": ch}
    h = _walk(f2, lambda t: rep.get(t))
    if ctx.dep(h):
        return None
    N = api.numerator(api.together(h))
    sign = 1 if not hyp else -1       # circular: S^2 + C^2 = 1; hyperbolic: C^2 - S^2 = 1

    def reduce_even(poly, kill, keep, kill_sq):
        """Rewrite poly (in kill, keep) replacing kill^2 by kill_sq; returns (A, B) with poly = A(keep) + kill B(keep)."""
        cs = api.coefficients(poly, [kill, keep])
        A = api.number(0)
        B = api.number(0)
        for (i, j), c in cs.items():
            term = c * keep ** j * kill_sq ** (i // 2)
            if i % 2:
                B = B + term
            else:
                A = A + term
        return api.expand(A), api.expand(B)

    uses = set()
    for t in atoms:
        uses.add(t.head.name)
    try:
        # try u = S (eliminate C^2), then u = C (eliminate S^2)
        sq_c = (1 - S * S) if circ else (1 + S * S)
        A, B = reduce_even(N, Cc, S, sq_c)
        which = None
        if _is_zero(B):
            which, poly = "S", A
        else:
            sq_s = (1 - Cc * Cc) if circ else (Cc * Cc - 1)
            A2, B2 = reduce_even(N, S, Cc, sq_s)
            if _is_zero(B2):
                which, poly = "C", A2
        if which is None:
            return None
        u = S if which == "S" else Cc
    except UnsupportedDomainError:
        return None
    if poly == 0:
        return None
    us = _poly_roots(poly, u)
    carrier = inv[which]
    out = []
    for r in us:
        out += _iso(carrier, r, (), 0, ctx)
    return out


def _is_zero(e):
    return api.expand(e) == 0


def _trig_to_exp_route(f, ctx):
    from .trig import trig_to_exp, trig_expand
    f2 = trig_to_exp(trig_expand(f))
    return _exp_substitution(f2, ctx, f)


# ---------------------------------------------------------------------------------------------- Lambert

def _real_branches(z, ctx):
    """[(k, conditions)] of the real branches of W at z (k = 0 and -1), decided or conditional."""
    real, s = _classify(z, ctx)
    if real is False:
        return []
    e_inv = api.exp(-1)
    d = _classify(z + e_inv, ctx)
    out = []
    if d[0] is False:
        return []
    if d[1] is not None and d[1] < 0:
        return []
    c0 = () if (d[1] is not None and d[1] >= 0) else (_ge(z, -e_inv),)
    out.append((0, c0))
    if d[1] == 0:
        return [(0, ())]
    if s is not None and s >= 0:
        return out
    if s is not None and s < 0:
        out.append((-1, c0))
        return out
    out.append((-1, c0 + (_lt(z, 0),)))
    return out


def _w_solutions(z, scale, shift, conds, ctx, sign=1):
    """x = sign * W_k(z) / scale + shift over the branches allowed by the domain."""
    out = []
    if ctx.domain == "complexes":
        if ctx.principal:
            return [(sign * product_log(0, z) / scale + shift, conds, 0)]
        C = ctx.const(1)
        return [(sign * product_log(C, z) / scale + shift, conds, 1)]
    for k, c in _real_branches(z, ctx):
        if ctx.principal and k != 0:
            continue
        v = sign * product_log(k, z) / scale + shift
        ctx.certified_real.append(v)
        out.append((v, conds + c, 0))
    return out


def _lambert(f, ctx):
    x = ctx.x
    # x^x
    pw = {}

    def find(t):
        if t.kind == "pow" and t.args[0] == x and t.args[1] == x:
            pw[t] = None
            return api.number(0)
        return None
    _walk(f, find)
    if pw:
        return _lambert_xx(f, list(pw)[0], ctx)
    atoms = _exp_atoms(f, ctx)
    if len(atoms) != 1:
        return None
    A = atoms[0]
    if A.kind == "call":
        B, arg = None, A.args[0]
    else:
        B, arg = A.args
    cd = _linear_in_x(arg, ctx)
    if cd is None:
        return None
    c, d = cd
    lb = api.number(1) if B is None else api.log(B)
    alpha, beta = c * lb, d * lb
    w = ctx.fresh("wsW")
    h = _walk(f, lambda t: w if t == A else None)
    if ctx.dep(h) is False:
        return None
    try:
        cs = api.coefficients(api.expand(h), [x, w])
    except UnsupportedDomainError:
        return None
    if any(i > 1 or j > 1 for (i, j) in cs):
        return None
    g = lambda i, j: cs.get((i, j), api.number(0))
    p0, p1, q0, q1 = g(0, 0), g(1, 0), g(0, 1), g(1, 1)
    if p1 == 0 and q1 == 0 or (p1 != 0 and q1 != 0):
        return None
    conds = ()
    if q1 == 0:
        # q0 e^(alpha x + beta) = -(p0 + p1 x): e^(alpha x + beta) = gamma x + delta
        gamma, delta = -p1 / q0, -p0 / q0
        z = -(alpha / gamma) * api.exp(beta - alpha * delta / gamma)
        for v in (alpha, gamma, q0):
            conds = _need(_nonzero(v, ctx), api.ne(v, 0), conds)
            if conds is None:
                return []
        return _w_solutions(_simp(z), alpha, -delta / gamma, conds, ctx, sign=-1)
    # (q0 + q1 x) e^(alpha x + beta) = -p0
    rho = -p0 * api.exp(-beta)
    for v in (alpha, q1):
        conds = _need(_nonzero(v, ctx), api.ne(v, 0), conds)
        if conds is None:
            return []
    if p0 == 0:
        return None
    z = alpha * rho / q1 * api.exp(alpha * q0 / q1)
    return _w_solutions(_simp(z), alpha, -q0 / q1, conds, ctx)


def _lambert_xx(f, A, ctx):
    x = ctx.x
    w = ctx.fresh("wsW")
    h = _walk(f, lambda t: w if t == A else None)
    if ctx.dep(h):
        return None
    cs = api.coefficients(api.expand(h), w)
    if set(cs) - {0, 1}:
        return None
    rho = _simp(-cs.get(0, api.number(0)) / cs[1])
    real, s = _classify(rho, ctx)
    out = []
    msgs = []
    if ctx.domain == "complexes":
        if rho == 1:
            sols = [api.number(1)]
        else:
            z = api.log(rho)
            sols = [z / product_log(0, z)]
        ctx.partial("x^x over the complexes: only the principal solution is returned "
                    "(further complex solutions come from the other branches of W and of log)")
        return [(v, (), 0) for v in sols]
    # x > 0: x = exp(W_k(log rho)) = log(rho) / W_k(log rho), k in {0, -1} real branches
    if real is False or s == 0 or (s is not None and s < 0):
        pos = []
    elif s is None:
        pos = None
    elif rho == 1:
        pos = [(api.number(1), ())]
    else:
        z = api.log(rho)
        pos = [(z / product_log(k, z), c) for k, c in _real_branches(z, ctx)
               if not (ctx.principal and k != 0)]
    if pos is None:
        raise _unsupported("x^x = r with r of unknown sign")
    out = [(v, c, 0) for v, c in pos]
    ctx.certified_real += [v for v, _ in pos]
    if ctx.domain in ("reals",):
        # negative integers n = -m: (-m)^(-m) = (-1)^m / m^m
        if real is True and s is not None:
            if s > 0 or True:
                for m in range(1, 80):
                    val = api.number((-1) ** m) / api.number(m) ** m
                    dd = _zero_test(val - rho)
                    if dd is True:
                        out.append((api.number(-m), (), 0))
                    elif dd is None:
                        raise _unsupported("x^x = r over the reals: negative integer solutions undecided")
                    if abs(float(_ball(api.number(m) ** (-m), 20)._re)) < 1e-300:
                        break
                # a magnitude of rho below every m^-m tested is not reached for realistic input
        else:
            raise _unsupported("x^x = r over the reals with undecided r")
    return out


# ---------------------------------------------------------------------------------------------- radicals

def _radical(f, ctx, original):
    """Elimination of radicals; candidates verified exactly (by the caller)."""
    x = ctx.x
    rels = []
    syms = []

    def fn(t):
        if t.kind == "pow" and ctx.dep(t.args[0]) and not ctx.dep(t.args[1]):
            q = _frac(t.args[1])
            if q is not None and q.denominator > 1:
                base = _walk(t.args[0], fn)
                s = ctx.fresh("wsR")
                rels.append(s ** q.denominator - base ** q.numerator if q.numerator > 0
                            else s ** q.denominator * base ** (-q.numerator) - 1)
                syms.append(s)
                return s
        return None
    h = _walk(f, fn)
    if not syms:
        return None
    # remaining x dependence must be polynomial / rational
    polys = [api.numerator(api.together(h))] + [api.numerator(api.together(r)) for r in rels]
    from .algebra import groebner_basis
    gens = list(reversed(syms)) + [x]
    try:
        basis = groebner_basis(polys, gens, order="lex", probabilistic=False)
    except Exception as e:
        raise _unsupported(f"elimination of radicals failed ({e})")
    params = api.free_symbols(f) - {x}             # parameters stay coefficients (sqrt(x + a) = x - 1)
    uni = [p for p in basis if api.free_symbols(p) <= {x} | params and x in api.free_symbols(p)]
    if not uni:
        raise _unsupported("elimination of radicals left no univariate polynomial")
    p = uni[-1]
    if api.free_symbols(p) == params:
        return []
    if params:
        return _radical_parametric(p, x, params, original)
    from .algebraic import roots as _roots
    try:
        cand = [r for r, _m in _roots(p, x)]
    except UnsupportedDomainError:
        raise _unsupported("candidates of the radical equation are not rational-coefficient roots")
    ctx.verify = True
    return [(r, (), 0) for r in cand]


_PARAM_SAMPLES = (Fraction(3, 2), Fraction(2), Fraction(5, 7), Fraction(13, 3), Fraction(-7, 6), Fraction(-1, 2), Fraction(-3))


def _radical_parametric(p, x, params, form):
    """Candidates of a radical equation with parameters: the roots of the eliminant p (radicals in the parameters,
    from the polynomial solver). A candidate that satisfies the original equation at every one of several rational
    parameter samples (positive and negative; certified Arb enclosures) is kept as is, one that fails at every sample
    is dropped, and one that holds at some samples only is kept with the condition that it satisfies the original
    equation (its validity depends on the parameters, as for sqrt(x + a) = x - 1 with a < -1)."""
    from .solve import solve as _solve
    try:
        cand = [s[x] for s in _solve([p], [x]).exact()]
    except UnsupportedDomainError:
        raise _unsupported("candidates of the radical equation with parameters are not expressible in radicals")
    except Exception as e:  # noqa: BLE001
        raise _unsupported(f"candidates of the radical equation with parameters: {e}")
    names = sorted(params, key=str)
    keep = []
    for v in cand:
        if not isinstance(v, Expr):
            raise _unsupported("candidates of the radical equation with parameters are algebraic numbers")
        ok = []
        for i in range(len(_PARAM_SAMPLES)):
            pt = {n: _rationalise(_PARAM_SAMPLES[(i + j) % len(_PARAM_SAMPLES)]) for j, n in enumerate(names)}
            try:
                b = api.evaluate(api.substitute(api.substitute(form, {x: v}), pt), backend="arb", digits=30)
                ok.append(abs(float(b.real)) < 1e-12 and abs(float(b.imag)) < 1e-12 and float(b.radius) < 1e-12)
            except Exception:  # noqa: BLE001
                ok.append(None)
        if all(o is True for o in ok):
            keep.append((v, (), 0))
        elif all(o is False for o in ok):
            continue
        else:
            keep.append((v, (api.eq(api.substitute(form, {x: v}), 0),), 0))
    return keep


def _rationalise(q):
    return api.rational(q.numerator, q.denominator)


# ---------------------------------------------------------------------------------------------- driver

def is_nonpolynomial(equations, unknowns) -> bool:
    """True when some equation contains, in an unknown, a function call, a non-integer power or a power with an
    unknown in the exponent."""
    xs = [api.symbol(u) if isinstance(u, str) else u for u in unknowns]
    for e in equations:
        form = _zero_form(e, xs)
        if _transcendental_in(form, xs):
            return True
    return False


def _transcendental_in(e, xs, memo=None):
    memo = {} if memo is None else memo
    if e in memo:
        return memo[e]
    r = False
    if e.kind in ("add", "mul", "pow", "call") and e.args:
        if e.kind == "call" and any(set(xs) & api.free_symbols(a) for a in e.args):
            r = True
        elif e.kind == "pow":
            b, p = e.args
            if set(xs) & api.free_symbols(p):
                r = True
            elif set(xs) & api.free_symbols(b):
                q = _frac(p)
                r = q is None or q.denominator != 1
        if not r:
            r = any(_transcendental_in(a, xs, memo) for a in e.args)
    memo[e] = r
    return r


def _zero_form(e, xs=()):
    names = {str(s): s for s in xs}
    if isinstance(e, tuple):
        return api._as_expr(e[0]) - api._as_expr(e[1])
    if isinstance(e, str):
        if "==" in e:
            lhs, rhs = e.split("==")
            return api.parse(lhs, symbols=names) - api.parse(rhs, symbols=names)
        return api.parse(e, symbols=names)
    return api._as_expr(e)


def _dedupe(rows):
    out = []
    for r in rows:
        if not any(r[0] == o[0] and r[1] == o[1] for o in out):
            out.append(r)
    return out


def _solve_factors(factors, ctx, form):
    rows = []
    for fct in factors:
        if fct.kind == "pow" and fct.args[1].kind == "number":
            fct = fct.args[0]
        if fct.kind == "number" or not ctx.dep(fct):
            continue
        rows += _solve_factor(fct, ctx, form)
    return rows


def _solve_factor(f, ctx, original):
    """Branches (value, conditions, constants used) of f = 0, f irreducible-ish and x-dependent."""
    if _count(f, ctx.x) == 1:
        return _iso(f, api.number(0), (), 0, ctx)
    heads = _scan_heads(f, ctx)
    if not heads:
        # polynomial factor: exact roots
        from .algebraic import roots as _roots
        try:
            return [(r, (), 0) for r, _m in _roots(f, ctx.x)]
        except UnsupportedDomainError:
            pass
    if heads & {"exp", "pow_x"} or heads & (_CIRC | _HYP):
        res = _lambert(f, ctx) if (heads & {"exp", "pow_x"}) and not heads & (_CIRC | _HYP) else None
        if res is not None:
            return res
    if heads & (_CIRC | _HYP):
        res = _circ_single(f, ctx)
        if res is not None:
            return res
        res = _trig_to_exp_route(f, ctx)
        if res is not None:
            return res
    if heads & {"exp"}:
        res = _exp_substitution(f, ctx, original)
        if res is not None:
            return res
    if "radical" in heads:
        res = _radical(f, ctx, original)
        if res is not None:
            return res
    raise _unsupported(f"no method applies to {f} = 0 (the unknown occurs several times in a form that does not "
                       "reduce to a polynomial in one function, a Lambert W form or a radical equation)")


def _scan_heads(f, ctx):
    heads = set()
    seen = set()

    def go(t):
        if t in seen or not ctx.dep(t):
            return
        seen.add(t)
        if t.kind == "call":
            heads.add(t.head.name)
        elif t.kind == "pow":
            b, p = t.args
            if ctx.dep(p):
                heads.add("pow_x" if b == ctx.x else "exp")
            else:
                q = _frac(p)
                if q is None or q.denominator != 1:
                    heads.add("radical")
        for a in t.args if t.kind in ("add", "mul", "pow", "call") else ():
            go(a)
    go(f)
    for n in list(heads):
        if n not in _ELEMENTARY_HEADS and n not in ("pow_x", "radical", "exp"):
            heads.add("other:" + n)
    if any(h.startswith("other:") for h in heads):
        raise _unsupported("unsupported function in the unknown: " + ", ".join(sorted(h[6:] for h in heads if h.startswith("other:"))))
    return heads


def solve_transcendental(equation, x, *, domain="complexes", principal=False, assumptions=None):
    """Solve one equation in one unknown beyond polynomials.

    ``domain``: "complexes" (default), "reals", "positives" (x > 0) or "integers" (only when the solution set is a
    finite list or an integer progression is decided, otherwise a coded unsupported error). With
    ``principal=True`` no integer constants are generated: periodic constants are taken as 0 and Lambert W keeps
    its principal branch (k = 0); the result is then a *subset* of the solutions and ``complete`` is False when
    that dropped any. The default returns general solution families with integer constants C1, C2, ...

    Returns a :class:`TranscendentalSolutions`. A case outside the methods raises ``UnsupportedDomainError``.

    >>> S = solve_transcendental("sin(x) == 1/2", "x")
    >>> [str(r["x"]) for r in S]
    ['pi / 6 + 2 * pi * C1', '5 * pi / 6 + 2 * pi * C1']
    """
    if domain not in _DOMAINS:
        raise UsageError(f"domain must be one of {_DOMAINS}")
    xs = api.symbol(x) if isinstance(x, str) else x
    from .assumptions import Assumptions, current_assumptions
    facts = Assumptions(current_assumptions(), assumptions)
    form = _zero_form(equation, [xs])
    ctx = _Ctx(xs, domain, principal, facts)
    if not ctx.dep(form):
        raise _unsupported("the equation does not contain the unknown")
    base_domain = "complexes" if domain == "complexes" else "reals"
    ctx.domain = domain if domain != "positives" and domain != "integers" else "reals"
    ctx.real = domain != "complexes"
    ctx.domain = "reals" if ctx.real else "complexes"
    numer = api.numerator(api.together(form))
    has_den = ctx.dep(api.denominator(api.together(form)))
    fac = api.factor(numer)
    factors = list(fac.args) if fac.kind == "mul" else [fac]
    rows = []
    try:
        rows = _solve_factors(factors, ctx, form)
    except UnsupportedDomainError:
        from .trig import trig_expand
        heads = _scan_heads(numer, ctx)
        if not heads & _CIRC:
            raise
        n2 = api.numerator(api.together(trig_expand(numer)))
        if n2 == numer:
            raise
        f2 = api.factor(n2)
        rows = _solve_factors(list(f2.args) if f2.kind == "mul" else [f2], ctx, form)
    rows = _dedupe(rows)
    if ctx.verify or has_den:
        rows = _verify_rows(rows, form, ctx)
    rows = _apply_domain(rows, domain, ctx)
    values = []
    conds = []
    consts = []
    for v, c, k in rows:
        v = _simp(v)
        names = tuple(f"C{i}" for i in range(1, k + 1) if api.symbol(f"C{i}") in api.free_symbols(v))
        values.append({xs: v})
        conds.append(c)
        consts.append(names)
    if principal and ctx.complete and any(consts):
        pass
    msgs = list(ctx.messages)
    complete = ctx.complete
    if principal:
        complete = False
        msgs.append("principal=True: periodic constants set to 0 and Lambert branches limited to k = 0; "
                    "further solutions exist")
    return TranscendentalSolutions(xs, values, conds, consts, complete, msgs, domain, principal)


def _sample_constants(names):
    return [{n: api.number(v) for n in names} for v in (0, 1, -2)]


def _residual_state(form, x, value, extra=None, numeric_ok=False):
    """True / False / None for form(value) = 0, with exact simplification first, then certified balls."""
    m = {x: value}
    if extra:
        m.update(extra)
    try:
        sub = api.substitute(form, m)
    except Exception:
        return False
    try:
        sub = _unwrap(sub)
        s = api.simplify(sub)
    except UnsupportedDomainError:
        return False
    except Exception:
        s = sub
    try:
        if s == 0:
            return True
        from .algebraic import root_reduce
        if root_reduce(s) == 0:
            return True
    except Exception:
        pass
    if s.kind == "constant" and s.name in ("zoo", "Indeterminate"):
        return False
    return _zero_test(s, numeric_ok)


def _verify_rows(rows, form, ctx):
    kept = []
    for v, c, k in rows:
        free = api.free_symbols(v) - set(api.free_symbols(form))
        extra = None
        if free:
            consts = [s for s in free if str(s).startswith("C")]
            states = []
            for sample in (0, 1, -2):
                extra = {s: api.number(sample) for s in consts}
                states.append(_residual_state(form, ctx.x, v, extra))
            if all(s is True for s in states):
                kept.append((v, c, k))
            elif all(s is False for s in states):
                continue
            else:
                raise _unsupported(f"candidate {v} could not be verified in the original equation")
            continue
        st = _residual_state(form, ctx.x, v, None, "productLog" in str(v))
        if st is True:
            kept.append((v, c, k))
        elif st is None:
            raise _unsupported(f"candidate {v} could not be verified exactly in the original equation")
    return kept


def _apply_domain(rows, domain, ctx):
    if domain == "complexes":
        return rows
    out = []
    for v, c, k in rows:
        has_const = any(str(s).startswith("C") for s in api.free_symbols(v) if s != ctx.x)
        params = api.free_symbols(v) - {s for s in api.free_symbols(v) if str(s).startswith("C")}
        if domain == "reals":
            if not has_const and not params and not any(v == w for w in ctx.certified_real):
                real, _ = _classify(v, ctx)
                if real is False:
                    continue
                if real is None:
                    raise _unsupported(f"cannot decide whether the candidate {v} is real")
            out.append((v, c, k))
        elif domain == "positives":
            if not has_const and not params:
                real, s = _classify(v, ctx)
                if any(v == w for w in ctx.certified_real) and s is not None:
                    real = True
                if real is False or (s is not None and s <= 0):
                    continue
                if s is None:
                    raise _unsupported(f"cannot decide the sign of the candidate {v}")
                out.append((v, c, k))
            else:
                out.append((v, c + (_gt(v, 0),), k))
        elif domain == "integers":
            if has_const or params:
                if has_const and not params:
                    cs = _linear_const(v)
                    if cs is not None and all(_frac(q) is not None and _frac(q).denominator == 1 for q in cs):
                        out.append((v, c, k))
                        continue
                raise _unsupported("integer domain: only finite solution lists and integer progressions are decided")
            q = _frac(_simp(v))
            if q is not None:
                if q.denominator == 1:
                    out.append((v, c, k))
                continue
            b = _ball(v, 40)
            if b is None or b.radius > 0.25 or abs(b._im) > b.radius * 1.0000001 + 1e-300:
                if b is not None and abs(b._im) > b.radius * 1.0000001 > 0:
                    continue
                raise _unsupported(f"cannot decide whether {v} is an integer")
            nearest = round(b._re)
            if abs(b._re - nearest) > b.radius * 1.0000001 + 1e-30:
                continue
            raise _unsupported(f"cannot decide whether {v} is an integer")
    return out


def _linear_const(v):
    cs = [s for s in api.free_symbols(v) if str(s).startswith("C")]
    if len(cs) != 1:
        return None
    try:
        d = api.coefficients(v, cs[0])
    except UnsupportedDomainError:
        return None
    if set(d) - {0, 1}:
        return None
    return [_simp(d.get(0, api.number(0))), _simp(d.get(1, api.number(0)))]


# ---------------------------------------------------------------------------------------------- verification

def verify_solution(equation, x, value, constants=None, digits: int = 30):
    """Check a solution by exact substitution. Returns ``("exact", residual)`` when the residual simplifies to 0,
    ``("numeric", ball)`` when only a certified ball containing 0 is available at ``digits`` digits, and
    ``("failed", residual)`` otherwise. ``constants`` maps constant names to integers."""
    xs = api.symbol(x) if isinstance(x, str) else x
    form = _zero_form(equation, [xs])
    value = api._as_expr(value)
    if constants:
        value = api.substitute(value, {api.symbol(k) if isinstance(k, str) else k: api.number(v)
                                       for k, v in constants.items()})
    sub = api.substitute(form, {xs: value})
    sub = _unwrap(sub)
    s = api.simplify(sub)
    for _ in range(2):
        if s == 0:
            break
        s = api.simplify(_unwrap(s))
    if s == 0:
        return "exact", s
    try:
        from .algebraic import root_reduce
        if root_reduce(s) == 0:
            return "exact", s
    except Exception:
        pass
    b = _ball(s, digits)
    if b is not None and abs(complex(b._re, b._im)) <= b.radius * 1.0000001 + 10.0 ** (-digits):
        return "numeric", b
    return "failed", s


# ---------------------------------------------------------------------------------------------- polynomial domains

def solve_polynomial_domain(equations, unknowns, domain):
    """``solve(..., domain=...)`` for a polynomial single equation: the exact roots filtered by the domain."""
    xs = [api.symbol(u) if isinstance(u, str) else u for u in unknowns]
    if len(xs) != 1 or len(equations) != 1:
        raise _unsupported("domain= is supported for one equation in one unknown")
    form = _zero_form(equations[0], xs)
    from .algebraic import roots as _roots
    rs = [r for r, _m in _roots(api.numerator(api.together(form)), xs[0])]
    ctx = _Ctx(xs[0], domain, False, None)
    ctx.real = domain != "complexes"
    rows = _apply_domain([(r, (), 0) for r in rs], domain, ctx)
    return TranscendentalSolutions(xs[0], [{xs[0]: r} for r, _, _ in rows], [() for _ in rows], [() for _ in rows],
                                   True, (), domain, False)


def solve_nonpolynomial(equations, unknowns, *, domain="complexes", principal=False, assumptions=None):
    """Entry point used by ``solve``: one equation in one unknown, transcendental or radical (or polynomial with an
    explicit domain)."""
    equations, unknowns = list(equations), list(unknowns)
    if len(equations) != 1 or len(unknowns) != 1:
        raise _unsupported("systems with transcendental equations are not supported")
    if not is_nonpolynomial(equations, unknowns):
        return solve_polynomial_domain(equations, unknowns, domain)
    return solve_transcendental(equations[0], unknowns[0], domain=domain, principal=principal,
                                assumptions=assumptions)


# ---------------------------------------------------------------------------------------------- script

def _script_product_log(*args):
    vals = [api._as_expr(a) for a in args]
    if len(vals) not in (1, 2):
        raise UsageError("productLog(z) or productLog(k, z)")
    return product_log(*vals)


def _script_rows(form, u, *, domain="complexes", principal=False):
    """Solutions of ``form == 0`` for the script ``solve`` as lists of (unknown, value) pairs; also returns the
    solutions object."""
    S = solve_transcendental(form, u, domain=domain, principal=principal)
    return S


SCRIPT_FUNCTIONS = {"productLog": _script_product_log}
