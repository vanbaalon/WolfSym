"""Calculus for derivations: functions substituted into derivatives, Euler-Lagrange equations,
integration, ordinary differential equations and power-series recurrences.

>>> x = symbol("x"); y = function("y", 1)
>>> dsolve(diff(y(x), x) - y(x), y(x))
C1 * exp(x)

Every result is checked: ``integrate`` differentiates its antiderivative and ``dsolve``
substitutes its solution back into the equation; a result that cannot be confirmed raises
UnsupportedDomainError instead of being returned. When the check needs (x y)^p = x^p y^p it is
made for positive values of the variables (``power_expand``), the usual setting for radii,
scale factors and densities.
"""

from __future__ import annotations

import contextvars as _contextvars
import functools as _functools
from math import factorial

from . import _core
from ._core import Expr, FunctionHead
from .api import (_as_expr, apart, atan, cos, diff, exp, expand, factor, free_symbols, limit, log, number, oo,
                  rational, replace, simplify, sin, sqrt, substitute, symbol, together)
from .errors import UnsupportedDomainError
from .integrate_fast import exact_check, exact_zero, fast_antiderivative, numeric_check
from .trig import exp_to_trig, trig_reduce, trig_simplify, trig_to_exp

__all__ = ["substitute_function", "euler_lagrange", "integrate", "dsolve", "power_recurrence", "Equation",
           "simplify_full", "canonical", "zero_test", "is_zero", "power_expand", "frobenius"]


# ---------------------------------------------------------------- equations and zero tests

class Equation:
    """lhs = rhs (as produced by the script syntax ``a = b``)."""

    __slots__ = ("lhs", "rhs")

    def __init__(self, lhs, rhs):
        self.lhs, self.rhs = lhs, rhs

    def expr(self) -> Expr:
        return _as_expr(self.lhs) - _as_expr(self.rhs)

    def __repr__(self):
        return f"{self.lhs} = {self.rhs}"


def _as_zero_form(eq) -> Expr:
    if isinstance(eq, Equation):
        return eq.expr()
    if isinstance(eq, tuple) and len(eq) == 2:
        return _as_expr(eq[0]) - _as_expr(eq[1])
    return _as_expr(eq)


_TRIG_NAMES = frozenset(("sin", "cos", "tan", "sinh", "cosh", "tanh", "sec", "csc", "cot", "sech", "csch", "coth"))


def _names(e) -> frozenset:
    """The function heads occurring in e (structural; printing a large expression to search it
    costs more than the computation it guards)."""
    return frozenset(_core.function_names(e)) if isinstance(e, Expr) else frozenset()


def _has_I(e) -> bool:
    return isinstance(e, Expr) and _core.has_imaginary(e)


_RECIPROCAL_NAMES = frozenset(("sec", "csc", "cot", "sech", "csch", "coth"))


def _has_reciprocal_trig(e: Expr) -> bool:
    return not _RECIPROCAL_NAMES.isdisjoint(_names(e))


def _has_trig(e: Expr) -> bool:
    return not _TRIG_NAMES.isdisjoint(_names(e))


def _exp_log(e: Expr) -> Expr:
    """exp(c log u + rest) -> u^c exp(rest) (u^c is exp(c log u) by definition)."""
    names = _names(e)
    if "exp" not in names or "log" not in names:
        return e

    def visit(n, new):
        n = rebuild_node(n, new)
        if n.kind == "call" and n.name == "exp":
            arg = expand(n.args[0])
            out, rest = number(1), number(0)
            for t in (arg.args if arg.kind == "add" else [arg]):
                fs = t.args if t.kind == "mul" else [t]
                logs = [f for f in fs if f.kind == "call" and f.name == "log"]
                if len(logs) == 1:
                    c = number(1)
                    for f in fs:
                        if f is not logs[0] and f != logs[0]:
                            c = c * f
                    if "log(" not in str(c):
                        out = out * logs[0].args[0] ** c
                        continue
                rest = rest + t
            if out != 1:
                return out * exp(rest)
        return n
    return _walk(e, visit, {})


def symbol_radicals(exprs) -> dict:
    """{symbol: q} for the symbols that occur with rational non-integer exponents (c^(1/3), c^(5/2)),
    q the lcm of the exponents' denominators."""
    from math import lcm
    out, seen = {}, set()
    stack = [_as_expr(x) for x in exprs]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "pow" and x.args[0].kind == "symbol" and x.args[1].is_number() and "/" in str(x.args[1]) \
                and "I" not in str(x.args[1]):
            q = int(str(x.args[1]).split("/")[1])
            out[x.args[0]] = lcm(out.get(x.args[0], 1), q)
        stack.extend(x.args)
    return out


def lift_radicals(exprs):
    """Rewrites expressions with radicals of symbols as rational ones: c -> u^q, c^(p/q) -> u^p for a
    fresh u standing for c^(1/q) (an isomorphism of the rings involved, valid on the principal
    branch). Returns (lifted expressions, lower) where lower(e) maps a result back."""
    rad = symbol_radicals(exprs)
    if not rad:
        return [_as_expr(x) for x in exprs], lambda e: e
    fresh = {c: symbol(f"wsRoot{c.name}{q}") for c, q in rad.items()}

    def visit(n, new):
        if n.kind == "symbol" and n in rad:
            return fresh[n] ** rad[n]
        if n.kind == "pow" and n.args[0] in rad and n.args[1].is_number() and "I" not in str(n.args[1]):
            k = n.args[1] * rad[n.args[0]]
            if "/" not in str(k):
                return fresh[n.args[0]] ** k
        return rebuild_node(n, new)
    memo = {}
    lifted = [_walk(_as_expr(x), visit, memo) for x in exprs]
    back = {fresh[c]: c ** (number(1) / q) for c, q in rad.items()}
    return lifted, lambda e: substitute(_as_expr(e), back)


def canonical(e) -> Expr:
    """A cheap deterministic normal form for display and caching: exp(c log u) -> u^c, the
    rational canonical form (together; radicals of symbols c^(p/q) are handled through c = u^q)
    and, when sin or cos occur, the trigonometric simplifier. No search."""
    e = _exp_log(_as_expr(e))
    if symbol_radicals([e]):
        (lifted,), lower = lift_radicals([e])
        e = lower(together(lifted))
    else:
        e = together(e)
    if e != 0 and _has_trig(e):
        t = together(trig_simplify(e))
        if t == 0 or len(str(t)) <= len(str(e)):
            e = t
    return e


_SF_CACHE = _contextvars.ContextVar("wolfsymb_simplify_full_cache", default=None)
_SF_FAST = _contextvars.ContextVar("wolfsymb_simplify_full_fast", default=False)


def _sf_scoped(fn=None, *, fast: bool = False):
    """Memoise simplify_full for the duration of one top-level integrate or dsolve call (the same
    sub-expressions are simplified again by the verification, the solvers and the solution check); the memo
    is dropped when the call returns, so separate calls stay independent. fast=True (dsolve) runs the
    bounded search of _simplify_full(fast=True) for every simplification inside the call."""
    def deco(fn):
        @_functools.wraps(fn)
        def run(*args, **kw):
            if _SF_CACHE.get() is not None:
                return fn(*args, **kw)
            token, ft = _SF_CACHE.set({}), _SF_FAST.set(fast)
            try:
                return fn(*args, **kw)
            finally:
                _SF_CACHE.reset(token)
                _SF_FAST.reset(ft)
        return run
    return deco(fn) if fn is not None else deco


def simplify_full(e, final: bool = False) -> Expr:
    """canonical, then the best-first simplify search (for the shortest form); large inputs get
    the shorter of their cancelled and factored forms instead of the search. Inside dsolve only the
    final=True calls (the solutions) search; the intermediate results (final=False) are put in the
    canonical form and, for rational functions, the shortest of their together, factored and apart forms."""
    memo = _SF_CACHE.get()
    if memo is None:
        return _simplify_full(e)
    from .assumptions import current_assumptions
    e = _as_expr(e)
    mode = _SF_FAST.get()
    if mode and not final:
        mode = 2
    key = (e, current_assumptions().fingerprint, mode)
    r = memo.get(key)
    if r is None:
        r = _simplify_full(e, mode)
        memo[key] = r
        memo[(r, key[1], mode)] = r                 # simplifying the result again is the identity
    return r


def _simplify_full(e, fast=False) -> Expr:
    e = canonical(e)
    if e == 0:
        return e
    if _core.leaf_count(e) > 12000:
        return e          # huge: printing it to measure would already be costly
    size = len(str(e))
    if size > 1500 or (size > 400 and _plain_rational(e)):
        # the search's cost grows quickly with the size, and on a large input it mostly rediscovers
        # the cancelled or the factored form: take the shorter of the two (huge inputs: as they are)
        if size > 20000:
            return e
        try:
            f = factor(e)
        except Exception:      # noqa: BLE001 - factoring is an optional improvement
            return e
        return f if len(str(f)) < size else e
    if fast:
        if _plain_rational(e):
            return _shortest_rational(e)
        if fast == 2:
            return e
        s = simplify(e, max_states=40, patience=10)
    else:
        s = simplify(e)
    return s if len(str(s)) <= size else e


def _shortest_rational(e: Expr) -> Expr:
    """The shortest of the together, factored and apart forms of a rational function (the search of simplify
    mostly rediscovers one of them; tens of milliseconds for a short input)."""
    from .api import factor_terms
    best, size = e, _core.leaf_count(e)
    cands = []
    try:
        cands.append(factor(e))
        for v in sorted(free_symbols(e), key=str):
            cands.append(apart(e, v))
            cands.append(factor(apart(e, v)))
            cands.append(factor_terms(apart(e, v)))
    except Exception:      # noqa: BLE001 - the candidates are optional improvements
        pass
    width = len(str(e))
    for c in cands:
        n, w = _core.leaf_count(c), len(str(c))
        if n < size or (n == size and w < width):
            best, size, width = c, n, w
    return best


def _plain_rational(e: Expr) -> bool:
    """Only numbers, symbols, sums, products, integer powers and rational powers of symbols
    (generators for the rational-function kernel)."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "pow":
            ex = x.args[1]
            if not ex.is_number() or "I" in str(ex):
                return False
            if "/" in str(ex) and x.args[0].kind != "symbol":
                return False
            stack.append(x.args[0])
        elif x.kind in ("add", "mul"):
            stack.extend(x.args)
        elif x.kind not in ("number", "symbol"):
            return False
    return True


def _radical_generators(e: Expr):
    """{base: q} for the powers base^(p/q) with a non-numeric base and non-integer exponent."""
    out = {}

    def visit(n, new):
        if n.kind == "pow" and not n.args[0].is_number() and n.args[1].is_number():
            ex = str(n.args[1])
            if "/" in ex:
                q = int(ex.split("/")[1])
                b = n.args[0]
                from math import lcm
                out[b] = lcm(out.get(b, 1), q)
        return n
    _walk(e, visit, {})
    return out


def _radical_zero(e: Expr):
    """Zero test with radicals: every base B^(p/q) is written s^k with s^q = B (one generator per
    base) and every function call containing a radical becomes a fresh symbol; the numerator, a
    polynomial in these, is reduced modulo the relations. True proves e = 0 (the relations hold
    for any consistent choice of roots); False only means the reduction is nonzero; None when
    there are no radicals or the expression has another shape."""
    gens = _radical_generators(e)
    if not gens:
        return None
    calls = {}

    def atomize(n, new):
        n = rebuild_node(n, new)
        if n.kind == "call" and _radical_generators(n):
            if n not in calls:
                calls[n] = symbol(f"wsCall{len(calls)}")
            return calls[n]
        return n
    e = _walk(e, atomize, {})
    gens = _radical_generators(e)
    if not gens:
        return together(e) == 0 or None
    syms = {b: symbol(f"wsRad{k}") for k, b in enumerate(gens)}
    # a radical inside a base (nested radicals) is not reduced: leave such expressions undecided
    if any(_radical_generators(b) for b in gens):
        return None

    def visit(n, new):
        n = rebuild_node(n, new)
        if n.kind == "pow" and n.args[0] in syms:
            b, ex = n.args
            q = gens[b]
            k = ex * q
            if k.is_number() and "/" not in str(k):
                return syms[b] ** int(str(k))
        return n
    try:
        t = together(_walk(e, visit, {}))
        from .api import coefficients, numerator
        num = numerator(t)
        cs = coefficients(expand(num), list(syms.values()))
    except Exception:
        return None
    bases = list(syms)
    total = number(0)
    for exps, c in cs.items():
        term = c
        for b, k in zip(bases, exps):
            q = gens[b]
            term = term * b ** (k // q) * syms[b] ** (k % q)
        total = total + term
    total = expand(total)
    if any(str(v) in str(total) for v in syms.values()):
        # independent radicals: a polynomial in s with coefficients free of s; zero iff all vanish
        try:
            cs2 = coefficients(total, list(syms.values()))
        except Exception:
            return None
        return all(together(c) == 0 for c in cs2.values())
    return together(total) == 0


def _algebraic(e: Expr) -> bool:
    """No built-in function calls (only arithmetic, rational powers and unknown functions)."""
    ok = [True]

    def visit(n, new):
        if n.kind == "call" and n.head.is_builtin:
            ok[0] = False
        elif n.kind == "pow" and not n.args[1].is_number():
            ok[0] = False
        elif n.kind == "constant":
            ok[0] = False
        return n
    _walk(e, visit, {})
    return ok[0]


def zero_test(e, positive: bool = False, search: bool = True):
    """(decided, trust): decided is True or False when e = 0 is settled, None otherwise; trust
    is "canonical" (a decision procedure: rational canonical form, radicals reduced modulo their
    relations, trigonometric functions through exponentials) or "heuristic" (the simplify
    search found zero). With ``positive`` the variables may be taken positive (power_expand). search=False
    stops before the simplify search (cheap decision procedures only; None when they do not decide)."""
    e = together(_exp_log(_as_expr(e)))
    if e == 0:
        return True, "canonical"
    r = _radical_zero(e)
    if r is True:
        return True, "canonical"
    if _has_trig(e):
        from .trig import trig_identity
        if trig_identity(e) is True:
            return True, "canonical"
    elif r is None and not _radical_generators(e) and _algebraic(e):
        # rational functions of symbols and unknown functions (no radicals): the rational
        # canonical form is nonzero, so the expression is. With radicals a nonzero reduction
        # proves nothing (bases may be dependent: sqrt(4 x) = 2 sqrt(x), nested radicals).
        return False, "canonical"
    if search and simplify(e) == 0:
        return True, "heuristic"
    if positive:
        pe = together(power_expand(e))
        if pe == 0 or _radical_zero(pe) is True or (search and simplify(pe) == 0):
            return True, "heuristic"
    return None, "heuristic"


def is_zero(e, positive: bool = False, search: bool = True) -> bool:
    """True when e is shown to be zero by zero_test."""
    return zero_test(e, positive, search)[0] is True


def power_expand(e) -> Expr:
    """(x y)^p -> x^p y^p and (x^a)^p -> x^(a p) for every power, and log(x y) -> log x + log y,
    log(x^a) -> a log x: identities valid when the quantities are positive (Mathematica's
    PowerExpand)."""
    def visit(n, new):
        n = rebuild_node(n, new)
        if n.kind == "pow" and not n.args[0].is_number():
            base, p = n.args
            if base.kind == "mul":
                out = number(1)
                for f in base.args:
                    out = out * _pe_pow(f, p)
                return out
            if base.kind == "pow":
                return _pe_pow(base.args[0], base.args[1] * p)
        if n.kind == "call" and n.name == "log":
            a = n.args[0]
            if a.kind == "mul":
                return sum((log(f) for f in a.args), number(0))
            if a.kind == "pow":
                return a.args[1] * log(a.args[0])
        return n
    prev, e = None, _as_expr(e)
    while prev is None or e != prev:
        prev, e = e, _walk(e, visit, {})
    return e


def _pe_pow(base, p):
    if base.kind == "pow" and not base.args[0].is_number():
        return _pe_pow(base.args[0], base.args[1] * p)
    if base.kind == "mul":
        out = number(1)
        for f in base.args:
            out = out * _pe_pow(f, p)
        return out
    return base ** p


# ---------------------------------------------------------------- functions in derivatives

def _walk(e: Expr, f, memo):
    """Bottom-up rebuild: f(node, new_args) returns the replacement."""
    key = e
    if key in memo:
        return memo[key]
    args = e.args
    new = [_walk(a, f, memo) for a in args]
    out = f(e, new)
    memo[key] = out
    return out


def _is_func_node(e: Expr, name: str) -> bool:
    return e.kind == "call" and not e.head.is_builtin and e.name == name


def _orders(e: Expr):
    o = e.head.orders
    return list(o) if o else [0] * e.head.arity


def substitute_function(expr, func, replacement):
    """expr with the function ``func`` (a head, or an applied call like y(x)) replaced by
    ``replacement``: a Python callable taking the arguments, or an expression in the variables
    of the applied call. Derivatives diff[...](y(...)) are replaced by the derivatives of the
    replacement."""
    expr = _as_expr(expr)
    if isinstance(func, Expr):
        params = list(func.args)
        name = func.name
        if callable(replacement):
            body_fn = replacement
        else:
            body = _as_expr(replacement)
            body_fn = lambda *a: substitute(body, dict(zip(params, a)))
    else:
        name = func.name
        body_fn = replacement
    dummies = None

    def visit(e, new):
        nonlocal dummies
        if _is_func_node(e, name):
            n = e.head.arity
            if dummies is None or len(dummies) != n:
                dummies = [symbol(f"wsArg{i}") for i in range(n)]
            body = _as_expr(body_fn(*dummies))
            for i, k in enumerate(_orders(e)):
                if k:
                    body = diff(body, dummies[i], k)
            return substitute(body, dict(zip(dummies, new)))
        return rebuild_node(e, new)
    return _walk(expr, visit, {})


def rebuild_node(e: Expr, new):
    if not new:
        return e
    if all(a is b or a == b for a, b in zip(e.args, new)):
        return e
    from .api import rebuild
    return rebuild(e, new)


def _func_nodes(expr: Expr, name: str):
    """All distinct nodes y(...) and derivatives of y in expr."""
    out = {}

    def visit(e, new):
        if _is_func_node(e, name):
            out[e] = _orders(e)
        return e
    _walk(expr, visit, {})
    return out


def euler_lagrange(L, funcs, variables=None):
    """Euler-Lagrange expressions E_u = sum over derivatives u_alpha of (-D)^alpha dL/du_alpha
    for each applied function u in ``funcs`` (e.g. A(r) or phi(t, x)); the field equations are
    E_u = 0. ``variables`` defaults to the arguments of the first function."""
    L = _as_expr(L)
    funcs = [funcs] if isinstance(funcs, Expr) else list(funcs)
    if variables is None:
        variables = list(funcs[0].args)
    out = []
    for u in funcs:
        nodes = _func_nodes(L, u.name)
        nodes.setdefault(u, [0] * len(u.args))
        jets = {node: symbol(f"wsJet{k}") for k, node in enumerate(nodes)}
        Lj = L
        for node in sorted(nodes, key=lambda n: -sum(nodes[n])):
            Lj = replace(Lj, node, jets[node])
        back = {s: n for n, s in jets.items()}
        total = number(0)
        for node, orders in nodes.items():
            term = substitute(diff(Lj, jets[node]), back)
            for var, k in zip(node.args, orders):
                if k:
                    term = diff(term, var, k)
            total = total + (-1) ** sum(orders) * term
        out.append(expand(total))
    return out[0] if len(out) == 1 else out


# ---------------------------------------------------------------- integration

def _depends(e: Expr, x: Expr) -> bool:
    return x in free_symbols(e)


def _split_constant(e: Expr, x: Expr):
    if e.kind == "mul":
        c, rest = number(1), number(1)
        for f in e.args:
            if _depends(f, x):
                rest = rest * f
            else:
                c = c * f
        return c, rest
    if _depends(e, x):
        return number(1), e
    return e, number(1)


def _is_polynomial(e: Expr, x: Expr) -> bool:
    try:
        from .api import coefficients
        cs = coefficients(expand(e), x)
    except Exception:
        return False
    return all(k >= 0 and not _depends(v, x) for k, v in cs.items())


def _is_rational(e: Expr, x: Expr) -> bool:
    from .api import denominator, numerator
    t = together(e)
    return _is_polynomial(numerator(t), x) and _is_polynomial(denominator(t), x)


def _linear(e: Expr, x: Expr):
    """(a, b) with e = a x + b, a free of x, or None."""
    d = together(diff(e, x))
    if _depends(d, x):
        return None
    return d, together(e - d * x)


def _int_power(e: Expr, x: Expr):
    if e == x:
        return x ** 2 / 2
    if e.kind == "pow" and e.args[0] == x and not _depends(e.args[1], x):
        n = e.args[1]
        if n == -1:
            return log(x)
        return x ** (n + 1) / (n + 1)
    return None


def _int_polynomial(e: Expr, x: Expr):
    from .api import coefficients
    total = number(0)
    for k, c in coefficients(expand(e), x).items():
        total = total + c * x ** (k + 1) / (k + 1)
    return total


import contextvars as _cv_rational

# integrate(..., rational_forms=...): how logarithmic parts of rational integrals are written
RATIONAL_FORMS = _cv_rational.ContextVar("wolfsymb_rational_forms", default="auto")
_RATIONAL_FORM_NAMES = ("auto", "radicals", "rootsum")
# antiderivatives proved by _int_rational_lrt (exact derivative checks), with their integrands: integrate does
# not repeat the (slower, sometimes undecided) zero test on them
_CERTIFIED: dict = {}


def _certify(F: Expr, e: Expr) -> None:
    if len(_CERTIFIED) > 256:
        _CERTIFIED.clear()
    _CERTIFIED[F] = e


def _rational_certified(F: Expr, f: Expr, x: Expr) -> bool:
    """F is a certified antiderivative of f: F (or F/c for a constant c) was produced and proved by
    _int_rational_lrt for an integrand equal to f (or f/c)."""
    g = _CERTIFIED.get(F)
    if g is not None:
        return together(g - f) == 0
    if F.kind == "mul":
        for k, c in enumerate(F.args):
            if c.is_number():
                rest = F.args[:k] + F.args[k + 1:]
                Fr = rest[0] if len(rest) == 1 else _mul_all(rest)
                g = _CERTIFIED.get(Fr)
                if g is not None:
                    return together(c * g - f) == 0
    return False


def _mul_all(fs):
    out = number(1)
    for v in fs:
        out = out * v
    return out


def _numeric_derivative_check(E: Expr, g: Expr, x: Expr) -> bool:
    """E' = g at three rational points (Arb, 30 digits): for closed forms that are exact by construction."""
    from .api import evaluate, rational
    dE = diff(E, x)
    for at in (rational(3, 7), rational(-11, 5), rational(29, 13)):
        try:
            a = complex(evaluate(substitute(dE, {x: at}), backend="arb", digits=30))
            b = complex(evaluate(substitute(g, {x: at}), backend="arb", digits=30))
        except Exception:  # noqa: BLE001 - a pole at the sample, or no value
            return False
        if abs(a - b) > 1e-22 * max(1.0, abs(b)):
            return False
    return True


def _int_rational_lrt(e: Expr, x: Expr):
    """Integration plan P4: rational functions with rational coefficients by Hermite reduction and
    Lazard-Rioboo-Trager in C++ (cpp/integrate/rational.cpp). Each logarithmic part is written with real
    logarithms and Rioboo's arctangents of polynomials (continuous on the real line) when its roots have a
    verified explicit form allowed by the policy (RATIONAL_FORMS, integrate(..., rational_forms=...)), else as
    rootSum. Explicit forms: radicals for residue or pole polynomials of degree <= 4 (Ferrari), real radical
    towers from blocks of conjugates for degrees 2^a 3^b up to 16 (C++, proved there by differentiation in the
    tower), and cos(q pi), sin(q pi) forms for poles on circles (binomials, cyclotomic polynomials: as
    Mathematica writes 1/(x^8 + 1)). The polynomial, rational and rootSum parts are checked by differentiation
    (canonical zero test of a rational function). None for other coefficients (parameters, radicals)."""
    syms = free_symbols(e)
    if syms - {x}:
        return None
    names = {str(s) for s in syms}
    t = next(symbol(n, x.context) for n in ("t", "s", "u", "v", "w") + tuple(f"t{k}" for k in range(1, 99))
             if n not in names)
    mode = RATIONAL_FORMS.get()
    try:
        parts = _core.integrate_rational_terms(e, x, t, mode, 600)
        if parts is None:
            return None
        poly, rat, logs = parts
        exact = poly + rat           # every logarithmic part as rootSum: the antiderivative to check
        total = poly + rat
        cap = 20000 if mode == "radicals" else 600
        for rs, E, _cubic in logs:
            if E is None:
                rs = _rootsum_over_poles(rs, x, t)
            exact = exact + rs
            if mode != "rootsum":
                # roots on circles: cos(q pi), sin(q pi) forms, preferred when they exist (Mathematica's shape)
                C = _circle_candidate(rs, x)
                if C is not None and (E is None or _core.leaf_count(C) < _core.leaf_count(E)) \
                        and _core.leaf_count(C) <= max(cap, 3 * _core.leaf_count(rs)) \
                        and _numeric_derivative_check(C, diff(rs, x), x):
                    E = C
            total = total + (rs if E is None else E)
        if not is_zero(together(diff(exact, x) - e)):
            return None
        _certify(total, e)
        return total
    except Exception:      # noqa: BLE001 - the partial-fraction rules below remain
        return None


def _circle_candidate(rs: Expr, x: Expr):
    """The cos/sin real form of a rootSum part whose poles lie on a circle (rootsum.circle_form), or None."""
    from .rootsum import _pole_form, circle_form
    if rs.kind != "call" or rs.name != "rootSum":
        return None
    try:
        E = circle_form(rs, x)
        if E is None:
            E = circle_form(_pole_form(rs, x), x)
        return E
    except Exception:  # noqa: BLE001
        return None


def _rootsum_over_poles(F: Expr, x: Expr, t: Expr) -> Expr:
    """F with each rootSum(R, c(t) log S(t, x), t) whose S has degree >= 2 in x and whose R has non-real roots
    written over the poles, rootSum(d, a(z)/d'(z) log(x - z), z) with a/d its derivative: conjugate poles pair
    up, so the values are real and continuous between real poles (the form over R jumps where some S(r, x)
    crosses the negative real axis)."""
    from .api import coefficients
    from .rootsum import root_sum
    out = number(0)
    for term in (F.args if F.kind == "add" else [F]):
        rs = [fac for fac in (term.args if term.kind == "mul" else [term]) if fac.kind == "call" and fac.name == "rootSum"]
        if len(rs) != 1:
            out = out + term
            continue
        p, form, tt = rs[0].args
        logs = [n for n in _core_nodes(form) if n.kind == "call" and n.name == "log"]
        try:
            deg_s = max(max(coefficients(expand(n.args[0]), x)) for n in logs) if logs else 0
        except Exception:  # noqa: BLE001
            deg_s = 0
        nreal = _sturm_real_roots(p, tt)
        if deg_s < 2 or nreal is None or nreal == degree_of(p, tt):
            out = out + term
            continue
        try:
            g = together(diff(term, x))
            from .api import fraction
            a, d = fraction(g)
            if _depends(a, t) or _depends(d, t) or "rootSum" in _names(g):
                out = out + term
                continue
            z = t
            pole = root_sum(substitute(d, {x: z}), substitute(a, {x: z}) / substitute(diff(d, x), {x: z}) * log(x - z), z)
            out = out + pole
        except Exception:  # noqa: BLE001
            out = out + term
    return out


def _core_nodes(e: Expr):
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        yield n
        stack.extend(n.args)


def degree_of(p: Expr, t: Expr) -> int:
    from .api import coefficients
    return max(coefficients(expand(p), t))


def _int_rational(e: Expr, x: Expr):
    F = _int_rational_lrt(e, x)
    if F is not None:
        return F
    from .api import coefficients, denominator, numerator
    total = number(0)
    parts = apart(together(e), x)
    for term in (parts.args if parts.kind == "add" else [parts]):
        c, rest = _split_constant(term, x)
        if rest == 1:
            total = total + c * x
            continue
        if _is_polynomial(rest, x):
            total = total + c * _int_polynomial(rest, x)
            continue
        # the partial fraction's own structure: N * B^(-k) (denominator() would expand B^k)
        num, base, k = number(1), None, 1
        for f in (rest.args if rest.kind == "mul" else [rest]):
            if f.kind == "pow" and f.args[1].is_number() and _depends(f.args[0], x) and \
                    f.args[1].to_python() < 0 and base is None and f.args[1].to_python() == int(f.args[1].to_python()):
                base, k = f.args[0], -int(f.args[1].to_python())
            else:
                num = num * f
        if base is None:
            num, base, k = numerator(rest), denominator(rest), 1
        bc = coefficients(expand(base), x)
        deg = max(bc)
        nc = coefficients(expand(num), x) if _depends(num, x) else {0: num}
        if deg == 1:
            a1 = bc[1]
            if max(nc) != 0:
                return None
            if k == 1:
                total = total + c * nc[0] / a1 * log(base)
            else:
                total = total + c * nc[0] / a1 * base ** (1 - k) / (1 - k)
            continue
        if k >= 2 and deg >= 2:
            # Hermite reduction: S B + T B' = N, int N/B^k = -T/((k-1) B^(k-1)) + int (S + T'/(k-1))/B^(k-1)
            red = _hermite_step(expand(num), expand(base), k, x)
            if red is None:
                return None
            rational_part, rest_num = red
            F = _int_rational(together(rest_num / base ** (k - 1)), x)
            if F is None:
                return None
            total = total + c * (rational_part + F)
            continue
        if deg == 2 and k == 1 and max(nc) <= 1:
            a2, a1, a0 = bc.get(2, 0), bc.get(1, 0), bc.get(0, 0)
            B, C = nc.get(1, 0), nc.get(0, 0)
            disc = 4 * a2 * a0 - a1 ** 2
            # (B x + C)/(a2 x^2 + a1 x + a0) = B/(2 a2) * base'/base + (C - B a1/(2 a2))/base
            part = B / (2 * a2) * log(base)
            rest_c = C - B * a1 / (2 * a2)
            if disc.is_number() and disc.to_python() < 0:
                # real irrational roots: logarithms, not atan of an imaginary argument
                r = sqrt(-disc)
                part = part + rest_c / r * log((2 * a2 * x + a1 - r) / (2 * a2 * x + a1 + r))
            else:
                q = sqrt(disc)
                part = part + rest_c * 2 / q * atan((2 * a2 * x + a1) / q)
            total = total + c * part
            continue
        return None
    return total


def _hermite_step(N: Expr, B: Expr, k: int, x: Expr):
    """One Hermite reduction step for N/B^k (B square-free): (rational part, numerator over B^(k-1))."""
    from .algebra import solve_linear
    from .api import coefficients, degree
    d = degree(B, x)
    Ss = [symbol(f"wsS{i}") for i in range(max(d - 1, 1))]
    Ts = [symbol(f"wsT{i}") for i in range(d)]
    S = sum((v * x ** i for i, v in enumerate(Ss)), number(0))
    T = sum((v * x ** i for i, v in enumerate(Ts)), number(0))
    eqs = [v for v in coefficients(expand(S * B + T * diff(B, x) - N), x).values() if v != 0]
    try:
        sol = solve_linear(eqs, Ss + Ts)
    except UnsupportedDomainError:
        return None
    S, T = substitute(S, sol), substitute(T, sol)
    S, T = substitute(S, {v: 0 for v in Ss + Ts}), substitute(T, {v: 0 for v in Ss + Ts})
    return -T / ((k - 1) * B ** (k - 1)), expand(S + diff(T, x) / (k - 1))


def _exp_poly_terms(e: Expr, x: Expr):
    """e as a list of (P(x), alpha, beta) with e = sum P exp(alpha x + beta), or None."""
    out = []
    for term in (e.args if e.kind == "add" else [e]):
        P, alpha, beta = number(1), number(0), number(0)
        for f in (term.args if term.kind == "mul" else [term]):
            if f.kind == "call" and f.name == "exp":
                lin = _linear(f.args[0], x)
                if lin is None:
                    return None
                alpha, beta = alpha + lin[0], beta + lin[1]
            elif f.kind == "pow" and f.args[0].kind == "call" and f.args[0].name == "exp" and f.args[1].is_number():
                lin = _linear(f.args[0].args[0], x)
                if lin is None:
                    return None
                alpha, beta = alpha + f.args[1] * lin[0], beta + f.args[1] * lin[1]
            elif _depends(f, x) and not _is_polynomial(f, x):
                return None
            else:
                P = P * f
        out.append((P, alpha, beta))
    return out


def _int_exp_poly(e: Expr, x: Expr):
    terms = _exp_poly_terms(expand(e), x)
    if terms is None:
        return None
    total = number(0)
    for P, alpha, beta in terms:
        if alpha == 0:
            total = total + exp(beta) * _int_polynomial(P, x)
            continue
        s, dP, k = number(0), P, 0
        while dP != 0:
            s = s + (-1) ** k * dP / alpha ** (k + 1)
            dP = diff(dP, x)
            k += 1
        total = total + exp(alpha * x + beta) * s
    return total


def _rational_in(e: Expr, x: Expr) -> bool:
    """e is a rational function of x itself: x enters only through sums, products and integer powers
    (no exp(x), log(x), sin(x) as atoms)."""
    stack = [e]
    while stack:
        n = stack.pop()
        if not _depends(n, x):
            continue
        if n.kind == "symbol":
            continue
        if n.kind in ("add", "mul"):
            stack.extend(n.args)
        elif n.kind == "pow" and n.args[1].is_number() and _int_value(n.args[1]) == n.args[1]:
            stack.append(n.args[0])
        else:
            return False
    return True


def _int_special(e: Expr, x: Expr):
    """Antiderivatives with erf and Ei: P(x) exp(A x^2 + B x + C) (completing the square, then the
    reduction 2A I_n = x^(n-1) e^q - (n-1) I_(n-2) - B I_(n-1)), and R(x) exp(alpha x + beta) for
    rational R with linear denominators (partial fractions; 1/(x - b) gives Ei, higher poles reduce
    by parts). None when the form does not apply."""
    from .api import coefficients, degree, erf, expIntegralEi, rational
    terms = []
    for term in (e.args if e.kind == "add" else [e]):
        R, arg = number(1), number(0)
        for f in (term.args if term.kind == "mul" else [term]):
            if f.kind == "call" and f.name == "exp":
                arg = arg + f.args[0]
            elif f.kind == "pow" and f.args[0].kind == "call" and f.args[0].name == "exp" and f.args[1].is_number():
                arg = arg + f.args[1] * f.args[0].args[0]
            elif _depends(f, x) and not _rational_in(f, x):
                return None
            else:
                R = R * f
        arg = expand(arg)
        if not _depends(arg, x) or not _is_polynomial(arg, x) or degree(arg, x) > 2:
            return None
        terms.append((R, arg))
    total = number(0)
    for R, arg in terms:
        cs = coefficients(arg, x)
        A, B, C = cs.get(2, number(0)), cs.get(1, number(0)), cs.get(0, number(0))
        if A != 0:
            if not _is_polynomial(R, x):
                return None
            a = -A
            base = exp(C + B ** 2 / (4 * a)) * sqrt(pi_()) / (2 * sqrt(a)) * erf(sqrt(a) * (x - B / (2 * a)))
            q = exp(arg)
            memo = {0: base}

            def I(n):
                if n < 0:
                    return number(0)
                if n not in memo:
                    memo[n] = (x ** (n - 1) * q - (n - 1) * I(n - 2) - B * I(n - 1)) / (2 * A)
                return memo[n]

            for k, ck in coefficients(expand(R), x).items():
                total = total + ck * I(int(k))
            continue
        if _is_polynomial(R, x):
            F = _int_exp_poly(R * exp(arg), x)
            if F is None:
                return None
            total = total + F
            continue
        alpha, beta = B, C
        for t in (lambda d: d.args if d.kind == "add" else [d])(apart(together(R), x)):
            if not _depends(t, x):
                total = total + t * exp(arg) / alpha
                continue
            if _is_polynomial(t, x):
                total = total + _int_exp_poly(t * exp(arg), x)
                continue
            c, k, b0 = number(1), 0, None
            for f in (t.args if t.kind == "mul" else [t]):
                if f.kind == "pow" and f.args[1].is_number() and _depends(f.args[0], x):
                    lin = _linear(f.args[0], x)
                    kk = -int(f.args[1].to_python())
                    if lin is None or kk <= 0 or b0 is not None:
                        return None
                    c, k, b0 = c * lin[0] ** (-kk), kk, -lin[1] / lin[0]
                elif _depends(f, x):
                    return None
                else:
                    c = c * f
            if b0 is None:
                return None
            # J_k = int e^(alpha x + beta) / (x - b)^k
            J = exp(beta + alpha * b0) * expIntegralEi(alpha * (x - b0))
            for m in range(2, k + 1):
                J = -exp(arg) / ((m - 1) * (x - b0) ** (m - 1)) + alpha / (m - 1) * J
            total = total + c * J
    return total


def _int_trig(e: Expr, x: Expr):
    """Polynomials times sines, cosines and exponentials of linear arguments."""
    if not _has_trig(e) and "exp" not in _names(e):
        return None
    if _has_trig(e):
        try:
            red = trig_reduce(e)
        except Exception:
            red = e
        ex = expand(trig_to_exp(red))
    else:
        ex = expand(e)
    r = _int_exp_poly(ex, x)
    if r is None:
        return None
    return _real_form(r) if _has_I(r) else r


def _real_form(e: Expr) -> Expr:
    """exp(a + i b) written as exp(a) (cos b + i sin b), then collected."""
    from .api import I

    def visit(n, new):
        n = rebuild_node(n, new)
        if n.kind == "call" and n.name == "exp" and "I" in str(n.args[0]):
            re, im = _re_im(expand(n.args[0]))
            return exp(re) * (cos(im) + I * sin(im))
        return n
    return together(expand(_walk(e, visit, {})))


def _re_im(arg: Expr):
    """(real part, imaginary part) of an expanded sum whose symbols are real: Gaussian
    coefficients are split through their conjugates."""
    from .api import I, add, parse
    re, im = [], []
    for t in (arg.args if arg.kind == "add" else [arg]):
        c, rest = number(1), number(1)
        for f in (t.args if t.kind == "mul" else [t]):
            if f.is_number():
                c = c * f
            else:
                rest = rest * f
        conj = parse(str(c).replace("I", "(-I)"))
        re.append(together((c + conj) / 2) * rest)
        im.append(together((c - conj) / (2 * I)) * rest)
    return add(*re), add(*im)      # one n-ary sum (adding term by term is quadratic)


def _candidates(e: Expr, x: Expr):
    """Inner expressions u for the substitution rule: call arguments, powers' bases, calls."""
    seen = []

    def visit(n, new):
        if _depends(n, x) and n != x:
            if n.kind == "call":
                seen.append(n)
                seen.extend(a for a in n.args if _depends(a, x) and a != x)
            elif n.kind == "pow":
                seen.append(n.args[0]) if n.args[0] != x else None
                if not n.args[1].is_number():
                    seen.append(n)
        return n
    _walk(e, visit, {})
    out = []
    for u in seen:
        if u not in out:
            out.append(u)
    return out


def _int_substitution(e: Expr, x: Expr, depth: int):
    t = symbol(f"wsSubst{depth}")          # one name per depth: a nested substitution must not reuse it
    for u in _candidates(e, x):
        du = diff(u, x)
        if du == 0:
            continue
        q = together(e / du)
        qt = replace(q, u, t)
        if _depends(qt, x):
            # u = g(x) with x recoverable linearly is common: try q expressed through u
            continue
        F = _antiderivative(qt, t, depth + 1)
        if F is not None:
            return substitute(F, {t: u}) if u.kind == "symbol" else replace(F, t, u)
    # inverse substitution: x = x(t) when u(x) = t is linear-fractional in x
    for u in _candidates(e, x):
        if u.kind == "call":
            continue
        try:
            roots = _solve_for(u - t, x)
        except UnsupportedDomainError:
            continue
        if len(roots) != 1:
            continue
        xt = roots[0]
        q = together(replace(substitute(e, {x: xt}), substitute(u, {x: xt}), t) * diff(xt, t))
        if _depends(q, x):
            continue
        F = _antiderivative(q, t, depth + 1)
        if F is not None:
            return replace(F, t, u) if u.kind != "symbol" else substitute(F, {t: u})
    return None


def _int_by_parts_log(e: Expr, x: Expr, depth: int):
    """P(x) log(u(x)) with P polynomial: Q log u - integral of Q u'/u."""
    c, rest = _split_constant(e, x)
    fs = rest.args if rest.kind == "mul" else [rest]
    logs = [f for f in fs if f.kind == "call" and f.name == "log"]
    if len(logs) != 1:
        return None
    other = together(rest / logs[0])
    if not _is_polynomial(other, x):
        return None
    Q = _int_polynomial(other, x)
    u = logs[0].args[0]
    rest_int = _antiderivative(together(Q * diff(u, x) / u), x, depth + 1)
    if rest_int is None:
        return None
    return c * (Q * logs[0] - rest_int)


def _int_derivative_node(e: Expr, x: Expr):
    """The integral of diff[x...](f(...x...)) lowers the order in x."""
    if e.kind != "call" or e.head.is_builtin or not e.head.orders:
        return None
    orders = list(e.head.orders)
    for i, a in enumerate(e.args):
        if a == x and orders[i] > 0:
            if any(_depends(b, x) for j, b in enumerate(e.args) if j != i):
                return None
            new = orders[:]
            new[i] -= 1
            base_args = list(e.args)
            from .api import function
            f = function(e.name, e.head.arity)(*base_args)
            for j, k in enumerate(new):
                if k:
                    f = diff(f, base_args[j], k)
            return f
    return None


def _fast_antiderivative(f: Expr, x: Expr):
    """integrate_fast: x^k exp(a x) cos/sin(b x) and x^m log(x)^n sums in closed form, verified by
    differentiation (None when outside the classes or the check fails)."""
    try:
        F = fast_antiderivative(f, x)
    except (ArithmeticError, ValueError, TypeError, AttributeError):
        return None
    if F is None:
        return None
    from .integrate_fast import EXACT_STATS
    if exact_check(F, f, x):                # exact in Q(x)(square roots)[exp, trig as indeterminates] (W9-3)
        EXACT_STATS["exact"] += 1
        return F
    EXACT_STATS["numeric"] += 1             # outside that test: the old checks (counted)
    text = str(F)
    if "sqrt" in text or "^(" in text:      # radicals: the exact zero test is the slow one, the certified numeric check first
        return F if numeric_check(F, f, x) or is_zero(diff(F, x) - f, positive=True) else None
    if not is_zero(diff(F, x) - f, positive=True) and not numeric_check(F, f, x):
        return None
    return F


def _antiderivative(f: Expr, x: Expr, depth: int = 0):
    if depth > 4:
        return None
    f = _as_expr(f)
    if not _depends(f, x):
        return f * x
    if f.kind == "add":
        whole = _int_rules(f, x, depth)
        if whole is not None:
            return whole
        total = number(0)
        for term in f.args:
            F = _antiderivative(term, x, depth)
            if F is None:
                return None
            total = total + F
        return total
    return _int_rules(f, x, depth)


def _int_rules(f: Expr, x: Expr, depth: int):
    c, g = _split_constant(f, x) if f.kind != "add" else (number(1), f)
    for rule in (_int_power, _int_derivative_node):
        r = rule(g, x)
        if r is not None:
            return c * r
    if _is_polynomial(g, x):
        return c * _int_polynomial(g, x)
    if _is_rational(g, x):
        r = _int_rational(g, x)
        if r is not None:
            return c * r
    r = _int_trig(g, x)
    if r is not None:
        return c * r
    r = _int_special(g, x)
    if r is not None:
        return c * r
    if g.kind == "add":
        ex = expand(g)
        if ex != g and ex.kind == "add":
            return None if depth > 2 else (lambda F: None if F is None else c * F)(_antiderivative(ex, x, depth + 1))
        return None
    r = _int_by_parts_log(g, x, depth)
    if r is not None:
        return c * r
    r = _int_substitution(g, x, depth)
    if r is not None:
        return c * r
    ex = expand(g)
    if ex != g and ex.kind == "add":
        F = _antiderivative(ex, x, depth + 1)
        if F is not None:
            return c * F
    r = _int_elementary_hook(g, x)
    if r is not None:
        return c * r
    return None


def _int_elementary_hook(g: Expr, x: Expr):
    """Integration plan P7 (wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm and
    special-function answers, after the table rules. None when the module is absent or finds nothing."""
    try:
        from .risch import integrate_elementary
    except ImportError:
        return None
    return integrate_elementary(g, x)


def _elementary_route(f: Expr, x: Expr, F):
    """Integration plan P7 on the whole integrand when the rules found nothing (or, with special=False,
    only a special-function answer): an antiderivative, None, or NonElementaryError with the proof."""
    try:
        from .risch import SPECIAL, decide, has_special
    except ImportError:
        return F
    if F is not None and free_symbols(f) <= {x} and _is_rational(f, x) and not _has_I(F):
        return F                                     # the rational integrator's real form (plan P4)
    if F is not None and (SPECIAL.get() or not has_special(F)):
        big = _core.leaf_count(F) > 6 * _core.leaf_count(f) + 20
        if (_has_I(F) and not _has_I(f)) or big:    # a real form for a real integrand (erfi, not erf(i x)),
            try:                                     # or the whole integrand at once when termwise is bulky
                G = decide(f, x)
            except UnsupportedDomainError:
                G = None
            if G is not None and not _has_I(G) and (not big or _core.leaf_count(G) < _core.leaf_count(F)):
                return G
        return F
    return decide(f, x)


def _definite_hook(f: Expr, x: Expr, a, b, assume):
    """Integration plan P8 (wolfsymb.definite): residues, hyperlogarithms, creative telescoping for
    definite integrals, before the antiderivative route. None when absent or not applicable."""
    try:
        from .definite import integrate_definite
    except ImportError:
        return None
    return integrate_definite(f, x, a, b, assume)


def _is_inf(v) -> bool:
    return not isinstance(v, Expr) and str(v) in ("oo", "-oo")


def _gaussian(f: Expr, x: Expr, a, b):
    """P(x) exp(-c x^2) over (-oo, oo) or (0, oo)."""
    if not (_is_inf(b) and str(b) == "oo"):
        return None
    full = _is_inf(a) and str(a) == "-oo"
    if not full and (_is_inf(a) or a != 0):
        return None
    terms = []
    for term in (expand(f).args if expand(f).kind == "add" else [expand(f)]):
        P, cc = number(1), None
        for g in (term.args if term.kind == "mul" else [term]):
            if g.kind == "call" and g.name == "exp" and _depends(g, x):
                from .api import coefficients
                try:
                    q = coefficients(expand(g.args[0]), x)
                except Exception:
                    return None
                if set(q) != {2}:
                    return None
                cc = -q[2] if cc is None else cc - q[2]
            else:
                P = P * g
        if cc is None or not _is_polynomial(P, x):
            return None
        terms.append((P, cc))
    from .api import coefficients
    total = number(0)
    for P, cc in terms:
        for k, coef in coefficients(expand(P), x).items():
            if k % 2 == 0:
                m = k // 2
                dfact = 1
                for j in range(1, 2 * m, 2):
                    dfact *= j
                val = number(dfact) * sqrt(pi_()) / (number(2) ** m * cc ** (m + rational(1, 2)))
                total = total + coef * (val if full else val / 2)
            elif not full:
                m = (k - 1) // 2
                total = total + coef * number(factorial(m)) / (2 * cc ** (m + 1))
    return total


def pi_():
    from .api import pi
    return pi


import contextvars as _contextvars
_IN_RS_LIMIT = _contextvars.ContextVar("wolfsymb_rootsum_limit", default=False)


def _sturm_real_roots(p: Expr, t: Expr) -> int | None:
    """The number of distinct real roots of the polynomial p in t with rational coefficients (Sturm), or None."""
    from fractions import Fraction
    from .api import coefficients
    try:
        cs = coefficients(expand(p), t)
        P = [Fraction(str(cs.get(k, 0))) for k in range(max(cs), -1, -1)]
    except Exception:  # noqa: BLE001
        return None

    def strip(a):
        while a and a[0] == 0:
            a = a[1:]
        return a

    def rem(a, b):
        a = list(a)
        while len(a) >= len(b) and a:
            q = a[0] / b[0]
            for i in range(len(b)):
                a[i] -= q * b[i]
            a = strip(a[1:]) if a[0] == 0 else strip(a)
        return a
    n = len(P) - 1
    dP = [c * (n - i) for i, c in enumerate(P[:-1])]
    seq = [P, dP]
    while len(seq[-1]) > 1:
        r = rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])

    def changes(vals):
        vals = [v for v in vals if v != 0]
        return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
    at_pos = [q[0] for q in seq]
    at_neg = [q[0] * (-1) ** (len(q) - 1) for q in seq]
    return changes(at_neg) - changes(at_pos)


def _rootsum_at_infinity(rs: Expr, x: Expr, sign: int):
    """(finite part, coefficient L of log|x|) of rootSum(p, sum a_j(t) log S_j(t, x), t) as x -> sign oo, or
    None. A linear S = x - t at -oo gives the branch I pi (1 - 2 [Im t > 0]) of log(x - t)."""
    from .api import coefficients, im, sign as sgn, unitStep
    from .rootsum import root_sum as root_sum_raw
    p, form, t = rs.args
    total, L = number(0), number(0)
    real_roots = _sturm_real_roots(p, t)
    for term in (expand(form).args if expand(form).kind == "add" else [expand(form)]):
        a, logs = number(1), []
        for fac in (term.args if term.kind == "mul" else [term]):
            if _depends(fac, x):
                logs.append(fac)
            else:
                a = a * fac
        if len(logs) != 1 or logs[0].kind != "call" or logs[0].name != "log":
            return None
        S = expand(logs[0].args[0])
        try:
            cs = coefficients(S, x)
        except Exception:  # noqa: BLE001
            return None
        d = max(cs)
        lc = cs[d]
        if any(_depends(c, x) for c in cs.values()):
            return None
        L = L + root_sum_raw(p, a * d, t)
        m = together(lc * (-1) ** d) if sign < 0 else lc
        if m.is_number() and x not in free_symbols(m) and t not in free_symbols(m):
            from .api import evaluate
            mv = complex(evaluate(m, backend="arb", digits=20))
            if abs(mv.imag) < 1e-30 and mv.real < 0:
                # on the cut: the side is that of the next coefficient w = s_(d-1)/lc (S = lc x^d (1 + w/x + ...))
                w = together(cs.get(d - 1, number(0)) / lc)
                if real_roots == 0 and t in free_symbols(w):
                    sigma = -sgn(im(expand(-w)))    # x -> -oo: Im(1 + w/x) has the sign of -Im w; m < 0 flips it
                else:
                    sigma = 2 * unitStep(im(w)) - 1
                total = total + root_sum_raw(p, a * (log(-m) + _I() * pi_() * sigma), t)
            elif m != 1:
                total = total + root_sum_raw(p, a * log(m), t)
        else:
            if real_roots != 0:
                return None                         # a root where the leading coefficient may be on the cut
            total = total + root_sum_raw(p, a * log(m), t)
    return total, L


def _rootsum_limit(F: Expr, x: Expr, point):
    """The limit of F with rootSum terms at +-oo: their finite parts plus the limit of the rest with the
    log|x| parts moved over (they cancel for convergent integrals), or None."""
    sign = 1 if str(point) == "oo" else -1
    ex = expand(F)
    fin, rest = number(0), number(0)
    for term in (ex.args if ex.kind == "add" else [ex]):
        c, rs = number(1), []
        for fac in (term.args if term.kind == "mul" else [term]):
            if fac.kind == "call" and fac.name == "rootSum":
                rs.append(fac)
            else:
                c = c * fac
        if not rs:
            lg = [fac for fac in (term.args if term.kind == "mul" else [term]) if _depends(fac, x)]
            if len(lg) == 1 and lg[0].kind == "call" and lg[0].name == "log" and _is_polynomial(lg[0].args[0], x) \
                    and free_symbols(lg[0].args[0]) <= {x}:
                # c log(P(x)) = c log(m) + c d log|x| + o(1), m = lc (sign)^d; P real: log of a negative = log|.| + I pi
                from .api import coefficients
                cs = coefficients(expand(lg[0].args[0]), x)
                d = max(cs)
                m = cs[d] * sign ** d
                c = together(term / lg[0])
                from .api import evaluate
                mv = complex(evaluate(m, backend="arb", digits=20)).real
                fin = fin + c * (log(m) if mv > 0 else log(-m) + _I() * pi_())
                rest = rest + c * d * log(sign * x)
                continue
            rest = rest + term
            continue
        if len(rs) != 1:
            return None
        r = _rootsum_at_infinity(rs[0], x, sign)
        if r is None:
            return None
        if _depends(c, x):
            # rootSum = r0 + L log|x| + o(1): with a bounded cofactor c the o(1) part vanishes
            cl = limit(c, x, point)
            if not isinstance(cl, Expr):
                return None
            fin = fin + cl * r[0]
        else:
            fin = fin + c * r[0]
        rest = rest + c * r[1] * log(sign * x)
    rest = together(rest) if _depends(rest, x) and "log" not in _names(together(rest)) else rest
    v = _limit(rest, x, point) if _depends(rest, x) else rest
    if not isinstance(v, Expr):
        return None
    return _merge_rootsums(fin + v)


def _merge_rootsums(e: Expr) -> Expr:
    """c1 rootSum(p, A, t) + c2 rootSum(p, B, t) -> rootSum(p, c1 A + c2 B, t) (same p and t)."""
    from .rootsum import root_sum
    if e.kind != "add":
        return e
    groups, rest = {}, number(0)
    for term in e.args:
        fs = term.args if term.kind == "mul" else [term]
        rs = [f for f in fs if f.kind == "call" and f.name == "rootSum"]
        if len(rs) != 1:
            rest = rest + term
            continue
        c = together(term / rs[0])
        if "rootSum" in _names(c):
            rest = rest + term
            continue
        key = (rs[0].args[0], rs[0].args[2])
        groups[key] = groups.get(key, number(0)) + c * rs[0].args[1]
    for (p, t), form in groups.items():
        rest = rest + root_sum(p, form, t)
    return rest


def _limit(F: Expr, x: Expr, point, side: str = "both"):
    """The limit, termwise over the expanded sum when the whole is not decided."""
    if _is_inf(point) and "rootSum" in _names(F) and not _IN_RS_LIMIT.get():
        tok = _IN_RS_LIMIT.set(True)
        try:
            r = _rootsum_limit(F, x, point)
        finally:
            _IN_RS_LIMIT.reset(tok)
        if r is not None:
            return r
    v = limit(F, x, point, side)
    if isinstance(v, Expr):
        return v
    ex = expand(F)
    if ex.kind == "add":
        total = number(0)
        for t in ex.args:
            w = limit(t, x, point, side)
            if not isinstance(w, Expr):
                return None
            total = total + w
        return total
    return None


def _known_positive(e: Expr) -> bool:
    """e is positive by its form: positive numbers, positive-assumed symbols, sums and products of them."""
    if e.kind == "number":
        from .api import im as im_part
        return im_part(e) == 0 and e.to_python() > 0
    if e.kind == "symbol":
        return bool(e.assumptions & (1 << 1))
    if e.kind == "constant":
        return True
    if e.kind in ("add", "mul"):
        return all(_known_positive(t) for t in e.args)
    return False


def _decaying_exponentials(F: Expr, x: Expr, sign: int, conditions: list) -> Expr:
    """F with each exp(s x + c) whose slope s is symbolic replaced by 0 at x -> sign oo, recording
    Re(s sign) < 0 (int_0^oo exp(-a x) dx = 1/a when Re a > 0)."""
    from .api import lt, re as re_part
    def visit(n, new):
        if n.kind == "call" and n.name == "exp" and _depends(n.args[0], x):
            lin = _linear(n.args[0], x)
            if lin is not None and not lin[0].is_number():
                slope = lin[0] * sign
                if not _known_positive(-slope):
                    conditions.append(lt(number(0), re_part(-slope)))
                return number(0)
        return rebuild_node(n, new) if new else n
    return _walk(F, visit, {})


def _zero_powers(v: Expr, conditions: list) -> Expr:
    """0^e with a symbolic exponent: 0 when Re e > 0 (the condition is recorded), as at the endpoint of
    int_0^1 x^a dx."""
    from .api import lt, re as re_part
    def visit(n, new):
        if n.kind == "pow" and n.args[0] == 0 and not n.args[1].is_number():
            if not _known_positive(n.args[1]):
                conditions.append(lt(number(0), re_part(n.args[1])))
            return number(0)
        return rebuild_node(n, new) if new else n
    return _walk(v, visit, {})


def _singular_value(v: Expr) -> bool:
    """A substituted endpoint value with a logarithmic singularity (log(0)): the limit decides instead."""
    seen, stack = set(), [v]
    while stack:
        e = stack.pop()
        if e in seen:
            continue
        seen.add(e)
        if e.kind == "call" and e.head.name == "log" and e.args and e.args[0] == 0:
            return True
        if e.kind == "call" and e.args and ((e.head.name in ("expIntegralEi", "cosIntegral", "coshIntegral")
                                             and e.args[0] == 0) or (e.head.name == "logIntegral" and e.args[0] == 1)):
            return True                         # Ei(0), Ci(0), Chi(0), li(1): logarithmic singularities
        stack.extend(e.args)
    return False


def _at(F: Expr, x: Expr, point, side: str, conditions=None):
    if _is_inf(point):
        v = _limit(F, x, point)
        if v is None and conditions is not None:
            sign = 1 if str(point) == "oo" else -1
            v = _limit(_decaying_exponentials(F, x, sign, conditions), x, point)
        if v is None:
            raise UnsupportedDomainError(f"integrate: the limit at {point} is not decided")
        return v
    if "besselK" in _names(F) or "besselY" in _names(F):
        from .besselint import bessel_limit, singular_at
        if singular_at(F, x, point):               # K_n(c x) at 0: a pole or a logarithm, not a number
            v = bessel_limit(F, x, point, side)
            if v is None:
                raise UnsupportedDomainError(f"integrate: the limit at {point} is not decided")
            return v
    try:
        v = substitute(F, {x: point})
        if conditions is not None:
            v = _zero_powers(v, conditions)
        v = together(v)
        if "zoo" not in str(v) and "Indeterminate" not in str(v) and not _singular_value(v):
            return v
    except Exception:
        pass
    v = _limit(F, x, point, side)
    if v is None:
        whole = limit(F, x, point, side)
        if _is_inf(whole):
            raise UnsupportedDomainError(f"integrate: the integral diverges at {point} "
                                         f"(the antiderivative {F} tends to {whole})")
        raise UnsupportedDomainError(f"integrate: the limit at {point} is not decided")
    return v


_INVERSE_HEADS = ("atan", "atanh", "asin", "acos", "asinh", "acosh")
_BY_PARTS_DEPTH = [0]


def _inverse_by_parts(f, x, assume=None):
    """int c g(u(x)) dx = P g(u) - int P g'(u) u' dx, P = int c dx, for an inverse function g (ArcCoth[x] = atanh(1/x),
    ArcSech[x] = acosh(1/x), atan(x^2), ...) and a multiplier c that is constant or rational with a rational P: the
    remainder is algebraic. None when the integrand has another shape or the remainder has no antiderivative here."""
    c, g = None, f
    if f.kind == "mul":
        calls = [t for t in f.args if t.kind == "call"]
        if len(calls) != 1:
            return None
        g = calls[0]
        c = f / g
    if g.kind != "call" or g.name not in _INVERSE_HEADS or len(g.args) != 1 or x not in free_symbols(g.args[0]):
        return None
    if _BY_PARTS_DEPTH[0] > 2:
        return None
    if c is None:
        P = x
    elif x not in free_symbols(c):
        P = c * x
    elif _is_rational(c, x):
        # a rational multiplier with a rational antiderivative P: int c g = P g - int P g'
        try:
            P = integrate(c, x)
        except UnsupportedDomainError:
            return None
        if not _is_rational(P, x):
            return None
    else:
        return None
    u = g.args[0]
    dg = diff(g, x)
    if g.name == "acosh" and u.kind == "pow" and len(u.args) == 2 and str(u.args[1]) == "-1":
        # ArcSech[v]' = -v'/(v (1 + v) sqrt((1 - v)/(1 + v))) on the whole plane (Mathematica's form); the chain-rule
        # form -v'/(v^2 sqrt(1/v - 1) sqrt(1/v + 1)) is the same function but the algebraic integrator cannot use it
        v = u.args[0]
        dg = -diff(v, x) / (v * (1 + v) * sqrt((1 - v) / (1 + v)))
    _BY_PARTS_DEPTH[0] += 1
    try:
        R = integrate(expand(-P * dg), x, assume=assume)
    except UnsupportedDomainError:
        return None
    finally:
        _BY_PARTS_DEPTH[0] -= 1
    return P * g + R


def _complex_check(F, f, x) -> bool:
    """dF/dx = f at complex points with complex parameters, where both sides evaluate (a piecewise result carries
    its own region and passes). Guards rewrites whose inner integral may be valid on a real region only."""
    from .api import I, evaluate
    if "piecewise" in _names(F):
        return True
    params = sorted(free_symbols(f) - {x}, key=str)
    d = diff(F, x)
    pts = (rational(3, 2) + I / 3, -rational(1, 4) - I / 2, rational(1, 3), rational(2, 9) + I * 2)
    vals = (rational(3, 2), rational(2, 3) + I / 5, rational(5, 7), rational(7, 3) - I / 4)
    checked = 0
    for k, t in enumerate(pts):
        m = {x: t}
        m.update({q: vals[(j + k) % len(vals)] for j, q in enumerate(params)})
        try:
            r = complex(evaluate(substitute(d - f, m), backend="arb", digits=30))
            v = complex(evaluate(substitute(f, m), backend="arb", digits=30))
        except Exception:  # noqa: BLE001 - not evaluable there
            continue
        if abs(r) > 1e-20 * (1 + abs(v)):
            return False
        checked += 1
    return checked >= 2


def _exp_of_inverse(f, x):
    """f with every exp(c g(u)) of an inverse hyperbolic g (and exp(I c atan(u))) written algebraically, by the
    identities of the principal branches: atanh u = (log(1 + u) - log(1 - u))/2, so exp(c atanh u) =
    (1 + u)^(c/2) (1 - u)^(-c/2); exp(c acosh z) = (z + sqrt(z - 1) sqrt(z + 1))^c; exp(c asinh z) =
    (z + sqrt(z^2 + 1))^c; exp(I c atan z) = (1 + I z)^(c/2) (1 - I z)^(-c/2). The same function, exactly;
    None when f has no such factor."""
    from .api import I
    found = []

    def walk(e):
        if e.kind == "call" and e.name == "exp" and len(e.args) == 1:
            found.append(e)
        for t in e.args:
            walk(t)
    walk(f)
    out = f
    for e in found:
        arg = e.args[0]
        terms = list(arg.args) if arg.kind == "mul" else [arg]
        calls = [t for t in terms if t.kind == "call"]
        if len(calls) != 1 or calls[0].name not in ("atanh", "acosh", "asinh", "atan") or len(calls[0].args) != 1:
            continue
        g = calls[0]
        c = arg / g
        u = g.args[0]
        if x not in free_symbols(u) or x in free_symbols(c):
            continue
        if g.name == "atanh":
            new = (1 + u) ** (c / 2) * (1 - u) ** (-c / 2)
        elif g.name == "acosh":
            new = (u + sqrt(u - 1) * sqrt(u + 1)) ** c
        elif g.name == "asinh":
            new = (u + sqrt(u ** 2 + 1)) ** c
        else:
            k = expand(c / I)
            if _has_I(k):
                continue
            new = (1 + I * u) ** (k / 2) * (1 - I * u) ** (-k / 2)
        out = replace(out, e, new)
    return None if out is f or out == f else out


def _lambert_check(F, f, x) -> bool:
    """dF/dx = f at a few positive points (the parameters positive too): the monomial Lambert substitution
    x = (w e^w/a)^(1/n) holds on the principal branch there."""
    from .api import evaluate
    params = sorted(free_symbols(f) - {x}, key=str)
    d = diff(F, x)
    for k, t in enumerate(("2/7", "3/5", "5/4", "9/4")):
        m = {x: rational(*map(int, t.split("/")))}
        m.update({q: rational(3 + j + k, 2 + j) for j, q in enumerate(params)})
        try:
            u = complex(evaluate(substitute(d - f, m), backend="arb", digits=30))
            v = complex(evaluate(substitute(f, m), backend="arb", digits=30))
        except Exception:  # noqa: BLE001 - a point outside the domain
            return False
        if abs(u) > 1e-20 * (1 + abs(v)):
            return False
    return True


def _lambert_substitution(f, x, assume=None):
    """int R(x, W(u)) dx for the Lambert W function W = productLog of one argument u = a + b x or u = a x^n:
    w = W(u), u = w e^w, so dx = (1 + w) e^w / b dw (linear) or dx = x (1 + w)/(n w) dw with x = (w e^w/a)^(1/n);
    the integral in w is mapped back with exp(c W(u)) = (u/W(u))^c. The linear case is exact; the monomial one is
    checked at positive points. None when f has another shape."""
    calls = set()

    def walk(e):
        if e.kind == "call" and e.name == "productLog" and len(e.args) == 1 and x in free_symbols(e.args[0]):
            calls.add(e)
        for t in e.args:
            walk(t)
    walk(f)
    if len(calls) != 1:
        return None
    Wu = calls.pop()
    u = Wu.args[0]
    w = symbol("wsLambertW")
    g = replace(f, Wu, w)
    b = diff(u, x)
    if x not in free_symbols(b):                       # u = a + b x
        if b == 0:
            return None
        a0 = substitute(u, {x: number(0)})
        X = (w * exp(w) - a0) / b
        dX = (1 + w) * exp(w) / b
        exact = True
    else:                                              # u = a x^n
        n = expand(x * b / u)
        if x in free_symbols(n) or n == 0 or n.kind != "number":
            return None
        a0 = expand(u / x ** n)
        if x in free_symbols(a0):
            return None
        X = (w * exp(w) / a0) ** (1 / n)
        dX = X * (1 + w) / (n * w)
        exact = False
    h = expand(substitute(g, {x: X}) * dX)
    if x in free_symbols(h):
        return None
    try:
        G = integrate(h, w, assume=assume)
    except UnsupportedDomainError:
        return None
    if "integrate" in _names(G):
        return None
    F = substitute(G, {w: Wu})
    for c in (1, 2, 3, 4, 5, 6, -1, -2, -3, -4, -5, -6):
        F = replace(F, exp(c * Wu), (u / Wu) ** c)       # e^(c W(u)) = (u / W(u))^c
    F = simplify(F)
    if not exact and not _lambert_check(F, f, x):
        return None
    return F


@_sf_scoped
def integrate(f, x, a=None, b=None, backend: str = "exact", digits: int = 30, assume=None, special: bool = True,
              real: bool = False, rational_forms: str = "auto", *, assumptions=None, report: bool = False):
    """Integrate with scoped refinement and optional domain/assumption metadata.

    assumptions is the conservative Stage 2 fact context; assume retains the
    existing integration-region API. report=True returns value, assumptions,
    residual_assumptions and required_conditions. Other options are unchanged.
    """
    from .assumptions import assuming, current_assumptions, refine, _report
    if assumptions is None and not current_assumptions().predicates and not report:
        return _integrate_unscoped(f, x, a, b, backend, digits, assume, special, real, rational_forms)
    original = _as_expr(f)
    with assuming(assumptions) as facts:
        if (a is not None or b is not None) and any(_as_expr(x) in _core.free_symbols(p) for p in facts.predicates):
            raise UnsupportedDomainError("scoped assumptions on a definite integration variable require an interval proof; express its domain through the bounds")
        value = _integrate_unscoped(refine(original), x, a, b, backend, digits, assume, special, real, rational_forms)
        if isinstance(value, Expr):
            value = refine(value)
        return _report(value, original, facts, "integrate") if report else value


def _integrate_unscoped(f, x, a=None, b=None, backend: str = "exact", digits: int = 30, assume=None, special: bool = True,
                        real: bool = False, rational_forms: str = "auto"):
    """The antiderivative of f in x (no constant), or the definite integral from a to b
    (a, b may be -oo, oo). Rules: powers and polynomials, rational functions (Hermite reduction
    and Lazard-Rioboo-Trager in C++: real logarithms and Rioboo's arctangents of polynomials, or
    rootSum when the roots have no compact radicals; partial fractions with parameters),
    polynomials times exponentials, polynomials times exp(quadratic) (erf), rational functions
    times exp(linear) with linear denominators (Ei), sines and cosines
    of linear arguments (and their products), polynomials times logarithms, derivatives of
    unknown functions, the substitution rule, and Gaussian moments over the real line. The
    antiderivative is differentiated and compared with f before it is used; a definite result is
    compared with the numerical integral (with sample values for parameters) before it is returned.
    A result valid only under a convergence condition is piecewise(value, condition, divergent()).

    Definite integrals of R(x)/sqrt(cubic or quartic) go through Carlson's reduction (wolfsymb.elliptic):
    Legendre F, E, Pi or Carlson R_F, R_D, R_J. assume: the region of the parameters, as a string of
    inequality chains ("a > b > u > c", "0 < k < 1 && p > 0") or comparison expressions; without it the
    result is piecewise(value, region, integral(...)) on the region of default sample values.

    backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric:
    certified by Arb's integrator where possible, else a double-exponential estimate with
    certified=False).

    After the rules (plan P7, wolfsymb.risch): Risch-Norman, the transcendental Risch algorithm for exp/log
    towers (trigonometric functions through exp(i x)) and special-function answers (Ei, li, erf, erfi, Si,
    Ci, Shi, Chi, Fresnel, Li_n, also Ei and Li2 of complex arguments in conjugate pairs, real for real x).
    An indefinite integral proved not elementary raises NonElementaryError with the proof; special=False allows
    elementary answers only. Trigonometric and hyperbolic functions of inverse functions are first written
    algebraically (sin(atan u) = u/sqrt(1 + u^2), tan(acos u) = sqrt(1 - u^2)/u, log(exp(u)) = u for real u).

    Logarithms (plan P7 policy): by default the antiderivative keeps Mathematica's convention, integrate(1/x) =
    log(x) (complex by the constant i pi for x < 0); logarithms of sign-changing transcendental or algebraic
    functions are always made real (wolfsymb.realform). real=True also writes log(u) of a real u that is
    negative somewhere on the real domain of f as log(u^2)/2 (= log|u|): integrate(1/x, x, real=True) =
    log(x^2)/2.

    rational_forms (logarithmic parts of rational integrals, also inside other methods): "auto" (default) writes
    a part explicitly (real logarithms and arctangents of polynomials, with radicals, real radical towers or
    cos/sin of rational multiples of pi) when that form is verified and has at most max(600, 3 x the rootSum's)
    leaves, and forms that need a non-pure cubic (Cardano or the cosine form) only when not longer than the
    rootSum; "radicals" forces the shortest explicit form whatever its size (Cardano and cosine forms for
    cubics: integrate(1/(x^3 + x + 1), x, rational_forms="radicals")); "rootsum" keeps rootSum for every part
    whose residue polynomial has degree >= 3."""
    f, x = _as_expr(f), _as_expr(x)
    from .risch import clear_hidden_zeros
    f = clear_hidden_zeros(f, x)    # constants that are zero through relations the kernel keeps (log(4) - 2 log(2))
    if a is not None and not _is_inf(a):
        a = clear_hidden_zeros(a, x)
    if b is not None and not _is_inf(b):
        b = clear_hidden_zeros(b, x)
    if rational_forms != "auto":
        if rational_forms not in _RATIONAL_FORM_NAMES:
            raise UnsupportedDomainError(f"integrate: rational_forms must be one of {_RATIONAL_FORM_NAMES}")
        token = RATIONAL_FORMS.set(rational_forms)
        try:
            return integrate(f, x, a, b, backend, digits, assume, special, real)
        finally:
            RATIONAL_FORMS.reset(token)
    if real:
        r = integrate(f, x, a, b, backend, digits, assume, special)
        if a is None and isinstance(r, Expr):
            from .realform import real_log_form
            r = real_log_form(r, f, x)
        return r
    if _has_reciprocal_trig(f):
        # sec, csc, cot (and sech, csch, coth) are integrated through sin and cos; the answer is written with
        # the reciprocal heads again where that is not longer
        from .api import _reciprocal_to_sin_cos_only
        g = _reciprocal_to_sin_cos_only(f)
        r = integrate(g, x, a, b, backend, digits, assume, special)
        if a is None and isinstance(r, Expr):
            from .realform import present_reciprocal
            r = present_reciprocal(r)
        return r
    if not special:
        from .risch import SPECIAL
        token = SPECIAL.set(False)
        try:
            return integrate(f, x, a, b, backend, digits, assume)
        finally:
            SPECIAL.reset(token)
    fastF = _fast_antiderivative(f, x) if backend == "exact" else None
    if backend != "arb" and fastF is None:
        from .risch import algebraic_rewrite
        g = algebraic_rewrite(f, x)
        if g != f:                  # an identity: the result is verified against g; f itself when g gets nowhere
            try:
                return integrate(g, x, a, b, backend, digits, assume, special)
            except UnsupportedDomainError as err:
                if type(err).__name__ == "NonElementaryError":
                    raise

    if backend == "arb":
        if a is None or b is None:
            raise UnsupportedDomainError("integrate(..., backend='arb') needs limits a and b")
        from .integration import integrate_numeric
        return integrate_numeric(f, x, a, b, digits)
    if backend != "exact":
        raise UnsupportedDomainError(f"integrate: unknown backend {backend!r}")
    if a is not None:
        a = a if _is_inf(a) else _as_expr(a)
        b = b if _is_inf(b) else _as_expr(b)
        g = _gaussian(f, x, a, b)
        if g is not None:
            return _verified(simplify_full(g), f, x, a, b)
        e = _elliptic_definite(f, x, a, b, assume)
        if e is not None:
            return e
        d = _definite_hook(f, x, a, b, assume)
        if d is not None:
            return d
    F = fastF
    fast = F is not None
    if not fast:
        F = _antiderivative(f, x)
    if a is None and not fast:
        F = _elementary_route(f, x, F)
    if F is None and a is None:
        F = _algebraic_antiderivative(f, x, assume)
        if F is not None:
            if not _has_I(f) and "log" in _names(F) and "piecewise" not in _names(F):
                from .realform import real_continuous
                F = real_continuous(F, f, x)     # logarithms of sign-changing algebraic functions made real
            return F
    if F is None and a is not None:
        v = _definite_algebraic(f, x, a, b)           # the antiderivative of an algebraic or trigonometric integrand
        if v is not None:                             # at the interval (endpoints where the radicals vanish included)
            return v
    holonomic = False
    if F is None and _has_holonomic_special(f, x):
        from .besselint import holonomicAntiderivative
        try:
            F = holonomicAntiderivative(f, x)        # checked against f numerically there
        except (WolfSymbError, ZeroDivisionError, ValueError, TypeError, KeyError):
            F = None
        holonomic = F is not None
    if F is None and a is None and "exp" in _names(f) and not _names(f).isdisjoint({"atanh", "acosh", "asinh", "atan"}) \
            and _BY_PARTS_DEPTH[0] <= 2:
        g = _exp_of_inverse(f, x)
        if g is not None:
            _BY_PARTS_DEPTH[0] += 1
            try:
                F = integrate(g, x, assume=assume)     # g is f written otherwise: its verified antiderivative is f's
                if not _complex_check(F, f, x):        # (unless it holds on a real region only)
                    F = None
                holonomic = F is not None
            except UnsupportedDomainError:
                F = None
            finally:
                _BY_PARTS_DEPTH[0] -= 1
    if F is None and a is None and "productLog" in _names(f):
        F = _lambert_substitution(f, x, assume)
        holonomic = F is not None                      # exact substitution, or checked at points
    if F is None and a is None:
        F = _inverse_by_parts(f, x, assume)
        # correct by construction: (x g + R)' = g + x g' - x g' once R' = -x g', and R was verified by integrate
        holonomic = F is not None
    if F is None:
        raise UnsupportedDomainError(f"integrate: no antiderivative found for {f}")
    if not (holonomic or fast or _rational_certified(F, f, x) or is_zero(diff(F, x) - f, positive=True)):
        F = _elementary_route(f, x, None) if a is None else None
        if F is None:
            raise UnsupportedDomainError(f"integrate: the antiderivative of {f} could not be verified")
    if not fast and not (free_symbols(f) <= {x} and _is_rational(f, x)) and _core.leaf_count(F) <= 500:
        F = simplify_full(F)       # rational functions keep the Lazard-Rioboo-Trager form (plan P4)
    if not fast and not _has_I(f) and not _is_rational(f, x) and (_has_trig(F) or not {"exp", "log", "atan"}.isdisjoint(_names(F))):
        # real and continuous where f is: log|u| forms and arctangents without jumps (wolfsymb.realform)
        from .realform import real_continuous
        F = real_continuous(F, f, x)
    if a is None:
        return F
    _interior_poles(f, x, a, b)
    conditions = []
    value = simplify_full(_at(F, x, b, "-", conditions) - _at(F, x, a, "+", conditions))
    if "rootSum" in _names(value):
        value = _merge_rootsums(expand(value))
    if not _polynomial_value_ok(value, f, x, a, b):  # a polynomial at rational ends: checked exactly, else numerically
        value = _verified(value, f, x, a, b)
    if conditions:
        from .api import and_, function, piecewise
        return piecewise([(value, and_(*conditions))], default=function("divergent", 0)())
    return value


def _definite_algebraic(f, x, a, b):
    """int_a^b f for an algebraic or trigonometric-algebraic f without parameters, by the antiderivative of
    wolfsymb.algint built around the midpoint of the interval and its one-sided limits at the ends (the radicals
    may vanish there: int_-1^1 dx/sqrt(1 - x^2) = pi); checked against the numerical integral. None when the
    route does not apply or the check fails."""
    from .algint import integrate_algebraic, integrate_trig, _TRIG
    from .api import evaluate
    from .elliptic import _calls
    from .errors import WolfSymbError
    if free_symbols(f) - {x} or _is_inf(a) or _is_inf(b) or free_symbols(a) or free_symbols(b):
        return None
    try:
        av = complex(evaluate(a, backend="arb", digits=20)).real
        bv = complex(evaluate(b, backend="arb", digits=20)).real
        if not av < bv:
            return None
        from fractions import Fraction
        mid = Fraction((av + bv) / 2).limit_denominator(1 << 16)
        sample = {x: rational(mid.numerator, mid.denominator)}
        trig = any(n.name in _TRIG for n in _calls(f))
        F = integrate_trig(f, x, sample, (a, b)) if trig else integrate_algebraic(f, x, sample)
        if F is None or "integral" in _names(F):
            return None
        conditions = []
        value = simplify_full(_at(F, x, b, "-", conditions) - _at(F, x, a, "+", conditions))
        if conditions:
            return None
        return _verified(value, f, x, a, b)
    except (WolfSymbError, ArithmeticError, ValueError, TypeError):
        return None


def _has_holonomic_special(f: Expr, x: Expr) -> bool:
    """f contains a Bessel, Airy, elliptic K/E or hypergeometric factor in x (antiderivatives in the module of the
    factor and its derivative: wolfsymb.besselint)."""
    heads = ("besselJ", "besselY", "besselI", "besselK", "airyAi", "airyBi", "ellipticK", "ellipticE",
             "hypergeometric2F1", "hypergeometric1F1", "hypergeometric0F1", "legendreP", "legendreQ")
    return any(n.kind == "call" and n.name in heads and x in free_symbols(n) for n in _core_nodes(f))


def _core_nodes(e):
    seen, stack, out = set(), [e], []
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        out.append(n)
        stack.extend(n.args)
    return out


def _interior_poles(f: Expr, x: Expr, a, b):
    """Raise when f (without parameters) has a pole inside (a, b): the antiderivative's values at the endpoints
    do not give the integral there (it diverges; a principal value is not taken on this route)."""
    if free_symbols(f) - {x}:
        return
    import mpmath as mp
    from .api import coefficients, denominator, evaluate
    try:
        d = denominator(together(f))
        if not _is_polynomial(d, x) or x not in free_symbols(d):
            return
        hit = _interior_root_exact(d, x, a, b)        # W9-3: exact isolation (FLINT), mpmath only when undecided
    except Exception:  # noqa: BLE001
        hit = None
    if hit is False:
        return
    if hit is not None and hit[0] == hit[1]:
        raise UnsupportedDomainError(f"integrate: the integrand has a pole at x = {hit[0]} inside "
                                     "the interval: the integral diverges (a principal value is not taken here)")
    # an irrational pole inside, or undecided: the numerical roots below (they also print the pole)
    try:
        cs = coefficients(expand(d), x)
        n = max(cs)
        coeffs = [complex(evaluate(cs.get(k, number(0)), backend="arb", digits=40)) for k in range(n, -1, -1)]
        lo = -mp.inf if _is_inf(a) else complex(evaluate(a, backend="arb", digits=20)).real
        hi = mp.inf if _is_inf(b) else complex(evaluate(b, backend="arb", digits=20)).real
        with mp.workdps(50):
            roots = mp.polyroots([mp.mpc(c) for c in coeffs], maxsteps=300, extraprec=200)
    except Exception:  # noqa: BLE001
        return
    for r in roots:
        if abs(mp.im(r)) < mp.mpf(10) ** -30 * max(1, abs(r)) and lo < mp.re(r) < hi:
            from fractions import Fraction
            q = Fraction(mp.nstr(mp.re(r), 40)).limit_denominator(10 ** 6)
            shown = str(q) if abs(mp.re(r) - mp.mpf(q.numerator) / q.denominator) < mp.mpf(10) ** -25 else mp.nstr(mp.re(r), 15)
            raise UnsupportedDomainError(f"integrate: the integrand has a pole at x = {shown} inside "
                                         "the interval: the integral diverges (a principal value is not taken here)")


def _interior_root_exact(d: Expr, x: Expr, a, b):
    """For a polynomial d with rational coefficients: False when no real root lies strictly inside (a, b), the
    isolating interval (lo, hi) of one that does, None when undecided (irrational coefficients, an endpoint that
    cannot be enclosed, a root too close to an endpoint)."""
    from fractions import Fraction
    from .polytools import root_intervals
    from .api import evaluate
    try:
        roots = root_intervals(d, x)
    except Exception:  # noqa: BLE001 - irrational or symbolic coefficients: the caller's numerical path
        return None

    def encl(v):
        if _is_inf(v):
            return None
        try:
            q = Fraction(v.to_python()) if v.kind == "number" else None
        except (TypeError, ValueError):
            q = None
        if q is not None:
            return q, q
        c = complex(evaluate(v, backend="arb", digits=30))
        m = Fraction(repr(c.real)) if abs(c.imag) < 1e-25 else None
        if m is None:
            raise ValueError
        eps = Fraction(1, 10 ** 12) * (1 + abs(m))
        return m - eps, m + eps
    try:
        A, B = encl(a), encl(b)
    except (ValueError, TypeError, ArithmeticError):
        return None
    neg_a = _is_inf(a)
    pos_b = _is_inf(b)
    for r in roots:
        lo, hi = r.lo, r.hi
        above_a = neg_a or lo > A[1]
        below_b = pos_b or hi < B[0]
        outside = (not neg_a and hi < A[0]) or (not pos_b and lo > B[1]) or \
            (lo == hi and ((not neg_a and lo <= A[0] and A[0] == A[1]) or (not pos_b and lo >= B[1] and B[0] == B[1])))
        if outside:
            continue
        if above_a and below_b:
            return lo, hi
        return None                                 # straddles an endpoint: undecided here
    return False


def _sample_values(e: Expr):
    """Rational sample values for the parameters of e (positive ones where the symbol is declared so)."""
    vals = {}
    picks = [rational(7, 5), rational(11, 6), rational(13, 9), rational(17, 7), rational(5, 3)]
    for k, s in enumerate(sorted(free_symbols(e), key=str)):
        v = picks[k % len(picks)]
        vals[s] = -v if (s.assumptions & (1 << 2)) else v      # bit 2: negative
    return vals


def _limit_symbols(f, x, a, b):
    out = set(free_symbols(f))
    for v in (a, b):
        if not _is_inf(v):
            out |= set(free_symbols(v))
    out.discard(x)
    return out


def _polynomial_value_ok(value, f, x, a, b) -> bool:
    """value = int_a^b f for a polynomial f with rational coefficients and rational a, b, checked by exact rational
    arithmetic (W9-3: 10x cheaper than the numerical integral); False when f, a, b are not of this kind or it differs."""
    from fractions import Fraction
    if _is_inf(a) or _is_inf(b) or free_symbols(f) - {x} or a.kind != "number" or b.kind != "number" \
            or value.kind != "number":
        return False
    P = _qp(f, x)
    if P is None:
        return False
    try:
        A, B, V = Fraction(a.to_python()), Fraction(b.to_python()), Fraction(value.to_python())
    except (TypeError, ValueError):
        return False
    return sum((c * (B ** (k + 1) - A ** (k + 1)) / (k + 1) for k, c in enumerate(P)), Fraction(0)) == V


def _verified(value: Expr, f: Expr, x: Expr, a, b, params=None) -> Expr:
    """value, after comparing it with the numerical integral (parameters given sample values, also those in
    the limits; params: the values to use). A disagreement raises; when the numerical integral cannot be
    computed the value is returned as is."""
    from .api import evaluate
    from .errors import WolfSymbError
    from .integration import integrate_numeric
    if params is None:
        syms = _limit_symbols(f, x, a, b)
        params = _sample_values(sum(syms, rational(0, 1))) if syms else {}
    params = dict(params)
    params.pop(x, None)
    try:
        fv = substitute(f, params) if params else f
        av = a if _is_inf(a) else (substitute(a, params) if params else a)
        bv = b if _is_inf(b) else (substitute(b, params) if params else b)
        num = integrate_numeric(fv, x, av, bv, 20)
        got = evaluate(substitute(value, params) if params else value, backend="arb", digits=20)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return value
    scale = max(1.0, abs(complex(num)))
    if abs(complex(got) - complex(num)) > 1e-12 * scale + 10 * num.radius:
        raise UnsupportedDomainError(f"integrate: the result {value} disagrees with the numerical integral "
                                     f"{num} (internal error; please report)")
    return value


def _relations(assume):
    """[(lhs, rhs, strict)] meaning lhs < rhs (or <=) from a string of chains or comparison expressions."""
    import re
    from .api import parse
    out = []
    if isinstance(assume, str):
        for part in re.split(r"&&|,| and ", assume):
            toks = re.split(r"(<=|>=|<|>)", part)
            for i in range(1, len(toks) - 1, 2):
                l, op, r = parse(toks[i - 1]), toks[i], parse(toks[i + 1])
                if op in ("<", "<="):
                    out.append((l, r, op == "<"))
                else:
                    out.append((r, l, op == ">"))
        return out
    items = assume if isinstance(assume, (list, tuple)) else [assume]
    stack = list(items)
    while stack:
        e = stack.pop()
        if e.kind == "call" and e.name == "and":
            stack.extend(e.args)
        elif e.kind == "call" and e.name in ("lt", "le"):
            for l, r in zip(e.args, e.args[1:]):
                out.append((l, r, e.name == "lt"))
        else:
            raise UnsupportedDomainError(f"integrate: assume needs inequalities, got {e}")
    return out


def _assumption_sample(assume, syms, seed=20261025):
    """Rational values of syms satisfying the assumed inequalities (deterministic search)."""
    import random
    from .api import evaluate
    rels = _relations(assume)
    syms = sorted(syms, key=str)
    rng = random.Random(seed)
    def ok(vals):
        for l, r, strict in rels:
            try:
                d = complex(evaluate(substitute(r - l, vals), backend="arb", digits=15))
            except Exception:  # noqa: BLE001
                return False
            if d.real < 0 or (strict and d.real == 0) or abs(d.imag) > 1e-12:
                return False
        return True
    for trial in range(4000):
        span = 4 + trial // 400
        vals = {s: rational(rng.randint(-12 * span, 12 * span), 12) for s in syms}
        if ok(vals):
            return vals
    raise UnsupportedDomainError(f"integrate: no sample point satisfies the assumptions {assume}")


_REGION_BUDGET = 5.0       # seconds per scan of _check_parameter_region


def _region_points(fx, x, grid, xconds, pars, per):
    """Up to `per` points of the grid, spread over those where f is real (and the conditions on x hold)."""
    from .api import evaluate, truth
    good = []
    for xv in grid:
        try:
            if xconds and not all(truth(c, {**pars, x: xv + k}) is True for c in xconds for k in (rational(-1, 500), 0, rational(1, 500))):
                continue
            fv = complex(evaluate(substitute(fx, {x: xv}), backend="arb", digits=15))
        except Exception:  # noqa: BLE001
            continue
        if abs(fv.imag) <= 1e-12 * max(1.0, abs(fv)) and abs(fv) <= 1e6:
            good.append(xv)
    def smooth(xv):          # f real and of comparable size at 10 h away: the stencil (h = 1/1000) is accurate there
        try:
            base = abs(complex(evaluate(substitute(fx, {x: xv}), backend="arb", digits=15)))
            for sg in (-1, 1):
                v = complex(evaluate(substitute(fx, {x: xv + sg * rational(1, 100)}), backend="arb", digits=15))
                if abs(v.imag) > 1e-12 * max(1.0, abs(v)) or not 0.2 * base <= abs(v) <= 5 * base + 1e-9:
                    return False
        except Exception:  # noqa: BLE001
            return False
        return True
    order = [round(i * (len(good) - 1) / (per - 1)) for i in range(per)] if len(good) > per else range(len(good))
    out, used = [], set()
    for i in order:
        for j in sorted(range(len(good)), key=lambda j: abs(j - i)):
            if j not in used and smooth(good[j]):
                used.add(j)
                out.append(good[j])
                break
    return out


def _region_scan(F, f, x, cands, grid, want, conds, per=6):
    """('fail', description) at the first parameter point where the derivative of F (a five-point stencil, h = 1/1000)
    disagrees with f at a point x where f is real, else ('ok', n): n comparisons made, at most `want`, within the
    time budget. For each parameter candidate `per` points are taken from the grid, spread over the real set of f
    (the components of the real line where f is real are all visited), and the comparisons run breadth first (a
    slow Arb evaluation of an elliptic integral costs one candidate, not all). Candidates where the conditions on
    the parameters do not hold are skipped."""
    from .api import evaluate, truth
    import time
    n = 0
    h = rational(1, 1000)
    stop = time.perf_counter() + _REGION_BUDGET
    pconds = [c for c in (conds or []) if x not in free_symbols(c)]
    xconds = [c for c in (conds or []) if x in free_symbols(c)]
    live = []
    for pars in cands:
        if len(live) >= want:
            break
        try:
            if pconds and not all(truth(c, pars) is True for c in pconds):
                continue
        except Exception:  # noqa: BLE001
            continue
        fx = substitute(f, pars)
        pts = _region_points(fx, x, grid, xconds, pars, per)
        if pts:
            live.append((pars, fx, substitute(F, pars), pts))
    for k in range(per):
        for pars, fx, Fx, pts in live:
            if k >= len(pts):
                continue
            if n >= want or time.perf_counter() > stop:
                return "ok", n
            xv = pts[k]
            try:
                fv = complex(evaluate(substitute(fx, {x: xv}), backend="arb", digits=20))
                v = [complex(evaluate(substitute(Fx, {x: xv + j * h}), backend="arb", digits=16)) for j in (-2, -1, 1, 2)]
            except Exception:  # noqa: BLE001 - not evaluable: nothing to compare
                continue
            d = (v[0] - 8 * v[1] + 8 * v[2] - v[3]) / (12 * 0.001)
            n += 1
            if abs(d - fv) > 1e-4 * max(1.0, abs(fv)):
                return "fail", ", ".join(f"{k_} = {v_}" for k_, v_ in pars.items()) + f", x = {xv}"
    return "ok", n


def _region_conditions(F, x, par):
    """Conditions on the parameters under which the radicals of F that involve parameters only have the sign they
    have at the sample (sqrt(a d - b c) with a d > b c, ...)."""
    from .api import evaluate, gt, lt
    from .elliptic import _pows
    conds, seen = [], set()
    for n in _pows(F):
        if n.kind != "pow" or n.args[1].is_number() and float(complex(evaluate(n.args[1], backend="arb", digits=10)).real) % 1 == 0:
            continue
        base = n.args[0]
        fs = free_symbols(base)
        if not fs or x in fs or str(base) in seen or not fs <= set(par):
            continue
        seen.add(str(base))
        try:
            v = complex(evaluate(substitute(base, par), backend="arb", digits=15)).real
        except Exception:  # noqa: BLE001
            continue
        if v > 0:
            conds.append(gt(base, rational(0, 1)))
        elif v < 0:
            conds.append(lt(base, rational(0, 1)))
    return conds


def _square_conditions(f, x, sample, odd=False):
    """The orientation of sqrt(g^2) = +-g taken at the sample for the factors g (of the radicands of f) that
    appear to an even power: g > 0 or g < 0 as it is there (the reduction keeps g with that sign; the other side
    of g = 0 needs the other sign)."""
    from .api import evaluate, gt, lt
    from .elliptic import _pows
    conds, seen = [], set()
    for n in _pows(f):
        if n.kind != "pow" or x not in free_symbols(n.args[0]) or n.args[1].is_number() and \
                float(complex(evaluate(n.args[1], backend="arb", digits=10)).real) % 1 == 0:
            continue
        t = factor(together(n.args[0]))
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number():
                g, m = g.args[0], int(g.args[1].to_python())
            if (m % 2 and not odd) or x not in free_symbols(g) or str(g) in seen:
                continue
            seen.add(str(g))
            try:
                v = complex(evaluate(substitute(g, sample), backend="arb", digits=15)).real
            except Exception:  # noqa: BLE001
                continue
            conds.append(gt(g, rational(0, 1)) if v > 0 else lt(g, rational(0, 1)))
    return conds


def _check_parameter_region(F, f, x, par, assume, trig, sample):
    """F was built at one sample of the parameters; the formulas of the elliptic, Carlson and Euler reductions are
    real only on a region of the parameters (the order of a d and b c, the sign of 2 - a). Compare F with the
    numerical integral at other parameter points (positive ones, or satisfying assume). None when F holds at all of
    them; else the conditions on the parameters (the signs of the parameter-only radicals at the sample) under
    which it holds at every point tried; UnsupportedDomainError when no such conditions are found: a wrong answer
    is worse than none."""
    import random
    syms = sorted(par, key=str)
    rng = random.Random(7919)
    xs = ([rational(k, 10) for k in range(-70, 71) if k] if trig else
          [rational(1, 7), rational(-1, 7)] + [rational(k, 2) for k in range(-60, 61) if k])
    cands = []
    for trial in range(120):
        if assume is not None:
            try:
                alt = _assumption_sample(assume, set(syms) | {x}, seed=1000 + trial)
            except UnsupportedDomainError:
                break
            if trial < 12 and x in alt and alt[x] not in xs:
                xs = list(xs) + [alt[x]]
            alt = {k: v for k, v in alt.items() if k != x}
        else:
            alt = {s_: rational(rng.randint(1, 24), rng.randint(2, 6)) for s_ in syms}
        if all(k in alt for k in syms):
            cands.append(alt)
    st, info = _region_scan(F, f, x, cands[:10], xs, 40, None)
    if st == "ok":
        return None
    for odd in (True,):      # the sign of every factor of the radicands (sqrt(g^2) = g included) as at the sample
        conds = _region_conditions(F, x, par) + _square_conditions(f, x, sample, odd)
        if conds:
            st2, n = _region_scan(F, f, x, cands, xs, 16, conds)
            if st2 == "ok" and n >= 2:
                return conds
    raise UnsupportedDomainError(
        f"integrate: the antiderivative found is not valid for all values of the parameters (it fails at {info}); "
        "give assume= with the region of the parameters wanted")


def _algebraic_antiderivative(f, x, assume, guard=True):
    """Algebraic and trigonometric-algebraic integrands (wolfsymb.algint, elliptic integrals included): an
    antiderivative valid on the interval of x around a sample point (from assume, else 7/10 for trigonometric
    integrands or a point where f is real and finite), checked there against the numerical integral."""
    from .algint import integrate_algebraic, integrate_trig, _TRIG
    from .api import evaluate
    from .elliptic import _calls
    from .integration import integrate_numeric
    syms = set(free_symbols(f)) - {x}
    trig = any(n.name in _TRIG for n in _calls(f))
    if assume is not None:
        sample = _assumption_sample(assume, syms | {x})
    else:
        picks = [rational(1, 2), rational(1, 3), rational(2, 7), rational(3, 7), rational(2, 9), rational(4, 9)]
        sample = {sy: picks[i % len(picks)] for i, sy in enumerate(sorted(syms, key=str))}   # moduli below 1
        for xv in ([rational(7, 10), rational(1, 5), rational(6, 5)] if trig else
                   [rational(1, 3), rational(2, 3), rational(3, 2), rational(5, 2), rational(-1, 3), rational(7, 2), rational(-3, 2),
                    rational(11, 2), rational(-7, 2), rational(19, 2), rational(-19, 2), rational(41, 2), rational(-41, 2)]):
            try:
                v = complex(evaluate(substitute(f, {**sample, x: xv}), backend="arb", digits=15))
                # the check interval x +- 1/50 must lie in the real domain too (a sample next to a root of a radicand)
                vs = [complex(evaluate(substitute(f, {**sample, x: xv + dx}), backend="arb", digits=15))
                      for dx in (rational(-1, 50), rational(1, 50))]
            except Exception:  # noqa: BLE001
                continue
            if abs(v.imag) < 1e-12 and all(abs(u.imag) < 1e-12 for u in vs):
                sample[x] = xv
                break
        else:
            return None
    interval = None
    if assume is not None:                           # bounds of x in the assumptions: the interval wanted
        lows = [l for l, r, _ in _relations(assume) if r == x and not free_symbols(l)]
        highs = [r for l, r, _ in _relations(assume) if l == x and not free_symbols(r)]
        if lows and highs:
            interval = (lows[0], highs[0])
    try:
        F = integrate_trig(f, x, sample, interval) if trig else integrate_algebraic(f, x, sample)
    except Exception:  # noqa: BLE001
        return None
    if F is None:
        return None
    par = {k: v for k, v in sample.items() if k != x}
    x0, x1 = sample[x] - rational(1, 50), sample[x] + rational(1, 50)
    try:
        if "integral" in _names(F):                  # genus >= 2: unevaluated basis integrals (algint, hyperelliptic)
            from .hyperelliptic import numeric_value
            v1, r1 = numeric_value(F, x, x1, 20, par)
            v0, r0 = numeric_value(F, x, x0, 20, par)
            d, tol = v1 - v0, r1 + r0
        else:
            d = complex(evaluate(substitute(F, {**par, x: x1}) - substitute(F, {**par, x: x0}), backend="arb", digits=20))
            tol = 0.0
        q = complex(integrate_numeric(substitute(f, par) if par else f, x, x0, x1, 20))
    except Exception:  # noqa: BLE001
        return None
    if abs(d - q) > 1e-12 * max(1.0, abs(q)) + tol:
        raise UnsupportedDomainError(f"integrate: the antiderivative {F} disagrees with the numerical integral "
                                     "(internal error; please report)")
    if par and guard and "integral" not in _names(F):
        conds = _check_parameter_region(F, f, x, par, assume, trig, sample)
        if conds:                                   # F holds on a region of the parameters only
            from .api import and_, function, piecewise
            return piecewise([(F, and_(*conds))], default=function("integral", 2)(f, x))
    if assume is None and not trig and not par and "integral" not in _names(F):
        from .algint import piecewise_antiderivative
        try:
            P = piecewise_antiderivative(f, x, sample, F)
        except Exception:  # noqa: BLE001 - an optional extension: F holds on the interval of the sample
            P = None
        if P is not None:
            return P
    return F


def _elliptic_definite(f, x, a, b, assume):
    """Carlson's reduction for int_a^b R(x)/sqrt(cubic or quartic): the verified value (piecewise with its
    region when no assumption was given), or None."""
    from .api import and_, function, piecewise
    from .elliptic import definite
    syms = _limit_symbols(f, x, a, b)
    sample = _assumption_sample(assume, syms) if (assume is not None and syms) else (
        _sample_values(sum(syms, rational(0, 1))) if syms else {})
    conds = []
    if not syms and _odd_in(f, x):
        return None                                 # x g(x^2): u = x^2 lowers the degree (x / sqrt(1 - x^4): asin(x^2) / 2)
    try:
        r = _legendre_complete(f, x, a, b) if not syms else None
    except (UnsupportedDomainError, TypeError, ValueError, ArithmeticError):
        r = None
    if r is None:
        try:
            r = definite(f, x, a, b, sample, conditions=conds)
        except UnsupportedDomainError:              # outside the algebraic class (trigonometric integrands): not this route
            r = None
    if r is None:
        r = _elliptic_trig(f, x, a, b, sample, conds, definite)
        if r is None:
            return None
    r = _complete_forms(r)
    r = _verified(r, f, x, a, b, sample)
    if conds and assume is None:
        return piecewise([(r, and_(*conds))], default=function("integral", 4)(f, x, a, b))
    return r


def _odd_in(f, x) -> bool:
    """f = x g(x^2) with g free of odd powers (f odd in x, no radical of x itself)."""
    try:
        g = together(f / x)
        return "sqrt(x)" not in str(g) and together(substitute(g, {x: -x}) - g) == 0
    except (UnsupportedDomainError, TypeError, ValueError):
        return False


def _complete_forms(r):
    """ellipticF(pi/2, m) -> ellipticK(m), ellipticE(pi/2, m) -> ellipticE(m) (complete integrals, Mathematica's form)."""
    from .api import ellipticE, ellipticK, pi as _pi, replace
    for n in _subexpressions(r):
        if n.kind == "call" and n.name in ("ellipticF", "ellipticE") and len(n.args) == 2 and n.args[0] == _pi / 2:
            r = replace(r, n, (ellipticK if n.name == "ellipticF" else ellipticE)(n.args[1]))
    return r


def _legendre_complete(f, x, a, b):
    """The complete integrals in Legendre's form (W9-3), without Carlson's reduction:
        int_0^(pi/2) c (p + q sin^2 x)^(-1/2) dx = c K(-q/p) / sqrt(p),  int_0^(pi/2) c (p + q sin^2 x)^(1/2) dx = c sqrt(p) E(-q/p)
    (p > 0, -q/p < 1; cos^2 = 1 - sin^2), and the same integrals as int_0^1 c (p + q x^2)^(-+1/2) / sqrt(1 - x^2) dx
    (x = sin t). None outside these shapes."""
    from fractions import Fraction
    from .api import ellipticE, ellipticK, pi as _pi, replace
    if _is_inf(a) or _is_inf(b) or a != 0:
        return None
    S = symbol("wsLegS")
    if together(b - _pi / 2) == 0:
        heads = {n.name for n in _subexpressions(f) if n.kind == "call"}
        if heads == {"cos"}:                        # x -> pi/2 - x: cos^2 plays the part of sin^2 (Mathematica's K(m))
            h = replace(f, cos(x) ** 2, S)
        else:
            h = replace(replace(f, cos(x) ** 2, 1 - S), sin(x) ** 2, S)
        if _depends(h, x):
            return None
    elif b == 1:
        g = f
        for n in _subexpressions(f):                # sqrt(1 - x^4) = sqrt(1 - x^2) sqrt(1 + x^2): factors positive on [0, 1]
            if n.kind == "pow" and str(n.args[1]) in ("1/2", "-1/2") and _is_polynomial(n.args[0], x):
                P = _qp(n.args[0], x)
                if P is None or len(P) != 5:
                    continue
                q_, r_ = _qdivmod(P, [Fraction(1), Fraction(0), Fraction(-1)])
                if any(r_) or len(q_) != 3 or q_[1] != 0 or not (q_[0] > 0 and q_[0] + q_[2] > 0):
                    continue
                rad = sqrt(1 - x ** 2) * sqrt(_qnum(q_[0]) + _qnum(q_[2]) * x ** 2)
                g = replace(g, n, rad if str(n.args[1]) == "1/2" else 1 / rad)
        h = together(g * sqrt(1 - x ** 2))
        if "sqrt" in str(h) and str(h).count("sqrt") > 1:
            return None
        h = substitute(power_expand(h), {x: sqrt(S)})
        if _depends(h, x) or "sqrt(wsLegS)" in str(h):
            return None
    else:
        return None
    c, base, e = Fraction(1), None, None
    for t in (h.args if h.kind == "mul" else (h,)):
        if t.kind == "number":
            try:
                c *= Fraction(t.to_python())
            except (TypeError, ValueError):
                return None
        elif t.kind == "pow" and base is None and t.args[1].kind == "number":
            try:
                e = Fraction(t.args[1].to_python())
            except (TypeError, ValueError):
                return None
            base = t.args[0]
        else:
            return None
    if base is None or e not in (Fraction(1, 2), Fraction(-1, 2)):
        return None
    lin = _linear(base, S)
    if lin is None or not lin[0].is_number() or not lin[1].is_number():
        return None
    try:
        q, p = Fraction(lin[0].to_python()), Fraction(lin[1].to_python())
    except (TypeError, ValueError):
        return None
    if p <= 0 or q == 0 or -q / p >= 1:
        return None
    m = _qnum(-q / p)
    if e < 0:
        return _qnum(c) * ellipticK(m) / sqrt(_qnum(p))
    return _qnum(c) * sqrt(_qnum(p)) * ellipticE(m)


def _elliptic_trig(f, x, a, b, sample, conds, definite):
    """int_0^(pi/2) R(sin(x)^2) dx with R algebraic (cos(x)^2 = 1 - sin(x)^2) as int_0^1 R(s^2) / sqrt(1 - s^2) ds
    (s = sin x, increasing on the interval), handed to Carlson's reduction: Legendre's forms K(m), E(m) (W9-3)."""
    from .api import pi as _pi, replace
    if _is_inf(a) or _is_inf(b) or not (a == 0 and together(b - _pi / 2) == 0):
        return None
    s = symbol("wsEllS")
    g = f
    for n in _subexpressions(f):
        if n.kind == "call" and n.name in ("sin", "cos") and n.args[0] != x:
            return None
    g = replace(replace(g, cos(x) ** 2, 1 - s ** 2), sin(x), s)
    if _depends(g, x) or not _depends(g, s) or together(substitute(g, {s: -s}) - g) != 0:
        return None                                 # (an odd power of cos x would leave x behind)
    try:
        return definite(together(g / sqrt(1 - s ** 2)), s, number(0), number(1), sample, conditions=conds)
    except UnsupportedDomainError:
        return None


# ---------------------------------------------------------------- ordinary differential equations

def _jets(expr: Expr, y: Expr, x: Expr):
    """{order: node} for the derivatives of y(x) in expr (order 0 is y(x) itself)."""
    nodes = _func_nodes(expr, y.name)
    out = {0: y}
    i = list(y.args).index(x)
    for node, orders in nodes.items():
        out[orders[i]] = node
    return out


def _poly_coeffs(e: Expr, s: Expr):
    from .api import coefficients
    return coefficients(expand(e), s)


def _solve_for(expr: Expr, s: Expr):
    """Roots in s of the numerator of expr: the numerator is factored and the roots of its
    factors of degree 1 and 2 in s are returned (a factor of higher degree raises)."""
    from .api import numerator
    num = numerator(together(expr))
    cs = _poly_coeffs(num, s)
    if min(cs) < 0 or max(cs) == 0:
        raise UnsupportedDomainError("solve: cannot solve for the unknown")
    if max(cs) <= 2:
        return _roots_low(cs)
    roots = []
    f = factor(num)
    for fac in (f.args if f.kind == "mul" else [f]):
        base, mult = fac, 1
        if fac.kind == "pow" and fac.args[1].is_number():
            base = fac.args[0]
        if not _depends(base, s):
            continue
        bc = _poly_coeffs(base, s)
        if max(bc) > 2:
            raise UnsupportedDomainError("solve: an irreducible factor of degree > 2 in the unknown")
        for r in _roots_low(bc):
            if all(together(r - q) != 0 for q in roots):
                roots.append(r)
    return roots


def _roots_low(cs):
    if max(cs) == 1:
        return [together(-cs.get(0, 0) / cs[1])]
    a2, a1, a0 = cs[2], cs.get(1, 0), cs.get(0, 0)
    d = _root(expand(a1 ** 2 - 4 * a2 * a0))
    if d == 0:
        return [together(-a1 / (2 * a2))]
    return [together((-a1 + d) / (2 * a2)), together((-a1 - d) / (2 * a2))]


def _root(e: Expr) -> Expr:
    """A square root of e (either branch: used for pairs of roots +-sqrt): squared factors are
    taken out and a negative numeric content gives a factor I."""
    from .api import I
    f = factor(together(e))
    out, inside = number(1), number(1)
    for fac in (f.args if f.kind == "mul" else [f]):
        if fac.is_number():
            if str(fac).startswith("-"):
                out, fac = out * I, -fac
            out = out * sqrt(fac)
        elif fac.kind == "pow" and fac.args[1].is_number() and str(fac.args[1]).lstrip("-").isdigit():
            k = int(str(fac.args[1]))
            out = out * fac.args[0] ** (k // 2)
            if k % 2:
                inside = inside * fac.args[0]
        else:
            inside = inside * fac
    return out * sqrt(inside) if inside != 1 else out


def _constants(n: int, avoid=()):
    """C1, C2, ... skipping names that already occur."""
    taken = {str(s) for s in avoid}
    out, k = [], 1
    while len(out) < n:
        if f"C{k}" not in taken:
            out.append(symbol(f"C{k}"))
        k += 1
    return out


def _first_order(G: Expr, ysym: Expr, x: Expr, C: Expr):
    """Solutions of y' = G(x, y) (G in terms of the symbol ysym)."""
    if not _depends(G, ysym):
        return [integrate(G, x) + C]
    p = together(diff(G, ysym))
    if not _depends(p, ysym):
        q = together(G - p * ysym)
        mu = simplify_full(exp(-integrate(p, x)))
        return [simplify_full((integrate(together(mu * q), x) + C) / mu, True)]
    # separable: factor G into a part in x and a part in y
    fG = factor(together(G))
    gx, hy = number(1), number(1)
    for fac in (fG.args if fG.kind == "mul" else [fG]):
        dx, dy = _depends(fac, x), _depends(fac, ysym)
        if dx and dy:
            break
        if dy:
            hy = hy * fac
        else:
            gx = gx * fac
    else:
        H = integrate(together(1 / hy), ysym)
        X = integrate(gx, x)
        return _invert(H, X, ysym, C)
    # Bernoulli: G = p(x) y + q(x) y^n; v = y^(1-n) solves the linear v' = (1-n)(p v + q)
    from .api import coefficients
    try:
        cs = coefficients(expand(G), ysym)
    except Exception:
        cs = {}
    if len(cs) == 2 and 1 in cs and all(not _depends(c, ysym) for c in cs.values()):
        n = next(k for k in cs if k != 1)
        from .odeclasses import bernoulli_solutions
        return bernoulli_solutions(cs[1], cs[n], number(n), x, C)
    raise UnsupportedDomainError("dsolve: first-order equation of an unsupported type")


def _invert(H: Expr, X: Expr, ysym: Expr, C: Expr):
    """Solve H(y) = X(x) + C for y: directly when H is rational in y, through exponentials
    when H is a combination of logarithms (the constant becomes multiplicative)."""
    logs = [t for t in (H.args if H.kind == "add" else [H])]
    if all(_is_log_term(t) for t in logs):
        prod = number(1)
        for t in logs:
            c, lg = _log_parts(t)
            prod = prod * lg.args[0] ** c
        rhs = simplify_full(exp(X)) * C
        return [simplify_full(r, True) for r in _solve_for(prod - rhs, ysym)]
    c, core = _split_constant(H, ysym)
    if core.kind == "pow" and core.args[1].is_number() and not _depends(core.args[1], ysym):
        # c u(y)^p = X + C  ->  u(y) = w ((X + C)/c)^(1/p), w^|p| = 1 when p is an integer (the +- branches);
        # for another p the real branch needs (X + C)/c > 0, recorded in the domains (odeclasses.DOMAINS)
        from .api import gt, rational
        from .odeclasses import note_domain
        u, p = core.args[0], core.args[1]
        base = (X + C) / c
        target = base ** (1 / p)
        if str(p).lstrip("-").isdigit() and abs(int(str(p))) >= 2:
            k_ = abs(int(str(p)))
            ws_ = [number(1)] + [(number(-1) if (2 * k // k_) % 2 else number(1)) if 2 * k % k_ == 0
                                 else number(-1) ** rational(2 * k, k_) for k in range(1, k_)]
            return [simplify_full(r, True) for w_ in ws_ for r in _solve_for(u - w_ * target, ysym)]
        out = [simplify_full(r, True) for r in _solve_for(u - target, ysym)]
        if not str(p).lstrip("-").isdigit():
            for r in out:
                note_domain(r, gt(base, 0))
        return out
    return [simplify_full(r, True) for r in _solve_for(H - X - C, ysym)]


def _is_log_term(t: Expr) -> bool:
    return _log_parts(t) is not None


def _log_parts(t: Expr):
    if t.kind == "call" and t.name == "log":
        return number(1), t
    if t.kind == "mul":
        logs = [f for f in t.args if f.kind == "call" and f.name == "log"]
        rest = [f for f in t.args if not (f.kind == "call" and f.name == "log")]
        if len(logs) == 1 and all(f.is_number() for f in rest):
            c = number(1)
            for f in rest:
                c = c * f
            return c, logs[0]
    return None


def _linear_second_order(a: Expr, b: Expr, c: Expr, rhs: Expr, x: Expr, C1, C2):
    """a y'' + b y' + c y = rhs."""
    b1, c1 = together(b / a), together(c / a)
    if not (_is_rational(b1, x) and _is_rational(c1, x)):
        sol = _exponential_change(b1, c1, together(rhs / a), x, C1, C2)
        if sol is not None:
            return sol
    m = symbol("wsRoot")
    basis = None
    if not _depends(b1, x) and not _depends(c1, x):
        basis = _basis(_solve_for(m ** 2 + b1 * m + c1, m), x, euler=False)
    else:
        # Euler-Cauchy: x^2 y'' + beta x y' + gamma y with beta = x b1, gamma = x^2 c1 constant
        beta, gamma = together(x * b1), together(x ** 2 * c1)
        if not _depends(beta, x) and not _depends(gamma, x):
            basis = _basis(_solve_for(m * (m - 1) + beta * m + gamma, m), x, euler=True)
    origin = None                                   # "special" / "hg": a basis in final form, checked cheaply below
    if basis is None:
        basis = _special_second_order(b1, c1, x)
        origin = "special" if basis is not None else None
        if basis is not None and _half_integer_bessel(basis[0]):
            eb = _half_bessel_elementary(basis)             # half-integer order: elementary (C7), DLMF 10.49
            if eb is not None:
                basis = eb
            else:
                from .kovacic import prefer_elementary
                kb = prefer_elementary(basis, b1, c1, x)
                if kb is not basis:
                    basis, origin = kb, None
    poly_error = None
    poly_basis = False
    if basis is None:
        try:
            basis = _polynomial_basis(b1, c1, x)
            poly_basis = basis is not None
        except UnsupportedDomainError as err:
            poly_error = err
    if basis is None:
        basis = _hypergeometric_basis([c1, b1, number(1)], x)
        origin = "hg" if basis is not None else None
    if basis is None:                               # Kovacic's algorithm: Liouvillian solutions (C7)
        from .kovacic import VERIFIED, kovacic_try
        basis, kov_error = kovacic_try(b1, c1, x)
        if basis is not None and not any(_has_hypergeometric(v) for v in basis):
            VERIFIED.set(True)                      # (a case-3 Klein pullback in 2F1 is checked below)
        elif basis is None and kov_error is not None:
            raise kov_error
    if basis is None and poly_error is not None:
        raise poly_error
    if basis is None:
        raise UnsupportedDomainError("dsolve: second-order linear equation with non-constant coefficients "
                                     "(try frobenius for series solutions)")
    f = together(rhs / a)
    if origin is not None and f == 0:
        # Bessel/Airy/Weber formulas (power-expanded) and HG-11 bases (closed heads, each checked by substitution
        # in ode_basis): no simplifier pass; the special formulas get dsolve's certified numerical residual check
        from .kovacic import VERIFIED
        if origin == "hg":
            VERIFIED.set(True)
            basis = [_expand_exponents(v) if _radical_bases(v) < 2 else simplify_full(v, True) for v in basis]
        else:
            _NUMERIC_OK.set(True)
        return _common_factor_form(C1, basis[0], C2, basis[1])
    if poly_basis:                                  # y1 factored, y2 simplified in _polynomial_basis
        y1, y2 = basis
        _NUMERIC_OK.set(True)
    else:
        y1, y2 = [simplify_full(v, True) if "integral" not in _names(v) else v for v in basis]
    hom = C1 * y1 + C2 * y2
    if f == 0:
        return hom
    from .kovacic import VERIFIED
    VERIFIED.set(False)
    W = simplify_full(y1 * diff(y2, x) - diff(y1, x) * y2)
    yp = -y1 * integrate(simplify_full(y2 * f / W), x) + y2 * integrate(simplify_full(y1 * f / W), x)
    yp = simplify_full(trig_reduce(expand(yp)), True) if _has_trig(yp) else simplify_full(yp, True)
    return hom + yp


def _radical_bases(e: Expr) -> int:
    """The number of distinct sums raised to non-integer powers in e (two of them, sqrt(1 - x) sqrt(x + 1), are worth
    the simplify pass that merges and factors them; otherwise _expand_exponents gives the same form)."""
    return len({n.args[0] for n in _subexpressions(e) if n.kind == "pow" and n.args[0].kind == "add"
                and not (n.args[1].kind == "number" and _is_int_number(n.args[1]))})


def _is_int_number(c) -> bool:
    try:
        return float(c.to_python()).is_integer()
    except (TypeError, ValueError):
        return False


def _expand_exponents(e: Expr) -> Expr:
    """Powers with symbolic or irrational exponents written with the exponent expanded (the only change the simplify
    pass made to ode_basis results on the corpus; W9-3: that pass cost 0.3-3 ms per basis)."""
    from .api import replace
    for n in _subexpressions(e):
        if n.kind == "pow" and n.args[1].kind != "number":
            ex = expand(n.args[1])
            if ex != n.args[1]:
                e = replace(e, n, n.args[0] ** ex)
    for c in _subexpressions(e):                    # sums in hypergeometric arguments over a common denominator: (x - 1) / 2
        if c.kind == "call" and c.name.startswith("hypergeometric"):
            new = c
            for n in c.args:
                if n.kind == "add" and any(t.kind == "number" and "/" in str(t) for t in n.args) \
                        and len(free_symbols(n)) == 1 and _is_polynomial(n, next(iter(free_symbols(n)))):
                    new = replace(new, n, factor(n))          # inside the call only (not in a radicand elsewhere)
            if new != c:
                e = replace(e, c, new)
    return e


def _exponential_change(b1: Expr, c1: Expr, f: Expr, x: Expr, C1, C2):
    """y'' + b1 y' + c1 y = f with coefficients rational in E = exp(lam x) (lam the gcd of the exponents): the
    change z = E, y(x) = w(z), w'' + (lam + b1)/(lam z) w' + c1/(lam^2 z^2) w = f/(lam^2 z^2) (Kamke 2.162:
    y'' + (exp(2x) - nu^2) y = 0 is Bessel's equation in exp(x)); the result is substituted back. None when
    the coefficients are not of this kind or the z-equation is not solved without unevaluated integrals."""
    from fractions import Fraction
    from math import gcd
    calls = [n for n in _subexpressions(b1, c1, f) if n.kind == "call" and n.name == "exp"]
    if not calls:
        return None
    ps = []
    for n in calls:
        lin = _linear(n.args[0], x)
        if lin is None or not lin[0].is_number():
            return None
        try:
            ps.append(Fraction(lin[0].to_python()))
        except (TypeError, ValueError):
            return None
    num = 0
    den = 1
    for p in ps:
        num = gcd(num, p.numerator)
        den = den * p.denominator // gcd(den, p.denominator)
    lam = Fraction(num, den)
    if lam == 0:
        return None
    z = symbol("wsZexp")
    rep = {}
    for n in calls:
        lin = _linear(n.args[0], x)
        k = Fraction(lin[0].to_python()) / lam
        rep[n] = exp(lin[1]) * z ** rational(k.numerator, k.denominator)
    from .api import replace
    def sub(e):
        for n_, v in rep.items():
            e = replace(e, n_, v)
        return together(e)
    B, Cc, F = sub(b1), sub(c1), sub(f)
    if any(_depends(v, x) for v in (B, Cc, F)):
        return None
    L = rational(lam.numerator, lam.denominator)
    try:
        sol = _linear_second_order(number(1), together((L + B) / (L * z)), together(Cc / (L ** 2 * z ** 2)),
                                   together(F / (L ** 2 * z ** 2)), z, C1, C2)
    except UnsupportedDomainError:
        return None
    if "integral" in _names(sol):
        return None
    from .kovacic import VERIFIED
    VERIFIED.set(False)                                 # check the solution in x as well
    sol = power_expand(sol)
    for n in _subexpressions(sol):                      # z^q -> exp(q lam x)
        if n.kind == "pow" and n.args[0] == z and not _depends(n.args[1], z):
            sol = replace(sol, n, exp(n.args[1] * L * x))
    return substitute(sol, {z: exp(L * x)})


def _subexpressions(*es):
    out, stack, seen = [], list(es), set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        out.append(n)
        stack.extend(n.args)
    return out


_SPECIAL_HEADS = ("besselJ", "besselY", "besselI", "besselK", "airyAi", "airyBi", "airyAiPrime", "airyBiPrime",
                  "erf", "erfc", "expIntegralEi", "expIntegralE", "hypergeometric0F1", "hypergeometric1F1",
                  "hypergeometricU", "hypergeometric2F1", "hypergeometricPFQ")


def _hypergeometric_basis(coeffs, x):
    """HG-11 (wolfsymb.hypergeom.recognize.ode_basis): independent solutions of sum_i coeffs[i] y^(i) = 0 in the
    hypergeometric heads (Gauss, Kummer, 0F1 and generalized θ-form equations, also after affine, Möbius and
    power changes of x and gauges x^rho (1 - x)^sigma, exp(lambda x)), checked by substitution; None otherwise."""
    try:
        from .hypergeom.recognize import ode_basis
    except ImportError:
        return None
    return ode_basis(coeffs, x)


def _has_hypergeometric(e) -> bool:
    return "hypergeometric" in _core.to_text(e, "surface")


def _linear_higher_order(ej, syms, x, order, avoid):
    """sum_i c_i y^(i) = 0 of order >= 3 with a hypergeometric basis: (C1 y1 + ... + Cr yr, [C1, ..., Cr])."""
    ys = [syms.get(i, symbol(f"wsY{i}")) for i in range(order + 1)]
    lin = [together(diff(ej, s)) for s in ys]
    if any(_depends(l, s) for l in lin for s in ys):
        raise UnsupportedDomainError("dsolve: nonlinear equation of order > 2")
    if together(substitute(ej, {s: 0 for s in ys})) != 0:
        raise UnsupportedDomainError("dsolve: an inhomogeneous linear equation of order > 2")
    basis = _hypergeometric_basis(lin, x)
    if basis is None:
        raise UnsupportedDomainError("dsolve: only first- and second-order equations and linear equations of "
                                     "hypergeometric type are supported")
    consts = _constants(order, avoid)
    return sum((c * y for c, y in zip(consts, basis)), number(0)), consts


def _special_second_order(b1: Expr, c1: Expr, x: Expr):
    """y'' + b1 y' + c1 y = 0 of Bessel type (b1 = 1/x, x^2 c1 = A x^2 - nu^2: J_nu, Y_nu of sqrt(A) x,
    or I_nu, K_nu of sqrt(-A) x for negative A) or Airy type (b1 = 0, c1 = -(k x + m): Ai, Bi of
    k^(1/3) (x + m/k)); None otherwise."""
    from .api import (airyAi, airyBi, besselI, besselJ, besselK, besselY, coefficients, degree)
    xb = together(x * b1)
    if not _depends(xb, x):
        # y = x^a Z_nu(sqrt(A) x): b1 = (1 - 2a)/x, x^2 c1 = A x^2 + a^2 - nu^2 (the Bessel equation after the gauge x^a)
        a_ = together((1 - xb) / 2)
        q = expand(together(x ** 2 * c1))
        if _is_polynomial(q, x) and degree(q, x) == 2:
            cs = coefficients(q, x)
            if cs.get(1, number(0)) == 0:
                A, B = cs[2], cs.get(0, number(0))
                nu2 = factor(expand(a_ ** 2 - B))
                if nu2.kind == "pow" and nu2.args[1] == 2:
                    nu = nu2.args[0]
                else:
                    nu = power_expand(sqrt(nu2))
                gauge = x ** a_ if a_ != 0 else number(1)
                if A.is_number() and A.to_python() < 0:
                    z = power_expand(sqrt(-A)) * x
                    return [gauge * besselI(nu, z), gauge * besselK(nu, z)]
                z = power_expand(sqrt(A)) * x
                return [gauge * besselJ(nu, z), gauge * besselY(nu, z)]
    if b1 == 0:
        lin = _linear(c1, x)
        if lin is not None and lin[0] != 0:
            k, m = -lin[0], -lin[1]
            z = _real_cbrt(k) * (x + m / k) if m != 0 else _real_cbrt(k) * x
            return [airyAi(z), airyBi(z)]
        # y'' = A x^m y (m rational, not 0, 1, -2): sqrt(x) Z_(+-nu)(2 sqrt(|A|) x^((m+2)/2) / |m + 2|), nu = 1/|m + 2|
        # (I and K for A > 0, J and Y for A < 0; the +-nu pair unless nu is an integer); Watson, Bessel Functions 4.31
        mono = _power_coefficient(c1, x)
        if mono is not None:
            from fractions import Fraction
            k, m = mono
            try:
                mf = Fraction(str(m))
            except ValueError:
                mf = None
            if mf is not None and mf not in (0, 1, -2) and mf.denominator <= 12 and k.is_number():
                kf = Fraction(str(k)) if "I" not in str(k) else None
                if kf is not None:
                    A = -kf                               # y'' = A x^m y
                    w = abs(mf + 2)
                    nu = number(1) / rational(w.numerator, w.denominator)
                    z = 2 * power_expand(sqrt(rational(abs(A).numerator, abs(A).denominator))) * x ** (m / 2 + 1) / rational(w.numerator, w.denominator)
                    fam = (besselI, besselK) if A > 0 else (besselJ, besselY)
                    if (1 / w).denominator == 1:
                        return [sqrt(x) * fam[0](nu, z), sqrt(x) * fam[1](nu, z)]
                    return [sqrt(x) * fam[0](nu, z), sqrt(x) * fam[0](-nu, z)]
    return _normal_form_special(b1, c1, x)


def _common_factor_form(C1, y1: Expr, C2, y2: Expr) -> Expr:
    """C1 y1 + C2 y2 with the factors common to y1 and y2 taken out: x^2 exp(x/2) (C1 M(..) + C2 U(..))."""
    f1 = list(y1.args) if y1.kind == "mul" else [y1]
    f2 = list(y2.args) if y2.kind == "mul" else [y2]
    common = []
    for f in f1:
        if f in f2 and (not f.is_number() or f.kind == "number"):
            common.append(f)
            f2.remove(f)
    if not common:
        return C1 * y1 + C2 * y2
    r1 = list(f1)
    for f in common:
        r1.remove(f)
    prod = lambda fs: _reduce_mul(fs)
    return prod(common) * (C1 * prod(r1) + C2 * prod(f2))


def _reduce_mul(fs):
    out = number(1)
    for f in fs:
        out = out * f
    return out


def _half_integer_bessel(e: Expr) -> bool:
    """A Bessel function of order 1/2 + n in e (only then is the Bessel equation, also after x -> c x^k,
    Liouvillian: Kovacic's algorithm is run for the elementary form), or an order that is not a number."""
    from fractions import Fraction
    for n in _subexpressions(e):
        if n.kind == "call" and n.name in ("besselJ", "besselY", "besselI", "besselK"):
            nu = n.args[0]
            if not nu.is_number():
                if not free_symbols(nu):            # an irrational or complex constant (I sqrt(3)/2): never n + 1/2
                    continue
                return True
            try:
                v = Fraction(nu.to_python())
            except (TypeError, ValueError):
                continue
            if v.denominator == 2:
                return True
    return False


def _half_bessel_elementary(basis):
    """The Bessel basis of order n + 1/2 (n >= 0) in elementary form, or None: each element g Z(n + 1/2, z) with a
    single Bessel call is replaced by g sqrt(z) z_n(z) (constant factors dropped) from the explicit sums of DLMF
    10.49.2 and 10.49.4 (spherical j_n, y_n: z^(n+1) j_n = sin(z - n pi/2) A(z) + cos(z - n pi/2) B(z),
    z^(n+1) y_n = -cos(z - n pi/2) A(z) + sin(z - n pi/2) B(z), A = sum (-1)^k a_2k z^(n-2k), B = sum (-1)^k a_(2k+1)
    z^(n-2k-1), a_k = (n+k)! / (2^k k! (n-k)!)) and of DLMF 10.49.12 (K: e^-z sum a_k z^(n-k), and its reflection
    z -> -z, e^z sum (-1)^k a_k z^(n-k), in place of I). The pair stays independent (J, Y -> j, y; I, K -> e^z, e^-z)."""
    from fractions import Fraction
    from math import factorial as fact
    out = []
    for el in basis:
        calls = [n for n in _subexpressions(el) if n.kind == "call" and n.name in ("besselJ", "besselY", "besselI", "besselK")]
        if len(calls) != 1 or not calls[0].args[0].is_number():
            return None
        c = calls[0]
        try:
            nu = Fraction(c.args[0].to_python())
        except (TypeError, ValueError):
            return None
        if nu.denominator != 2:
            return None
        head = c.name
        if nu < 0:                                     # J_(-nu) ~ Y_nu, Y_(-nu) ~ J_nu (DLMF 10.2.3); K_(-nu) = K_nu
            if head == "besselI":
                return None
            head = {"besselJ": "besselY", "besselY": "besselJ"}.get(head, head)
            nu = -nu
        n = int(nu - Fraction(1, 2))
        z = c.args[1]
        a = [Fraction(fact(n + k), 2 ** k * fact(k) * fact(n - k)) for k in range(n + 1)]
        def poly(cs):
            return sum((_qnum(v) * z ** e for e, v in cs.items() if v), number(0))
        if head in ("besselJ", "besselY"):
            A = {n - 2 * k: (-1) ** k * a[2 * k] for k in range(n // 2 + 1)}
            B = {n - 2 * k - 1: (-1) ** k * a[2 * k + 1] for k in range((n - 1) // 2 + 1)} if n else {}
            s_, c_ = [(1, 0), (0, -1), (-1, 0), (0, 1)][n % 4]       # sin(z - n pi/2) = s_ sin z + c_ cos z
            cs_, cc_ = [(0, 1), (1, 0), (0, -1), (-1, 0)][n % 4]     # cos(z - n pi/2) = cs_ sin z + cc_ cos z
            if head == "besselY":
                s_, c_, cs_, cc_ = -cs_, -cc_, s_, c_
            ps = {e: s_ * A.get(e, 0) + cs_ * B.get(e, 0) for e in set(A) | set(B)}
            pc = {e: c_ * A.get(e, 0) + cc_ * B.get(e, 0) for e in set(A) | set(B)}
            lead = (ps if any(ps.values()) else pc)                # the highest power of z with a positive coefficient
            if lead[max(e for e, v in lead.items() if v)] < 0:
                ps, pc = {e: -v for e, v in ps.items()}, {e: -v for e, v in pc.items()}
            body = poly(ps) * sin(z) + poly(pc) * cos(z)
        else:
            sg = -1 if head == "besselK" else 1
            body = exp(sg * z) * factor(poly({n - k: (-sg) ** k * a[k] for k in range(n + 1)}))
        out.append(power_expand(replace(el, c, body / z ** (n + rational(1, 2)))))
    return out


def _real_cbrt(k: Expr) -> Expr:
    """The real cube root of a number k (-(-k)^(1/3) for k < 0), k^(1/3) otherwise."""
    if k.is_number():
        from .api import evaluate
        try:
            v = complex(evaluate(k, backend="arb", digits=15))
        except Exception:  # noqa: BLE001
            v = 0j
        if v.imag == 0 and v.real < 0:
            return -((-k) ** rational(1, 3))
    return k ** rational(1, 3)


def _normal_form_special(b1: Expr, c1: Expr, x: Expr):
    """y'' + b1 y' + c1 y = 0 with rational b1, c1 through the normal form u'' = r u, y = exp(-1/2 int b1) u,
    r = b1^2/4 + b1'/2 - c1, when r is one of the standard forms (X = x - x0):

    * r = k x + m (Airy): Ai, Bi of k^(1/3) (x + m/k), the real cube root;
    * r = alpha X^2 + delta (Weber; parabolic cylinder functions, DLMF 12.2): D_nu(s X) and D_(-nu-1)(I s X) with
      s^4 = 4 alpha (s = sqrt(2) alpha^(1/4), or (1 + I) (-alpha)^(1/4) for alpha < 0), nu = -delta/s^2 - 1/2, the pair
      Mathematica's DSolve returns; only when neither Kummer series exp(-mu X^2/2) 1F1((1 + delta/mu)/4; 1/2; mu X^2),
      X exp(-mu X^2/2) 1F1((3 + delta/mu)/4; 3/2; mu X^2), mu = sqrt(alpha), terminates (otherwise the solutions are
      Liouvillian and Kovacic's algorithm gives them in closed form);
    * r = A X^m + C / X^2, m != -2 (Lommel's generalized Bessel equation, Watson 4.31): sqrt(X) Z_nu(beta X^((m+2)/2)),
      beta = 2 sqrt(|A|) / |m + 2|, nu = sqrt(1 + 4 C) / |m + 2|, J and Y for A < 0, I and K for A > 0.

    Returns two independent solutions or None. Credits: the pullback-matching idea for second-order equations
    with special-function solutions is that of Debeerst, van Hoeij and Koepf (ISSAC 2008, Bessel) and Imamoglu and
    van Hoeij (JSC 83, 2017, 2F1 and Whittaker); here only pullbacks x -> c (x - x0)^k with these standard forms."""
    from fractions import Fraction
    from .api import (airyAi, airyBi, besselI, besselJ, besselK, besselY, coefficients, degree, denominator,
                      numerator, parabolicCylinderD, I)
    if not (_is_rational(b1, x) and _is_rational(c1, x)):
        return None
    r = together(b1 ** 2 / 4 + diff(b1, x) / 2 - c1)
    if r == 0:
        return None
    try:
        from .kovacic import _exp_int, _to_rf
        gauge = power_expand(_exp_int(_to_rf(-b1 / 2, x), x)) if b1 != 0 else number(1)
    except (UnsupportedDomainError, TypeError, ValueError, KeyError, ZeroDivisionError):
        return None
    N, Dn = numerator(r), denominator(r)

    def frac(e):
        if not e.is_number():
            return None
        try:
            v = e.to_python()
        except (TypeError, ValueError):
            return None
        return Fraction(v) if isinstance(v, (int, Fraction)) else None
    out = None
    if not _depends(Dn, x) and _is_polynomial(N, x):
        cs = coefficients(expand(r), x)
        deg = max(cs)
        if deg == 1:
            k, m = cs[1], cs.get(0, number(0))
            z = expand(_real_cbrt(k) * (x + m / k))
            out = [airyAi(z), airyBi(z)]
        elif deg == 2:
            al, be, ga = cs[2], cs.get(1, number(0)), cs.get(0, number(0))
            alf = frac(al)
            if alf is None:
                return None
            x0 = -be / (2 * al)
            delta = together(ga - be ** 2 / (4 * al))
            mu = power_expand(sqrt(al)) if alf > 0 else I * power_expand(sqrt(-al))
            X = x - x0 if x0 != 0 else x
            a1 = together((1 + delta / mu) / 4)
            for p in (a1, a1 + rational(1, 2)):
                pf = frac(p)
                if pf is not None and pf <= 0 and pf.denominator == 1:
                    return None                         # a terminating series: Liouvillian (Kovacic's algorithm)
            if delta == 0:
                return None                             # Bessel I_(+-1/4): the power path
            # D_nu(s X) and D_(-nu-1)(I s X) with s^4 = 4 alpha (s = sqrt(2) alpha^(1/4), or (1 + I) (-alpha)^(1/4)
            # for alpha < 0), a = delta/s^2 = delta/(2 mu), nu = -a - 1/2: Mathematica's DSolve pair (DLMF 12.2.1)
            s = power_expand(sqrt(2) * al ** rational(1, 4)) if alf > 0 else \
                (1 + I) * power_expand((-al) ** rational(1, 4))
            a_ = together(delta / (2 * mu))
            out = [parabolicCylinderD(-a_ - rational(1, 2), expand(s * X)),
                   parabolicCylinderD(a_ - rational(1, 2), expand(I * s * X))]
    else:
        # one pole x0 (rational): r(X + x0) = A X^m + C X^-2
        fac = factor(Dn)
        base = None
        for f_ in (fac.args if fac.kind == "mul" else [fac]):
            b_ = f_.args[0] if f_.kind == "pow" else f_
            if _depends(b_, x):
                if base is not None and together(b_ - base) != 0:
                    return None
                base = b_
        lin = _linear(base, x) if base is not None else None
        if lin is None:
            return None
        x0 = together(-lin[1] / lin[0])
        Xs = symbol("wsX")
        rX = expand(together(substitute(r, {x: Xs + x0}) * Xs ** 2))
        if not _is_polynomial(rX, Xs):
            return None
        cs = {k_: v for k_, v in coefficients(rX, Xs).items() if v != 0}
        if len(cs) != 2 or 0 not in cs:
            return None
        C = cs[0]
        mm = max(cs) - 2
        A = cs[max(cs)]
        Af, Cf = frac(A), frac(C)
        if Af is None or Cf is None:
            return None
        w = abs(mm + 2)
        X = x - x0 if x0 != 0 else x
        nu = power_expand(sqrt(1 + 4 * C)) / w
        z = 2 * power_expand(sqrt(A if Af > 0 else -A)) * X ** rational(mm + 2, 2) / w
        fam = (besselI, besselK) if Af > 0 else (besselJ, besselY)
        out = [sqrt(X) * fam[0](nu, z), sqrt(X) * fam[1](nu, z)]
    if out is None:
        return None
    return [power_expand(gauge * v) for v in out]


def _power_coefficient(c1: Expr, x: Expr):
    """(k, m) with c1 = k x^m (k free of x), or None."""
    c, dep = [], []
    for f in (c1.args if c1.kind == "mul" else [c1]):
        (dep if _depends(f, x) else c).append(f)
    if len(dep) != 1:
        return None
    f = dep[0]
    if f == x:
        m = number(1)
    elif f.kind == "pow" and f.args[0] == x and not _depends(f.args[1], x):
        m = f.args[1]
    else:
        return None
    k = number(1)
    for v in c:
        k = k * v
    return k, m


def _polynomial_basis(b1: Expr, c1: Expr, x: Expr):
    """A polynomial solution y1 of y'' + b1 y' + c1 y = 0 (rational b1, c1: Hermite, Legendre, Laguerre,
    Chebyshev, Gegenbauer at integer parameters) and y2 = y1 int(W / y1^2), W = exp(-int b1), when that
    integral is elementary or expressible by erf/Ei; None otherwise."""
    from .algebra import solve_linear
    from .api import coefficients, degree, denominator, numerator
    if not (_is_rational(b1, x) and _is_rational(c1, x)):
        return None
    db, dc = denominator(together(b1)), denominator(together(c1))
    A, B, C = expand(db * dc), expand(numerator(together(b1)) * dc), expand(numerator(together(c1)) * db)
    if not all(_is_polynomial(v, x) for v in (A, B, C)):
        return None
    degs = {k: (degree(v, x) if v != 0 else -10 ** 6) for k, v in (("A", A), ("B", B), ("C", C))}
    delta = max(degs["A"] - 2, degs["B"] - 1, degs["C"])
    lead = lambda v, k: coefficients(v, x)[degs[k]]
    d = symbol("wsDeg")
    eq = (lead(A, "A") * d * (d - 1) if degs["A"] - 2 == delta else 0) + \
         (lead(B, "B") * d if degs["B"] - 1 == delta else 0) + (lead(C, "C") if degs["C"] == delta else 0)
    eq = expand(_as_expr(eq))
    if not _depends(eq, d):
        return None
    cands = sorted({int(r.to_python()) for r in _solve_for(eq, d) if r.is_number() and r == _int_value(r)
                    and 0 <= r.to_python() <= 60})
    for n in cands:
        ps = [symbol(f"wsP{k}") for k in range(n)]
        y1 = x ** n + sum((p * x ** k for k, p in enumerate(ps)), number(0))
        res = expand(A * diff(y1, x, 2) + B * diff(y1, x) + C * y1)
        eqs = [v for v in coefficients(res, x).values() if v != 0]
        if not ps and eqs:
            continue                    # the constant y1 = 1 is not a solution (HG-11 fix: it was accepted unchecked)
        try:
            sol = solve_linear(eqs, ps) if ps else {}
        except UnsupportedDomainError:
            continue
        if ps and any(_depends(v, s) for v in sol.values() for s in ps):
            continue
        y1 = factor(expand(substitute(y1, sol))) if ps else y1
        if y1 == 0:
            continue
        if ps and any(str(v).startswith("wsP") for v in free_symbols(y1)):     # an undetermined coefficient left
            y1 = substitute(y1, {p_: 0 for p_ in ps})
            if y1 == 0 or not is_zero(expand(A * diff(y1, x, 2) + B * diff(y1, x) + C * y1)):
                continue
        y2 = _reduction_fast(y1, b1, x)
        if y2 is not None:
            return [y1, y2]
        try:
            W = power_expand(simplify_full(exp(-integrate(b1, x))))
            y2 = simplify_full(y1 * integrate(simplify_full(W / y1 ** 2), x), True)
        except UnsupportedDomainError:
            raise UnsupportedDomainError(f"dsolve: one solution is {y1}; the second is not elementary "
                                         f"(try frobenius for series solutions)") from None
        return [y1, y2]
    return None


# -- reduction of order with a polynomial solution, by linear algebra (wave 9, W9-3) -----------------------------------
# For y'' + b1 y' + c1 y = 0 with a polynomial solution y1 and W = exp(-int b1) = h exp(p) (h a product of integer
# powers of rational linear factors, p a polynomial), y2 = y1 int W / y1^2 dx. That integrand is (N / Dn) exp(p) with
# polynomials N, Dn; Risch's algorithm for an exponential extension (Bronstein, Symbolic Integration I, 2005, 6.2 and
# 5.7-5.9) says the elementary part is (Q / E) exp(p) with E = gcd(Dn, Dn') and a polynomial Q; what is left is
# c0 exp(p) for quadratic p (erf/erfi) or sum c_i exp(p) / (x - a_i) for linear p (Ei) or p = 0 (logarithms). Writing
# Dn = E F, the condition (Q exp(p) / E)' + remainder = (N / Dn) exp(p) is the linear system
#     Q' F + Q (p' F - E' F / E) + Dn (c0 + sum c_i / (x - a_i)) = N
# for the coefficients of Q and the c's (exact rationals). Its solution is the antiderivative by construction: no
# simplifier pass and no zero test are needed (dsolve still checks the residual exactly, integrate_fast.exact_zero).

def _qp(e: Expr, x: Expr):
    """Coefficient list (Fractions, low to high) of a polynomial in x with rational coefficients, or None."""
    from fractions import Fraction
    from .api import coefficients
    try:
        cs = coefficients(expand(e), x)
    except (UnsupportedDomainError, TypeError, ValueError):
        return None
    if not cs:
        return [Fraction(0)]
    out = [Fraction(0)] * (max(cs) + 1)
    for k, v in cs.items():
        if k < 0 or v.kind != "number":
            return None
        try:
            out[k] = Fraction(v.to_python())
        except (TypeError, ValueError):
            return None
    return out


def _qtrim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _qadd(p, q):
    n = max(len(p), len(q))
    return _qtrim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def _qmul(p, q):
    from fractions import Fraction
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return _qtrim(out)


def _qder(p):
    from fractions import Fraction
    return _qtrim([i * c for i, c in enumerate(p)][1:] or [Fraction(0)])


def _qdivmod(a, b):
    from .integrate_fast import _qdivmod as dm
    q, r = dm(a, _qtrim(b))
    return _qtrim(q), _qtrim(r or [0])


def _qroots(p):
    """Rational roots of p (each once) and the cofactor without them."""
    from fractions import Fraction
    from math import lcm
    roots = []
    p = _qtrim(p)
    while len(p) > 1:
        den = 1
        for c in p:
            den = lcm(den, c.denominator)
        ints = [int(c * den) for c in p]
        k = next(i for i, c in enumerate(ints) if c)
        if k:
            roots.append(Fraction(0))
            p = _qtrim(p[k:])
            continue
        a0, an = abs(ints[0]), abs(ints[-1])
        if a0 > 10 ** 6 or an > 10 ** 6:
            break
        found = None
        for num in [d for d in range(1, a0 + 1) if a0 % d == 0]:
            for dd in [d for d in range(1, an + 1) if an % d == 0]:
                for r in (Fraction(num, dd), Fraction(-num, dd)):
                    v = Fraction(0)
                    for c in reversed(p):
                        v = v * r + c
                    if v == 0:
                        found = r
                        break
                if found is not None:
                    break
            if found is not None:
                break
        if found is None:
            break
        roots.append(found)
        p, _ = _qdivmod(p, [-found, Fraction(1)])
    return roots, p


def _qsolve(rows, nvars):
    """A solution of the linear system rows (each [coefficients..., rhs]) over Q (free unknowns 0), or None."""
    from fractions import Fraction
    rows = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(nvars):
        k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        inv = 1 / rows[r][c]
        rows[r] = [v * inv for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    if any(all(v == 0 for v in row[:-1]) and row[-1] != 0 for row in rows[r:]):
        return None
    sol = [Fraction(0)] * nvars
    for i, c in enumerate(piv):
        sol[c] = rows[i][-1]
    return sol


def _qexpr(p, x):
    """sum p[i] x^i as an integer polynomial in factored form times its rational content."""
    from fractions import Fraction
    from math import gcd, lcm
    den = 1
    for c in p:
        den = lcm(den, Fraction(c).denominator)
    ints = [int(c * den) for c in p]
    g = 0
    for c in ints:
        g = gcd(g, c)
    g = g or 1
    if ints and ints[-1] < 0:
        g = -g
    body = sum((number(c // g) * x ** i for i, c in enumerate(ints) if c), number(0))
    return factor(body), Fraction(g, den)


def _reduction_fast(y1: Expr, b1: Expr, x: Expr):
    """y2 = y1 int exp(-int b1) / y1^2 for a polynomial y1 by the linear system above, or None (outside the class)."""
    from fractions import Fraction
    from .api import coefficients, denominator, erf, erfi, expIntegralEi, numerator, pi, sqrt
    Y = _qp(y1, x)
    B, A = _qp(numerator(together(b1)), x), _qp(denominator(together(b1)), x)
    if Y is None or B is None or A is None or len(Y) < 2 and Y[0] == 0:
        return None
    # b1 = P0 + R / A, R / A = sum r_i / (x - a_i) over the simple rational roots of A
    P0, R = _qdivmod(B, A)
    roots, rest = _qroots(A)
    if len(rest) > 1 or len(set(roots)) != len(roots):
        return None
    dA = _qder(A)
    hnum, hden = [Fraction(1)], [Fraction(1)]
    for a in roots:
        ev = lambda q: sum((c * a ** i for i, c in enumerate(q)), Fraction(0))     # noqa: E731
        r = ev(R) / ev(dA)
        if r.denominator != 1:
            return None
        lin = [-a, Fraction(1)]
        for _ in range(abs(int(r))):
            if r > 0:
                hden = _qmul(hden, lin)          # W has (x - a)^(-r)
            else:
                hnum = _qmul(hnum, lin)
    p = _qtrim([Fraction(0)] + [-c / (i + 1) for i, c in enumerate(P0)])         # p = -int P0
    dp = len(p) - 1 if any(p) else 0
    if dp > 2:
        return None
    N, Dn = hnum, _qmul(_qmul(Y, Y), hden)
    from .integrate_fast import _qgcd
    E = _qtrim(_qgcd(Dn, _qder(Dn)))
    F, r0 = _qdivmod(Dn, E)
    dE = _qder(E)
    EF, r1 = _qdivmod(_qmul(dE, F), E)
    if any(r0) or any(r1):
        return None
    pp = _qder(p)
    rem = []                                      # (polynomial Dn * g, kind, a) for the remainder integrands g
    if dp == 2:
        rem.append((Dn, "erf", None))
    elif dp <= 1:
        froots, _ = _qroots(F)
        for a in froots:
            q, _ = _qdivmod(Dn, [-a, Fraction(1)])
            rem.append((q, "ei" if dp == 1 else "log", a))
    m = max(len(N), len(Dn)) - len(F) - max(dp - 1, 0) + 2
    m = max(m, len(E) + 1, 1)
    # the columns: Q = sum q_k x^k contributes x^k' F + x^k (p' F - E' F / E)
    L = _qadd(_qmul(pp, F), [-c for c in EF])
    cols = []
    for k in range(m):
        xk = [Fraction(0)] * k + [Fraction(1)]
        cols.append(_qadd(_qmul(_qder(xk), F) if k else [Fraction(0)], _qmul(xk, L)))
    cols += [g for g, _, _ in rem]
    n = max(len(c) for c in cols + [N])
    rows = [[(c[i] if i < len(c) else Fraction(0)) for c in cols] + [N[i] if i < len(N) else Fraction(0)]
            for i in range(n)]
    sol = _qsolve(rows, len(cols))
    if sol is None:
        return None
    Q = _qtrim(sol[:m])
    # y2 = y1 Q / E exp(p) + sum c y1 S
    terms = []
    ep = exp(_qexpr(p, x)[0] * _qexpr(p, x)[1]) if any(p) else number(1)
    YQ = _qmul(Y, Q)
    q, r_ = _qdivmod(YQ, E)
    if any(Q):
        if any(r_):
            num_, cn = _qexpr(YQ, x)
            den_, cd = _qexpr(E, x)
            terms.append((cn / cd, num_ / den_ * ep))
        else:
            e_, c_ = _qexpr(q, x)
            terms.append((c_, e_ * ep))
    ye, yc = _qexpr(Y, x)
    if dp == 2 and sol[m]:
        al, be, ga = p[2], p[1], p[0]
        u = [be / (2 * al), Fraction(1)]
        sa = sqrt(_qnum(abs(al)))
        shift = ga - be * be / (4 * al)
        arg = expand(sa * (x + _qnum(u[0])))
        sp = (erfi if al > 0 else erf)(arg) * sqrt(pi)
        c = sol[m] * yc / 2
        if sa.kind == "number":
            c = c / Fraction(sa.to_python())
        else:
            sp = sp / sa
        if shift:
            sp = sp * exp(_qnum(shift))
        terms.append((c, ye * sp))
    elif dp <= 1:
        logs = [(c, a) for (g, kind, a), c in zip(rem, sol[m:]) if c and kind == "log"]
        if logs and len({abs(c) for c, _ in logs}) == 1:     # (log(x - 1) - log(x + 1)) as Mathematica groups them
            c0 = abs(logs[0][0])
            terms.append((c0 * yc, ye * sum(((1 if c > 0 else -1) * log(x - _qnum(a) if a else x) for c, a in logs),
                                            number(0))))
            rem = [r_ for r_ in rem if r_[1] != "log"]
        for (g, kind, a), c in zip(rem, sol[m:]):
            if not c:
                continue
            xa = x - _qnum(a) if a else x
            if kind == "log":
                sp = log(xa)
            else:
                lam, mu = p[1], p[0]
                sp = expIntegralEi(expand(_qnum(lam) * xa))
                if lam * a + mu:
                    sp = sp * exp(_qnum(lam * a + mu))
            terms.append((c * yc, ye * sp))
    if not terms:
        return None
    from math import gcd, lcm
    den = 1
    for c, _ in terms:
        den = lcm(den, c.denominator)
    g = 0
    for c, _ in terms:
        g = gcd(g, int(c * den))
    scale = Fraction(g, den)
    out = sum((_qnum(c / scale) * t for c, t in terms), number(0))
    return out


def _qnum(c):
    from fractions import Fraction
    c = Fraction(c)
    return number(c.numerator) if c.denominator == 1 else rational(c.numerator, c.denominator)


def _int_value(r: Expr) -> Expr:
    from .api import floor
    return floor(r)


def _numeric_zero(e: Expr, trials: int = 3) -> bool:
    """e vanishes at a few rational points chosen for its free symbols (certified balls, 30 digits): the
    check for solutions with special functions, whose identities the symbolic zero test does not know."""
    from .api import evaluate
    syms = sorted(free_symbols(e), key=str)
    pts = [rational(3, 7), rational(5, 11), rational(7, 13), rational(11, 17), rational(13, 19), rational(17, 23)]
    for t in range(trials):
        vals = {s: pts[(t + 2 * k) % len(pts)] + t for k, s in enumerate(syms)}
        try:
            v = evaluate(substitute(e, vals), backend="arb", digits=30)
        except Exception:  # noqa: BLE001 - a point where the expression is singular proves nothing
            return False
        if abs(complex(v)) > 1e-20:
            return False
    return True


def frobenius(eq, func, n: int = 6):
    """Series solutions sum a_k x^(k + s) + O(x^(n + s + 1)) about x = 0 of a linear ODE with polynomial
    coefficients, one per root s of the indicial equation (a_0 = 1). A root s whose recurrence meets a
    resonance with a nonzero right side needs a logarithmic solution and is skipped; a resonance with a
    zero right side leaves that coefficient free (set to 0)."""
    x = func.args[0]
    m = symbol("wsM")
    rec = power_recurrence(eq, func, m)
    if not rec:
        return []
    jmin = min(rec)
    out = []
    for s0 in _solve_for(rec[jmin], m):
        a = [number(1)]
        ok = True
        for K in range(1, n + 1):
            rhs = number(0)
            for j, cj in rec.items():
                if j > jmin and K + jmin - j >= 0:
                    rhs = rhs - a[K + jmin - j] * substitute(cj, {m: K + jmin - j + s0})
            lead = together(substitute(rec[jmin], {m: K + s0}))
            rhs = together(rhs)
            if lead == 0:
                if rhs != 0:
                    ok = False
                    break
                a.append(number(0))
            else:
                a.append(together(rhs / lead))
        if ok:
            out.append(sum((ak * x ** (k + s0) for k, ak in enumerate(a)), number(0)))
    return out


def _basis(roots, x, euler: bool):
    """Two independent solutions from the roots of the characteristic (or indicial) equation:
    exp(r x) (x^r for Euler-Cauchy); a double root adds a factor x (log x); complex conjugate
    roots alpha +- i beta give exp(alpha x) cos(beta x), exp(alpha x) sin(beta x) (with log x
    in place of x for Euler-Cauchy)."""
    from .api import I
    arg = log(x) if euler else x
    if len(roots) == 1 or together(roots[0] - roots[1]) == 0:
        r = roots[0]
        return [exp(r * arg), arg * exp(r * arg)]
    r1, r2 = roots
    re, im = together((r1 + r2) / 2), together((r1 - r2) / (2 * I))
    if not _has_I(re) and not _has_I(im) and _has_I(r1):
        return [exp(re * arg) * cos(im * arg), exp(re * arg) * sin(im * arg)]
    return [exp(r1 * arg), exp(r2 * arg)]


_NUMERIC_OK = _contextvars.ContextVar("wolfsymb_dsolve_numeric_ok", default=False)
_FINAL_FORM = _contextvars.ContextVar("wolfsymb_dsolve_final_form", default=False)


@_sf_scoped(fast=True)
def dsolve(eq, func, *conditions):
    """Solutions of an ordinary differential equation for an applied function y(x).

    First order: y' = G(x) (integration), linear (integrating factor), separable (with the
    implicit relation solved for y when it is rational in y or a combination of logarithms).
    Second order: y missing (reduction to first order in y'), linear with constant
    coefficients or of Euler-Cauchy type, Bessel (J, Y; I, K) and Airy equations (scaled and
    shifted arguments), polynomial coefficients with a polynomial solution (Legendre and the like,
    the second solution by reduction of order when it is elementary), with a right-hand side by
    variation of parameters. Solutions with special functions are checked numerically at rational
    points (their identities are beyond the symbolic zero test); see frobenius for series.
    Integration constants are C1, C2. Returns the solution (or a list when there are several
    branches); every solution is substituted back and checked. Conditions such as
    y(0) = 1 or (y'(x) /. x -> 0) = 0 (Equation objects or (lhs, rhs) pairs) fix the constants."""
    if isinstance(eq, (list, tuple)) or isinstance(func, (list, tuple)):
        from .linsys import solve_linear_system      # constant-coefficient linear systems (core plan C7b)
        eqs = list(eq) if isinstance(eq, (list, tuple)) else [eq]
        fs = list(func) if isinstance(func, (list, tuple)) else [func]
        conds = [c for cs in conditions for c in (cs if isinstance(cs, list) else [cs])]
        return solve_linear_system(eqs, fs, conds)
    expr = _as_zero_form(eq)
    if not isinstance(func, Expr) or func.kind != "call" or len(func.args) != 1:
        raise UnsupportedDomainError("dsolve: give the unknown as an applied function y(x)")
    x = func.args[0]
    from .risch import clear_hidden_zeros
    expr = clear_hidden_zeros(expr, x)      # coefficients that are zero through relations (log(4) - 2 log(2)): the order drops
    jets = _jets(expr, func, x)
    order = max(jets)
    syms = {k: symbol(f"wsY{k}") for k in jets}
    ej = expr
    for k in sorted(jets, reverse=True):
        ej = replace(ej, jets[k], syms[k])
    C1, C2 = _constants(2, free_symbols(expr))
    from .kovacic import VERIFIED
    from .odeclasses import DOMAINS
    VERIFIED.set(False)
    _NUMERIC_OK.set(False)
    _FINAL_FORM.set(False)
    DOMAINS.set({})
    if order == 1:
        y0, y1 = syms[0], syms[1]
        sols = []
        try:
            for G in _solve_for(ej, y1):
                sols.extend(_first_order(G, y0, x, C1))
        except UnsupportedDomainError as err:       # Riccati, exact, homogeneous, Clairaut, general Bernoulli (C7)
            from .odeclasses import first_order_fallback
            sols = first_order_fallback(ej, y0, y1, x, C1, func, err)
    elif order == 2:
        y2 = syms[2]
        if 0 not in syms or not _depends(ej, syms[0]):
            # y missing: first-order equation for v = y'
            v = symbol("wsV")
            e1 = substitute(ej, {syms[1]: v, y2: symbol("wsV1")}) if 1 in syms else None
            if e1 is None:
                sols = [integrate(integrate(g, x) + C1, x) + C2 for g in _solve_for(ej, y2)]
            else:
                sols = []
                for G in _solve_for(e1, symbol("wsV1")):
                    for vsol in _first_order(G, v, x, C1):
                        sols.append(integrate(vsol, x) + C2)
        else:
            y0, y1s = syms[0], syms.get(1, symbol("wsY1"))
            lin = [together(diff(ej, s)) for s in (y2, y1s, y0)]
            if any(_depends(l, s) for l in lin for s in (y0, y1s, y2)):
                raise UnsupportedDomainError("dsolve: nonlinear second-order equation")
            a, b, c = lin
            rhs = together(-substitute(ej, {y0: 0, y1s: 0, y2: 0}))
            sols = [_linear_second_order(a, b, c, rhs, x, C1, C2)]
    else:
        sol, consts = _linear_higher_order(ej, syms, x, order, free_symbols(expr))
        sols = [sol]
    out, doms = [], []
    for s in sols:
        cond = DOMAINS.get().get(str(s))
        if isinstance(s, Equation):                 # implicit solution, checked by implicit differentiation
            out.append(s)
            doms.append(cond)
            continue
        if VERIFIED.get():                          # Kovacic basis, checked in kovacic.py (integrals by the chain rule)
            out.append(s)
            doms.append(DOMAINS.get().get(str(s)))
            continue
        if _NUMERIC_OK.get():                       # polynomial basis + erf/Ei/log second solution: exact residual
            res = substitute_function(expr, func, s)  # in Q(x)(roots)[T] (integrate_fast.exact_zero), else numeric
            if exact_zero(res, x) or _numeric_zero(res):
                out.append(s)
                doms.append(cond)
                continue
        if not _FINAL_FORM.get():                   # (Clairaut's C x + f(C) and envelopes are already in final form)
            s = simplify_full(s, True)
        residual = substitute_function(expr, func, s)
        if _has_hypergeometric(s):                  # HG-11: numerical check at points inside |x| < 1
            from .hypergeom.recognize import residual_zero
            if not residual_zero(residual, x):
                raise UnsupportedDomainError(f"dsolve: the solution {s} could not be verified")
        elif not is_zero(residual):
            if is_zero(residual, positive=True):    # the identity needs x > 0 (logarithms, fractional powers)
                cond = _and_condition(cond, x)
            else:
                special = any(h in _core.to_text(s, "surface") for h in _SPECIAL_HEADS)
                if not (special and _numeric_zero(residual)):
                    raise UnsupportedDomainError(f"dsolve: the solution {s} could not be verified")
        out.append(s)
        doms.append(cond)
    _LAST_DOMAINS.set(doms)
    if conditions:
        conds = [c for cs in conditions for c in (cs if isinstance(cs, list) else [cs])]
        ints = {}
        if any("integral" in _names(s) for s in out if not isinstance(s, Equation)):
            out, ints = _integrals_to_placeholders(out, x)         # int_x0^x f: W(x0) = 0, W' = f
        from .odeclasses import impose_implicit
        imposed, err, doms2 = [], None, []
        for s, d0 in zip(out, doms):
            try:
                r = (_impose(s, func, conditions, consts if order > 2 else [C1, C2], d0, doms2, ints) if not isinstance(s, Equation)
                     else impose_implicit(s, func, conds))
            except UnsupportedDomainError as e_:       # a branch (one sign of a root) that cannot meet the conditions
                err = err or e_
                continue
            if isinstance(s, Equation):
                doms2.append(None)
            imposed.extend(r if isinstance(r, list) else [r])
        if not imposed:
            raise err
        out = imposed
        if ints:
            out = [_placeholders_to_integrals(o, ints, x, func, conditions) for o in out]
        _LAST_DOMAINS.set(doms2)
    return out[0] if len(out) == 1 else out


_LAST_DOMAINS = _cv_rational.ContextVar("wolfsymb_dsolve_last_domains", default=[])


def _and_condition(cond, x):
    from .api import function, gt
    pos = gt(x, 0)
    return pos if cond is None else function("and", 2)(cond, pos)


def dsolve_domains():
    """For the solutions returned by the last dsolve call (a list in the same order, also for a single solution):
    None when the solution is exact, else the condition (on x and the constants) under which it solves the equation:
    v > 0 for the real branch of a fractional power in Bernoulli and separable solutions, x > 0 where the exact
    zero test needs it."""
    return list(_LAST_DOMAINS.get())


def _integrals_to_placeholders(sols, x):
    from .api import function
    """The solutions with each integral(f, x) replaced by W_k(x), W_k a placeholder function (W_k(x0) = 0, W_k' = f
    once the lower limit is the point x0 of the conditions); also {name: f}."""
    ints, nodes = {}, {}
    for s in sols:
        if isinstance(s, Equation):
            continue
        for n in _core_nodes(s):
            if n.kind == "call" and n.name == "integral" and len(n.args) == 2 and n.args[1] == x and n not in nodes:
                nodes[n] = function(f"wsIntegral{len(nodes)}", 1)
                ints[f"wsIntegral{len(ints)}"] = n.args[0]
    out = []
    for s in sols:
        if not isinstance(s, Equation):
            for n, W in nodes.items():
                s = replace(s, n, W(x))
        out.append(s)
    return out, ints


def _resolve_placeholders(e, ints, x):
    """W_k(x0) -> 0 and the n-th derivative of W_k at a point -> the (n-1)-th derivative of f there."""
    for name, f in ints.items():
        for node, orders in list(_func_nodes(e, name).items()):
            n = orders[0]
            e = replace(e, node, number(0) if n == 0 else substitute(diff(f, x, n - 1), {x: node.args[0]}))
    return e


def _placeholders_to_integrals(s, ints, x, func, conditions):
    from .api import function
    """W_k(x) -> integral(f(t), t, x0, x), x0 the point of the conditions (all conditions must be at one point)."""
    pts = {n.args[0] for c in conditions for n in _func_nodes(_as_zero_form(c), func.name)}
    if len(pts) != 1:
        raise UnsupportedDomainError("dsolve: conditions at several points for a solution with an integral")
    x0 = next(iter(pts))
    t = symbol("t")
    if t in free_symbols(s) or any(t in free_symbols(f) for f in ints.values()):
        t = symbol("wsT")
    for name, f in ints.items():
        for node in list(_func_nodes(s, name)):
            s = replace(s, node, function("integral", 4)(substitute(f, {x: t}), t, x0, x))
    return s


def _solve_square_root_constant(e: Expr, C: Expr):
    """Candidate values of the constant C in e = 0 when C occurs under one square root r = sqrt(g(C)) (a separable or
    Bernoulli solution: y = sqrt(2 C1 + 2 x)). With R a symbol for r, e reduces modulo R^2 = g to a + b R (a, b rational
    in C), so R = -a/b and a^2 - b^2 g = 0 is a polynomial in C. The candidates still have to be checked by the
    caller (squaring can add a wrong sign)."""
    from .api import coefficients, numerator
    atoms = {}
    def visit(n, new):
        if n.kind == "pow" and _depends(n.args[0], C) and n.args[1] == rational(1, 2):
            atoms[n] = n
        return n
    _walk(e, visit, {})
    if len(atoms) != 1:
        raise UnsupportedDomainError("dsolve: the conditions cannot be solved for the constant")
    r = next(iter(atoms))
    g = r.args[0]
    R = symbol("wsSqrtConst")
    num = numerator(together(replace(e, r, R)))
    cs = coefficients(expand(num), R)
    a = b = number(0)
    for k, v in cs.items():                       # R^k = g^(k//2) R^(k%2)
        if k < 0:
            raise UnsupportedDomainError("dsolve: the conditions cannot be solved for the constant")
        if k % 2:
            b = b + v * g ** (k // 2)
        else:
            a = a + v * g ** (k // 2)
    return _solve_for(expand(a ** 2 - b ** 2 * g), C)


def _impose(sol: Expr, func: Expr, conditions, constants, cond=None, cond_out=None, ints=None):
    """sol with its integration constants fixed by the conditions (a linear system)."""
    from .algebra import solve_linear
    used = [c for c in constants if c in free_symbols(sol)]
    res = (lambda e: _resolve_placeholders(e, ints, x_)) if ints else (lambda e: e)
    x_ = func.args[0]
    eqs = [together(res(substitute_function(_as_zero_form(c), func, sol))) for c in conditions]
    if len(eqs) > len(used):
        raise UnsupportedDomainError("dsolve: more conditions than integration constants")
    unknowns = used[:len(eqs)]
    try:
        lin = solve_linear(eqs, unknowns)
        if cond_out is not None:
            cond_out.append(None if cond is None else substitute(cond, {c: lin[c] for c in unknowns}))
        return simplify_full(substitute(sol, {c: lin[c] for c in unknowns}), True)
    except UnsupportedDomainError:
        pass
    # constants in denominators or nonlinear (Bernoulli, separable solutions): clear denominators
    from .api import numerator
    nums = [numerator(together(e)) for e in eqs]
    if len(unknowns) == 1:
        try:
            values = [{unknowns[0]: r} for r in _solve_for(nums[0], unknowns[0])]
        except UnsupportedDomainError:
            values = [{unknowns[0]: r} for r in _solve_square_root_constant(eqs[0], unknowns[0])]
    else:
        from .solve import solve as poly_solve
        values = poly_solve(nums, unknowns).exact()
    outs = []
    x0 = None
    for c0 in conditions:
        nodes = list(_func_nodes(_as_zero_form(c0), func.name))
        if nodes:
            x0 = nodes[0].args[0]
            break
    for v in values:
        if cond is not None and x0 is not None:     # the branch of a fractional power must be the real one at x0
            from .odeclasses import holds
            if not holds(substitute(cond, v), {func.args[0]: x0}):
                continue
        s = simplify_full(substitute(sol, v), True)
        if all(is_zero(together(res(substitute_function(_as_zero_form(c), func, s)))) for c in conditions) and s not in outs:
            outs.append(s)
            if cond_out is not None:
                cond_out.append(None if cond is None else substitute(cond, v))
    if not outs:
        raise UnsupportedDomainError("dsolve: the conditions cannot be met by this solution")
    return outs[0] if len(outs) == 1 else outs


# ---------------------------------------------------------------- power series

def power_recurrence(eq, func, m=None):
    """For a linear ODE in y(x) with Laurent-polynomial coefficients: L[x^m] = sum_j c_j(m)
    x^(m + j). Returns {j: c_j(m)}. For y = sum_k a_k x^(k + s) the lowest j gives the
    indicial equation c_jmin(s) = 0, and with two shifts j0 < j1 the coefficients obey
    c_j1(k + s) a_k + c_j0(k + s + j1 - j0) a_(k + j1 - j0) = 0."""
    expr = _as_zero_form(eq)
    x = func.args[0]
    m = m if m is not None else symbol("m")
    L = substitute_function(expr, func, lambda t: t ** m)
    q = expand(together(L / x ** m))
    from .api import coefficients
    cs = coefficients(q, x)
    return {k: factor(v) for k, v in sorted(cs.items())}


def _I():
    from .api import I
    return I


def rootsum_limit(expr: Expr, x: Expr, point, direction: str = "both"):
    """The limit of an expression with rootSum terms depending on x (api.limit falls back to it): at +-oo the
    finite parts of the sums over the roots (log(x - t) at -oo takes the branch I pi (1 - 2 [Im t > 0])) and the
    log|x| parts combined with the rest; at a finite point each rootSum continuous there (its value matches the
    values just beside the point) is replaced by its value. None when not decided."""
    from .api import evaluate, rational
    expr = _as_expr(expr)
    if _is_inf(point):
        tok = _IN_RS_LIMIT.set(True)
        try:
            return _rootsum_limit(expr, x, point)
        finally:
            _IN_RS_LIMIT.reset(tok)
    point = _as_expr(point)
    sums = [n for n in _core_nodes(expr) if n.kind == "call" and n.name == "rootSum" and _depends(n, x)]
    if not sums:
        return None
    repl = {}
    for k, rs in enumerate(sums):
        try:
            v = substitute(rs, {x: point})
            c = complex(evaluate(v, backend="arb", digits=20))
            eps = rational(1, 10 ** 8)
            for side in (point - eps, point + eps):
                w = complex(evaluate(substitute(rs, {x: side}), backend="arb", digits=20))
                if abs(w - c) > 1e-5 * max(1.0, abs(c)):
                    return None
        except Exception:  # noqa: BLE001 - a root at the point (a pole or a logarithmic singularity)
            return None
        repl[rs] = (symbol(f"wsRootSumValue{k}"), v)
    from .api import replace
    e2 = expr
    for rs, (sym, _) in repl.items():
        e2 = replace(e2, rs, sym)
    w = limit(e2, x, point, direction) if _depends(e2, x) else e2
    if not isinstance(w, Expr):
        return None
    return substitute(w, {sym: v for sym, v in repl.values()})


from . import risch as _risch   # noqa: E402,F401 - loaded with the package: the first integral does not pay for the import
