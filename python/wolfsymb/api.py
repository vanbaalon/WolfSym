"""Public WolfSymb API (PLAN-V4 catalogue sections A, B and F, P0 subset).

Expressions are immutable and hash-consed; ``==`` compares L0 structure
(docs_external/semantics.md). Text input and output use the FacetIR projections:
Surface (``x^2 + sin(x)``), Strict, Core (S-expressions) and Object (JSON).
"""

from __future__ import annotations

import random
import time as _time
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable, Mapping

from . import _core
from ._core import Context, Expr, FunctionHead
from .errors import (
    AssumptionError,
    NumericalPrecisionError,
    DivisionByZeroError,
    ExpansionBudgetExceeded,
    NodeBudgetExceeded,
    UnsupportedDomainError,
    WolfSymbError,
)

# --------------------------------------------------------------------- Unknown


class _UnknownType:
    """Tri-state "don't know" (PLAN-V4 §3.3). ``bool(Unknown)`` raises."""

    _instance = None

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __bool__(self):
        raise TypeError("Unknown has no truth value; test with `is True` / `is Unknown`")

    def __repr__(self):
        return "Unknown"

    def __reduce__(self):
        return (_UnknownType, ())


Unknown = _UnknownType()

# --------------------------------------------------------------------- contexts and budgets


def context(characteristic: int = 0, **conventions: str) -> Context:
    """The immutable context with these settings (idempotent, catalogue 005).

    ``characteristic=p`` (a word-size prime): the polynomial layer (expand, together,
    cancel, factor, gcd_poly, solve_linear) works over F_p by default for expressions of
    this context; constructors still do exact arithmetic over Q(i)."""
    return _core.make_context(characteristic, {k: str(v) for k, v in conventions.items()})


def default_context() -> Context:
    return _core.default_context()


@dataclass(frozen=True)
class Budget:
    """Immutable resource budget (catalogue 006). ``None`` means unlimited."""

    terms: int | None = None
    seconds: float | None = None
    nodes: int | None = None


def _accepts_budget(fn):
    """Adds ``budget=Budget(seconds=s)`` to fn: the call runs under a cooperative time limit
    (TimeBudgetExceeded when it is exceeded; interrupt_all() stops it as well)."""
    import functools

    @functools.wraps(fn)
    def wrapper(*args, budget: "Budget | None" = None, **kwargs):
        if budget is not None and budget.seconds is not None:
            with time_limit(budget.seconds):
                return _check_nodes(fn(*args, **kwargs), budget)
        return _check_nodes(fn(*args, **kwargs), budget)

    return wrapper


def _check_nodes(result, budget):
    """Budget.nodes bounds the size of a result: more distinct DAG nodes raise NodeBudgetExceeded
    (its .partial is the result). The check is on the result, not on intermediate expressions."""
    if budget is not None and budget.nodes is not None and isinstance(result, Expr):
        unique = _core.node_stats(result)[0]
        if unique > budget.nodes:
            err = NodeBudgetExceeded(f"the result has {unique} distinct nodes (budget {budget.nodes})")
            err.partial = result
            raise err
    return result


def budget(terms: int | None = None, seconds: float | None = None, nodes: int | None = None) -> Budget:
    return Budget(terms=terms, seconds=seconds, nodes=nodes)


# --------------------------------------------------------------------- atoms


def _ctx(context: Context | None) -> Context:
    return context if context is not None else _core.default_context()


def _assumption_bits(assumptions: Mapping[str, bool]) -> int:
    table = _core.assumption_bits()
    bits = 0
    for key, value in assumptions.items():
        if key not in table:
            raise AssumptionError(f"unknown assumption '{key}'; known: {', '.join(sorted(table))}")
        if value is not True:
            raise AssumptionError(f"assumption '{key}' must be True (negated assumptions are not supported yet)")
        bits |= table[key]
    return bits


def symbol(name: str, context: Context | None = None, **assumptions: bool) -> Expr:
    """Scalar symbol identified by (name, assumptions, context) (catalogue 001)."""
    return _core.symbol(name, _assumption_bits(assumptions), _ctx(context))


def symbols(names: str, context: Context | None = None, **assumptions: bool) -> tuple[Expr, ...]:
    """Several symbols, order preserved (catalogue 002): ``x, y = symbols("x y")``."""
    parts = [p for p in names.replace(",", " ").split() if p]
    return tuple(symbol(p, context, **assumptions) for p in parts)


def add(*terms, context: Context | None = None) -> Expr:
    """Sum of many terms in one step (Python's sum() adds one term at a time)."""
    if len(terms) == 1 and not isinstance(terms[0], (Expr, int)):
        terms = tuple(terms[0])
    return _core.add_n([_as_expr(t, context) for t in terms], context)


def mul(*factors, context: Context | None = None) -> Expr:
    """Product of many factors in one step."""
    if len(factors) == 1 and not isinstance(factors[0], (Expr, int)):
        factors = tuple(factors[0])
    return _core.mul_n([_as_expr(f, context) for f in factors], context)


def rational(p: int, q: int = 1, context: Context | None = None) -> Expr:
    """Normalised exact fraction (catalogue 003)."""
    return _core.rational(p, q, _ctx(context))


def number(value, context: Context | None = None) -> Expr:
    """Exact number from a Python int or Fraction."""
    return _core.number(value, _ctx(context))


def function(name: str, arity: int, context: Context | None = None) -> FunctionHead:
    """Typed function head (catalogue 004); re-declaring with the same arity is idempotent."""
    return _core.function(name, arity, _ctx(context))


def _as_expr(x, context: Context | None = None) -> Expr:
    if isinstance(x, Expr):
        return x
    return _core.number(x, _ctx(context))


def _builtin(name: str):
    def f(x):
        x = _as_expr(x)
        return _core.builtin_function(name, x.context)(x)

    f.__name__ = name
    f.__doc__ = f"The built-in function {name}."
    return f


exp = _builtin("exp")
log = _builtin("log")
sin = _builtin("sin")
cos = _builtin("cos")
tan = _builtin("tan")
sinh = _builtin("sinh")
cosh = _builtin("cosh")
tanh = _builtin("tanh")
asin = _builtin("asin")
acos = _builtin("acos")
atan = _builtin("atan")
asinh = _builtin("asinh")
acosh = _builtin("acosh")
atanh = _builtin("atanh")
# Reciprocal trigonometric and hyperbolic functions (Mathematica Sec, Csc, Cot, Sech, Csch, Coth): heads of their own,
# not rewritten to 1/cos(x) etc. when built; integrate, trig_to_exp and the zero test go through sin and cos.
sec = _builtin("sec")
csc = _builtin("csc")
cot = _builtin("cot")
sech = _builtin("sech")
csch = _builtin("csch")
coth = _builtin("coth")
sec.__doc__ = "The secant sec(z) = 1/cos(z) (meromorphic; poles at pi/2 + k pi)."
csc.__doc__ = "The cosecant csc(z) = 1/sin(z) (meromorphic; poles at k pi)."
cot.__doc__ = "The cotangent cot(z) = cos(z)/sin(z) (meromorphic; poles at k pi)."
sech.__doc__ = "The hyperbolic secant sech(z) = 1/cosh(z)."
csch.__doc__ = "The hyperbolic cosecant csch(z) = 1/sinh(z)."
coth.__doc__ = "The hyperbolic cotangent coth(z) = cosh(z)/sinh(z)."
_gamma1 = _builtin("Gamma")


def gamma(a, z=None, z1=None):
    """gamma(a) = Gamma(a); gamma(a, z) the upper incomplete Gamma(a, z) = int_z^inf t^(a-1) exp(-t) dt (Mathematica
    Gamma[a, z], principal branch, cut z in (-inf, 0]); gamma(a, z0, z1) = Gamma(a, z0) - Gamma(a, z1). FacetIR head
    Gamma (parse and scripts read gamma(...) as Gamma(...); a bare `gamma` stays a symbol)."""
    if z is None:
        return _gamma1(a)
    args = [a, z] if z1 is None else [a, z, z1]
    ctx = next((v.context for v in args if isinstance(v, Expr)), None)
    es = [_as_expr(v, ctx) for v in args]
    up = lambda lo: _core.builtin_function("Gamma", es[0].context, 2)(es[0], lo)
    return up(es[1]) if z1 is None else up(es[1]) - up(es[2])
_zeta1 = _builtin("zeta")


def zeta(*s):
    """zeta(s): the Riemann zeta function; zeta(s1, ..., sk) with k >= 2: the
    multiple zeta value sum_{n1 > ... > nk >= 1} prod_j n_j^(-s_j) (negative indices:
    alternating slots, see mzv)."""
    if len(s) == 1:
        return _zeta1(s[0])
    if not s:
        raise TypeError("zeta needs at least one argument")
    ctx = next((a.context for a in s if isinstance(a, Expr)), None)
    args = [_as_expr(a, ctx) for a in s]
    return _core.function("mzv", -1, args[0].context)(*args)


@_accepts_budget
def zeta_reduce(e, even_basis: str = "pi", regularization: str | None = None, T=None) -> Expr:
    """Reduce every multiple zeta value in e (an expression or a series) to the basis (FacetIR zetaReduce).

    Uses all double shuffle relations, Hoffman's relation and duality, weight by
    weight (up to zeta_max_weight(), 20 by default); the result is a polynomial in pi^2 (or zeta(2) with
    even_basis="zeta") and the irreducibles zeta(3), zeta(5), zeta(5, 3), ...
    Alternating (Euler) sums such as mzv(-1) or zeta(-2, 1) are reduced up to
    weight 8 in a basis containing log(2); then every value in e uses that basis.

    Divergent words (s1 = 1, the largest summation index) are refused (E_ETA_DIVERGENT) unless
    `regularization` is "stuffle" (harmonic, zeta(1) = T; T = EulerGamma, the default, is the eta
    convention of dropping log N) or "shuffle" (iterated integrals, zeta(1) = T; T = 0 by default).
    """
    if isinstance(e, _core.Series):
        return e.map_coefficients(lambda c: zeta_reduce(c, even_basis, regularization, T))
    if isinstance(e, SeriesSum):
        return SeriesSum([zeta_reduce(part, even_basis, regularization, T) for part in e.parts])
    if regularization is None:
        return _core.zeta_reduce(_as_expr(e), even_basis)
    x = _as_expr(e)
    if T is None:
        T = _core.constant("EulerGamma", x.context) if regularization == "stuffle" else 0
    return _core.zeta_reduce_regularized(x, regularization, _as_expr(T, x.context), even_basis)


def zeta_basis(weight: int, alternating: bool = False) -> list:
    """The irreducible MZVs (as index tuples) of weight <= `weight` used by zeta_reduce;
    alternating=True gives the basis of Euler sums (negative index = alternating slot)."""
    gens = _core.zeta_generators(weight, 2 if alternating else 1)  # every generator loaded so far
    return [tuple(w) for w in gens if sum(map(abs, w)) <= weight]


def mzv(*s):
    """The multiple zeta value sum_{n1 > ... > nk >= 1} prod_j sigma_j^(n_j) n_j^(-|s_j|), where a
    negative index s_j gives the alternating sign sigma_j = -1 (Euler sums): mzv(-1) = -log 2.
    Unlike zeta(s), a single negative index is the alternating sum, not the Riemann zeta function."""
    if not s:
        raise TypeError("mzv needs at least one index")
    ctx = next((a.context for a in s if isinstance(a, Expr)), None)
    args = [_as_expr(a, ctx) for a in s]
    return _core.function("mzv", -1, args[0].context)(*args)


def eta(x, *s):
    """eta(u, s1, ..., sk): the eta function sum_{n1 > ... > nk >= 0} prod_j z_j^(n_j) (u + i n_j)^(-|s_j|)
    with z_j = -1 for a negative index (a twisted slot); eta(u) = 1. See wolfsymb.eta for the algebra."""
    x = _as_expr(x)
    args = [x] + [_as_expr(a, x.context) for a in s]
    return _core.function("eta", -1, x.context)(*args)


def hpl(x, *m):
    """hpl(x, m1, ..., mk): the harmonic polylogarithm H(m1, ..., mk; x)
    (Remiddi–Vermaseren letters -1, 0, 1, or Maitre's m-notation, stored in
    a-notation). Printed in Mathematica syntax as HPL[{m1, ..., mk}, x]; on the
    cut x > 1 the value is read at x + i0. See wolfsymb.polylog for numerics."""
    x = _as_expr(x)
    args = [x] + [_as_expr(a, x.context) for a in m]
    return _core.function("hpl", -1, x.context)(*args)


def mpl(y, *a):
    """mpl(y, a1, ..., an): Goncharov's multiple polylogarithm G(a1, ..., an; y),
    the iterated integral along the straight line from 0 to y (a letter on that
    segment is passed as for y + i0). Printed as G[{a1, ..., an}, y]."""
    y = _as_expr(y)
    args = [y] + [_as_expr(b, y.context) for b in a]
    return _core.function("mpl", -1, y.context)(*args)


# Complex projections, modulus, phase (GFX-CORE-001). Not holomorphic: derivatives need a real
# variable (symbol(..., real=True)), otherwise they stay unevaluated. arg is the principal value in
# (-pi, pi], arg(-1) = pi; arg(0) and atan2(0, 0) are undefined (UndefinedValueError when evaluated).
re = _builtin("re")
im = _builtin("im")
conjugate = _builtin("conjugate")
modulus = _builtin("abs")  # exported as wolfsymb.abs and wolfsymb.modulus
arg = _builtin("arg")


def atan2(y, x):
    """The angle of the point (x, y) in (-pi, pi], for real y and x; y first (as C's atan2;
    Mathematica's ArcTan[x, y] takes x first)."""
    y = _as_expr(y)
    x = _as_expr(x, y.context)
    return _core.builtin_function("atan2", y.context)(y, x)


# Real scalar helpers (GFX-CORE-003): real arguments (a non-real number raises). Exact on rationals and
# integer-assumed symbols; in Arb a value next to a jump is decided at higher precision, never guessed.
# Derivatives stay unevaluated derivative heads (no zero derivative across a jump); no series.
floor = _builtin("floor")
ceil = _builtin("ceil")
truncate = _builtin("truncate")
roundEven = _builtin("round")       # exported as wolfsymb.round (ties to even, as Mathematica's Round)
fractionalPart = _builtin("fractionalPart")
sign = _builtin("sign")
unitStep = _builtin("unitStep")
floor.__doc__ = "The greatest integer <= x."
ceil.__doc__ = "The least integer >= x."
truncate.__doc__ = "x rounded towards 0 (Mathematica's IntegerPart)."
roundEven.__doc__ = "The nearest integer to x, ties to even (round(5/2) = 2, as Mathematica's Round)."
fractionalPart.__doc__ = "x - truncate(x), with the sign of x (as Mathematica's FractionalPart)."
sign.__doc__ = "The sign -1, 0 or 1 of a real x (not the phase of a complex number)."
unitStep.__doc__ = "0 for x < 0, 1 for x >= 0 (as Mathematica's UnitStep)."


def _minmax(name: str, args):
    if not args:
        raise TypeError(f"{name} needs at least one argument")
    ctx = next((a.context for a in args if isinstance(a, Expr)), None)
    return _core.function(name, -1, _ctx(ctx))(*[_as_expr(a, ctx) for a in args])


def minimum(*args):
    """min(a1, ..., an) of real values: flattened, numbers reduced, duplicates dropped (wolfsymb.min)."""
    return _minmax("min", args)


def maximum(*args):
    """max(a1, ..., an) of real values (wolfsymb.max)."""
    return _minmax("max", args)


def clamp(x, lo, hi):
    """min(max(x, lo), hi), as Mathematica's Clip[x, {lo, hi}]."""
    return minimum(maximum(x, lo), hi)


def discontinuities(e, x) -> list:
    """The places where e may jump or have a kink as a function of the real variable x, as predicates
    that hold on them: floor(f) and its relatives give eq(fractionalPart(f), 0) (f an integer), round
    gives eq(fractionalPart(f + 1/2), 0), sign and unitStep give eq(f, 0), min/max give eq(a, b) for
    each pair, piecewise its conditions' boundaries eq(a, b). Only the parts that depend on x are listed;
    the list is a superset (a listed place need not be a jump)."""
    e = _as_expr(e)
    x = _as_expr(x, e.context)
    out, seen = [], set()

    def add(c):
        if c not in seen and c != false:
            seen.add(c)
            out.append(c)

    stack, visited = [e], set()
    while stack:
        n = stack.pop()
        if n in visited:
            continue
        visited.add(n)
        stack.extend(n.args)
        if n.kind != "call" or x not in _core.free_symbols(n):
            continue
        a = n.args
        if n.name in ("floor", "ceil", "truncate", "fractionalPart"):
            add(eq(fractionalPart(a[0]), 0))
        elif n.name == "round":
            add(eq(fractionalPart(a[0] + rational(1, 2)), 0))
        elif n.name in ("sign", "unitStep"):
            add(eq(a[0], 0))
        elif n.name in ("min", "max"):
            for i in range(len(a)):
                for j in range(i + 1, len(a)):
                    add(eq(a[i], a[j]))
        elif n.name in ("lt", "le", "eq", "ne"):
            add(eq(a[0], a[1]))
    return out


# Predicates and piecewise (GFX-CORE-002). Constructors, not Python operators: == on expressions stays
# structural equality, and bool() of an undecided predicate is never taken silently.
def _binary_builtin(name: str, swap: bool = False):
    def f(a, b):
        a = _as_expr(a) if isinstance(a, Expr) or not isinstance(b, Expr) else _as_expr(a, b.context)
        b = _as_expr(b, a.context)
        if swap:
            a, b = b, a
        return _core.builtin_function(name, a.context)(a, b)
    return f


lt = _binary_builtin("lt")
le = _binary_builtin("le")
gt = _binary_builtin("lt", swap=True)    # a > b is lt(b, a)
ge = _binary_builtin("le", swap=True)    # a >= b is le(b, a)
eq = _binary_builtin("eq")
ne = _binary_builtin("ne")
lt.__doc__ = "a < b for real values (ordering a non-real value is an error)."
le.__doc__ = "a <= b for real values."
gt.__doc__ = "a > b, stored as lt(b, a)."
ge.__doc__ = "a >= b, stored as le(b, a)."
eq.__doc__ = "The predicate a = b (structural equality of expressions is ==)."
ne.__doc__ = "The predicate a != b."


def not_(c):
    """Logical negation of a predicate."""
    c = _as_expr(c)
    return _core.builtin_function("not", c.context)(c)


def _logic(name: str, conditions):
    conditions = [_as_expr(c) for c in conditions]
    ctx = conditions[0].context if conditions else None
    return _core.function(name, -1, _ctx(ctx))(*conditions)


def and_(*conditions):
    """Conjunction (flattened, sorted, true dropped; no condition gives true)."""
    return _logic("and", conditions)


def or_(*conditions):
    """Disjunction (flattened, sorted, false dropped; no condition gives false)."""
    return _logic("or", conditions)


def piecewise(pairs, default=0):
    """piecewise([(value, condition), ...], default): the first branch whose condition holds, else the
    default (0 when not given, as Mathematica's Piecewise). Only the chosen branch is evaluated."""
    pairs = list(pairs)
    exprs = []
    for v, c in pairs:
        exprs += [v, c]
    exprs.append(default)
    ctx = next((e.context for e in exprs if isinstance(e, Expr)), None)
    return _core.function("piecewise", -1, _ctx(ctx))(*[_as_expr(e, ctx) for e in exprs])


true = _core.builtin_function("true", None)()
false = _core.builtin_function("false", None)()


def truth(predicate, substitutions: Mapping | None = None, digits: int = 30):
    """True, False or Unknown: the value of a predicate after substituting. Exact first (the
    constructors fold numbers), then certified ball arithmetic; equality of distinct exact constants
    by the exact zero test; symbols left over, values on a boundary or undecidable equality give
    Unknown. Ordering a non-real value raises."""
    e = _as_expr(predicate)
    if substitutions:
        e = substitute(e, substitutions)
    if e == true or e == _core.builtin_function("true", e.context)():
        return True
    if e == false or e == _core.builtin_function("false", e.context)():
        return False
    if _core.free_symbols(e):
        return Unknown
    t = _core.truth_arb(e, digits)
    if t >= 0:
        return bool(t)
    if e.kind == "call" and e.name in ("eq", "ne") and len(e.args) == 2:
        d = e.args[0] - e.args[1]
        z = _core.constant_is_zero(d)
        if z is None:
            from .calculus import zero_test   # radicals reduced modulo their relations (denesting)
            ok, trust = zero_test(d)
            z = True if (ok is True and trust == "canonical") else None
        if z is not None:
            return z if e.name == "eq" else not z
    return Unknown


def polygamma(n, x):
    x = _as_expr(x)
    return _core.builtin_function("polygamma", x.context)(_as_expr(n, x.context), x)


# Special functions (GFX-CORE-008), Mathematica's conventions: Bessel functions take (nu, z),
# ellipticK/ellipticE the parameter m (not the modulus k = sqrt(m)), expIntegralE (n, z). Certified
# values by Arb (acb_hypgeom, acb_elliptic); real C code only for erf, erfc and integer-order J/Y.
erf = _builtin("erf")
erfc = _builtin("erfc")
airyAi = _builtin("airyAi")
airyBi = _builtin("airyBi")
airyAiPrime = _builtin("airyAiPrime")
airyBiPrime = _builtin("airyBiPrime")
ellipticK = _builtin("ellipticK")
expIntegralEi = _builtin("expIntegralEi")


def _arity_builtin(name: str, doc: str):
    # a built-in taking all its arguments in one context; names shared by arity (ellipticE, ellipticPi)
    def f(*args):
        ctx = next((a.context for a in args if isinstance(a, Expr)), None)
        xs = [_as_expr(a, ctx) for a in args]
        return _core.builtin_function(name, xs[0].context, len(xs))(*xs)
    f.__name__, f.__doc__ = name, doc
    return f


# Elliptic integrals (integration plan P1), Mathematica's conventions: parameter m = k^2, amplitude phi.
ellipticE = _arity_builtin("ellipticE", "ellipticE(m): the complete elliptic integral E(m), cut m in (1, inf); "
                                        "ellipticE(phi, m) = int_0^phi sqrt(1 - m sin^2 t) dt (Mathematica EllipticE).")
ellipticF = _arity_builtin("ellipticF", "ellipticF(phi, m) = int_0^phi dt / sqrt(1 - m sin^2 t) (Mathematica EllipticF).")
ellipticPi = _arity_builtin("ellipticPi", "ellipticPi(n, m) = Pi(n|m), complete; ellipticPi(n, phi, m) = int_0^phi dt / "
                                          "((1 - n sin^2 t) sqrt(1 - m sin^2 t)) (Mathematica EllipticPi).")
carlsonRF = _arity_builtin("carlsonRF", "Carlson's R_F(x, y, z) = 1/2 int_0^inf dt / sqrt((t+x)(t+y)(t+z)).")
carlsonRD = _arity_builtin("carlsonRD", "Carlson's R_D(x, y, z) = R_J(x, y, z, z).")
carlsonRJ = _arity_builtin("carlsonRJ", "Carlson's R_J(x, y, z, p) = 3/2 int_0^inf dt / ((t+p) sqrt((t+x)(t+y)(t+z))).")
carlsonRC = _arity_builtin("carlsonRC", "Carlson's R_C(x, y) = R_F(x, y, y).")
carlsonRG = _arity_builtin("carlsonRG", "Carlson's R_G(x, y, z), the symmetric integral of the second kind.")
jacobiSN = _arity_builtin("jacobiSN", "The Jacobi function sn(u|m), parameter m (Mathematica JacobiSN[u, m]).")
jacobiCN = _arity_builtin("jacobiCN", "The Jacobi function cn(u|m).")
jacobiDN = _arity_builtin("jacobiDN", "The Jacobi function dn(u|m).")
jacobiAmplitude = _arity_builtin("jacobiAmplitude", "The amplitude am(u|m), inverse of ellipticF in its first argument; "
                                                    "for real m < 1 continuous along real u.")
weierstrassP = _arity_builtin("weierstrassP", "The Weierstrass function p(u; g2, g3) (Mathematica WeierstrassP[u, {g2, g3}]).")
weierstrassPPrime = _arity_builtin("weierstrassPPrime", "p'(u; g2, g3), with p'^2 = 4 p^3 - g2 p - g3.")
weierstrassZeta = _arity_builtin("weierstrassZeta", "The Weierstrass zeta function, zeta' = -p.")
weierstrassSigma = _arity_builtin("weierstrassSigma", "The Weierstrass sigma function, sigma'/sigma = zeta.")


# Legendre functions, Mathematica's LegendreP/LegendreQ: (n, x), (n, m, x), (n, m, type, x); type 1 (default),
# 2 (Ferrers: cuts (-inf, -1), (1, inf)), 3 (Hobson: cut (-inf, 1)). Arb's acb_hypgeom_legendre_p/q.
def _legendre(name: str, doc: str):
    def f(n, *rest, type=None):
        xs = list(rest)
        if type is not None:
            if len(xs) == 1:
                xs = [0] + xs
            if len(xs) != 2:
                raise TypeError(f"{name}: 'type' goes with (n, x) or (n, m, x), not with the 4-argument form")
            xs = [xs[0], type, xs[1]]
        args = [n] + xs
        ctx = next((a.context for a in args if isinstance(a, Expr)), None)
        es = [_as_expr(a, ctx) for a in args]
        return _core.builtin_function(name, es[0].context, len(es))(*es)
    f.__name__, f.__doc__ = name, doc
    return f


legendreP = _legendre("legendreP", "The Legendre function of the first kind P_n(x), the associated P_n^m(x) and "
                                   "legendreP(n, m, type, x) (Mathematica LegendreP; type 1 default, 2 Ferrers, 3 Hobson).")
legendreQ = _legendre("legendreQ", "The Legendre function of the second kind Q_n(x), the associated Q_n^m(x) and "
                                   "legendreQ(n, m, type, x) (Mathematica LegendreQ; type 1 default, 2 Ferrers, 3 Hobson).")


def _order_builtin(name: str, doc: str):
    def f(nu, z):
        z = _as_expr(z) if isinstance(z, Expr) or not isinstance(nu, Expr) else _as_expr(z, nu.context)
        return _core.builtin_function(name, z.context)(_as_expr(nu, z.context), z)
    f.__name__, f.__doc__ = name, doc
    return f


besselJ = _order_builtin("besselJ", "The Bessel function J_nu(z) (Mathematica BesselJ[nu, z]); cut z in (-inf, 0] for non-integer nu.")
besselY = _order_builtin("besselY", "The Bessel function Y_nu(z); cut z in (-inf, 0].")
besselI = _order_builtin("besselI", "The modified Bessel function I_nu(z); cut z in (-inf, 0] for non-integer nu.")
besselK = _order_builtin("besselK", "The modified Bessel function K_nu(z); cut z in (-inf, 0].")
expIntegralE = _order_builtin("expIntegralE", "The exponential integral E_n(z) = int_1^inf exp(-z t) t^(-n) dt (Mathematica ExpIntegralE[n, z]); cut z in (-inf, 0].")
parabolicCylinderD = _order_builtin("parabolicCylinderD", "Weber's parabolic cylinder function D_nu(z) (Mathematica ParabolicCylinderD[nu, z]; DLMF 12, D_nu = U(-nu-1/2, .)); entire in z.")
gammaRegularized = _order_builtin("gammaRegularized", "The regularized upper incomplete gamma function Q(a, z) = Gamma(a, z)/Gamma(a) (Mathematica GammaRegularized[a, z]; entire in a, cut z in (-inf, 0]).")
erf.__doc__ = "The error function 2/sqrt(pi) int_0^z exp(-t^2) dt (entire)."
erfc.__doc__ = "1 - erf(z) (entire)."
airyAi.__doc__ = "The Airy function Ai(z) (entire); airyAiPrime is Ai'(z)."
airyBi.__doc__ = "The Airy function Bi(z) (entire); airyBiPrime is Bi'(z)."
ellipticK.__doc__ = "The complete elliptic integral K(m), parameter m (Mathematica EllipticK[m]); cut m in [1, inf)."
expIntegralEi.__doc__ = "The exponential integral Ei(z) = -PV int_{-z}^inf exp(-t)/t dt; cut z in (-inf, 0)."

# Special-function answers of integration (plan P7), Mathematica's conventions; values by Arb.
sinIntegral = _builtin("sinIntegral")
cosIntegral = _builtin("cosIntegral")
sinhIntegral = _builtin("sinhIntegral")
coshIntegral = _builtin("coshIntegral")
logIntegral = _builtin("logIntegral")
erfi = _builtin("erfi")
fresnelS = _builtin("fresnelS")
fresnelC = _builtin("fresnelC")
polyLog = _order_builtin("polyLog", "The polylogarithm Li_s(z) = sum_{k>=1} z^k/k^s (Mathematica PolyLog[s, z]); "
                                    "polyLog(2, z) is the dilogarithm; cut z in [1, inf).")
sinIntegral.__doc__ = "The sine integral Si(z) = int_0^z sin(t)/t dt (entire)."
cosIntegral.__doc__ = "The cosine integral Ci(z) = EulerGamma + log(z) + int_0^z (cos(t) - 1)/t dt; cut z in (-inf, 0]."
sinhIntegral.__doc__ = "The hyperbolic sine integral Shi(z) = int_0^z sinh(t)/t dt (entire)."
coshIntegral.__doc__ = "The hyperbolic cosine integral Chi(z) = EulerGamma + log(z) + int_0^z (cosh(t) - 1)/t dt; cut z in (-inf, 0]."
logIntegral.__doc__ = "The logarithmic integral li(z) = Ei(log z) (principal value across z = 1); cut z in (-inf, 0]."
erfi.__doc__ = "The imaginary error function erfi(z) = -I erf(I z) = 2/sqrt(pi) int_0^z exp(t^2) dt (entire)."
fresnelS.__doc__ = "The Fresnel integral S(z) = int_0^z sin(pi t^2/2) dt (entire)."
fresnelC.__doc__ = "The Fresnel integral C(z) = int_0^z cos(pi t^2/2) dt (entire)."

# Hypergeometric functions (HG-01, docs/hypergeom-contract.md), Mathematica's names, argument order and
# principal values; certified values by Arb (acb_hypgeom). The regularized forms divide by prod Gamma(b_j)
# and are finite at the lower-parameter poles where the ordinary functions raise errors.ParameterPole.
hypergeometric0F1 = _arity_builtin("hypergeometric0F1", "The confluent hypergeometric limit function 0F1(; b; z) = "
                                   "sum_k z^k / ((b)_k k!) (Mathematica Hypergeometric0F1[b, z]); entire in z.")
hypergeometric0F1Regularized = _arity_builtin("hypergeometric0F1Regularized", "0F1(; b; z)/Gamma(b), entire in b and z "
                                              "(Mathematica Hypergeometric0F1Regularized[b, z]).")
hypergeometric1F1 = _arity_builtin("hypergeometric1F1", "Kummer's function M(a, b, z) = 1F1(a; b; z) = sum_k (a)_k z^k / "
                                   "((b)_k k!) (Mathematica Hypergeometric1F1[a, b, z]); entire in z.")
hypergeometric1F1Regularized = _arity_builtin("hypergeometric1F1Regularized", "1F1(a; b; z)/Gamma(b), entire in a, b, z "
                                              "(Mathematica Hypergeometric1F1Regularized[a, b, z]).")
hypergeometricU = _arity_builtin("hypergeometricU", "Tricomi's confluent hypergeometric function U(a, b, z) "
                                 "(Mathematica HypergeometricU[a, b, z]); cut z in (-inf, 0].")
hypergeometric2F1 = _arity_builtin("hypergeometric2F1", "Gauss's hypergeometric function 2F1(a, b; c; z) = sum_k (a)_k "
                                   "(b)_k z^k / ((c)_k k!) (Mathematica Hypergeometric2F1[a, b, c, z]); cut z in (1, inf).")
hypergeometric2F1Regularized = _arity_builtin("hypergeometric2F1Regularized", "2F1(a, b; c; z)/Gamma(c), entire in the "
                                              "parameters (Mathematica Hypergeometric2F1Regularized[a, b, c, z]).")


def _pfq(name, a_list, b_list, z):
    a_list, b_list = list(a_list), list(b_list)
    ctx = next((v.context for v in [*a_list, *b_list, z] if isinstance(v, Expr)), None)
    args = [_as_expr(v, ctx) for v in [len(a_list), len(b_list), *a_list, *b_list, z]]
    return _core.function(name, -1, args[0].context)(*args)


def hypergeometricPFQ(a_list, b_list, z):
    """The generalized hypergeometric function pFq(a1..ap; b1..bq; z) = sum_k prod (a_i)_k / prod (b_j)_k z^k/k!
    (Mathematica HypergeometricPFQ[{a..}, {b..}, z]). Stored as the variadic head hypergeometricPFQ(p, q, a.., b.., z);
    (p, q) = (0, 1), (1, 1), (2, 1) give the fixed heads 0F1, 1F1, 2F1."""
    return _pfq("hypergeometricPFQ", a_list, b_list, z)


def hypergeometricPFQRegularized(a_list, b_list, z):
    """pFq(a; b; z)/prod Gamma(b_j), finite at the lower-parameter poles (Mathematica HypergeometricPFQRegularized)."""
    return _pfq("hypergeometricPFQRegularized", a_list, b_list, z)


# Appell's double hypergeometric functions (Mathematica AppellF1..AppellF4, argument order as Mathematica). Values:
# the double series with a certified tail bound near the origin, elsewhere the certified Pfaffian continuation of
# wolfsymb.hypergeom (radial path from the origin: the principal sheet).
appellF1 = _arity_builtin("appellF1", "Appell F1(a; b1, b2; c; x, y) = sum (a)_{m+n} (b1)_m (b2)_n / ((c)_{m+n} m! n!) "
                                      "x^m y^n (Mathematica AppellF1[a, b1, b2, c, x, y]); cuts x, y in (1, inf).")
appellF2 = _arity_builtin("appellF2", "Appell F2(a; b1, b2; c1, c2; x, y) = sum (a)_{m+n} (b1)_m (b2)_n / ((c1)_m (c2)_n "
                                      "m! n!) x^m y^n (Mathematica AppellF2[a, b1, b2, c1, c2, x, y]).")
appellF3 = _arity_builtin("appellF3", "Appell F3(a1, a2; b1, b2; c; x, y) = sum (a1)_m (a2)_n (b1)_m (b2)_n / ((c)_{m+n} "
                                      "m! n!) x^m y^n (Mathematica AppellF3[a1, a2, b1, b2, c, x, y]).")
appellF4 = _arity_builtin("appellF4", "Appell F4(a, b; c1, c2; x, y) = sum (a)_{m+n} (b)_{m+n} / ((c1)_m (c2)_n m! n!) "
                                      "x^m y^n (Mathematica AppellF4[a, b, c1, c2, x, y]).")


def _appell_hook(kind, args, digits):
    from .hypergeom.appell import numeric_hook
    return numeric_hook(kind, args, digits)


_core.set_appell_hook(_appell_hook)


def sqrt(x):
    x = _as_expr(x)
    return x ** _core.rational(1, 2, x.context)


I = _core.imaginary_unit(None)
pi = _core.constant("pi", None)
E = _core.constant("E", None)  # represented as exp(1)
EulerGamma = _core.constant("EulerGamma", None)
Catalan = _core.constant("Catalan", None)  # Catalan's constant G = beta(2) = 0.915965594177...

# --------------------------------------------------------------------- text

_SYNTAXES = ("facet", "mathematica")
_syntax = "facet"


def set_syntax(name: str) -> None:
    """Choose the syntax used by ``repr``/``str`` and by ``parse`` without a dialect.

    ``"facet"`` (default): FacetIR surface, ``x^2 + sin(x)``.
    ``"mathematica"``: Wolfram Language InputForm, ``x^2 + Sin[x]``.
    This is presentation only; it never changes what an expression is.
    """
    global _syntax
    if name not in _SYNTAXES:
        raise ValueError(f"syntax must be one of {_SYNTAXES}")
    _core.set_display_syntax(name)
    _syntax = name


def get_syntax() -> str:
    return _syntax


class syntax:
    """Temporarily switch syntax: ``with syntax("mathematica"): print(e)``."""

    def __init__(self, name: str):
        self.name = name

    def __enter__(self):
        self.previous = get_syntax()
        set_syntax(self.name)
        return self

    def __exit__(self, *exc):
        set_syntax(self.previous)
        return False


def parse(text: str, dialect: str | None = None, symbols: Mapping[str, Expr] | None = None,
          context: Context | None = None, strict: bool = False) -> Expr:
    """Parse text (catalogue 007). Never evaluates code.

    Dialects: the FacetIR projections ``"surface"``, ``"strict"``, ``"core"``,
    ``"object"``, and ``"mathematica"`` (InputForm or FullForm). Without a
    dialect, the current syntax decides (``"surface"`` by default, see
    set_syntax). Names in ``symbols`` are resolved first; with
    ``strict=True`` unknown names are errors instead of new declarations.
    """
    if dialect is None:
        dialect = "mathematica" if _syntax == "mathematica" else "surface"
    e = _core.parse(text, dialect, dict(symbols or {}), context, strict)
    if "root" in text:   # root(x^5 - x + 1, 1) reads back as the canonical root object
        from .algebraic import canonical_roots
        e = canonical_roots(e)
    return e


def to_text(expr: Expr, projection: str = "surface") -> str:
    """Text in a projection: FacetIR ``"surface"``, ``"strict"``, ``"core"``,
    ``"object"``, ``"latex"``, or Mathematica ``"mathematica"`` / ``"fullform"``."""
    return _core.to_text(expr, projection)


def latex(expr: Expr, *, page_width: float | None = None) -> str:
    """LaTeX projection; optionally reflow to a width in math em units.

    Omit ``page_width`` for the original canonical single-line projection.
    For pagination use ``wolfsymb.math_layout.layout_latex`` on that projection.
    """
    text = _core.latex(expr)
    if page_width is not None:
        from .math_layout import line_break_latex
        return line_break_latex(text, page_width)
    return text


def to_mathematica(expr: Expr, full_form: bool = False) -> str:
    return _core.to_mathematica(expr, full_form)


def from_mathematica(text: str, symbols: Mapping[str, Expr] | None = None,
                     context: Context | None = None, strict: bool = False) -> Expr:
    return parse(text, "mathematica", symbols, context, strict)


# --------------------------------------------------------------------- structure


def free_symbols(expr: Expr) -> set[Expr]:
    """Unbound scalar symbols (catalogue 009)."""
    return set(_core.free_symbols(_as_expr(expr)))


@_accepts_budget
def substitute(expr: Expr, mapping: Mapping, simultaneous: bool = True) -> Expr:
    """Simultaneous, symbols-only substitution (catalogue 010)."""
    if not simultaneous:
        raise UnsupportedDomainError("only simultaneous substitution is supported")
    expr = _as_expr(expr)
    pairs = [(_as_expr(k, expr.context), _as_expr(v, expr.context)) for k, v in mapping.items()]
    return _core.substitute(expr, pairs)


def replace(expr: Expr, old: Expr, new) -> Expr:
    """Structural subtree replacement, no pattern semantics (catalogue 011)."""
    expr = _as_expr(expr)
    return _core.replace(expr, _as_expr(old, expr.context), _as_expr(new, expr.context))


def canonical(expr: Expr) -> Expr:
    """L0 normalisation; the identity on constructor output (catalogue 012)."""
    return _core.canonical(_as_expr(expr))


@_accepts_budget
def diff(expr, var: Expr, n: int = 1) -> Expr:
    """Exact derivative (catalogue 029)."""
    return _core.diff(_as_expr(expr), var, n)


def _modulus(expr, modulus):
    """The modulus of an operation: explicit, else the context's characteristic (None for 0)."""
    if modulus is not None:
        return modulus
    ctx = expr.context if isinstance(expr, Expr) else None
    p = ctx.characteristic if ctx is not None else 0
    return p or None


def expand(expr, max_terms: int | None = None, budget: Budget | None = None, modulus: int | None = None) -> Expr:
    """Bounded algebraic expansion (catalogue 015); over F_p with ``modulus=p``.

    Raises ExpansionBudgetExceeded (with ``.partial`` set to the unexpanded
    input) before allocating more than the term budget.
    """
    expr = _as_expr(expr)
    modulus = _modulus(expr, modulus)
    if modulus is not None:
        return _budgeted(_core.expand_mod, budget, expr, int(modulus))
    limit = max_terms if max_terms is not None else (budget.terms if budget and budget.terms is not None else -1)
    try:
        return _budgeted(_core.expand, budget, expr, limit)
    except ExpansionBudgetExceeded as e:
        e.partial = expr
        raise


def together(expr, budget: Budget | None = None, modulus: int | None = None) -> Expr:
    """Canonical rational form: coprime numerator and denominator over Q(i)
    (V1 §5.6); over F_p with ``modulus=p`` (monic denominator)."""
    modulus = _modulus(expr, modulus)
    if modulus is not None:
        return _budgeted(_core.together_mod, budget, _as_expr(expr), int(modulus))
    return _budgeted(_core.together, budget, _as_expr(expr))


def cancel(expr, budget: Budget | None = None, modulus: int | None = None) -> Expr:
    """Same canonical rational form as together() (V1 §5.6)."""
    return together(expr, budget, modulus)


def fraction(expr) -> tuple[Expr, Expr]:
    """(numerator, denominator) of the canonical form, both with integer coefficients (catalogue 022)."""
    return tuple(_core.fraction(_as_expr(expr)))


def factor(expr, gaussian: bool = False, budget: Budget | None = None, modulus: int | None = None,
           extension=None) -> Expr:
    """Factorisation (catalogue 017): over Q for real coefficients, over Q(i)
    when a coefficient is non-real or ``gaussian=True`` (like Mathematica's
    ``Factor[e, GaussianIntegers -> True]``); over F_p with ``modulus=p``; over a number field with
    ``extension=`` an algebraic number or list of them (wolfsymb.numberfield, Trager)."""
    if extension is not None:
        from .numberfield import factor_over
        return factor_over(expr, extension)
    modulus = _modulus(expr, modulus)
    if modulus is not None:
        return _budgeted(_core.factor_mod, budget, _as_expr(expr), int(modulus))
    return _budgeted(_core.factor, budget, _as_expr(expr), gaussian)


def resultant(f, g, x) -> Expr:
    """The resultant of the polynomials f and g with respect to x (rational coefficients).

    >>> resultant(x**2 - a, x - b, x)
    b^2 - a
    """
    f = _as_expr(f)
    return _core.resultant(f, _as_expr(g, f.context), _as_expr(x, f.context))


def discriminant(f, x) -> Expr:
    """The discriminant of the polynomial f with respect to x (rational coefficients)."""
    f = _as_expr(f)
    return _core.discriminant(f, _as_expr(x, f.context))


def gcd_poly(f, g, budget: Budget | None = None, modulus: int | None = None) -> Expr:
    """Monic polynomial gcd over Q, over Q(i) for non-real coefficients, or
    over F_p with ``modulus=p`` (catalogue 026)."""
    f = _as_expr(f)
    modulus = _modulus(f, modulus)
    if modulus is not None:
        return _budgeted(_core.gcd_mod, budget, f, _as_expr(g, f.context), int(modulus))
    return _budgeted(_core.gcd_poly, budget, f, _as_expr(g, f.context))


def coeff(expr, monomial, n: int | None = None) -> Expr:
    """Exact coefficient of a monomial in the expanded form (catalogue 023). With n,
    the coefficient of monomial^n for a generator monomial, n may be zero or negative:
    coeff(e, x, 0) is the part of e free of x."""
    expr = _as_expr(expr)
    if n is None:
        return _core.coeff(expr, _as_expr(monomial, expr.context))
    return coefficients(expr, monomial).get(int(n), number(0, expr.context))


def coefficients(expr, gens, normalize: bool = False) -> dict:
    """Coefficients of a Laurent polynomial: {exponent: coefficient} for one generator,
    {(e1, e2, ...): coefficient} for a list. Generators are symbols or atoms such as
    log(u); exponents may be negative; zero coefficients are omitted. Raises
    UnsupportedDomainError when a generator occurs other than with an integer power
    (e.g. in a denominator that is not a monomial). normalize=True returns each coefficient
    as one normalised rational function of the other symbols (together), computed from
    expr = N/D by expanding N only: much faster when expr has denominators in parameters."""
    expr = _as_expr(expr)
    single = not isinstance(gens, (list, tuple))
    gs = [_as_expr(g, expr.context) for g in ([gens] if single else gens)]
    pairs = (_core.coefficients_rational if normalize else _core.coefficients)(expr, gs)
    return {(k[0] if single else tuple(k)): c for k, c in pairs}


def degree(expr, var: Expr) -> int:
    """Degree in a symbol; -1 for zero (catalogue 024)."""
    return _core.degree(_as_expr(expr), var)


# --------------------------------------------------------------------- evaluation


def _flog10(x: Fraction) -> float:
    """log10 of a positive Fraction of any size."""
    import math
    return math.log10(x.numerator) - math.log10(x.denominator)


@dataclass(frozen=True)
class Ball:
    """A numerical value in ball arithmetic: midpoints as decimal strings, plus a radius.

    ``certified`` is True when the ball is a proved enclosure (every truncation
    error bounded); False when a tail was only estimated (eta words of depth >= 2).
    """

    real: str
    imag: str
    radius: float
    _re: float
    _im: float
    certified: bool = True
    rad: str = ""   # the radius exactly, "m e" = m * 2^e (decimal integers), "inf"; "" = only the float is known

    # ``radius`` is a double: an upper bound that saturates for tiny radii (2^-1000 from Arb) and is inf beyond the
    # double range; ``radius_exact`` / ``radius_log10`` / ``radius_text`` carry the radius at any magnitude.

    @property
    def radius_exact(self):
        """The radius as an exact Fraction (any magnitude); None when infinite or unknown (NaN)."""
        if self.rad:
            if self.rad == "inf":
                return None
            m, e = (int(t) for t in self.rad.split())
            return Fraction(m) * Fraction(2) ** e
        if self.radius != self.radius or self.radius == float("inf"):
            return None
        return Fraction(self.radius)

    @property
    def radius_log10(self) -> float:
        """log10 of the radius (-inf for an exact ball, inf when infinite/unknown), also far outside the double
        range."""
        r = self.radius_exact
        if r is None:
            return float("inf")
        if r == 0:
            return float("-inf")
        return _flog10(r)

    @property
    def radius_text(self) -> str:
        """The radius as a short decimal upper bound ("2.41e-1003"), any magnitude."""
        r = self.radius_exact
        if r is None:
            return "inf" if self.radius == float("inf") or self.rad == "inf" else "nan"
        if r == 0:
            return "0"
        e = int(_flog10(r) // 1)
        m = r / Fraction(10) ** e
        while m >= 10:
            m, e = m / 10, e + 1
        while m < 1:
            m, e = m * 10, e - 1
        k = -((-m * 100).numerator // (m * 100).denominator)     # ceil(100 m): 3 significant digits, rounded up
        if k >= 1000:
            k, e = 100, e + 1
        return f"{k // 100}.{k % 100:02d}e{e:+d}"

    def __repr__(self):
        return (f"Ball(real={self.real!r}, imag={self.imag!r}, radius={self.radius_text}, "
                f"certified={self.certified})")

    def __complex__(self):
        return complex(self._re, self._im)

    def __float__(self):
        if self._im != 0:
            raise TypeError("the value is not real")
        return self._re

    def __str__(self):
        if self._im == 0:
            return self.real
        return f"{self.real} + {self.imag}*I"


@_accepts_budget
def evaluate(expr, substitutions: Mapping | None = None, backend: str = "exact", digits: int = 30):
    """Exact or explicitly numerical evaluation (catalogue 089).

    ``backend="exact"`` substitutes and returns an expression (a number when
    nothing symbolic is left); ``backend="arb"`` returns a Ball with ``digits``
    significant digits.
    """
    expr = _as_expr(expr)
    if substitutions:
        expr = substitute(expr, substitutions)
    if backend == "exact":
        return expr
    if backend == "arb":
        try:
            re, im, re_d, im_d, rad, certified, rad_exact = _core.evaluate_arb(expr, digits)
        except NumericalPrecisionError:
            b = _calcium_ball(expr, digits)
            if b is None:
                raise
            return b
        return Ball(re, im, rad, re_d, im_d, certified, rad_exact)
    raise UnsupportedDomainError(f"unknown backend '{backend}'")


def _calcium_ball(expr, digits):
    """The value of a closed algebraic or elementary constant through Calcium, where ball arithmetic cannot settle
    a branch (nested radicals of the casus irreducibilis: cube roots of complex numbers whose sums are real, square
    roots of values on the negative real axis). None when the expression has no Calcium form."""
    if free_symbols(expr):
        return None
    from .zerotest import _ca_tree
    tree = _ca_tree(expr, {})
    if tree is None:
        return None
    try:
        re, im, rr, ri, _real = _core.calcium_numeric(tree, int(digits))
    except WolfSymbError:
        return None
    from decimal import Decimal
    re_s, im_s = (format(Decimal(t), "f") if "e" not in t.lower() else t for t in (re, im))
    return Ball(re_s, im_s, max(rr, ri), float(re), float(im), True)


# Per-point, per-output statuses of batch evaluation (GFX-CORE-005), shared with codegen.compile.
BATCH_STATUS = ("finite", "domainInvalid", "nonfinite", "unsupported", "precisionExhausted", "cancelled")


def _point_value(v, ctx):
    """A batch input value as an exact expression: floats (and numpy floats) are their exact binary values."""
    if isinstance(v, Expr):
        return v
    if isinstance(v, complex) or type(v).__name__.startswith("complex"):
        v = complex(v)
        return _point_value(v.real, ctx) + _point_value(v.imag, ctx) * _core.imaginary_unit(_ctx(ctx))
    if isinstance(v, float) or type(v).__name__.startswith("float"):
        f = Fraction(float(v))
        return rational(f.numerator, f.denominator, ctx)
    return _as_expr(int(v) if type(v).__name__.startswith("int") and not isinstance(v, int) else v, ctx)


class BatchResult:
    """Values of several outputs at many points, each with its own status (``BATCH_STATUS``):

    - ``finite``: an accurate ball (``digits`` significant digits);
    - ``domainInvalid``: the value is undefined or outside the function's domain (arg(0), a real-only
      function at a non-real value); ``message`` says which;
    - ``nonfinite``: a pole or singular point (the ball stays infinite as the precision rises);
    - ``unsupported``: the output has no numerical implementation (declared functions, derivative
      heads, symbols that are not inputs), the same at every point;
    - ``precisionExhausted``: not accurate (or a condition not decided) at the highest precision tried;
    - ``cancelled``: not reached before a time limit or ``interrupt_all()``.

    Arrays (numpy) of shape (points, outputs): ``values`` (complex midpoints, NaN unless finite or
    precisionExhausted), ``radius``, ``status`` (indices into ``BATCH_STATUS``), ``certified`` (False
    where a tail was only estimated). ``ball(i, j)`` gives the Ball, ``message(i, j)`` the reason for
    a failure, ``counts()`` the number of entries per status."""

    def __init__(self, rows, npoints: int, nout: int, digits: int):
        self._rows, self.shape, self.digits = rows, (npoints, nout), digits

    def _array(self, k, dtype):
        import numpy as np
        return np.array([r[k] for r in self._rows], dtype=dtype).reshape(self.shape)

    @property
    def values(self):
        import numpy as np
        return self._array(2, np.float64) + 1j * self._array(3, np.float64)

    @property
    def radius(self):
        import numpy as np
        return self._array(4, np.float64)

    @property
    def status(self):
        import numpy as np
        return self._array(6, np.int8)

    @property
    def certified(self):
        return self._array(5, bool)

    def _row(self, i, j):
        return self._rows[i * self.shape[1] + j]

    def status_name(self, i: int, j: int) -> str:
        return BATCH_STATUS[self._row(i, j)[6]]

    def message(self, i: int, j: int) -> str:
        return self._row(i, j)[7]

    def ball(self, i: int, j: int) -> Ball:
        r = self._row(i, j)
        return Ball(r[0], r[1], r[4], r[2], r[3], r[5])

    def counts(self) -> dict:
        out = {name: 0 for name in BATCH_STATUS}
        for r in self._rows:
            out[BATCH_STATUS[r[6]]] += 1
        return out

    def __repr__(self):
        c = {k: v for k, v in self.counts().items() if v}
        return f"BatchResult({self.shape[0]} points x {self.shape[1]} outputs, {c})"


def evaluate_batch(outputs, inputs, points, digits: int = 30, time_limit: float | None = None,
                   backend: str = "arb") -> BatchResult:
    """Certified ball values of ``outputs`` at many ``points`` (rows of values for ``inputs``), with a
    status per point and output (see BatchResult): one pole or undefined value does not discard the
    batch. The semantics are those of ``evaluate(..., backend="arb")``; at each point the outputs share
    one evaluation of their common subexpressions and the precision is raised only for those not yet
    accurate.

    Values are exact numbers or closed expressions (pi/3); Python and numpy floats are taken as their
    exact binary values. Cancellation is cooperative: ``time_limit`` (seconds) or ``interrupt_all()``
    stop the batch between points and inside the evaluation of a point, and the entries not reached
    are ``cancelled`` (no exception). Inside one evaluation a single Arb call (one polylog or eta sum)
    is not interrupted.

    ``backend="fast"`` (opt-in, ``digits`` <= 15): outputs that are hypergeometric heads with numeric parameters go
    through the FP64 fast path (wolfsymb.hypergeom.fast.fast_evaluate_batch): fast points are ``finite`` with
    ``certified=False`` and the error estimate as radius, points whose estimate is too large are recomputed by
    Arb (certified); any other output, or digits > 15, uses the certified evaluator as with ``backend="arb"``."""
    if backend not in ("arb", "fast"):
        raise UnsupportedDomainError(f"evaluate_batch: unknown backend '{backend}' ('arb' or 'fast')")
    if backend == "fast" and digits <= 15:
        from .hypergeom.fast import fast_evaluate_batch
        r = fast_evaluate_batch(outputs, inputs, points, digits=digits)
        if r is not None:
            return r
    outputs = [outputs] if isinstance(outputs, Expr) else [_as_expr(o) for o in outputs]
    ctx = outputs[0].context if outputs else None
    inputs = [_as_expr(v, ctx) for v in inputs]
    rows = [[_point_value(v, ctx) for v in row] for row in points]
    if time_limit is not None:
        with _time_limit_scope(time_limit):  # the parameter shadows wolfsymb.time_limit
            flat = _core.evaluate_batch(outputs, inputs, rows, digits)
    else:
        flat = _core.evaluate_batch(outputs, inputs, rows, digits)
    return BatchResult(flat, len(rows), len(outputs), digits)


# Box (set-valued) evaluation (GFX-CORE-007), kept apart from point evaluation.
BOX_STATUS = ("certified", "unknown", "unresolved", "unsupported", "domainInvalid")


def _box_bounds(spec, ctx):
    """An input's interval as exact bounds: a number, (lo, hi) for reals, or complex corners (lo, hi) of a
    rectangle; floats are their exact binary values."""
    if not isinstance(spec, (tuple, list)):
        spec = (spec, spec)
    lo, hi = (_point_value(v, ctx) for v in spec)
    if im(lo) == 0 and im(hi) == 0:
        return [lo, hi]
    return [re(lo), re(hi), im(lo), im(hi)]


class BoxResult:
    """Enclosures of outputs over boxes (``evaluate_box``). Arrays of shape (boxes, outputs): ``lower``
    and ``upper`` (real parts, outward-rounded doubles), ``imag_lower``/``imag_upper``, ``status``
    (indices into ``BOX_STATUS``); ``dependency`` (per output: an input occurs more than once, so the
    enclosure may be wider than the true range); ``message(i, j)``, ``counts()``.

    ``certified``: every value of the output over the box lies in the bounds. ``unknown``: no finite
    enclosure (a pole, singular point, undefined point or a real-only function off the real axis may lie
    in the box) -- not a proof that one does. ``unresolved``: stopped by the time limit or an interrupt.
    A certified bound says nothing about topology: four corner signs of a contour cell prove nothing about
    its inside, while a certified bound away from 0 proves that the cell has no zero."""

    def __init__(self, rows, dependency, nboxes, nout):
        self._rows, self.dependency, self.shape = rows, list(dependency), (nboxes, nout)

    def _array(self, k, dtype):
        import numpy as np
        return np.array([r[k] for r in self._rows], dtype=dtype).reshape(self.shape)

    @property
    def lower(self):
        return self._array(0, float)

    @property
    def upper(self):
        return self._array(1, float)

    @property
    def imag_lower(self):
        return self._array(2, float)

    @property
    def imag_upper(self):
        return self._array(3, float)

    @property
    def status(self):
        import numpy as np
        return self._array(4, np.int8)

    def status_name(self, i: int, j: int) -> str:
        return BOX_STATUS[self._rows[i * self.shape[1] + j][4]]

    def message(self, i: int, j: int) -> str:
        return self._rows[i * self.shape[1] + j][5]

    def bounds(self, i: int, j: int):
        """(lower, upper) of the real part, or ((re_lo, re_hi), (im_lo, im_hi)) when the enclosure is not real."""
        r = self._rows[i * self.shape[1] + j]
        return (r[0], r[1]) if r[2] == r[3] == 0 else ((r[0], r[1]), (r[2], r[3]))

    def counts(self) -> dict:
        out = {name: 0 for name in BOX_STATUS}
        for r in self._rows:
            out[BOX_STATUS[r[4]]] += 1
        return out

    def __repr__(self):
        c = {k: v for k, v in self.counts().items() if v}
        return f"BoxResult({self.shape[0]} boxes x {self.shape[1]} outputs, {c})"


def evaluate_box(outputs, inputs, boxes, prec: int = 64, time_limit: float | None = None) -> BoxResult:
    """Outward enclosures of ``outputs`` over each box (a row giving every input an interval: a number,
    (lo, hi), or complex corners (lo, hi) of a rectangle), by the natural interval extension in ball
    arithmetic at ``prec`` bits. This is set-valued evaluation, not ``evaluate_batch`` at points:
    piecewise expressions give the hull of the branches that may be chosen, floor and sign the hull of
    their values, and the principal value across a cut is enclosed from both sides. See BoxResult for the
    statuses; ``time_limit`` leaves the remaining boxes ``unresolved``."""
    outputs = [outputs] if isinstance(outputs, Expr) else [_as_expr(o) for o in outputs]
    ctx = outputs[0].context if outputs else None
    inputs = [_as_expr(v, ctx) for v in inputs]
    rows = [[_box_bounds(spec, ctx) for spec in box] for box in boxes]
    if time_limit is not None:
        with _time_limit_scope(time_limit):
            flat, dep = _core.evaluate_box(outputs, inputs, rows, prec)
    else:
        flat, dep = _core.evaluate_box(outputs, inputs, rows, prec)
    return BoxResult(flat, dep, len(rows), len(outputs))


# --------------------------------------------------------------------- serialisation and summaries


def serialize(expr: Expr, format: str = "cbor", schema_version: int = 1) -> bytes:
    """Deterministic, schema-versioned bytes (catalogue 097)."""
    if format != "cbor" or schema_version != 1:
        raise UnsupportedDomainError("only format='cbor', schema_version=1 is supported")
    return _core.serialize(expr)


def deserialize(data: bytes, validate: bool = True, max_bytes: int | None = None,
                context: Context | None = None) -> Expr:
    """Validating, size-bounded decoder that never executes code (catalogue 098). Decoding always
    validates: ``validate=False`` is rejected."""
    if not validate:
        raise UnsupportedDomainError("deserialize always validates; validate=False is not supported")
    return _core.deserialize(data, context, max_bytes if max_bytes is not None else 256 << 20)


def import_(expr, context: Context) -> Expr:
    """The same expression in another context (also for the constants I, pi, E, EulerGamma,
    which are created in the default context): import_(pi, c) * symbol("x", context=c)."""
    expr = _as_expr(expr)
    if expr.context == context:
        return expr
    return _core.deserialize(_core.serialize(expr), context, 256 << 20)


def _expr_reduce(self):
    # pickle / copy support through the deterministic CBOR form (the context travels with it)
    return (deserialize, (serialize(self),))


Expr.__reduce__ = _expr_reduce


def set_threads(n: int) -> None:
    """Worker threads for parallel kernels: FLINT's, the Groebner engine and the shared pool
    (default: min(hardware threads, 8)).

    Results are byte-identical for every thread count; only speed changes.
    """
    _core.set_threads(n)


def get_threads() -> int:
    return _core.get_threads()


def term_count(expr) -> int:
    """Number of top-level terms of a sum (1 for anything else), in O(1)."""
    return _core.term_count(_as_expr(expr))


def _bytes(size) -> int:
    if isinstance(size, (int, float)):
        return int(size)
    t = str(size).strip().upper().replace("IB", "B")
    for unit, f in (("TB", 2 ** 40), ("GB", 2 ** 30), ("MB", 2 ** 20), ("KB", 2 ** 10), ("B", 1)):
        if t.endswith(unit):
            return int(float(t[:-len(unit)]) * f)
    return int(float(t))


def expand_to_file(expr, path, memory="1GB", format: str = "text", spill_dir=None) -> dict:
    """Expand ``expr`` into a file, one term per line, holding at most about ``memory`` of result terms in memory
    (term streams with spilling to disk; open-items plan A4). ``format``: "text" (FacetIR surface) or "mathematica"
    (InputForm). The terms come in the stream's monomial order, not canonical order; ``load_terms`` reads the file
    back as an expression. Returns the counts: terms, runs (spill files merged), spilled_terms, peak_bytes, atoms."""
    import os
    import tempfile
    if format not in ("text", "mathematica"):
        raise ValueError("format must be 'text' or 'mathematica'")
    path = os.fspath(path)
    d = spill_dir or os.path.dirname(os.path.abspath(path)) or tempfile.gettempdir()
    out = _core.stream_expand_to_file(_as_expr(expr), path, _bytes(memory), os.fspath(d), format)
    out["path"] = path
    return out


def load_terms(path, format: str = "text", chunk: int = 100000) -> Expr:
    """The sum of the terms in a file written by expand_to_file (one term per line), parsed and added in chunks."""
    parse_one = (lambda t: from_mathematica(t)) if format == "mathematica" else (lambda t: parse(t))
    total, part = [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                part.append(parse_one(line))
                if len(part) >= chunk:
                    total.append(add(*part))
                    part = []
    if part:
        total.append(add(*part))
    return add(*total) if total else number(0)


def terms(expr, offset: int = 0, limit: int = 50) -> list[Expr]:
    """A page of the top-level terms of a sum, in canonical order (PLAN-V4 §9.3)."""
    expr = _as_expr(expr)
    if expr.kind != "add":
        return [expr][offset:offset + limit]
    return list(_core.term_slice(expr, max(0, int(offset)), max(0, int(limit))))


def describe(expr) -> dict:
    """A compact summary instead of the full expression (V1 §5.10)."""
    expr = _as_expr(expr)
    unique, tree, depth = _core.node_stats(expr)
    if expr.kind == "add" and term_count(expr) > 64:     # a preview of a huge sum from its first terms only
        head = to_text(add(*_core.term_slice(expr, 0, 8)))
        text = head + " + ..." if len(head) < 400 else head
    else:
        text = to_text(expr)
    return {
        "kind": expr.kind,
        "terms": term_count(expr),
        "free_symbols": sorted(s.name for s in free_symbols(expr)),
        "functions": _core.function_names(expr),
        "unique_nodes": unique,
        "tree_size": tree,
        "depth": depth,
        "rational_in_symbols": _core.is_rational_in_symbols(expr),
        "context": expr.context.id,
        "preview": text if len(text) <= 200 else text[:197] + "...",
    }


# --------------------------------------------------------------------- equivalence


# Assumption bits (cpp/expr/expr.hpp): real 1, positive 2, negative 4, nonnegative 8, nonzero 16, integer 32.
def _sample(sym: Expr, rng: random.Random, span: int) -> int:
    """An integer in the symbol's assumption domain (integers are real, so `real` is always met)."""
    bits = sym.assumptions
    if bits & 2:
        return rng.randint(1, span)
    if bits & 4:
        return -rng.randint(1, span)
    if bits & 8:
        return rng.randint(0, span)
    v = rng.randint(-span, span)
    if bits & 16 and v == 0:
        v = 1
    return v


def _witness(diff_expr: Expr, lhs: Expr, rhs: Expr, tries: int = 64):
    """A point where lhs - rhs is defined and provably nonzero, or None.

    Every symbol is sampled inside its assumption domain (positive, negative,
    nonnegative, nonzero), so a witness never violates a declaration. The variables
    are those of both sides (the difference may have none, as for x + 1 versus
    x + 2). In characteristic p the two sides are compared modulo p. Otherwise a
    point counts when the sides become different exact numbers, or when ball
    arithmetic proves their difference nonzero (a ball excluding zero is a proof)."""
    syms = sorted(free_symbols(lhs) | free_symbols(rhs), key=lambda s: s.name)
    rng = random.Random(0x5EED)  # deterministic
    p = lhs.context.characteristic
    if p:
        for attempt in range(tries):
            pt = [rng.randrange(p) for _ in syms]
            try:
                va = _core.evaluate_mod(lhs, syms, [pt], p)[0] if syms else None
                vb = _core.evaluate_mod(rhs, syms, [pt], p)[0] if syms else None
                if not syms:
                    va = _core.evaluate_mod(lhs, [], [[]], p)[0]
                    vb = _core.evaluate_mod(rhs, [], [[]], p)[0]
            except WolfSymbError:
                return None  # not rational: no exact evaluation mod p
            if va is not None and vb is not None and va != vb:
                return {s.name: v for s, v in zip(syms, pt)}
        return None
    for attempt in range(tries):
        span = 7 + 13 * attempt
        point = {s: _sample(s, rng, span) for s in syms}
        try:
            a = substitute(lhs, point) if syms else lhs
            b = substitute(rhs, point) if syms else rhs
        except DivisionByZeroError:
            continue
        if a.is_number() and b.is_number():
            if a != b:
                return {s.name: v for s, v in point.items()}
            continue
        try:
            ball = _core.evaluate_arb(a - b, 20)
        except WolfSymbError:
            continue
        re_d, im_d, rad = ball[2], ball[3], ball[4]  # (re, im, re_d, im_d, radius, certified)
        if max(abs(re_d), abs(im_d)) > 2 * rad and (re_d != 0 or im_d != 0):
            return {s.name: v for s, v in point.items()}
    return None


def equivalent(lhs, rhs, context: Context | None = None, method: str = "auto",
               budget: Budget | None = None, evidence: bool = False):
    """Tri-state equality (catalogue 013): True, False (with a witness) or Unknown.

    ``budget.seconds`` bounds the time (TimeBudgetExceeded when it runs out).
    """
    if budget is not None and budget.seconds is not None:
        with time_limit(budget.seconds):
            return _equivalent(lhs, rhs, context, method, evidence)
    return _equivalent(lhs, rhs, context, method, evidence)


def _equivalent(lhs, rhs, context, method, evidence):
    """Tri-state equality (catalogue 013): True, False (with a witness) or Unknown.

    Ladder: L0 structure, then the canonical rational form over Q(i) with
    non-rational atoms as independent indeterminates. ``False`` is returned
    only with an exact witness point (PLAN-V4 §3.13).
    """
    if method != "auto":
        raise UnsupportedDomainError(f"equivalent: method {method!r} is not available (only 'auto', the ladder "
                                     "L0, canonical form, constant zero test, trigonometric form, witness)")
    lhs = _as_expr(lhs, context)
    rhs = _as_expr(rhs, lhs.context)

    # Trust levels (PLAN-V4 §3.11): "certified" for decisions by exact computation or by a ball that
    # excludes zero (there is no separate trusted checker yet); None for Unknown.
    def result(value, trust, witness=None, step=None):
        if not evidence:
            return value
        return {"value": value, "trust": trust, "witness": witness, "method": step}

    if lhs == rhs:
        return result(True, "certified", step="L0")
    d = lhs - rhs
    p = lhs.context.characteristic
    if p:  # characteristic p: exact arithmetic modulo p decides rational expressions
        try:
            if together(d) == 0:
                return result(True, "certified", step=f"canonical form mod {p}")
        except WolfSymbError:
            return result(Unknown, None, step=f"not rational: undecided in characteristic {p}")
        w = _witness(d, lhs, rhs)
        if w is not None:
            return result(False, "certified", witness=w, step=f"witness mod {p}")
        return result(Unknown, None, step="no witness found")
    zero = _core.is_rational_zero(d)
    if zero is not True and not free_symbols(d):
        # A closed constant: the zero test normalises logs, zeta and MZV values and proves
        # nonzero with a ball that excludes zero (audit A2).
        z = _core.constant_is_zero(d)
        if z is True:
            return result(True, "certified", step="constant zero test (normalised constants)")
        if z is False:
            return result(False, "certified", witness={}, step="constant zero test (ball excludes zero)")
    elif zero is not True and _core.constant_is_zero(d) is True:
        return result(True, "certified", step="canonical form after normalising constants")
    if zero is True:
        return result(True, "certified", step="rational canonical form")
    if zero is False:
        w = _witness(d, lhs, rhs)
        if w is not None:
            return result(False, "certified", witness=w, step="witness in the assumption domain")
        return result(Unknown, None, step="no witness found")
    # Non-rational atoms: a zero canonical form is still a proof.
    if together(d) == 0:
        return result(True, "certified", step="rational canonical form over atoms")
    if _has_trig(d):
        from .trig import trig_identity
        if trig_identity(d) is True:
            return result(True, "certified", step="exponential form of the trigonometric functions")
    w = _witness(d, lhs, rhs)
    if w is not None:  # a point in the assumption domain where ball arithmetic proves lhs != rhs
        return result(False, "certified", witness=w, step="witness in the assumption domain (ball arithmetic)")
    return result(Unknown, None, step="undecided")


# --------------------------------------------------------------------- polynomial rings


class PolynomialRing:
    """Typed polynomial domain over Q with named generators (catalogue 025).

    Elements are native FLINT polynomials (audit A6): arithmetic never goes through the
    expression DAG; ``to_expr()`` converts on request.
    """

    def __init__(self, names: Iterable[str], coefficients: str = "QQ", order: str = "grevlex",
                 context: Context | None = None):
        if coefficients != "QQ":
            raise UnsupportedDomainError("only coefficients='QQ' is supported")
        self.coefficients = coefficients
        self.order = order
        self.context = _ctx(context)
        self.symbols = tuple(symbol(n, self.context) for n in names)
        self._ring = _core.poly_ring(list(self.symbols), "degrevlex" if order == "grevlex" else order)
        self.gens = tuple(PolyElement._wrap(self, _core.Poly.generator(self._ring, i)) for i in range(len(self.symbols)))

    def __call__(self, value) -> "PolyElement":
        if isinstance(value, PolyElement):
            if value.ring is not self:
                raise UnsupportedDomainError("elements of different polynomial rings")
            return value
        return PolyElement(self, _as_expr(value, self.context))

    def __repr__(self):
        return f"PolynomialRing(QQ, [{', '.join(s.name for s in self.symbols)}])"


class PolyElement:
    __slots__ = ("ring", "_p", "_expr")

    def __init__(self, ring: PolynomialRing, expr: Expr):
        self.ring = ring
        self._p = _core.Poly.from_expr(ring._ring, expr)
        self._expr = None

    @classmethod
    def _wrap(cls, ring, p):
        e = cls.__new__(cls)
        e.ring = ring
        e._p = p
        e._expr = None
        return e

    def _other(self, o):
        if isinstance(o, PolyElement):
            if o.ring is not self.ring:
                raise UnsupportedDomainError("elements of different polynomial rings")
            return o._p
        if isinstance(o, (int, Fraction)) and not isinstance(o, bool):
            return _core.Poly.constant(self.ring._ring, _as_expr(o, self.ring.context))
        return None

    def __add__(self, o):
        q = self._other(o)
        return NotImplemented if q is None else PolyElement._wrap(self.ring, self._p.add(q))

    __radd__ = __add__

    def __sub__(self, o):
        q = self._other(o)
        return NotImplemented if q is None else PolyElement._wrap(self.ring, self._p.sub(q))

    def __rsub__(self, o):
        q = self._other(o)
        return NotImplemented if q is None else PolyElement._wrap(self.ring, q.sub(self._p))

    def __mul__(self, o):
        q = self._other(o)
        return NotImplemented if q is None else PolyElement._wrap(self.ring, self._p.mul(q))

    __rmul__ = __mul__

    def __pow__(self, k):
        if not isinstance(k, int) or k < 0:
            raise UnsupportedDomainError("polynomial powers need a non-negative integer exponent")
        return PolyElement._wrap(self.ring, self._p.pow(k))

    def __neg__(self):
        return PolyElement._wrap(self.ring, self._p.neg())

    def __eq__(self, o):
        q = self._other(o)
        return q is not None and self._p.equal(q)

    def __hash__(self):
        return self._p.hash()

    def degree(self, var=None) -> int:
        if var is None:
            return self._p.total_degree()
        v = var.to_expr() if isinstance(var, PolyElement) else var
        if v not in self.ring.symbols:
            raise UnsupportedDomainError(f"{v} is not a generator of {self.ring}")
        return self._p.degree(self.ring.symbols.index(v))

    def __len__(self):
        return self._p.length()

    def to_expr(self) -> Expr:
        if self._expr is None:
            self._expr = self._p.to_expr()
        return self._expr

    @property
    def expr(self) -> Expr:
        return self.to_expr()

    def __repr__(self):
        return repr(self.to_expr())


def polynomial_ring(names: str, coefficients: str = "QQ", order: str = "grevlex",
                    context: Context | None = None):
    """``R, (u, v) = polynomial_ring("u v")``."""
    parts = [p for p in names.replace(",", " ").split() if p]
    R = PolynomialRing(parts, coefficients, order, context)
    return R, R.gens


# --------------------------------------------------------------------- series, asymptotics, limits

Series = _core.Series


class _Special:
    """Values a limit can take besides a finite expression."""

    __slots__ = ("name", "mathematica")

    def __init__(self, name, mathematica):
        self.name = name
        self.mathematica = mathematica

    def __repr__(self):
        if _syntax == "mathematica":
            return self.mathematica
        return self.name

    def __neg__(self):
        if self is oo:
            return _minus_oo
        if self is _minus_oo:
            return oo
        return self

    def __pos__(self):
        return self

    def __bool__(self):
        raise TypeError(f"{self.name} has no truth value")

    def __reduce__(self):
        return (_special_by_name, (self.name,))

    # Arithmetic as Mathematica's: 2 oo = oo, -oo, oo - oo = Indeterminate, x + oo = oo, c / oo = 0,
    # oo^n; a symbolic factor gives DirectedInfinity(x) (Mathematica's x Infinity).
    def _sign_of(self):
        return 1 if self is oo else -1 if self is _minus_oo else None

    @staticmethod
    def _number_sign(v):
        """The sign of a real number (1, -1, 0), None for anything else."""
        if isinstance(v, (int, Fraction)) and not isinstance(v, bool):
            v = _as_expr(v)
        if isinstance(v, Expr) and v.kind == "number" and im(v) == 0:
            return 1 if truth(lt(0, v)) is True else -1 if truth(lt(v, 0)) is True else 0
        return None

    def __mul__(self, other):
        if self is Indeterminate or other is Indeterminate:
            return Indeterminate
        if isinstance(other, _Special):
            a, b = self._sign_of(), other._sign_of()
            return zoo if a is None or b is None else (oo if a * b > 0 else _minus_oo)
        sg = _Special._number_sign(other)
        if sg is not None:
            if sg == 0:
                return Indeterminate
            if self is zoo:
                return zoo
            return self if sg > 0 else -self
        if self is zoo:
            return zoo
        f = _core.function("DirectedInfinity", 1, None)
        return f(_as_expr(other)) if self is oo else f(-_as_expr(other))

    __rmul__ = __mul__

    def __add__(self, other):
        if self is Indeterminate or other is Indeterminate:
            return Indeterminate
        if isinstance(other, _Special):
            if other is self and self is not zoo:
                return self
            return Indeterminate
        return self                                   # finite + oo = oo (also for symbols, as Mathematica)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other if isinstance(other, _Special) else -_as_expr(other))

    def __rsub__(self, other):
        return (-self) + other

    def __truediv__(self, other):
        if isinstance(other, _Special):
            return Indeterminate
        sg = _Special._number_sign(other)
        if sg == 0:
            return zoo
        return self * (1 / _as_expr(other))

    def __rtruediv__(self, other):
        if self is Indeterminate:
            return Indeterminate
        return number(0) if not isinstance(other, _Special) else Indeterminate

    def __pow__(self, k):
        sg = _Special._number_sign(k)
        if self is Indeterminate or sg is None:
            return Indeterminate
        if sg == 0:
            return Indeterminate
        if sg < 0:
            return number(0)
        if self is _minus_oo:
            kk = _as_expr(k)
            return oo if kk.is_number() and (kk / 2) == floor(kk / 2) else _minus_oo if kk.is_number() and kk == floor(kk) else zoo
        return self


oo = _Special("oo", "Infinity")                    # +infinity
_minus_oo = _Special("-oo", "-Infinity")
zoo = _Special("zoo", "ComplexInfinity")           # infinite with no definite direction
Indeterminate = _Special("Indeterminate", "Indeterminate")  # e.g. different one-sided limits


def _special_by_name(name):
    return {"oo": oo, "-oo": _minus_oo, "zoo": zoo, "Indeterminate": Indeterminate}[name]


def _point(point, context):
    if point is oo:
        return None, True
    if point is _minus_oo:
        raise UnsupportedDomainError("expansions at -oo: substitute x -> -x and expand at oo")
    if isinstance(point, str) and point in ("oo", "inf", "Infinity"):
        return None, True
    return _as_expr(point, context), False


@_accepts_budget
def series(expr, x: Expr, point=0, order=6, *, terms: int | None = None, side: int = 1) -> Series:
    """Series of expr in x at point (a number, an expression, or oo).

    ``order`` keeps the terms with exponent <= order, the meaning of
    Mathematica's Series[f, {x, a, n}]; at oo the expansion is in 1/x.
    ``terms=k`` instead returns the first k nonzero terms, however far they are.
    Coefficients are exact and may contain parameters and log(x); prefactors
    such as x^a or exp(1/x) are kept outside the series.
    ``side=-1`` expands at a finite point for x < point: logarithms are written
    log(point - x) (real there, as Mathematica's Log[1 - x] at x -> 1); the default
    side=+1 writes log(x - point), the principal-branch expansion for x > point.
    """
    expr = _as_expr(expr, x.context)
    if point is _minus_oo and terms is None:  # x -> -oo: expansion in 1/x, logarithms as log(-x)
        parts = _core.series_parts_minus_infinity(expr, x, order)
        return parts[0] if len(parts) == 1 else SeriesSum(parts)
    p, inf = _point(point, x.context)
    if p is not None and not inf and "Gamma" in _core.function_names(expr):
        from .series_gamma import gamma_series     # gamma(g(x)) at a regular point or a pole (Laurent series)
        _g = gamma_series(expr, x, p, order, terms, side)
        if _g is not None:
            return _g
    if terms is not None:
        return _core.series_terms(expr, x, p if p is not None else 0, inf, terms)
    parts = _core.series_parts(expr, x, p if p is not None else 0, inf, order, side)
    return parts[0] if len(parts) == 1 else SeriesSum(parts)


@_accepts_budget
def inverse_series(s, var: Expr | None = None):
    """Series of the inverse function (Mathematica's InverseSeries): for
    s = b0 + b1 (x - a) + ... with b1 != 0, x as a series in ``var`` (default
    the same variable) at b0. Numeric coefficients use FLINT's fast reversion."""
    return s.inverse(var if var is not None else s.var)


class SeriesSum:
    """A sum of series with different non-analytic prefactors, such as
    exp(1/x) * (1 + ...) + x^a * (2 + ...); returned by series() when the
    terms of a sum cannot share one prefactor."""

    def __init__(self, parts):
        self.parts = list(parts)

    def truncate(self) -> Expr:
        return _core.add_n([p.truncate() for p in self.parts], None)

    normal = truncate

    def __iter__(self):
        return iter(self.parts)

    def __len__(self):
        return len(self.parts)

    def __repr__(self) -> str:
        return " + ".join(f"({p!r})" for p in self.parts)


@_accepts_budget
def asymptotic(expr, x: Expr, point=oo, terms: int = 1) -> Expr:
    """The first ``terms`` nonzero terms of the expansion at point (default oo)."""
    return series(expr, x, point, terms=terms).truncate()


class DirectedInfinity:
    """Infinite limit in a complex direction (a unit number), like
    Mathematica's DirectedInfinity[z]: |f| -> oo with arg f -> arg z."""

    def __init__(self, direction: Expr):
        self.direction = direction

    def __eq__(self, other):
        return isinstance(other, DirectedInfinity) and equivalent(self.direction, other.direction) is True

    def __hash__(self):
        return hash(("DirectedInfinity", self.direction))

    def __repr__(self):
        if _syntax == "mathematica":
            return f"DirectedInfinity[{to_mathematica(self.direction)}]"
        return f"DirectedInfinity({self.direction})"


_LIMIT_VALUES = {"+oo": lambda v: oo, "-oo": lambda v: _minus_oo, "zoo": lambda v: zoo,
                 "indeterminate": lambda v: Indeterminate, "unknown": lambda v: Unknown,
                 "finite": lambda v: v, "directed": lambda v: DirectedInfinity(v)}


def _limit_value(pair):
    kind, value = pair
    return _LIMIT_VALUES[kind](value)


@_accepts_budget
def limit(expr, x: Expr, point, direction: str = "both"):
    """Limit of expr as x -> point (a number, an expression, oo or -oo).

    ``direction``: "both" (default), "+" (from above) or "-" (from below).
    Returns an expression, oo, -oo, zoo (complex infinity), Indeterminate
    (one-sided limits differ) or Unknown (not decided).

    Mathematica's Direction vocabulary is also accepted (see ``limits_c6``): "FromAbove" and -1 (through
    larger values), "FromBelow" and 1 (through smaller values), "Reals", "Complexes", or a complex number
    d for the ray x = point - d s (``direction=-1j``: from the upper half plane).
    """
    expr = _as_expr(expr, x.context)
    dirs = {"both": 0, "+": 1, "above": 1, "-": -1, "below": -1}
    if not isinstance(direction, str) or direction not in dirs:
        from .limits_c6 import directional_limit
        return directional_limit(expr, x, point, direction)
    if point is oo or point is _minus_oo:
        v = _limit_value(_core.limit(expr, x, 0, 1 if point is oo else -1, 0))
    else:
        v = _limit_value(_core.limit(expr, x, _as_expr(point, x.context), 0, dirs[direction]))
    if v is Unknown and "rootSum" in _core.function_names(expr):
        # sums over the roots of a polynomial (antiderivatives of rational functions): wolfsymb.calculus
        from .calculus import rootsum_limit
        r = rootsum_limit(expr, x, point, direction)
        if r is not None:
            return r
    if v is Unknown:
        # nested exp/log, oscillating factors: Gruntz's algorithm (C6b)
        from .gruntz import gruntz_limit
        r = gruntz_limit(expr, x, point, dirs[direction])
        if r is not None:
            return r
    elif v is zoo:
        # |f| -> oo: the direction, when it converges (DirectedInfinity, as Mathematica), from the complex Gruntz path
        from .gruntz import gruntz_limit
        try:
            r = gruntz_limit(expr, x, point, dirs[direction])
        except Exception:  # noqa: BLE001  (refinement failed or spent the budget: zoo stays, sound but coarser)
            r = None
        if r is oo or r is _minus_oo or isinstance(r, DirectedInfinity):
            return r
    return v


# --------------------------------------------------------------------- derivatives


def gradient(expr, variables) -> list[Expr]:
    """[df/dx1, ..., df/dxn] by reverse mode: one pass over the DAG whatever
    the number of variables, sharing subexpressions between the components."""
    return list(_core.gradient(_as_expr(expr), list(variables)))


def jacobian(exprs, variables) -> list[list[Expr]]:
    """Matrix of first derivatives, rows for expressions, columns for variables."""
    return _core.jacobian([_as_expr(e) for e in exprs], list(variables))


def hessian(expr, variables) -> list[list[Expr]]:
    """Symmetric matrix of second derivatives (reverse mode over the gradient)."""
    return [list(r) for r in _core.hessian(_as_expr(expr), list(variables))]


def derivatives_at(expr, x: Expr, point, n: int) -> list[Expr]:
    """[f(a), f'(a), ..., f^(n)(a)] from one Taylor expansion (Taylor mode)."""
    s = series(expr, x, point, n)
    if isinstance(s, SeriesSum) or s.prefactor != 1 or s.valuation < 0 or s.den != 1 or any(
            x in _core.free_symbols(c) for _, c in s.terms()):
        raise UnsupportedDomainError("the function is not analytic at the point (branch point or log terms)")
    out, fact = [], 1
    for k in range(n + 1):
        if k:
            fact *= k
        out.append(s.coefficient(k) * fact)
    return out


# --------------------------------------------------------------------- kernel entry point


def run(text: str, dialect: str | None = None, symbols: Mapping[str, Expr] | None = None,
        context: Context | None = None, strict: bool = False):
    """Evaluate text with operations, in FacetIR or Mathematica syntax.

    FacetIR: ``series[x -> 0](sin(x)/x) @ need(order(4))``, ``lim[x -> 0](f)``,
    ``expand(e)``, ``together(e)``, ``normal(S)``, ``N(e) @ need(digits(30))``.
    Mathematica: ``Series[f, {x, 0, 4}]``, ``Limit[f, x -> Infinity]``,
    ``Normal[...]``, ``Expand[...]``, ``N[e, 30]``, ``D[f, x]``.
    Returns an expression, a Series, a limit value or a Ball.

    This is the single-expression C++ evaluator (also behind ``WolfSymbRun``/``WSSeries`` in Mathematica): it
    has no definitions or patterns. Whole Mathematica programs (``f[n_] := ...``, ``Module``, associations) run in
    ``wolfsymb.mathematica_bridge.Session().eval(text)``, the session of ``WolfSymb[...]`` in the package.
    """
    if dialect is None:
        dialect = "mathematica" if _syntax == "mathematica" else "surface"
    kind, value = _core.run(text, dialect, dict(symbols or {}), context, strict)
    if kind == "expression":
        return value
    if kind == "series":
        return value
    if kind == "limit":
        return _limit_value(value)
    re, im, re_d, im_d, rad, certified = value
    return Ball(re, im, rad, re_d, im_d, certified)


# --------------------------------------------------------------------- time budgets

import contextlib as _contextlib
import time as _time


@_contextlib.contextmanager
def time_limit(seconds: float):
    """Cooperative time budget for kernel calls made in this thread.

    Long kernel loops check it and raise TimeBudgetExceeded; a nested limit
    can only shorten the outer one. A single FLINT call (one large product
    or factorisation) is not interrupted.
    """
    previous = _core.deadline_remaining()
    started = _time.monotonic()
    limit = seconds if previous < 0 else min(seconds, previous)
    _core.set_deadline(limit)
    try:
        yield
    finally:
        if previous < 0:
            _core.clear_deadline()
        else:
            left = previous - (_time.monotonic() - started)
            _core.set_deadline(max(left, 1e-9))


_time_limit_scope = time_limit


def interrupt_all() -> None:
    """Make every running kernel operation (any thread) stop at its next check."""
    _core.interrupt_all()


class AbortController:
    """One-shot, thread-safe cancellation handle for a calculation scope.

    ``abort()`` can be called from a UI/control thread. It never kills the
    process. Create a new handle for the next calculation; do not reset one
    while native workers may still hold it.
    """

    def __init__(self):
        self._native = _core.AbortController()

    def abort(self) -> bool:
        return self._native.abort()

    @property
    def requested(self) -> bool:
        return self._native.requested


@_contextlib.contextmanager
def abort_scope(controller: AbortController | None = None):
    """Run a calculation with a targeted abort handle; retain kernel context.

    An abort raises ``errors.OperationAborted`` (a KeyboardInterrupt subclass)
    and unwinds normally. Native parallel workers inherit the handle. Leaving
    the scope restores the previous cancellation context, even after abort.
    Completed assignments and external side effects are not rolled back.
    A single non-cooperative FLINT/Arb call may finish before observing abort.
    This stops execution; it is not a suspended native stack or a checkpoint.
    """
    controller = controller if controller is not None else AbortController()
    scope = _core.AbortScope(controller._native)
    try:
        _core.check_abort()
        yield controller
        _core.check_abort()  # Reject a result that raced with an abort request.
    finally:
        scope.close()


def check_abort() -> None:
    """Cancellation checkpoint for Python algorithms inside abort_scope()."""
    _core.check_abort()


def abort(controller: AbortController | None = None) -> bool:
    """Request a targeted stop; without a handle abort the innermost scope now.

    No active scope means False, never a global interrupt of unrelated work.
    """
    return controller.abort() if controller is not None else _core.abort_current()


def resident_memory() -> int:
    """Current resident memory of this process in bytes; -1 where the platform does not report it."""
    return _core.resident_memory()


@_contextlib.contextmanager
def memory_limit(max_bytes: int, *, interval: float = 0.01):
    """Soft guard on this process's resident memory: stop the enclosed calculation with MemoryBudgetExceeded.

    A watchdog thread reads the resident memory every ``interval`` seconds; above ``max_bytes`` it aborts the
    calculation as abort() would, at its next cooperative check, and the scope raises
    ``errors.MemoryBudgetExceeded`` instead of the OS killing the process. The limit is on the whole process,
    including data held before the scope. A single FLINT call (one large elimination) finishes before it can stop,
    so size such calls beforehand: the exact matrix routines check ``max_bytes=`` estimates before eliminating.
    """
    from .errors import MemoryBudgetExceeded, OperationAborted, UnsupportedDomainError
    import threading
    limit = int(max_bytes)
    if _core.resident_memory() < 0:
        raise UnsupportedDomainError("memory_limit: resident memory is not available on this platform")
    controller = AbortController()
    hit = []
    stop = threading.Event()

    def watch():
        while not stop.wait(interval):
            rss = _core.resident_memory()
            if rss > limit:
                hit.append(rss)
                controller.abort()
                return

    watcher = threading.Thread(target=watch, name="wolfsymb-memory-limit", daemon=True)
    watcher.start()
    try:
        with abort_scope(controller):
            yield
    except OperationAborted:
        if hit:
            raise MemoryBudgetExceeded(
                f"resident memory {hit[0] / 1e9:.2f} GB exceeded memory_limit {limit / 1e9:.2f} GB",
                data={"resident_bytes": hit[0], "max_bytes": limit}) from None
        raise
    finally:
        stop.set()
        watcher.join()


def _budgeted(fn, budget, *args, **kwargs):
    if budget is not None and budget.seconds is not None:
        with time_limit(budget.seconds):
            return _check_nodes(fn(*args, **kwargs), budget)
    return _check_nodes(fn(*args, **kwargs), budget)


# --------------------------------------------------------------------- tools for search and learning


def leaf_count(expr) -> int:
    """Mathematica's LeafCount of the expression (heads count; Rational and
    Complex are decomposed; exp(x) is Power[E, x])."""
    return _core.leaf_count(_as_expr(expr))


def digest(expr) -> str:
    """Stable SHA-256 digest of the L0 form, the same on every platform.

    Covers the structure, exact numbers, symbol names and assumptions,
    function heads and the context settings (``wolfsymb-digest-v1``).
    """
    return _core.digest(_as_expr(expr))


def stats(expr) -> dict:
    """Statistics from one traversal, without rendering the expression:
    unique_nodes, tree_size, depth, term_count, leaf_count,
    rational_in_symbols, polynomial, gaussian, max_coefficient_bits,
    symbols, calls."""
    return _core.stats(_as_expr(expr))


def poly_info(expr, variables=None) -> dict:
    """Degree vector, total degree, term count, coefficient height (bits)
    and rational content of a polynomial (expanded first if needed)."""
    return _core.poly_info(_as_expr(expr), list(variables or []))


def subexpr(expr, path) -> Expr:
    """The subexpression at a path of indices into ``Expr.args``."""
    return _core.subexpr(_as_expr(expr), list(path))


def replace_at(expr, path, value) -> Expr:
    """Replace only the occurrence at ``path`` (``replace`` replaces every
    occurrence of a subtree); the spine above it is rebuilt through L0."""
    expr = _as_expr(expr)
    return _core.replace_at(expr, list(path), _as_expr(value, expr.context))


def rebuild(like, args) -> Expr:
    """A node of the same kind as ``like`` built from a new argument list."""
    like = _as_expr(like)
    return _core.rebuild(like, [_as_expr(a, like.context) for a in args])


def numerator(expr, budget: Budget | None = None) -> Expr:
    return _budgeted(_core.numerator, budget, _as_expr(expr))


def denominator(expr, budget: Budget | None = None) -> Expr:
    return _budgeted(_core.denominator, budget, _as_expr(expr))


def factor_terms(expr, budget: Budget | None = None) -> Expr:
    """Pull out rational content and the common monomial: 6x^2 + 4x -> 2x(3x + 2)."""
    return _budgeted(_core.factor_terms, budget, _as_expr(expr))


_COEFF_OPS = {None: "", "": "", "together": "together", "cancel": "cancel", "factor": "factor",
              "expand": "expand", "factor_terms": "factor_terms"}


def collect(expr, variables, coeff_transform: str | None = None, budget: Budget | None = None) -> Expr:
    """Collect in the variables (nested in their order), like Mathematica's
    Collect; ``coeff_transform`` names an operation applied to coefficients:
    "together", "cancel", "factor", "expand" or "factor_terms"."""
    expr = _as_expr(expr)
    if isinstance(variables, Expr):
        variables = [variables]
    if coeff_transform not in _COEFF_OPS:
        raise ValueError(f"coeff_transform must be one of {sorted(k for k in _COEFF_OPS if k)}")
    return _budgeted(_core.collect, budget, expr, list(variables), _COEFF_OPS[coeff_transform])


def apart(expr, variable: Expr, budget: Budget | None = None) -> Expr:
    """Partial fractions in ``variable`` over Q (other symbols are
    coefficients), like Mathematica's Apart."""
    from .risch import clear_hidden_zeros    # a leading coefficient that is zero through relations (log(4) - 2 log(2))
    expr = clear_hidden_zeros(expr, variable)
    return _budgeted(_core.apart, budget, _as_expr(expr), variable)


def merge_terms(expr, indices, op: str = "together", variable: Expr | None = None,
                budget: Budget | None = None) -> Expr:
    """Apply ``op`` to the sum of the chosen terms (indices into ``expr.args``)
    of a sum and rebuild it. Operations: together, cancel, factor, expand,
    factor_terms, apart, collect (the last two need ``variable``)."""
    return _budgeted(_core.merge_terms, budget, _as_expr(expr), list(indices), op, variable)


def apply_op(expr, op: str, variable: Expr | None = None, budget: Budget | None = None) -> Expr:
    """A named operation: expand, together, cancel, factor, factor_terms,
    apart, collect, numerator, denominator."""
    return _budgeted(_core.apply_op, budget, _as_expr(expr), op, variable)


def is_expanded(expr) -> bool:
    return _core.is_expanded(_as_expr(expr))


def is_together(expr) -> bool:
    return _core.is_together(_as_expr(expr))


def is_factored(expr) -> bool:
    return _core.is_factored(_as_expr(expr))


def is_collected(expr, variables) -> bool:
    if isinstance(variables, Expr):
        variables = [variables]
    return _core.is_collected(_as_expr(expr), list(variables))


def is_apart(expr, variable: Expr) -> bool:
    return _core.is_apart(_as_expr(expr), variable)


def evaluate_mod(expr, variables, points, p: int) -> list:
    """Evaluate at many points modulo a prime p (rows of ``points`` give the
    values of ``variables``); None where a denominator vanishes mod p."""
    p = int(p)
    return _core.evaluate_mod(_as_expr(expr), list(variables), [[int(v) % p for v in pt] for pt in points], p)


# --------------------------------------------------------------------- simplification search


def measure(expr, name: str = "leaf_count") -> float:
    """A complexity measure: leaf_count, tree_size, dag_size, term_count or depth."""
    return _core.measure(_as_expr(expr), name)


def default_actions(expr, max_candidates: int = 64) -> list:
    """The kernel's default candidate moves for ``expr``, root first.

    Each action is a dict ``{"path", "op", "indices", "inner_op", "var",
    "prior"}``: apply ``op`` at ``subexpr(expr, path)``; ``merge_terms``
    applies ``inner_op`` to the sum of the chosen ``indices``."""
    return _core.default_actions(_as_expr(expr), int(max_candidates))


def apply_action(expr, action: dict) -> Expr:
    """Apply one move (a dict as returned by ``default_actions``). Only
    value-preserving operations are accepted."""
    return _core.apply_action(_as_expr(expr), action)


def _denominator_factors(e: Expr) -> set:
    """Irreducible factors (over Q) of the bases of negative integer powers in e."""
    out = set()
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "pow":
            b, k = n.args
            if k.is_number() and k.to_python() is not None and not isinstance(k.to_python(), complex) and k.to_python() < 0:
                f = factor(b)
                parts = f.args if f.kind == "mul" else [f]
                for q in parts:
                    base = q.args[0] if q.kind == "pow" else q
                    if not base.is_number() and free_symbols(base):
                        out.add(base)
        if n.kind in ("add", "mul", "pow", "call"):
            stack.extend(n.args)
    return out


_EXACT_VALUE_HEADS = frozenset(("sin", "cos", "tan", "sec", "csc", "cot", "asin", "acos", "atan", "polygamma"))
_RECIPROCAL_TRIG = frozenset(("sec", "csc", "cot", "sech", "csch", "coth"))


def _has_heads(e, names) -> bool:
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call" and x.head.name in names:
            return True
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


def _reciprocal_to_sin_cos(e):
    """e with sec, csc, cot, sech, csch, coth (and tan, tanh) written through sin, cos, sinh, cosh."""
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind == "call" and out.head.name in _RECIPROCAL_TRIG | {"tan", "tanh"} and len(out.args) == 1:
            a = out.args[0]
            out = {"sec": lambda: 1 / cos(a), "csc": lambda: 1 / sin(a), "cot": lambda: cos(a) / sin(a),
                   "tan": lambda: sin(a) / cos(a), "tanh": lambda: sinh(a) / cosh(a),
                   "sech": lambda: 1 / cosh(a), "csch": lambda: 1 / sinh(a),
                   "coth": lambda: cosh(a) / sinh(a)}[out.head.name]()
        memo[x] = out
        return out
    return walk(e)


def _reciprocal_to_sin_cos_only(e):
    """e with only sec, csc, cot, sech, csch, coth rewritten (tan, tanh kept)."""
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind == "call" and out.head.name in _RECIPROCAL_TRIG and len(out.args) == 1:
            a = out.args[0]
            out = {"sec": lambda: 1 / cos(a), "csc": lambda: 1 / sin(a), "cot": lambda: 1 / tan(a),
                   "sech": lambda: 1 / cosh(a), "csch": lambda: 1 / sinh(a),
                   "coth": lambda: 1 / tanh(a)}[out.head.name]()
        memo[x] = out
        return out
    return walk(e)


def _has_trig(e) -> bool:
    names = ("sin", "cos", "tan", "sinh", "cosh", "tanh", "exp", "sec", "csc", "cot", "sech", "csch", "coth")
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call" and x.head.name in names:
            return True
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


def simplify(expr, propose=None, estimate=None, measure: str = "leaf_count",
             budget: Budget | None = None, max_states: int = 200, max_candidates: int = 64,
             patience: int | str = "auto", report: bool = False, assumptions=None,
             denest: bool = True, rationalize=None, gamma: bool = True, powsimp: bool = True, modulo=None,
             moves: bool = True, full: bool = False):
    """Refine under scoped assumptions, then run bounded exact simplification search.

    ``denest`` (default True) denests ``sqrt(a + b sqrt(c))`` and cube roots when the result is proved equal and not
    larger; ``rationalize`` (default None = numeric algebraic denominators always; True or "always" also conjugates
    symbolic radicals with conditions; False off); ``gamma`` (default True) reduces Gamma, factorial, binomial,
    pochhammer and beta ratios (wolfsymb.denest, wolfsymb.gammasimp); ``powsimp`` (default True) merges
    ``a^n b^n`` and sums of logarithms when the bases are positive (wolfsymb.powsimp).

    ``patience`` (default "auto") ends the kernel search at a plateau: after max(8, n, 1.5 s) expanded states without
    improvement, n being the leaf count of the input and s the number of states it took to reach the current best form
    (status "plateau" in the report; wolfsymb.simplifyext.kernel_patience); an integer k stops after k states without
    improvement (the earlier default was 50; 0 never stops).

    ``modulo`` (equations: strings ``"a == b"``, ``eq`` expressions or a list of them) reduces the result by the
    Groebner basis of the equations (wolfsymb.modsimp.simplify_modulo).

    ``moves`` (default True) runs the second stage (wolfsymb.simpsearch): rule-database moves at any subexpression
    inside a bounded best-first search, and cancellation of sum terms proved zero by ``zerotest``; ``full=True``
    gives it the larger budget of ``fullSimplify``.

    Assumptions accepts native predicates, strings or Assumptions. report=True
    includes required_conditions and residual_assumptions alongside the existing
    search report; conditions retains the legacy cancelled-denominator factors.

    Results are memoised (wolfsymb.simplifyext.memo_get: key, bounds and bypass rules are documented there).
    """
    if not (report or propose or estimate or modulo is not None or budget is not None) and isinstance(expr, Expr):
        _X = (_SL or _simp_late()).X
        memo_get, memo_put, top_call = _X.memo_get, _X.memo_put, _X.top_call
        _mk = (expr, measure, max_states, max_candidates, patience, denest, rationalize, gamma, powsimp, moves, full)
        _hit = memo_get(_mk, assumptions)
        if _hit is not None:
            return _hit[0]
        _t0 = _time.perf_counter()
        with top_call:      # per-call caches of the stages (wolfsymb.simplifyext)
            _val = _simplify_impl(expr, propose, estimate, measure, budget, max_states, max_candidates, patience,
                                  report, assumptions, denest, rationalize, gamma, powsimp, modulo, moves, full)
        _fn = _core.function_names(expr)
        if "Gamma" in _fn or "gammaRegularized" in _fn:      # Gamma(n, z), Q(1/2, z), ... stay compact unless the closed form wins
            _val = _incomplete_gamma_if_smaller(expr, _val, propose, estimate, measure, budget, max_states, max_candidates,
                                                patience, report, assumptions, denest, rationalize, gamma, powsimp, modulo,
                                                moves, full)
        memo_put(_mk, assumptions, _val, _time.perf_counter() - _t0)
        return _val
    return _simplify_impl(expr, propose, estimate, measure, budget, max_states, max_candidates, patience, report,
                          assumptions, denest, rationalize, gamma, powsimp, modulo, moves, full)


def _incomplete_gamma_if_smaller(expr, val, *args, **kwargs):
    """The upper incomplete Gamma(a, z) and Q(a, z) of integer and half-integer order are not expanded at construction
    (as Mathematica); simplify tries the closed forms (wolfsymb.physics_special.function_expand: erfc, exp and polynomials)
    and returns that result only when it is strictly smaller by leaf count (Gamma(3, z) - exp(-z)(z^2 + 2z + 2) -> 0)."""
    from .physics_special import _incomplete_gamma_closed, _nodes
    todo = [n for n in _nodes(expr) if n.kind == "call" and n.name in ("Gamma", "gammaRegularized") and len(n.args) == 2
            and not n.head.orders and _incomplete_gamma_closed(n) is not None]
    if not todo or len(todo) > 8:
        return val
    ex = expr
    for n in todo:
        ex = replace(ex, n, _incomplete_gamma_closed(n))
    alt = _simplify_impl(ex, *args, **kwargs)
    return alt if isinstance(alt, Expr) and leaf_count(alt) < leaf_count(val) else val


_SL = None


def _simp_late():
    """The stage modules of simplify (they import api, so they are bound at the first call, not at import)."""
    global _SL
    import types
    from . import assumptions, simplifyext, simppipe, simpsearch, simprules, specialvalues, trig
    _SL = types.SimpleNamespace(A=assumptions, X=simplifyext, P=simppipe, Q=simpsearch, R=simprules, V=specialvalues,
                                T=trig)
    return _SL


def _simplify_impl(*args, **kwargs):
    """One simplify call: its C++ searches (main and rule-stage) share a deterministic work budget (cpp/tools/simplify.cpp,
    SizeLimits.session_work); the best state found so far is returned when it is exhausted."""
    _L = _SL or _simp_late()
    _L.P.session(True)
    try:
        return _simplify_impl_body(*args, **kwargs)
    finally:
        _L.P.session(False)


def _simplify_impl_body(expr, propose, estimate, measure, budget, max_states, max_candidates, patience, report,
                        assumptions, denest, rationalize, gamma, powsimp, modulo, moves, full, value_only=False):
    _L = _SL or _simp_late()        # the stage modules, imported once (a function-level import costs ~1 us per name)
    _refine, _report = _L.A._refine, _L.A._report
    original = _as_expr(expr)
    facts = _L.X.facts_for(assumptions)       # cached Assumptions(current_assumptions(), assumptions)
    if _L.P.RATIONAL and not (assumptions is not None or report or propose or estimate or modulo is not None or full
                              or budget is not None or value_only or facts.predicates) \
            and (measure, max_states, max_candidates, patience, denest, rationalize, gamma, powsimp, moves) == _SIMPLE_DEFAULTS \
            and _L.P.active():
        # rational functions of plain symbols: every stage in one C++ call (cpp/simplify, bindings/simplify_pipeline.cpp)
        _rv0 = _L.P.rational(original, facts)
        if _rv0 is not None:
            return _rv0
    if not (report or propose or estimate or modulo is not None) and measure == "leaf_count":
        _ev = _L.X.early_value(original, facts)    # a constant polynomial in sin, cos (one kernel call)
        if _ev is not None:
            return _ev
    _refine_needed, _symbol_subs = (_L.X.refine_needed if facts.predicates else _L.X.refine_needed_plain), _L.X.symbol_subs
    e = _refine(original, facts) if _refine_needed(original) else original
    _ext = dict(denest=denest, rationalize=rationalize, gamma=gamma, powsimp=powsimp, facts=facts)
    _pre_simplify = _L.X.pre_simplify
    e, _pre_conditions = _pre_simplify(e, **_ext)
    forward = _symbol_subs(e, facts)
    if not (forward or report or propose or estimate or modulo is not None) and measure == "leaf_count":
        _fp = _L.X.fast_path(e)      # cheap tiers before the search (W6-4)
        if _fp is not None:
            return _fp
    back = {v: k for k, v in forward.items()}
    r = _simplify_search(substitute(e, forward) if forward else e, propose, estimate, measure,
                         budget, max_states, max_candidates, patience, report=True,
                         conditions=report and not value_only)
    _rv = substitute(r["value"], back) if back else r["value"]
    r["value"] = _refine(_rv, facts) if _refine_needed(_rv) else _rv
    _post, _post_conditions = _pre_simplify(r["value"], post=True, **_ext)
    if _post is not r["value"]:
        r["value"] = _post
        if measure == "leaf_count":
            r["cost_after"] = leaf_count(_post)
    if moves and measure == "leaf_count":  # rule moves and equivalence cancellation (wolfsymb.simpsearch)
        _extend, _FULL, _SIMPLE = _L.Q.extend, _L.Q.FULL, _L.Q.SIMPLE
        _inner = lambda x: substitute(_simplify_search(substitute(x, forward) if forward else x, propose, estimate,
                                                       measure, budget, 40, 32, 15), back if back else {})
        _trace = []
        _v = _extend(r["value"], facts, _inner, _FULL if full else _SIMPLE, trace=_trace)
        if _v is not r["value"]:
            r["value"], r["trace"] = _v, list(r["trace"]) + _trace
            r["cost_after"] = leaf_count(_v)
    if modulo is not None:  # equations: reduce by their Groebner basis (wolfsymb.modsimp)
        from .simplifyext import modulo_pass
        r["value"] = modulo_pass(r["value"], modulo)
        if measure == "leaf_count":
            r["cost_after"] = leaf_count(r["value"])
    if measure == "leaf_count" and modulo is None and rationalize not in (True, "always") \
            and r["value"] is not original and _core.free_symbols(original) and leaf_count(r["value"]) > leaf_count(original):
        # never larger than a symbolic input, as Mathematica's Simplify (abs(x) with x < 0 stays abs(x), not -x);
        # closed constants keep their evaluated forms (zeta(4) = pi^4/90); an explicit rationalize=True may grow the
        # expression. Simplify corpus 1, W9-5.
        r["value"] = original
        r["cost_after"] = leaf_count(original)
    if not report or value_only:     # value_only: report=True search settings (no fast path) without building the report
        return r["value"]
    if back:
        r["conditions"] = [substitute(p, back) for p in r["conditions"]]
        r["trace"] = [{**step, "result": substitute(step["result"], back)} for step in r["trace"]]
    result = {**r, **_report(r["value"], original, facts, "simplify")}
    result["required_conditions"] += [ne(p, 0) for p in r["conditions"] if facts.ask(ne(p, 0)) is not True]
    result["required_conditions"] += list(_pre_conditions) + list(_post_conditions)
    result["required_conditions"] = sorted(set(result["required_conditions"]), key=str)
    result["profile"] = f"search:{max_states}/{max_candidates}/{patience}"
    return result


_SIMPLE_DEFAULTS = ("leaf_count", 200, 64, "auto", True, None, True, True, True)     # simplify's own defaults

_TRIG_STAGE_LEAVES = 1500     # largest input of the trigonometric stage (corpora and fuzz: 259)
_TRIG_STAGE_TERMS = 50000     # term budget of its expansions (corpora and fuzz: the largest candidate has ~2 000)
_TRIG_STAGE_SECONDS = 20.0    # wall-clock backstop of the stage (corpora and fuzz: at most 0.6 s)


_CIRCULAR_HYPERBOLIC = frozenset(("sin", "cos", "tan", "sinh", "cosh", "tanh", "sec", "csc", "cot", "sech", "csch", "coth"))


def _trig_stage_possible(v, _L):
    """False when the trigonometric stage cannot shorten ``v``: its only trigonometric heads are exp with real arguments
    (exp(y), exp(3)): expansion and reduction act on circular and hyperbolic calls and on exp of a complex argument, and
    the search already reduces expressions in exp(real) as rational functions of those atoms. Everything else runs the stage."""
    if _L.R.has_heads(v, _CIRCULAR_HYPERBOLIC):
        return True
    if not _L.P.active():
        return True
    return _L.P.has_complex_number(v)


def _trig_stage(v, seconds):
    """trig.trig_simplify(v) bounded: it expands (trig_expand, expand) without a term budget, and a 750-leaf sum with
    nested sin(sin(2 x - 2)) and tan(sin(..)) reached 1.5 GB. Inputs of more than _TRIG_STAGE_LEAVES leaves are
    skipped, the rest runs under a cooperative time limit (a kernel loop raises, the candidate is dropped); v is
    returned unchanged then (docs/agents/w10-18b/NOTES.md)."""
    if leaf_count(v) > _TRIG_STAGE_LEAVES:
        return v
    from .errors import BudgetExceeded
    T = (_SL or _simp_late()).T
    outer, T._TERM_CAP[0] = T._TERM_CAP[0], _TRIG_STAGE_TERMS
    try:
        with time_limit(min(float(seconds), _TRIG_STAGE_SECONDS)):
            out = T.trig_simplify(v)
    except BudgetExceeded:
        out = v
    finally:
        T._TERM_CAP[0] = outer
    return out


def _simplify_search(expr, propose=None, estimate=None, measure: str = "leaf_count",
             budget: Budget | None = None, max_states: int = 200, max_candidates: int = 64,
             patience: int | str = 50, report: bool = False, conditions: bool = True):
    """The simplest equal form found by a best-first search over exact moves (an Expr).

    The search is deterministic: it is bounded by ``max_states`` expanded states
    (and ``patience`` expansions without improvement), never by the clock, so the
    result is the same on every machine. ``budget=Budget(seconds=s)`` adds a hard
    wall-clock abort (default 60 s), reported as status "time".

    Moves: expand, together, cancel, factor, factor_terms, apart, collect, pairwise
    merges, the assumption-guarded rules (sqrt and log of positive quantities,
    exp(log z) = z, log(exp z) = z for real z) and the Pythagorean rewrites
    (sin^2 + cos^2 = 1, cosh^2 - sinh^2 = 1). ``propose(expr) -> list[action]`` and
    ``estimate(expr) -> float`` plug in a strategy (e.g. a learned policy).

    ``report=True`` returns ``{"value", "cost_before", "cost_after", "trace",
    "states", "status", "trust", "conditions"}``: ``status`` is "complete",
    "stalled", "plateau" (patience "auto"), "budget" (states), "time" or "optimal" (the best form reached a proved lower
    bound of the measure, so the rest of the search could not change it); ``conditions`` lists the factors whose
    nonvanishing the result assumes (denominators cancelled along the way, e.g.
    x - 1 for (x^2 - 1)/(x - 1) -> x + 1); ``trust`` is "certified" (every step is an
    exact kernel operation, valid where the conditions hold).
    """
    e = _as_expr(expr)
    seconds = budget.seconds if budget is not None and budget.seconds is not None else 60.0
    _L = _SL or _simp_late()
    _kernel_patience = _L.X.kernel_patience
    _TRIG_HEADS, _has_heads = _L.R.TRIG_HEADS, _L.R.has_heads     # per-call head memo (same answers)
    _sv_heads, _special_values = _L.V.call_heads, _L.V.special_values
    _values_possible = _L.P.values_possible       # C++ probe: False when neither stage can match
    _sv_may, _ex_may = _values_possible(e)
    if _sv_may and _has_heads(e, _sv_heads()):
        e = _special_values(e)      # registry of special values (wolfsymb.specialvalues, plan C4)
        _ex_may = _values_possible(e)[1]
    if _ex_may and _has_heads(e, _EXACT_VALUE_HEADS):
        # exact values with nested radicals (sin(pi/12), atan(2 - sqrt(3)), polygamma(1, 1/4)): wolfsymb.trig
        e = _L.T.exact_values(e)
    patience = _kernel_patience(patience, e)    # "auto" -> the kernel's plateau rule (cpp/tools/simplify.cpp)
    r = _core.simplify(e, propose, estimate, measure, float(seconds),
                       int(max_states), int(max_candidates), int(patience))
    if measure == "leaf_count" and _has_heads(r["value"], _RECIPROCAL_TRIG):
        # sec, csc, cot (and the hyperbolic ones) through sin and cos for the search; kept when shorter
        alt = _core.simplify(_reciprocal_to_sin_cos(r["value"]), propose, estimate, measure, float(seconds),
                             int(max_states), int(max_candidates), int(patience))["value"]
        if _has_heads(alt, _TRIG_HEADS):
            t = _trig_stage(alt, seconds)
            alt = t if leaf_count(t) < leaf_count(alt) else alt
        if leaf_count(alt) < leaf_count(r["value"]):
            r["trace"] = list(r["trace"]) + [{"action": "reciprocal_trig", "result": alt}]
            r["value"] = alt
    if measure == "leaf_count" and _has_heads(r["value"], _TRIG_HEADS) and _trig_stage_possible(r["value"], _L):
        # Trigonometric forms: expansion, reduction and the exponential zero test (wolfsymb.trig).
        t = _trig_stage(r["value"], seconds)
        if leaf_count(t) < leaf_count(r["value"]):
            r["trace"] = list(r["trace"]) + [{"action": "trig_simplify", "result": t}]
            r["value"] = t
    if not report:
        return r["value"]
    if not conditions:      # the caller (simplify without report=True) never reads the cancelled-denominator factors
        r["conditions"], r["trust"] = [], "certified"
        return r
    states = [e] + [step["result"] for step in r["trace"]]
    before = set()
    for st in states:
        before |= _denominator_factors(st)
    after = _denominator_factors(r["value"])
    r["conditions"] = sorted((f for f in before if f not in after), key=lambda f: _core.to_text(f, "surface"))
    r["trust"] = "certified"
    return r


# --------------------------------------------------------------------- self-description

_CAPABILITIES = (
    "parse", "to_text", "to_mathematica", "expand_to_file", "load_terms", "from_mathematica", "serialize", "deserialize", "digest",
    "expand", "together", "cancel", "factor", "factor_terms", "gcd_poly", "resultant", "discriminant", "collect", "apart",
    "numerator", "denominator", "merge_terms", "apply_op", "coeff", "coefficients", "degree", "poly_info",
    "diff", "gradient", "jacobian", "hessian", "derivatives_at", "series", "asymptotic", "limit",
    "equivalent", "evaluate", "evaluate_mod", "leaf_count", "stats", "subexpr", "replace_at", "rebuild",
    "is_expanded", "is_together", "is_factored", "is_collected", "is_apart", "time_limit",
    "interrupt_all", "run", "set_threads", "simplify", "default_actions", "apply_action", "measure",
    "Assumptions", "assuming", "refine", "complex_expand", "full_simplify",
    "PackedMatrix", "packed_matrix", "normal", "SparseArray", "linear_solve", "row_reduce", "matrix_rank", "null_space", "coefficient_arrays",
    "nintegrate", "QuadratureResult", "Contour",
    "RationalLinearSystem", "SystemLocalBasis", "SystemTransport", "LinearSystemSolution", "dsolve_linear",
    "ODESystem", "ODESolution", "ODEEvent", "solve_ivp", "ndsolve", "ShootingResult", "shooting_solve",
    "eigensystem", "eigenvalues", "eigenvectors", "numerical_matrix_exp", "numerical_rank",
    "matrix_power", "matrix_dot", "matrix_transpose", "matrix_det", "matrix_inverse", "lattice_reduce",
    "AbortController", "abort_scope", "abort", "check_abort",
    "quotient_ring", "algebra", "commutator", "anticommutator", "weyl_algebra", "lie_algebra",
    "clifford_algebra", "grassmann_algebra", "q_commuting_algebra", "q_oscillator", "shift_algebra",
    "differential_algebra", "virasoro_algebra", "series_weighted",
)


def capabilities() -> dict:
    """What this installed version implements (feature detection for clients)."""
    import wolfsymb as _ws

    return {
        "version": _ws.__version__,
        "digest_scheme": "wolfsymb-digest-v1",
        "function_catalogue": "wolfsymb.function_catalogue()",
        "serialization_schema": 1,
        "functions": {name: callable(getattr(_ws, name, None)) for name in _CAPABILITIES},
        "neural_runtime": hasattr(_core, "neural"),
        "abort": {
            "request_scoped": hasattr(_core, "AbortController"),
            "parallel_workers": hasattr(_core, "AbortController"),
            "preserves_context": True,
            "resumes_native_stack": False,
            "hard_interrupts_foreign_calls": False,
        },
        "limits": {
            "factor": "over Q, over Q(i) with gaussian=True, over F_p with modulus=p",
            "apart": "over Q; parameters as coefficients",
            "time_limit": "cooperative; single FLINT calls are not interrupted",
            "quotient_ring": "Buchberger over Q(i)(parameters); inverses need a zero-dimensional or elimination quotient",
            "algebra": "unique normal forms when confluent; family confluence checked on a label window",
        },
    }
