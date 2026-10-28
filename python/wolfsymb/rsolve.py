"""Recurrence solving (core plan C7): ``rsolve`` and generating functions.

``rsolve(eqs, f, n)`` solves an ordinary difference equation for an unknown sequence f(n) in the manner of
Mathematica's RSolve. ``eqs`` is one equation or a list of equations and initial values (``f(0) = 1``); an
equation is an ``Equation`` (script syntax ``a == b``), a pair ``(lhs, rhs)`` or an expression equal to zero.
The result is the closed form of f(n); with fewer initial values than the order it contains the constants
C1, C2, ... (names already present are skipped). Several branches would be returned as a list.

Classes, tried in this order:

1. linear with constant coefficients: the characteristic polynomial and its roots (``roots``, exact: radicals,
   or ``root`` objects). A root of multiplicity m gives n^k r^n, k < m; complex-conjugate pairs with an
   argument that is a rational multiple of pi become rho^n cos(theta n) and rho^n sin(theta n), otherwise
   the exponentials r^n, conj(r)^n. A right-hand side that is a sum of polynomial * exponential * sin/cos
   terms in n is handled by undetermined coefficients (annihilator calculus, resonance included); any other
   right-hand side by variation of constants, a sum evaluated with ``summation.closed_sum``;
2. linear with polynomial coefficients: hypergeometric solutions by Petkovsek's Hyper
   (``hypergeom.recognize.hyper_solutions``); when they do not span the solution space, reduction of order
   and a closed form of the sum of the resulting lower-order solutions (d'Alembertian solutions); rational and
   hypergeometric right-hand sides by Abramov's algorithm (``recognize.particular_solution``);
3. first order f(n+1) = a(n) f(n) + b(n): product and sum closed forms (``closed_product``/``closed_sum``);
4. nonlinear: f(n+1) = c f(n)^k and the Moebius (Riccati) form f(n+1) = (a f(n) + b)/(c f(n) + d);
5. initial values: the constants are solved for exactly.

A general solution is returned only when the solutions found span the solution space; otherwise a coded
``UnsupportedDomainError`` is raised (or, with ``partial=True``, a ``PartialSolution`` listing what was found).
Every solution is checked against the recurrence at n = 0 .. 29 with exact values before it is returned.

``generating_function(a, n, x)`` is sum_{n >= 0} a(n) x^n in closed form; ``series_coefficient(gf, x, n)`` is the
inverse for rational generating functions (script ``generatingFunction``, ``seriesCoefficient``).
"""

from __future__ import annotations

from fractions import Fraction

from . import _core, api
from ._core import Expr, FunctionHead
from .trig import exp_to_trig, trig_expand, trig_to_exp
from .errors import UnsupportedDomainError, UsageError, UndefinedValueError, WolfSymbError

__all__ = ["rsolve", "PartialSolution", "generating_function", "series_coefficient", "normalize_shifts"]

_CHECK_TERMS = 16
_TRIG = frozenset(("sin", "cos", "tan", "sinh", "cosh", "sec", "csc", "cot"))


# ------------------------------------------------------------------ small helpers

def _num(x) -> Expr:
    if isinstance(x, Expr):
        return x
    if isinstance(x, Fraction):
        return api.rational(x.numerator, x.denominator)
    return api.number(x)


def _simp(e) -> Expr:
    e = _num(e)
    if e.kind in ("number", "symbol"):     # already simplest (no simplifier call, cold or memoised)
        return e
    if _heavy(e):                          # Cardano radicals: simplify is far too slow; values are checked numerically
        return e
    return api.simplify(e)


def _heavy(e) -> bool:
    if api.leaf_count(e) > 400:
        return True
    for s in _walk(e):
        if s.kind == "pow" and s.args[1].kind == "number":
            q = _rat(s.args[1])
            if q is not None and q.denominator > 2:
                return True
    return False


def _is_number(e) -> bool:
    return isinstance(e, Expr) and e.kind == "number"


def _rat(e):
    """Fraction of an exact rational number expression, else None."""
    if isinstance(e, (int, Fraction)):
        return Fraction(e)
    if isinstance(e, Expr) and e.kind == "number":
        try:
            v = e.to_python()
        except TypeError:
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _free(e, n) -> bool:
    """True when the expression does not depend on the symbol n."""
    return n not in api.free_symbols(_num(e))


def _has_symbols(e) -> bool:
    return bool(api.free_symbols(_num(e)))


def _walk(e):
    yield e
    if isinstance(e, Expr) and e.kind not in ("number", "symbol", "constant"):
        for a in e.args:
            yield from _walk(a)


def _unfact(e):
    """factorial(x) -> gamma(x + 1) (the numerical evaluator has no factorial head)."""
    e = _num(e)
    names = set(_core.function_names(e))
    if not ({"factorial", "pochhammer"} & names):
        return e
    from .calculus import rebuild_node

    def visit(x):
        if x.kind in ("number", "symbol", "constant"):
            return x
        x = rebuild_node(x, [visit(a) for a in x.args])
        if x.kind == "call" and x.name == "factorial":
            return api.gamma(x.args[0] + 1)
        if x.kind == "call" and x.name == "pochhammer" and len(x.args) == 2:
            return api.gamma(x.args[0] + x.args[1]) / api.gamma(x.args[0])
        return x
    return visit(e)


def _cx(e):
    """Complex floating value of an exact closed expression (30 digits through Arb), or None."""
    try:
        b = api.evaluate(_unfact(e), backend="arb", digits=40)
        return complex(float(b.real), float(b.imag))
    except (WolfSymbError, ValueError, TypeError, ArithmeticError, AttributeError):
        return None


def _zero(e) -> bool:
    """e is zero: for a closed numeric expression to 40 digits (120-digit Arb evaluation), else exactly after
    simplification."""
    e = _num(e)
    if not _has_symbols(e):
        try:
            b = api.evaluate(_unfact(e), backend="arb", digits=120)
            return abs(float(b.real)) < 1e-40 and abs(float(b.imag)) < 1e-40
        except (WolfSymbError, ValueError, TypeError, ArithmeticError, AttributeError):
            pass
    e = _simp(e)
    if _is_number(e):
        return _rat(e) == 0 if _rat(e) is not None else False
    return False


def _same(a, b) -> bool:
    """a and b are the same number (exact test, then numerical)."""
    if _zero(a - b):
        return True
    try:
        a2 = _simp(exp_to_trig(a)) if "exp" in _core.function_names(_num(a)) else a
        b2 = _simp(exp_to_trig(b)) if "exp" in _core.function_names(_num(b)) else b
        return _zero(a2 - b2)
    except Exception:  # noqa: BLE001
        return False


def _at(e, n, k) -> Expr:
    e = _num(e)
    if e.kind == "number" or (e.kind != "symbol" and n not in api.free_symbols(e) and not _has_symbols(e)):
        return e                           # a constant coefficient: nothing to substitute or simplify
    v = api.substitute(e, {n: _num(k)})
    return _simp_closed(v)


def _simp_closed(v) -> Expr:
    """Value of a closed-form term at an integer index. A numeric value (no symbols) is brought to canonical radical
    form by ``expand`` (exact, a few microseconds) instead of the full simplifier search, which cost ~0.5 ms per value
    and dominated every solved recurrence; values with parameters still go through ``simplify``."""
    v = _num(v)
    if v.kind == "number":
        return v
    if not _has_symbols(v) and not _heavy(v):
        try:
            return api.expand(v)
        except WolfSymbError:
            pass
    return _simp(v)


def _bad_value(v: Expr) -> bool:
    s = str(v)
    return "zoo" in s or "Indeterminate" in s or "oo" in s or "nan" in s


def _poly_coeffs(p, n) -> dict:
    """{degree: coefficient} of a polynomial in n (coefficients may contain parameters)."""
    d = api.coefficients(api.expand(_num(p)), [n])
    return {k[0]: v for k, v in d.items()}


def _polynomial_in(p, n) -> bool:
    try:
        cs = api.coefficients(api.expand(_num(p)), [n])
    except WolfSymbError:
        return False
    return all(k[0] >= 0 for k in cs)


def _constants(count, avoid):
    taken = {str(s) for e in avoid for s in api.free_symbols(_num(e))}
    out, k = [], 1
    while len(out) < count:
        if f"C{k}" not in taken:
            out.append(api.symbol(f"C{k}"))
        k += 1
    return out


class _Unsupported(UnsupportedDomainError):
    def __init__(self, msg):
        super().__init__(msg if str(msg).startswith("rsolve:") else f"rsolve: {msg}")


def _unsupported(msg):
    return UnsupportedDomainError(f"rsolve: {msg}")


# ------------------------------------------------------------------ solutions with exact values

class _Sol:
    """A solution of the recurrence: its closed form ``expr`` (in n) and a function giving its exact value at an
    integer index (independent of the closed form, so that the closed form can be checked against it)."""

    def __init__(self, expr, n, valfn=None):
        self.expr = expr
        self.n = n
        self.root = None                   # (r, k) for n^k r^n with r a characteristic root
        self._valfn = valfn
        self._cache = {}

    def val(self, k):
        if k not in self._cache:
            if self._valfn is not None:
                v = self._valfn(k)
            else:
                v = _at(self.expr, self.n, k)
            self._cache[k] = _simp_closed(v)
        return self._cache[k]


class PartialSolution:
    """Result of ``rsolve(..., partial=True)`` when the solutions found do not span the solution space.

    ``solutions`` lists independent solutions of the homogeneous equation, ``particular`` a particular solution of
    the inhomogeneous one (or None), ``order`` the order of the recurrence; ``complete`` is False. It is NOT the
    general solution."""

    complete = False

    def __init__(self, solutions, particular, order, reason):
        self.solutions = list(solutions)
        self.particular = particular
        self.order = order
        self.reason = reason

    def __repr__(self):
        return (f"PartialSolution(order {self.order}, {len(self.solutions)} independent solution(s) found: "
                f"{[str(s) for s in self.solutions]}, particular={self.particular}; {self.reason})")


# ------------------------------------------------------------------ parsing

def _resolve_f(f, n):
    if isinstance(f, str):
        name = f
    elif isinstance(f, FunctionHead):
        name = f.name
    elif isinstance(f, Expr) and f.kind == "call":
        name = f.name
        if n is None and len(f.args) == 1:
            n = f.args[0]
    elif isinstance(f, Expr) and f.kind == "symbol":
        name = f.name
    else:
        raise UsageError("rsolve: the unknown must be a function name or an applied function f(n)")
    if isinstance(n, str):
        n = api.symbol(n)
    if not (isinstance(n, Expr) and n.kind == "symbol"):
        raise UsageError("rsolve: the variable n must be a symbol")
    return name, n


def _zero_form(eq):
    from .calculus import Equation
    if isinstance(eq, Equation):
        return eq.expr()
    if isinstance(eq, tuple) and len(eq) == 2:
        return _num(eq[0]) - _num(eq[1])
    return _num(eq)


def _f_nodes(e, name):
    seen, out = set(), []
    for s in _walk(e):
        if s.kind == "call" and s.name == name:
            if len(s.args) != 1:
                raise UsageError(f"rsolve: {name} must have one argument")
            if str(s) not in seen:
                seen.add(str(s))
                out.append(s)
    return out


def _int_value(e):
    v = _rat(e)
    return int(v) if v is not None and v.denominator == 1 else None


def _offset(node, n):
    d = _simp(api.expand(node.args[0] - n))
    k = _int_value(d)
    if k is None:
        raise _unsupported(f"the argument {node.args[0]} of {node.name} is not n plus an integer")
    return k


def _lcm_dens(dens, n):
    dens = [d for d in dens if not _free(d, n)]
    if not dens:
        return _num(1)                     # constant coefficients: no import of the hypergeometric machinery
    from .hypergeom import recognize
    return recognize._lcm(dens, n)


def _parse(eqs, name, n):
    """-> (kind, data, inits): kind 'linear' with (a, g, r) or 'nonlinear' with (E, y0, y1)."""
    items = list(eqs) if isinstance(eqs, list) else [eqs]
    rec, inits = None, {}
    for eq in items:
        z = _zero_form(eq)
        nodes = _f_nodes(z, name)
        if not nodes:
            if _simp(z) == 0:
                continue
            raise UsageError(f"rsolve: the equation {z} = 0 does not involve {name}")
        if all(_free(nd.args[0], n) for nd in nodes):
            if len(nodes) != 1:
                raise UsageError("rsolve: an initial value must be of the form f(k) = value")
            nd = nodes[0]
            k = _int_value(nd.args[0])
            if k is None:
                raise UsageError("rsolve: the index of an initial value must be an integer")
            s = api.symbol("wsRInit")
            E = api.replace(z, nd, s)
            c = api.diff(E, s)
            if not _free(c, s) or _simp(c) == 0:
                raise UsageError("rsolve: an initial value must be linear in f(k)")
            v = _simp(-api.substitute(E, {s: _num(0)}) / c)
            if k in inits and not _zero(inits[k] - v):
                raise UndefinedValueError(f"rsolve: contradictory initial values for {name}({k})")
            inits[k] = v
        else:
            if rec is not None:
                raise _unsupported("systems of recurrences (more than one equation in f(n + k)) are not supported")
            rec = (z, nodes)
    if rec is None:
        raise UsageError("rsolve: no recurrence found (an equation in f(n + k) with symbolic n)")
    z, nodes = rec
    offs = {}
    for nd in nodes:
        offs[_offset(nd, n)] = nd
    ys = {k: api.symbol("wsRY" + (str(k) if k >= 0 else "m" + str(-k))) for k in offs}
    E = z
    for k, nd in offs.items():
        E = api.replace(E, nd, ys[k])
    ysyms = set(ys.values())
    cs = {k: api.diff(E, ys[k]) for k in offs}
    linear = all(not (api.free_symbols(c) & ysyms) for c in cs.values())
    if not linear:
        if any(k not in (min(offs), min(offs) + 1) for k in offs) or len(offs) != 2:
            raise _unsupported("a nonlinear recurrence is only supported in the form f(n + 1) = G(f(n))")
        k0 = min(offs)
        if k0 != 0:
            E = api.substitute(E, {n: n - k0})
            ys0, ys1 = ys[k0], ys[k0 + 1]
        else:
            ys0, ys1 = ys[0], ys[1]
        return "nonlinear", (E, ys0, ys1), inits
    g = _simp(-api.substitute(E, {y: _num(0) for y in ysyms}))
    m, M = min(offs), max(offs)
    r = M - m
    # rational coefficients -> polynomial coefficients
    parts = []
    dens = []
    for k in range(m, M + 1):
        c = api.together(_simp(cs[k])) if k in cs else _num(0)
        nu, de = api.fraction(c)
        if not _polynomial_in(nu, n) or not _polynomial_in(de, n):
            raise _unsupported(f"the coefficient {c} of {name}(n + {k}) is not a rational function of n")
        parts.append((nu, de))
        dens.append(de)
    L = _lcm_dens(dens, n)
    a = []
    for nu, de in parts:
        a.append(api.expand(api.together(nu * L / de)))
    if r == 0:
        raise _unsupported("the equation does not relate different values of the sequence")
    if m > 0 and any(k < m for k in inits):
        raise _unsupported(f"the recurrence relates only f(n) with n >= {m}; initial values at smaller indices are free")
    if m != 0:
        a = [api.expand(api.substitute(c, {n: n - m})) for c in a]
        g = api.substitute(g, {n: n - m})
    g = _simp(g * L if not _free(L, n) or L != _num(1) else g)
    if m != 0:
        pass
    a = [_simp(c) for c in a]
    if _simp(a[0]) == 0 or _simp(a[-1]) == 0:
        raise _unsupported("the leading or trailing coefficient vanishes identically")
    return "linear", (a, g, r), inits


# ------------------------------------------------------------------ exponential-polynomial decomposition

def _linear_in(e, n):
    """(a, d) with e = a n + d, a and d free of n, else None."""
    a = _simp(api.diff(e, n))
    if not _free(a, n):
        return None
    d = _simp(e - a * n)
    if not _free(d, n):
        return None
    return a, d


def _exp_poly(g, n):
    """g as sum of c n^k lam^n: {key: [lam, {k: c}]}, or None."""
    g = _num(g)
    if _simp(g) == 0:
        return {}
    if _TRIG & set(_core.function_names(g)):
        try:
            g = trig_to_exp(g)
        except Exception:  # noqa: BLE001
            return None
    g = api.expand(g)
    terms = list(g.args) if g.kind == "add" else [g]
    out = {}
    for t in terms:
        factors = list(t.args) if t.kind == "mul" else [t]
        const, k, lam, ea = _num(1), 0, _num(1), _num(0)
        for f in factors:
            if _free(f, n):
                const = const * f
            elif f == n:
                k += 1
            elif f.kind == "pow":
                base, ex = f.args
                if base == n:
                    ik = _int_value(ex)
                    if ik is None or ik < 0:
                        return None
                    k += ik
                elif _free(base, n):
                    ad = _linear_in(ex, n)
                    if ad is None:
                        return None
                    lam = lam * base ** ad[0]
                    const = const * base ** ad[1]
                else:
                    return None
            elif f.kind == "call" and f.name == "exp":
                ad = _linear_in(f.args[0], n)
                if ad is None:
                    return None
                ea = ea + ad[0]
                const = const * api.exp(ad[1])
            else:
                return None
        lam = _simp(lam)
        ea = _simp(ea)
        lamn = lam ** n * (api.exp(ea * n) if ea != 0 else _num(1))
        lam = lam * (api.exp(ea) if ea != 0 else _num(1))
        key = str(lam)
        ent = out.setdefault(key, [lam, lamn, {}])
        ent[2][k] = ent[2].get(k, _num(0)) + const
    return out


# ------------------------------------------------------------------ constant coefficients

def _const_roots(a, n):
    lam = api.symbol("wsRLam")
    P = sum((_num(c) * lam ** j for j, c in enumerate(a)), _num(0))
    from .algebraic import roots
    return roots(P, lam)


def _classify(r):
    """('real', None) | ('upper', conj) | ('lower', None) | ('unknown', None) for a root expression."""
    if _rat(r) is not None:
        return "real", None
    z = _cx(r)
    if z is None:
        return "unknown", None
    if abs(z.imag) < 1e-12 * max(1.0, abs(z)):
        return "real", None
    if z.imag > 0:
        return "upper", api.conjugate(r)
    return "lower", None


def _polar(r):
    """rho (exact) and theta/pi (Fraction) of a complex algebraic number with theta a rational multiple of pi,
    else None."""
    z = _cx(r)
    if z is None:
        return None
    import math
    th = math.atan2(z.imag, z.real) / math.pi
    frac = None
    for q in (1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 16, 20, 24, 30, 36, 40, 60):
        p = round(th * q)
        if abs(th * q - p) < 1e-9:
            frac = Fraction(p, q)
            break
    if frac is None:
        return None
    m2 = abs(z) ** 2
    q = Fraction(m2).limit_denominator(10000)
    if not _zero(_simp(api.expand(r * api.conjugate(r))) - _num(q)) and not _zero(api.re(r) ** 2 + api.im(r) ** 2 - _num(q)):
        return None
    rho2 = _num(q)
    rho = _simp(api.sqrt(rho2))
    check = rho * (api.cos(_num(frac) * api.pi) + api.I * api.sin(_num(frac) * api.pi))
    if not _zero(r - check):
        return None
    return rho, frac, rho2


def _const_homog(a, n, real=True):
    """Basis of the constant-coefficient homogeneous recurrence sum a_j f(n + j) = 0."""
    rts = _const_roots(a, n)
    basis = []
    seen_conj = []
    for r, m in rts:
        if _rat(r) == 0:
            raise _unsupported("the characteristic polynomial has the root 0 (the trailing coefficient vanishes): the "
                               "closed form would hold only from some n on; solve the shifted recurrence")
        kind, conj = _classify(r)
        if kind == "lower":
            if real and any(_same(r, c) for c in seen_conj):
                continue
            if real and _polar(r) is not None or real and _polar(api.conjugate(r)) is not None:
                continue
        if kind == "upper" and real:
            pol = _polar(r)
            if pol is not None:
                rho, frac, rho2 = pol
                seen_conj.append(_simp(conj))
                theta = _num(frac) * api.pi
                if rho == 1:
                    amp = _num(1)
                else:
                    q = _rat(rho2)
                    amp = (_num(rho2) ** (n / 2)) if q is not None and _rat(rho) is None else rho ** n
                for k in range(m):
                    pk = n ** k if k else _num(1)
                    basis.append(_Sol(pk * amp * api.cos(theta * n), n))
                    basis.append(_Sol(pk * amp * api.sin(theta * n), n))
                continue
        for k in range(m):
            pk = n ** k if k else _num(1)
            sol = _Sol(pk * r ** n, n)
            sol.root = (r, k)
            basis.append(sol)
    return basis


def _root_ok(a, r, k) -> bool:
    """n^k r^n solves sum a_j f(n + j) = 0 (numeric a_j), proved exactly: r is a root of P(lam) = sum a_j lam^j
    of multiplicity > k, i.e. P(r) = P'(r) = ... = P^(k)(r) = 0, each an exact ``expand`` to 0 (radicals of a
    quadratic or a binomial). False when that is not decided this way (the caller then checks values)."""
    cs = [_rat(c) for c in a]
    if any(c is None for c in cs):
        return False
    for i in range(k + 1):
        v = _num(0)
        for j, c in enumerate(cs):
            if j >= i and c:
                f = 1
                for t in range(i):
                    f *= j - t
                v = v + _num(c * f) * r ** (j - i)
        try:
            if api.expand(v) != 0:
                return False
        except WolfSymbError:
            return False
    return True


# ------------------------------------------------------------------ hypergeometric solutions

def _rho_value(rho, n, j):
    v = _simp(api.substitute(rho, {n: _num(j)}))
    if _bad_value(v) or (_is_number(v) and _rat(v) == 0):
        raise _Unsupported("a hypergeometric solution has a zero or pole at a nonnegative integer")
    return v


def _hyper_sol(rho, n):
    """The solution prod_{j < n} rho(j) of y(n + 1) = rho(n) y(n)."""
    rho = _simp(rho)
    if _free(rho, n):
        expr = rho ** n

        def valfn(k):
            return rho ** k
        return _Sol(expr, n, valfn)
    k = api.symbol("wsRk")
    from .summation import closed_product
    try:
        expr = closed_product(api.substitute(rho, {n: k}), k, _num(0), n - 1)
    except UnsupportedDomainError as ex:
        raise _Unsupported(f"no closed form for the product of {rho}: {ex}") from None
    cache = {0: _num(1)}

    def valfn(m):
        if m not in cache:
            p = valfn(m - 1) * _rho_value(rho, n, m - 1)
            cache[m] = _simp(p)
        return cache[m]
    return _Sol(expr, n, valfn)


def _reduce_order(a, rho, n):
    """Coefficients (polynomials) of the recurrence for v = u(n + 1) - u(n), where y = y1 u and y1(n+1) = rho y1."""
    r = len(a) - 1
    R = [_num(1)]
    for t in range(r):
        R.append(api.together(R[-1] * api.substitute(rho, {n: n + t})))
    b = []
    for i in range(r):
        s = _num(0)
        for j in range(i + 1, r + 1):
            s = s + a[j] * R[j]
        b.append(api.together(s))
    dens = [api.fraction(c)[1] for c in b]
    L = _lcm_dens(dens, n)
    return [_simp(api.expand(api.together(c * L))) for c in b]


def _homog(a, n, depth=0):
    """(basis, complete, note) for the homogeneous equation with polynomial coefficients a."""
    r = len(a) - 1
    if all(_free(c, n) for c in a):
        if any(_has_symbols(c) for c in a):
            if r == 1:
                return [_hyper_sol(_simp(-a[0] / a[1]), n)], True, ""
            raise _unsupported("symbolic constant coefficients are only supported for first order")
        return _const_homog(a, n), True, ""
    if r == 1:
        return [_hyper_sol(_simp(-a[0] / a[1]), n)], True, ""
    from .hypergeom import recognize
    try:
        rhos = recognize.hyper_solutions(list(a), n)
    except (WolfSymbError, ArithmeticError, ValueError):
        rhos = []
    sols = []
    note = ""
    for rho in rhos:
        try:
            sols.append((rho, _hyper_sol(rho, n)))
        except _Unsupported as ex:
            note = str(ex)
    if len(sols) == r:
        return [s for _, s in sols], True, ""
    if not sols or depth > 4:
        return [], False, "no hypergeometric solution found" + (f" ({note})" if note else "")
    rho1, y1 = sols[0]
    try:
        b = _reduce_order(a, rho1, n)
    except (WolfSymbError, ArithmeticError):
        return [s for _, s in sols], False, "reduction of order failed"
    vs, ok, why = _homog(b, n, depth + 1)
    out = [y1]
    complete = ok
    from .summation import closed_sum
    k = api.symbol("wsRk")
    for v in vs:
        try:
            S = closed_sum(api.substitute(v.expr, {n: k}), k, _num(0), n - 1)
        except UnsupportedDomainError:
            complete = False
            why = "a sum arising in the reduction of order has no closed form"
            continue

        def valfn(m, v=v, y1=y1):
            return y1.val(m) * sum((v.val(j) for j in range(m)), _num(0))
        out.append(_Sol(y1.expr * S, n, valfn))
    if len(out) < r:
        complete = False
        why = why or "the reduced equation is not completely solved"
    return out, complete and len(out) == r, why


# ------------------------------------------------------------------ particular solutions

def _particular_const(a, g, n):
    """Undetermined coefficients for constant coefficients and g = sum c n^k lam^n, or None."""
    ep = _exp_poly(g, n)
    if ep is None:
        return None
    total = _num(0)
    r = len(a) - 1
    for key, (lam, lamn, poly) in ep.items():
        d = max(poly)
        lam = _simp(exp_to_trig(lam)) if "exp" in _core.function_names(lam) else lam
        # delta_i = sum_j a_j j^i lam^j / i!
        deltas = {}

        def delta(i):
            if i not in deltas:
                s = _num(0)
                for j in range(r + 1):
                    s = s + a[j] * (j ** i) * lam ** j
                deltas[i] = _simp(s / _fact(i))
            return deltas[i]
        m = 0
        while _zero(delta(m)):
            m += 1
            if m > r + 1:
                return None
        h = {}
        for i in range(d, -1, -1):
            s = poly.get(i, _num(0))
            for t in range(1, d - i + 1):
                s = s - delta(m + t) * h[i + t] * (_fact(i + t) // _fact(i))
            h[i] = _simp(s / delta(m))
        q = _num(0)
        for i, c in h.items():
            q = q + c * _num(Fraction(_fact(i), _fact(i + m))) * n ** (i + m)
        total = total + (q if _rat(lam) == 1 else q * lamn)
    if _core.has_imaginary(total):
        total2 = _simp(exp_to_trig(api.expand(total)))
        total = total2
    return total


def _fact(i):
    import math
    return math.factorial(i)


def _det(M):
    k = len(M)
    if k == 1:
        return M[0][0]
    s = _num(0)
    for j in range(k):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        s = s + (-1) ** j * M[0][j] * _det(minor)
    return s


def _variation(a, g, basis, n):
    """y_p(n) = sum_i y_i(n) sum_{k=0}^{n-1} w_i(k) g(k): variation of constants (Green's function)."""
    from .summation import closed_sum
    r = len(a) - 1
    k = api.symbol("wsRk")
    M = [[api.substitute(b.expr, {n: k + j}) for b in basis] for j in range(1, r + 1)]
    ak = api.substitute(a[r], {n: k})
    D = _simp(_det(M))
    if _zero(D):
        raise _unsupported("the solutions found are dependent (zero Casoratian)")
    gk = api.substitute(g, {n: k})
    total = _num(0)
    for i, b in enumerate(basis):
        Mi = [row[:] for row in M]
        for j in range(r):
            Mi[j][i] = _num(1) / ak if j == r - 1 else _num(0)
        w = _simp(_det(Mi) / D)
        try:
            S = closed_sum(_simp(w * gk), k, _num(0), n - 1)
        except UnsupportedDomainError as ex:
            raise _unsupported(f"the sum arising in variation of constants has no closed form ({ex})") from None
        total = total + b.expr * S
    return total


def _particular(a, g, basis, n):
    """(expr, valfn) of a particular solution."""
    if all(_free(c, n) for c in a) and not any(_has_symbols(c) for c in a):
        yp = _particular_const(a, g, n)
        if yp is not None:
            return yp
    else:
        from .hypergeom import recognize
        try:
            yp = recognize.particular_solution(list(a), g, n)
        except (WolfSymbError, ArithmeticError, ValueError):
            yp = None
        if yp is not None:
            return _simp(yp)
    if all(_free(c, n) for c in a):
        # complex exponentials make the Casoratian sums tractable
        basis = _const_homog(a, n, real=False)
    return _variation(a, g, basis, n)


# ------------------------------------------------------------------ checks

def _residual_ok(a, g, n, fval, shift=0):
    """True/False/None: sum_j a_j(m) f(m + j) = g(m) for m = 0 .. 29 (exact)."""
    r = len(a) - 1
    checked = 0
    for m in range(_CHECK_TERMS):
        try:
            cs = [_at(c, n, m) for c in a]
            if _is_number(cs[-1]) and _rat(cs[-1]) == 0:
                continue
            gm = _at(g, n, m) if g is not None else _num(0)
            if _bad_value(gm) or any(_bad_value(c) for c in cs):
                continue
            res = _num(0)
            for j in range(r + 1):
                res = res + cs[j] * fval(m + j)
            res = res - gm
        except (WolfSymbError, ArithmeticError, ZeroDivisionError):
            continue
        if _bad_value(res):
            continue
        z = _zero(res)
        if not z:
            if _has_symbols(res):
                return None
            return False
        checked += 1
    return True if checked else None


def _closed_vs_val(sol, n):
    """Compare the closed form at a few integers with the exact values (numerically); False on mismatch."""
    for k in range(0, 8):
        try:
            v = sol.val(k)
            e = _at(sol.expr, n, k)
        except (WolfSymbError, ArithmeticError, ZeroDivisionError):
            continue
        if _bad_value(e) or _bad_value(v):
            continue
        if _has_symbols(v) or _has_symbols(e):
            continue
        if not _zero(e - v):
            ce, cv = _cx(e), _cx(v)
            if ce is None or cv is None:
                continue
            if abs(ce - cv) > 1e-12 * max(1.0, abs(cv)):
                return False
    return True


# ------------------------------------------------------------------ linear driver

def _combine(basis, yp, inits, n, consts_avoid, name):
    r = len(basis)
    Cs = _constants(r, consts_avoid)
    pk = lambda k: yp.val(k) if yp is not None else _num(0)       # noqa: E731
    if inits and r:
        from .algebra import solve_linear
        eqs = []
        for k, v in inits.items():
            eqs.append(sum((Cs[i] * basis[i].val(k) for i in range(r)), _num(0)) + pk(k) - v)
        sol = solve_linear(eqs, Cs)
        if not sol.consistent:
            raise UndefinedValueError(f"rsolve: the initial values are inconsistent with the {name} recurrence")
        mapping = {c: _simp(sol[c]) if c in sol else c for c in Cs}
    else:
        mapping = {c: c for c in Cs}
    total = yp.expr if yp is not None else _num(0)
    for i in range(r):
        c = mapping[Cs[i]]
        if _is_number(c) and _rat(c) == 0:
            continue
        total = total + c * basis[i].expr
    if inits and r == 0:
        raise _unsupported("initial values given for a recurrence without free constants")
    if inits:
        left = [c for c in Cs if c in api.free_symbols(total)]
        if left:
            fresh = _constants(len(left), consts_avoid)
            total = api.substitute(total, dict(zip(left, fresh)))
    return _tidy(total)


def _tidy(e):
    from .hypergeom import recognize
    try:
        e2 = recognize.fold(e)
        return _simp(e2)
    except (WolfSymbError, ArithmeticError, ValueError):
        return e


def _solve_linear_class(a, g, r, inits, n, name, eq_syms, partial):
    basis, complete, why = _homog(a, n)
    inhom = g is not None and not (_is_number(g) and _rat(g) == 0)
    if not complete:
        yp = None
        if inhom and basis:
            try:
                ypx = _particular(a, g, basis, n)
                yp = ypx
            except UnsupportedDomainError:
                yp = None
        if partial:
            return PartialSolution([b.expr for b in basis], yp, r, why or "the solutions found do not span the solution space")
        raise _unsupported(
            f"found {len(basis)} of {r} independent solutions ({why}); the general solution is not available"
            + (f"; found: {', '.join(str(b.expr) for b in basis)}" if basis else ""))
    # exact checks of the homogeneous basis
    for b in basis:
        root = getattr(b, "root", None)
        if root is not None and _root_ok(a, *root):
            continue                       # a characteristic root, proved exactly: no value checks needed
        ok = _residual_ok(a, None, n, b.val)
        if ok is False or not _closed_vs_val(b, n):
            raise _unsupported("internal check failed for a homogeneous solution (not returned)")
    yp = None
    if inhom:
        ypexpr = _particular(a, g, basis, n)
        yp = _Sol(ypexpr, n, None)
        if ypexpr is not None:
            ok = _residual_ok(a, g, n, yp.val)
            if ok is False:
                # the closed form may fail to evaluate at integers (heads): retry with variation of constants
                ypexpr = _variation(a, g, _const_homog(a, n, real=False) if all(_free(c, n) for c in a) else basis, n)
                yp = _Sol(ypexpr, n, None)
                if _residual_ok(a, g, n, yp.val) is False:
                    raise _unsupported("internal check failed for the particular solution (not returned)")
    if inits:
        used = set(inits)
        if len(used) > r:
            pass
        if yp is None:
            out = _combine_roots(basis, inits, n, name)
            if out is not None:
                return out
    return _combine(basis, yp, inits, n, eq_syms, name)


def _combine_roots(basis, inits, n, name):
    """Initial-value fit of a homogeneous constant-coefficient recurrence whose basis is n^k r^n with real
    irrational characteristic roots r = a + b sqrt(d) (a != 0), written as Mathematica does without the simplifier
    search (~4 ms on a first call): c * (sum q_i n^k r_i^n) with rational q_i, the first term of the sum with a
    positive sign, roots with their content factored ((1 + sqrt(5))/2). None when the coefficients are not
    rational multiples of one number, or the basis is of another kind (the general path then decides)."""
    if not basis or len(inits) != len(basis):
        return None
    for b in basis:
        if b.root is None:
            return None
        rt = b.root[0]
        if _has_symbols(rt) or _heavy(rt) or "I" in str(rt) or _rat(rt) is not None:
            return None                    # rational roots: the general path's sums (2 * 3^n - 2^n) stay
        if api.expand(rt).kind != "add":
            return None                    # roots +-sqrt(d): Mathematica merges them (2^(n/2) ((-1)^n - 1))
    from .algebra import solve_linear
    Cs = [api.symbol(f"wsRC{i}") for i in range(len(basis))]
    eqs = [sum((Cs[i] * basis[i].val(k) for i in range(len(basis))), _num(0)) - v for k, v in inits.items()]
    if any(_has_symbols(v) for v in inits.values()):
        return None
    sol = solve_linear(eqs, Cs)
    if not sol.consistent:
        raise UndefinedValueError(f"rsolve: the initial values are inconsistent with the {name} recurrence")
    if sol.free:
        return None
    cs = [_simp_closed(sol[c]) for c in Cs]
    nz = [i for i, c in enumerate(cs) if not (_is_number(c) and _rat(c) == 0)]
    if not nz:
        return _Final(_num(0))
    c0 = cs[nz[0]]
    qs = {}
    for i in nz:
        q = _simp_closed(api.expand(cs[i] / c0))
        if _rat(q) is None:
            return None
        qs[i] = _rat(q)
    terms = []
    for i in nz:
        r, k = basis[i].root
        base = _core.factor_terms(r)
        if base.kind == "mul" and _is_number(base.args[0]) and _rat(base.args[0]).denominator == 1:
            base = r                       # 1 - sqrt(2), not -(sqrt(2) - 1); (1 - sqrt(5))/2 as -(sqrt(5) - 1)/2
        terms.append(_num(qs[i]) * (n ** k if k else _num(1)) * base ** n)
    inner = sum(terms[1:], terms[0])
    first = inner.args[0] if inner.kind == "add" else inner
    if first.kind == "mul" and first.args and _is_number(first.args[0]) and (_rat(first.args[0]) or 0) < 0:
        inner, c0 = -inner, -c0
    return _Final(c0 * inner)


class _Final:
    """A result already in its final form (rsolve skips powsimp)."""
    __slots__ = ("expr",)

    def __init__(self, expr):
        self.expr = expr


# ------------------------------------------------------------------ nonlinear classes

def _nonlinear(E, y0, y1, inits, n, name, eq_syms):
    A = api.diff(E, y1)
    if api.free_symbols(A) & {y1}:
        raise _unsupported("the nonlinear recurrence is not solvable for f(n + 1)")
    E0 = api.substitute(E, {y1: _num(0)})
    G = api.together(_simp(-E0 / A))
    if n in api.free_symbols(G):
        raise _unsupported("a nonlinear recurrence with n-dependent coefficients is not supported")
    # power law  f(n+1) = c f(n)^k
    dG = _simp(y0 * api.diff(G, y0) / G) if _simp(G) != 0 else None
    if dG is not None and _free(dG, y0):
        kk = dG
        c = _simp(G / y0 ** kk)
        if _free(c, y0) and _rat(kk) is not None and _rat(kk) not in (0, 1):
            return _power_law(c, kk, inits, n, name, eq_syms)
    nu, de = api.fraction(G)
    if _polynomial_in(nu, y0) and _polynomial_in(de, y0):
        pn, pd = _poly_coeffs(nu, y0), _poly_coeffs(de, y0)
        if max(pn) <= 1 and max(pd) <= 1:
            aa, bb = pn.get(1, _num(0)), pn.get(0, _num(0))
            cc, dd = pd.get(1, _num(0)), pd.get(0, _num(0))
            if not any(_has_symbols(x) for x in (aa, bb, cc, dd)) and _simp(cc) != 0:
                return _moebius(_rat(aa), _rat(bb), _rat(cc), _rat(dd), inits, n, name, eq_syms)
    raise _unsupported("nonlinear recurrence outside the supported classes f(n+1) = c f(n)^k and "
                       "f(n+1) = (a f(n) + b)/(c f(n) + d)")


def _power_law(c, k, inits, n, name, eq_syms):
    kk = _num(k)
    kn = kk ** n
    cexp = (kn - 1) / (kk - 1)
    if inits:
        if set(inits) != {0}:
            raise _unsupported("initial value of a nonlinear recurrence must be f(0)")
        C = inits[0]
    else:
        C = _constants(1, eq_syms)[0]
    sol = C ** kn * c ** cexp if not (_rat(c) == 1) else C ** kn
    # exact check by iteration
    if inits:
        v = inits[0]
        for m in range(1, 12):
            v = _simp(c * v ** k)
            if _bad_value(v):
                break
            e = _at(sol, n, m)
            if not _zero(e - v):
                ce, cv = _cx(e), _cx(v)
                if ce is not None and cv is not None and abs(ce - cv) > 1e-9 * max(1.0, abs(cv)):
                    raise _unsupported("internal check failed for the power-law solution (not returned)")
    return sol


def _moebius(a, b, c, d, inits, n, name, eq_syms):
    det = a * d - b * c
    if det == 0:
        raise _unsupported("degenerate Moebius recurrence (constant ratio); solve it as a first-order equation")
    # q(n + 2) = (a + d) q(n + 1) - det q(n); f = p/q, p = (q(n + 1) - d q(n)) / c
    coeffs = [_num(det), _num(-(a + d)), _num(1)]
    basis = _const_homog(coeffs, n)
    if len(basis) != 2:
        raise _unsupported("internal error in the Moebius recurrence")
    y1, y2 = basis

    def P(sol, k):
        return (sol.val(k + 1) - d * sol.val(k)) / c

    def q_expr(A, B):
        return A * y1.expr + B * y2.expr

    def p_expr(A, B):
        qa = q_expr(A, B)
        return (api.substitute(qa, {n: n + 1}) - d * qa) / c
    if inits:
        if len(inits) != 1:
            raise _unsupported("one initial value is expected for a first-order nonlinear recurrence")
        (k0, v), = inits.items()
        A = _simp(P(y2, k0) - v * y2.val(k0))
        B = _simp(-(P(y1, k0) - v * y1.val(k0)))
        if _zero(A) and _zero(B):
            raise _unsupported("the initial value is a fixed point of a degenerate branch")
    else:
        A, B = _num(1), _constants(1, eq_syms)[0]
    sol = p_expr(A, B) / q_expr(A, B)
    # check by iteration
    if inits:
        (k0, v), = inits.items()
        cur = v
        for m in range(k0 + 1, k0 + 10):
            den = c * cur + d
            if _is_number(den) and _rat(den) == 0:
                break
            cur = _simp((a * cur + b) / den)
            try:
                e = _at(sol, n, m)
            except (WolfSymbError, ArithmeticError, ZeroDivisionError):
                break
            if _bad_value(e):
                break
            if not _zero(e - cur):
                ce, cv = _cx(e), _cx(cur)
                if ce is not None and cv is not None and abs(ce - cv) > 1e-9 * max(1.0, abs(cv)):
                    raise _unsupported("internal check failed for the Moebius solution (not returned)")
    return sol


# ------------------------------------------------------------------ public rsolve

def rsolve(eqs, f, n=None, *, partial=False):
    """Solve a recurrence (or a list of a recurrence and initial values) for f(n): the closed form of f(n).

    Without enough initial values the constants C1, C2, ... appear. See the module documentation for the
    supported classes. ``partial=True`` returns a ``PartialSolution`` instead of raising when only some of the
    independent solutions are found."""
    name, n = _resolve_f(f, n)
    if isinstance(eqs, tuple) and len(eqs) == 2 and not isinstance(eqs[0], tuple):
        eqs = [eqs]
    elif isinstance(eqs, tuple):
        eqs = list(eqs)
    items = eqs if isinstance(eqs, list) else [eqs]
    eq_syms = [_zero_form(e) for e in items]
    kind, data, inits = _parse(items, name, n)
    if kind == "nonlinear":
        E, y0, y1 = data
        return _nonlinear(E, y0, y1, inits, n, name, eq_syms)
    a, g, r = data
    out = _solve_linear_class(a, g, r, inits, n, name, eq_syms, partial)
    if isinstance(out, _Final):
        return out.expr
    if isinstance(out, Expr):               # (1/2)^n (1+sqrt(5))^n -> ((1+sqrt(5))/2)^n (wolfsymb.powsimp)
        from .powsimp import powsimp
        out = powsimp(out)
    return out


# ------------------------------------------------------------------ shift normalisation (for exact checks)

def normalize_shifts(e, n):
    """Normal form of an expression in n for exact comparison of shifted closed forms.

    b^(c n + d) becomes b^d E, with E a fresh symbol standing for b^(c n); exp(c n + d) likewise; factorial(n + k),
    Gamma(n + k) and pochhammer(a, n + k) (k an integer) become the rational factor in n times factorial(n),
    respectively pochhammer(a, n); trigonometric functions of n + integer are expanded. The result is a rational
    expression in these atoms: ``simplify(together(expand(.)))`` of an identity between closed forms gives 0."""
    e = _num(e)
    from .calculus import rebuild_node
    atoms = {}

    def atom(base, c):
        key = (str(base), str(c))
        if key not in atoms:
            atoms[key] = api.symbol(f"wsE{len(atoms)}")
        return atoms[key]

    def shift_of(arg):
        d = _int_value(_simp(arg - n))
        return d

    def visit(x):
        if x.kind in ("number", "symbol", "constant"):
            return x
        x = rebuild_node(x, [visit(a) for a in x.args])
        if x.kind == "pow" and _free(x.args[0], n) and not _free(x.args[1], n):
            ad = _linear_in(x.args[1], n)
            if ad is not None:
                return x.args[0] ** ad[1] * atom(x.args[0], ad[0])
        if x.kind == "call" and x.name == "exp" and not _free(x.args[0], n):
            ad = _linear_in(x.args[0], n)
            if ad is not None:
                return api.exp(ad[1]) * atom("exp", ad[0])
        if x.kind == "call" and x.name in ("factorial", "Gamma", "gamma") and len(x.args) == 1:
            arg = x.args[0] - (1 if x.name in ("Gamma", "gamma") else 0)
            k = shift_of(arg)
            if k is not None:
                base = api.function("factorial", 1)(n)
                r = base
                if k > 0:
                    for j in range(1, k + 1):
                        r = r * (n + j)
                else:
                    for j in range(0, -k):
                        r = r / (n - j)
                return r
        if x.kind == "call" and x.name == "pochhammer" and len(x.args) == 2 and _free(x.args[0], n):
            k = shift_of(x.args[1])
            if k is not None:
                a0 = x.args[0]
                r = x if k == 0 else api.function("pochhammer", 2)(a0, n)
                if k > 0:
                    for j in range(k):
                        r = r * (a0 + n + j)
                elif k < 0:
                    for j in range(1, -k + 1):
                        r = r / (a0 + n - j)
                return r
        return x
    out = visit(e)
    if _TRIG & set(_core.function_names(out)):
        out = trig_expand(out)
    return out


# ------------------------------------------------------------------ generating functions

def generating_function(a, n, x):
    """sum_{n >= 0} a(n) x^n in closed form (Mathematica's GeneratingFunction).

    ``a`` is a hypergeometric term, polynomial, exponential, or a sum of such in n. A symbolic x gives the value
    where the series converges (for a geometric ratio r x, |r x| < 1)."""
    from .summation import closed_sum
    n, x = _sym(n), _sym(x)
    a = _num(a)
    ep = _exp_poly(a, n) if n not in api.free_symbols(x) else None
    if ep:
        y = api.symbol("wsRy")
        total = _num(0)
        for key, (lam, lamn, poly) in ep.items():
            if _rat(lam) == 0:
                continue
            for k, c in poly.items():
                t = _num(1) / (1 - y)
                for _ in range(k):
                    t = _simp(y * api.diff(t, y))
                total = total + c * api.substitute(t, {y: lam * x})
        r = api.together(total)
        return _simp(exp_to_trig(r)) if _core.has_imaginary(r) else _simp(r)
    try:
        r = closed_sum(_simp(a * x ** n), n, _num(0), api.oo)
    except UnsupportedDomainError as ex:
        raise _unsupported(f"generating_function: no closed form ({ex})") from None
    return _simp(r) if not _has_head(r) else r


def _has_head(e) -> bool:
    return bool({"hypergeometricPFQ", "hypergeometric1F1", "hypergeometric2F1", "hypergeometric0F1"}
                & set(_core.function_names(_num(e))))


def _sym(s):
    if isinstance(s, str):
        return api.symbol(s)
    if isinstance(s, Expr) and s.kind == "symbol":
        return s
    raise UsageError("generating_function: n and x must be symbols")


def series_coefficient(gf, x, n):
    """The coefficient of x^n in a rational function gf(x) regular at 0 (inverse of ``generating_function``):
    a closed form valid for every n >= 0 when deg(numerator) < deg(denominator), expressed through the roots of the
    denominator (through ``rsolve``)."""
    x, n = _sym(x), _sym(n)
    gf = api.together(_num(gf))
    nu, de = api.fraction(gf)
    if not (_polynomial_in(nu, x) and _polynomial_in(de, x)):
        raise _unsupported("series_coefficient: only rational functions of x are supported")
    pn = {k: _rat(v) for k, v in _poly_coeffs(nu, x).items()}
    pd = {k: _rat(v) for k, v in _poly_coeffs(de, x).items()}
    if any(v is None for v in list(pn.values()) + list(pd.values())):
        raise _unsupported("series_coefficient: rational coefficients are required")
    if pd.get(0, 0) == 0:
        raise _unsupported("series_coefficient: the function has a pole at x = 0")
    dd, dn = max(pd), max(pn) if pn else -1
    if dn >= dd:
        raise _unsupported("series_coefficient: numerator degree must be less than the denominator degree")
    # sum_j pd_j a_{m-j} = pn_m  -> homogeneous for m >= dn + 1; a_0 .. a_{dd-1} from the series
    a0 = []
    for m in range(dd):
        s = pn.get(m, Fraction(0))
        for j in range(1, min(m, dd) + 1):
            s -= pd.get(j, Fraction(0)) * a0[m - j]
        a0.append(s / pd[0])
    f = api.function("wsRSeq", 1)
    eqs = [sum((_num(pd.get(j, Fraction(0))) * f(n + dd - j) for j in range(dd + 1)), _num(0))]
    eqs += [(f(k), _num(a0[k])) for k in range(dd)]
    res = rsolve([eqs[0]] + [e for e in eqs[1:]], f, n)
    return _simp(res)


# ------------------------------------------------------------------ script bindings

def _script(fn):
    return lambda *args, **kw: fn(*args, **kw)


def _script_series_coefficient(e, spec):
    """seriesCoefficient(e, {x, x0, n}): a symbolic n at x0 = 0 takes the closed form above; anything else is
    the existing Taylor coefficient of script.py (a numeric order, or an expansion point other than 0)."""
    from . import script
    x, x0, order = spec[0], spec[1], spec[2]
    symbolic = isinstance(order, api.Expr) and order.kind == "symbol"
    if symbolic and isinstance(x0, (int, api.Expr)) and str(x0) == "0":
        return series_coefficient(e, x, order)
    return script._taylor_coefficient(e, x, x0, order)


SCRIPT_FUNCTIONS = {
    "rsolve": _script(rsolve),
    "generatingFunction": _script(generating_function),
    "seriesCoefficient": _script_series_coefficient,
}
