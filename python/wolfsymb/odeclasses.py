"""First-order ODE classes beyond separable and linear (core plan C7): Bernoulli with any exponent,
homogeneous (y/x), Riccati, exact equations with integrating factors, and Clairaut.

`dsolve` calls `first_order_fallback` when its own first-order solvers (integration, linear, separable, integer
Bernoulli) give up. Each class returns explicit solutions y = f(x, C1) when it can solve for y, else an
`Equation` F(x, y(x)) = C1 (implicit solutions are checked by implicit differentiation).

Classes and sources:
  Bernoulli y' = p y + q y^n: v = y^(1-n) is linear (J. Bernoulli 1695; Leibniz 1696).
  homogeneous y' = g(y/x): u = y/x separates (Euler 1769; Ince, Ordinary Differential Equations, 1926, ch. 2).
  Riccati y' = q0 + q1 y + q2 y^2: y = -u'/(q2 u) turns it into the linear u'' - (q1 + q2'/q2) u' + q2 q0 u = 0,
    which is sent to the second-order solvers (constant coefficients, Euler, Bessel/Airy, polynomial, hypergeometric
    and Kovacic's algorithm, see kovacic.py); with a known particular solution yp the substitution
    y = yp + 1/v gives a linear equation (Riccati 1724; Euler; Kamke, Differentialgleichungen I, 1.1-1.2).
  exact equations M dx + N dy = 0 with M_y = N_x: F = int M dx + int (N - d/dy int M dx) dy; integrating factors
    mu(x), mu(y) (Euler 1768; Ince ch. 2), mu(x + y), mu(x y) (Sharma, Math. Gazette 1966) and mu = x^a y^b with
    constants a, b found by linear algebra (Boyce and DiPrima, Elementary Differential Equations, sec. 2.6).
  Clairaut y = x y' + f(y'): general solution y = C x + f(C), singular solution the envelope (Clairaut 1734).
"""

from __future__ import annotations

from contextvars import ContextVar

from .errors import UnsupportedDomainError

__all__ = ["first_order_fallback", "riccati", "bernoulli", "bernoulli_solutions", "homogeneous", "exact", "clairaut",
           "DOMAINS"]

# {str(solution): condition} for solutions that are exact only where the condition holds (a fractional power of
# the linearised unknown: the real branch needs v > 0); dsolve reads it and reports it (calculus.dsolve_domains).
DOMAINS: ContextVar[dict] = ContextVar("wolfsymb_dsolve_domains", default={})


def note_domain(sol, cond) -> None:
    d = dict(DOMAINS.get())
    d[str(sol)] = cond
    DOMAINS.set(d)


def holds(cond, vals) -> bool:
    """The domain condition (a comparison, or an `and` of them) is true at the point vals."""
    from .api import truth
    if cond.kind == "call" and cond.name == "and":
        return all(holds(a, vals) for a in cond.args)
    return truth(cond, vals) is True


def carry_domain(old, new):
    """new inherits the domain condition of old (a solution rewritten without changing where it holds)."""
    cond = DOMAINS.get().get(str(old))
    if cond is not None:
        note_domain(new, cond)
    return new


def _cal():
    from . import calculus
    return calculus


def _simp(e):
    c = _cal()
    try:
        return c.simplify_full(e, True)       # the bounded search (these results decide the class of the equation)
    except TypeError:
        return e


def _zero(e) -> bool:
    c = _cal()
    from .api import together
    return bool(c.is_zero(together(e), positive=True))


def _zero_n(e) -> bool:
    """e = 0 numerically at four positive rational points (certified balls, 30 digits; the symbolic zero test does
    not identify sqrt(y^2/x^2 + 1) with sqrt(x^2 + y^2)/x and its simplify search costs tens of milliseconds
    before it fails); the symbolic test only when fewer than three points can be evaluated."""
    from .api import evaluate, rational, substitute
    syms = sorted(_cal().free_symbols(e), key=str)
    pts = [rational(3, 7), rational(5, 4), rational(9, 5), rational(13, 6), rational(7, 3)]
    good = 0
    for t in range(4):
        vals = {s: pts[(t + 2 * k) % len(pts)] + t for k, s in enumerate(syms)}
        try:
            if abs(complex(evaluate(substitute(e, vals), backend="arb", digits=30))) > 1e-15:
                return False
        except Exception:  # noqa: BLE001
            continue
        good += 1
    return good >= 3 or _zero(e)


# ---------------------------------------------------------------- Bernoulli

def _power_of(t, y):
    """(coefficient, exponent) of a term c * y^e with c free of y, else None."""
    from .api import number
    c = _cal()
    if t == y:
        return number(1), number(1)
    factors = t.args if t.kind == "mul" else [t]
    coef, e = number(1), number(0)
    for f in factors:
        if f == y:
            e = e + 1
        elif f.kind == "pow" and f.args[0] == y and not c._depends(f.args[1], y):
            e = e + f.args[1]
        elif c._depends(f, y):
            return None
        else:
            coef = coef * f
    return coef, e


def bernoulli(G, y, x, C, func=None):
    """y' = p(x) y + q(x) y^n for any numeric n (n = 0, 1 are linear and not handled here)."""
    from .api import expand, number, symbol
    c = _cal()
    terms = list(expand(G).args) if expand(G).kind == "add" else [expand(G)]
    parts = {}
    for t in terms:
        pe = _power_of(t, y)
        if pe is None:
            return None
        coef, e = pe
        if not e.is_number():
            return None
        parts[e] = parts.get(e, number(0)) + coef
    if len(parts) != 2 or number(1) not in parts:
        return None
    n = next(e for e in parts if e != 1)
    if n == 0:
        return None
    return bernoulli_solutions(parts[number(1)], parts[n], n, x, C)


def bernoulli_solutions(p, q, n, x, C):
    """All solutions of y' = p y + q y^n (n numeric, not 0 or 1). v = y^m, m = 1 - n, solves the linear
    v' = m (p v + q) and y = v^(1/m). For an integer m with |m| >= 2 the |m| branches y = w v^(1/m) (w^|m| = 1)
    are all returned, as Mathematica does (n = 3, -1: the signs). For other m (a fractional power of y) the single
    solution v^(1/m) is exact where v > 0 (the real branch of y^m = v): the condition is recorded in DOMAINS."""
    from .api import gt, number, rational, symbol
    c = _cal()
    m = 1 - n
    v = symbol("wsBernoulliV")
    out = []
    integer = m.is_number() and str(m).lstrip("-").isdigit()
    for vs in c._first_order(c.together(m * (p * v + q)), v, x, C):
        base = vs
        if integer and abs(int(str(m))) >= 2:
            k_ = abs(int(str(m)))
            root = _simp(base ** (number(1) / m))
            for k in range(k_):
                if k == 0:
                    w_ = number(1)
                elif 2 * k % k_ == 0:
                    w_ = number(-1) if (2 * k // k_) % 2 else number(1)
                else:
                    w_ = number(-1) ** rational(2 * k, k_)
                out.append(_simp(w_ * root))
        else:
            sol = _simp(base ** (number(1) / m))
            out.append(sol)
            if not integer:
                note_domain(sol, gt(base, 0))
    return out


# ---------------------------------------------------------------- homogeneous

def homogeneous(G, y, x, C, func=None):
    """y' = g(y/x): with u = y/x, x u' = g(u) - u is separable: explicit through dsolve's separable solver, else
    the implicit relation int du / (g(u) - u) - log x = C."""
    from .api import diff, log, symbol, substitute
    c = _cal()
    u = symbol("wsHomU")
    Gu = _simp(c.together(substitute(G, {y: u * x})))
    Gu = c.power_expand(Gu)
    if c._depends(Gu, x):
        return None
    try:
        return [carry_domain(s, _simp(x * s))
                for s in c._first_order(c.power_expand(_simp(c.together((Gu - u) / x))), u, x, C)]
    except UnsupportedDomainError:
        pass
    try:
        H = c.integrate(c.together(1 / (Gu - u)), u)
    except UnsupportedDomainError:
        return None
    F = substitute(H, {u: y / x}) - log(x)
    if not _zero_n(diff(F, x) + diff(F, y) * G):
        return None
    return _implicit(F, y, x, C, func)


# ---------------------------------------------------------------- Riccati

def riccati(G, y, x, C, func=None, particular=None):
    """y' = q0 + q1 y + q2 y^2 (q's rational in x, or anything the linear solvers accept). With `particular`
    (a known solution yp) the substitution y = yp + 1/v leads to a linear equation; otherwise y = -u'/(q2 u)
    and the second-order linear equation for u goes to the second-order solvers (Kovacic's algorithm among
    them): y = -(u1' + C u2') / (q2 (u1 + C u2))."""
    from .api import coefficients, diff, expand, number, symbol, substitute
    c = _cal()
    try:
        cs = coefficients(expand(G), y)
    except UnsupportedDomainError:
        return None
    if set(cs) - {0, 1, 2} or 2 not in cs or any(c._depends(v, y) for v in cs.values()):
        return None
    q0, q1, q2 = cs.get(0, number(0)), cs.get(1, number(0)), cs[2]
    q0, q1, q2 = (c.together(v) for v in (q0, q1, q2))
    if particular is not None:
        yp = c._as_expr(particular)
        if not _zero(diff(yp, x) - (q0 + q1 * yp + q2 * yp ** 2)):
            raise UnsupportedDomainError("riccati: the given particular solution does not satisfy the equation")
        v = symbol("wsRiccatiV")
        sols = c._first_order(c.together(-(q1 + 2 * q2 * yp) * v - q2), v, x, C)
        return [_simp(yp + 1 / s) for s in sols]
    k1, k2 = symbol("wsRiccatiK1"), symbol("wsRiccatiK2")
    b = c.together(-(q1 + diff(q2, x) / q2))
    cc = c.together(q2 * q0)
    U = c._linear_second_order(number(1), b, cc, number(0), x, k1, k2)
    U = c.substitute(U, {k2: number(1), k1: C})
    best = _simp(-diff(U, x) / (q2 * U))
    try:                                    # the logarithmic derivative of the factored U, factor by factor: often shorter
        from . import _core
        F = c.factor(U)
        terms = []
        for f in (F.args if F.kind == "mul" else (F,)):
            b, e = f.args if f.kind == "pow" else (f, number(1))
            if c._depends(b, x):
                terms.append(_simp(-e * diff(b, x) / (q2 * b)))
        alt = c.together(terms[0]) if len(terms) == 1 else sum(terms[1:], terms[0])
        if _core.leaf_count(alt) < _core.leaf_count(best):
            best = alt
    except (UnsupportedDomainError, TypeError, ValueError, IndexError):
        pass
    return [best]


# ---------------------------------------------------------------- exact equations and integrating factors

def _implicit(F, y, x, C, func):
    """y from F(x, y) = C when F is solved by _solve_for, else the Equation F = C in terms of func."""
    c = _cal()
    from .api import substitute
    try:
        sols = [_simp(s) for s in c._solve_for(F - C, y)]
        if sols:
            return sols
    except UnsupportedDomainError:
        pass
    lhs = substitute(F, {y: func}) if func is not None else F
    return [c.Equation(lhs, C)]


def _exact_potential(M, N, y, x):
    """F with F_x = M, F_y = N when M_y = N_x, else None."""
    from .api import diff
    c = _cal()
    if not _zero(diff(M, y) - diff(N, x)):
        return None
    try:
        IM = c.integrate(M, x)
        h = _simp(N - diff(IM, y))
        if c._depends(h, x):
            return None
        return IM + c.integrate(h, y)
    except UnsupportedDomainError:
        return None


def _is_function_of(R, z_of_xy, y, x):
    return None


def _factors(M, N, y, x):
    """Candidate integrating factors mu with the exactness check done by the caller."""
    from .api import diff, exp, number, symbol, substitute
    c = _cal()
    My, Nx = diff(M, y), diff(N, x)
    D = _simp(My - Nx)
    if _zero(D):
        yield number(1)
        return
    try:
        R = _simp(c.together(D / N))
        if not c._depends(R, y):
            yield exp(c.integrate(R, x))
    except UnsupportedDomainError:
        pass
    try:
        R = _simp(c.together(-D / M))
        if not c._depends(R, x):
            yield exp(c.integrate(R, y))
    except UnsupportedDomainError:
        pass
    # mu(z), z = x + y and z = x y: (M_y - N_x) / (N z_x - M z_y) must depend on z only
    z = symbol("wsMuZ")
    for zexpr, ysub in ((x + y, z - x), (x * y, z / x)):
        den = N * diff(zexpr, x) - M * diff(zexpr, y)
        if _zero(den):
            continue
        R = _simp(c.together(D / den))
        Rz = _simp(substitute(R, {y: ysub}))
        if not c._depends(Rz, x):
            try:
                yield substitute(exp(c.integrate(Rz, z)), {z: zexpr})
            except UnsupportedDomainError:
                pass
    # mu = x^a y^b: a N / x - b M / y = M_y - N_x at sample points, then verified exactly
    from .api import rational
    pts = [(rational(2, 3), rational(3, 5)), (rational(5, 7), rational(-4, 9)), (rational(-3, 4), rational(7, 8))]
    a_, b_ = symbol("wsMuA"), symbol("wsMuB")
    eqs = []
    for px, py in pts:
        s = {x: px, y: py}
        eqs.append(substitute(a_ * N / x - b_ * M / y - D, s))
    from .algebra import solve_linear
    try:
        sol = solve_linear(eqs[:2], [a_, b_])
    except UnsupportedDomainError:
        return
    av, bv = sol[a_], sol[b_]
    if not (av.is_number() and bv.is_number()):
        return
    if _zero(substitute(a_ * N / x - b_ * M / y - D, {a_: av, b_: bv})):
        yield x ** av * y ** bv


def exact(G, y, x, C, func=None):
    """y' = G(x, y) as M dx - N dy = 0 (M/N the numerator/denominator of G): exact, or after multiplication by an
    integrating factor mu(x), mu(y), mu(x + y), mu(x y), x^a y^b; the potential F(x, y) = C is solved for y when
    possible (else an Equation)."""
    from .api import diff, fraction, number, together
    c = _cal()
    num, den = fraction(together(G))
    M, N = num, -den
    for mu in _factors(M, N, y, x):
        F = _exact_potential(_simp(mu * M), _simp(mu * N), y, x)
        if F is None:
            continue
        if not _zero_n(diff(F, x) + diff(F, y) * G):
            continue
        return _implicit(F, y, x, C, func)
    return None


# ---------------------------------------------------------------- Clairaut

def clairaut(ej, y, p, x, C):
    """y = x p + f(p) (p = y'): the general solution y = C x + f(C) and the singular solution (the envelope,
    x = -f'(p)) when its p can be solved for."""
    from .api import diff, substitute
    c = _cal()
    if not c._depends(ej, p) or not c._depends(ej, y):
        return None
    try:
        Ys = c._solve_for(ej, y)
    except UnsupportedDomainError:
        return None
    if len(Ys) != 1:
        return None
    f = c.together(Ys[0] - x * p)
    if c._depends(f, x) or c._depends(f, y):
        return None
    out = [_simp(substitute(Ys[0], {p: C}))]
    try:
        for pv in c._solve_for(x + diff(f, p), p):
            sing = c.together(substitute(Ys[0], {p: pv}))
            out.append(sing if sing.kind != "add" else _simp(sing))   # a single term is already in final form
    except UnsupportedDomainError:
        pass
    return out


# ---------------------------------------------------------------- entry point

def first_order_fallback(ej, y0, y1, x, C, func, err):
    """Solutions of the first-order equation ej(x, y0, y1) = 0 by the classes above; raises err (the error of
    dsolve's own solvers) when none applies."""
    c = _cal()
    try:
        cl = clairaut(ej, y0, y1, x, C)
    except (UnsupportedDomainError, TypeError):
        cl = None
    if cl:
        c._FINAL_FORM.set(True)
        return cl
    try:
        Gs = c._solve_for(ej, y1)
    except UnsupportedDomainError:
        raise err from None
    sols = []
    for G in Gs:
        found = None
        for cls in (bernoulli, homogeneous, riccati, exact):
            try:
                found = cls(G, y0, x, C, func)
            except (UnsupportedDomainError, TypeError, ValueError):
                found = None
            if found:
                break
        if not found:
            raise err
        sols.extend(found)
    if not all(isinstance(s, c.Equation) or _verified(ej, y0, y1, x, s) for s in sols):
        raise err
    from .kovacic import VERIFIED
    VERIFIED.set(True)                     # every solution above was checked here (exactly, else numerically)
    return sols


def _verified(ej, y0, y1, x, s) -> bool:
    """ej(x, s, s') = 0 exactly, else at every sample point (certified balls, 30 digits) where the solution's
    domain condition (DOMAINS) holds: all of at least six points must pass. Sample points: x in a rational grid and
    several values of each constant."""
    from .api import diff, evaluate, rational, substitute
    c = _cal()
    res = substitute(ej, {y0: s, y1: diff(s, x)})
    if _exact_zero(res, x, s):
        return True
    cond = DOMAINS.get().get(str(s))
    consts = sorted((v for v in c.free_symbols(res) if str(v).startswith("C")), key=str)
    good = 0
    xs = (rational(3, 7), rational(5, 4), rational(9, 5), rational(13, 6), rational(7, 3), rational(11, 5),
          rational(1, 3), rational(17, 5))
    for k, p in enumerate(xs):
        for j in range(4):
            vals = {v: rational(k + 2 + 3 * j, 3) * (1 if (j % 2 == 0) else -1) for v in consts}
            vals[x] = p
            if cond is not None and not holds(cond, vals):
                continue
            try:
                v = complex(evaluate(substitute(res, vals), backend="arb", digits=30))
            except Exception:  # noqa: BLE001 - a singular point proves nothing
                continue
            if not abs(v) <= 1e-15:
                return False
            good += 1
    return good >= 6


def _exact_zero(res, x, s) -> bool:
    """res = 0 by the cheap symbolic zero tests (no simplify search: what they leave undecided goes to the numerical
    check of _verified): without assumptions, else for x > 0 (recorded as a domain)."""
    from .api import function, gt, together
    c = _cal()
    if c.is_zero(together(res), search=False):
        return True
    if c.is_zero(together(res), positive=True, search=False):
        old = DOMAINS.get().get(str(s))
        note_domain(s, gt(x, 0) if old is None else function("and", 2)(old, gt(x, 0)))
        return True
    return False


def impose_implicit(sol, func, conditions):
    """The constant of an implicit solution F(x, y(x)) = C1 from one condition y(x0) = y0: C1 = F(x0, y0)."""
    from .api import substitute, symbol
    c = _cal()
    if len(conditions) != 1:
        raise UnsupportedDomainError("dsolve: an implicit solution takes one condition y(x0) = y0")
    cond = c._as_zero_form(conditions[0])
    nodes = list(c._func_nodes(cond, func.name))
    if len(nodes) != 1 or nodes[0].name != func.name or nodes[0] == func:
        raise UnsupportedDomainError("dsolve: unsupported condition for an implicit solution")
    node = nodes[0]
    if len(node.args) != 1 or c._depends(node.args[0], func.args[0]):
        raise UnsupportedDomainError("dsolve: unsupported condition for an implicit solution")
    x0, Yv = node.args[0], symbol("wsImplicitY")
    c0 = substitute(c.replace(cond, node, Yv), {Yv: 0})
    y0 = -c0
    ysym = symbol("wsImplicitYs")
    F = c.replace(sol.lhs, func, ysym)
    x = func.args[0]
    val = _simp(substitute(F, {x: x0, ysym: y0}))
    return c.Equation(sol.lhs, val)
