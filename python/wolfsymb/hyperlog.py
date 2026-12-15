"""Hyperlogarithms in several variables: the fibration basis and symbolic integration over (0, oo)^n, the core of
HyperInt (E. Panzer, arXiv:1403.3385; F. Brown, arXiv:0804.1660) and PolyLogTools' ToFibrationBasis (C. Duhr,
F. Dulat, arXiv:1904.07279), computed exactly (C++: cpp/hyperlog).

>>> from wolfsymb import parse, symbols
>>> from wolfsymb.hyperlog import *
>>> x, y = symbols("x y")
>>> hyperint(1/((1 + x)*(x + y)), [x], keep=[y])                 # mpl(y, 0)/(y - 1)
>>> hyperint(1/((1 + x)*(1 + y)*(1 + x + y)), [x, y])              # pi^2/6... (a number)
>>> fibration_basis(parse("mpl(x, -y)"), [y, x])                  # G(-y; x) with the dependence on y first

Conventions: mpl(z, s1, ..., sn) = G(s1, ..., sn; z), d/dz G(s, w; z) = G(w; z)/(z - s). Every variable is
integrated or kept in (0, oo), where the functions of the integrand must be analytic (E_CONTOUR, E_DIVERGENT otherwise).
Letters on the positive axis that appear in between are passed above, by splitting the path (HyperInt's contour
deformation); a result with such a letter s in a kept variable y (as log(1 - y)) is read at y + i0 beyond y = s.
Divergent integrals regulated by eps: dimreg, hyperint_eps. An integrand is integrable when it is linearly reducible in the given order (E_NOT_LINEARLY_REDUCIBLE otherwise; see
wolfsymb.feynman_graph.linear_reducible_orders); divergences at the boundaries raise E_DIVERGENT unless
allow_divergent (then the regularised value is returned).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse

__all__ = ["hyperint", "fibration_basis", "primitive", "g_series", "find_divergences", "dimreg",
           "hyperint_eps"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def hyperint(expr, variables, keep=(), allow_divergent: bool = False, order: str = "given", max_orders: int = 200):
    """int_0^oo ... int_0^oo expr d(variables[0]) ... in that order (a variable given as (x, 0, 1) is integrated over
    (0, 1) instead, through x = t/(1 + t)); the result in the fibration basis of keep (numbers for keep = ()).

    order="auto": if the given order fails (not linearly reducible), the linearly reducible orders of the polynomials of
    expr (wolfsymb.feynman_graph.linear_reducible_orders) are tried in turn, at most max_orders of them."""
    from .api import substitute, symbol
    f = _e(expr)
    vs = []
    for v in variables:
        if isinstance(v, (tuple, list)):
            x, lo, hi = (_e(v[0]), _e(v[1]), _e(v[2]))
            if str(lo) != "0" or str(hi) not in ("1", "oo", "inf", "infinity"):
                raise ValueError("hyperint: ranges are (x, 0, 1) or (x, 0, oo)")
            if str(hi) == "1":
                t = x
                f = substitute(f, {x: t / (1 + t)}) / (1 + t) ** 2
            vs.append(x)
        else:
            vs.append(_e(v))
    ks = [_e(k) for k in keep]
    if order != "auto":
        return _core.hlog_integrate(f, vs, ks, bool(allow_divergent))
    from .errors import UnsupportedDomainError
    try:
        return _core.hlog_integrate(f, vs, ks, bool(allow_divergent))
    except UnsupportedDomainError as ex:
        if getattr(ex, "code", "") not in ("E_CONTOUR", "E_NOT_LINEARLY_REDUCIBLE"):
            raise
        last = ex
    from .feynman_graph import linear_reducible_orders
    from .api import fraction
    polys = [fraction(f)[1]] + _log_arguments(f)
    for o in linear_reducible_orders(polys, vs, int(max_orders)):
        try:
            return _core.hlog_integrate(f, list(o), ks, bool(allow_divergent))
        except UnsupportedDomainError as ex:
            if getattr(ex, "code", "") not in ("E_CONTOUR", "E_NOT_LINEARLY_REDUCIBLE"):
                raise
            last = ex
    raise last


def _log_arguments(f) -> list:
    out = []

    def walk(e):
        if e.kind == "call" and e.name == "log":
            out.append(e.args[0])
        for a in (e.args if e.kind in ("call", "add", "mul", "pow") else ()):
            walk(a)
    walk(f)
    return out


def fibration_basis(expr, variables):
    """expr (rational functions times logs, mpl, hpl, polyLog of rational functions) as sum c prod_k
    mpl(variables[k], w_k) with the letters of w_k free of variables[0..k] (exact: no numerical fit)."""
    return _core.hlog_fibration_basis(_e(expr), [_e(v) for v in variables])


def primitive(expr, x):
    """A primitive in x of expr = sum R(x) mpl(x, w) (logs and other polylogarithms are rewritten first)."""
    return _core.hlog_primitive(_e(expr), _e(x))


def g_series(expr, x, order: int):
    """Every mpl(x, w) and hpl(x, w) of expr with letters free of x expanded at x = 0 through x^order (with log x)."""
    return _core.hlog_g_series(_e(expr), _e(x), int(order))


def find_divergences(expr, variables, eps="eps") -> list:
    """The divergent scalings of prod_i P_i(x)^(a_i + b_i eps) over (0, oo)^n (HyperInt's findDivergences), as
    ({x: 1 (x -> 0) or -1 (x -> oo)}, degree): the integral over the scale behaves as int dl/l l^degree, divergent for
    degree <= 0 at eps = 0."""
    vs = [_e(v) for v in variables]
    return [({str(v): s for v, s in zip(vs, sc) if s}, d) for sc, d in _core.hlog_find_divergences(_e(expr), vs, _e(eps))]


def dimreg(expr, variables, eps="eps") -> list:
    """Analytic regularisation by partial integration (Panzer, arXiv:1401.4361; HyperInt's dimregPartial applied until
    nothing diverges): expr, a sum of products of powers P_i(x)^(a_i + b_i eps), as a list of (prefactor(eps), f) with
    int expr = sum prefactor * int f and every f convergent at eps = 0."""
    return _core.hlog_dimreg(_e(expr), [_e(v) for v in variables], _e(eps))


def hyperint_eps(expr, variables, eps="eps", eps_order: int = 0, keep=(), order: str = "auto", max_orders: int = 50):
    """int_(0,oo)^n expr as a Laurent series in eps through eps^eps_order, expr a sum of products of powers
    P_i(x)^(a_i + b_i eps) with integer a_i, times any factors free of the variables (gamma functions, ...).
    Divergences are removed with dimreg, the convergent integrands expanded in eps and integrated with hyperint.
    order="auto" looks for a linearly reducible order of the variables; "given" keeps theirs."""
    from .api import series
    f, e = _e(expr), _e(eps)
    vs, ks = [_e(v) for v in variables], [_e(k) for k in keep]
    terms = []
    for pref, g in dimreg(f, vs, e):
        poles = -_valuation(pref, e)
        K = int(eps_order) + poles
        if K >= 0:
            terms.append((pref, _core.hlog_eps_expand(g, vs, e, K)))
    total = _e(0)
    chosen = None
    for pref, coeffs in terms:
        inner = _e(0)
        for k, c in enumerate(coeffs):
            if str(c) == "0":
                continue
            v, chosen = _integrate_auto(c, vs, ks, order, max_orders, chosen)
            inner = inner + v * e ** k
        total = total + pref * inner
    return series(total, e, 0, int(eps_order))


def _valuation(pref, e) -> int:
    from .api import series
    s = series(pref, e, 0, terms=1)
    return int(str(s.valuation() if callable(s.valuation) else s.valuation))


def _integrate_auto(c, vs, ks, order, max_orders, chosen):
    """(the integral, the order used): the order that worked before first, then the linearly reducible ones."""
    from .errors import UnsupportedDomainError
    if order != "auto":
        return _core.hlog_integrate(c, vs, ks, False), vs
    tried, last = [], None

    def candidates():
        if chosen is not None:
            yield chosen
        from .api import fraction
        from .feynman_graph import linear_reducible_orders
        logs = _log_arguments(c)
        den = fraction(c)[1] if not logs else _denominator(c)
        yield from (list(o) for o in linear_reducible_orders([den] + logs, vs, int(max_orders)))
        yield vs
    for o in candidates():
        key = [str(v) for v in o]
        if key in tried:
            continue
        tried.append(key)
        try:
            return _core.hlog_integrate(c, [_e(v) for v in o], ks, False), o
        except UnsupportedDomainError as ex:
            if getattr(ex, "code", "") != "E_NOT_LINEARLY_REDUCIBLE":
                raise
            last = ex
    raise last


def _denominator(f):
    """The product of the polynomial bases with negative exponents in f."""
    seen = {}

    def walk(t):
        if t.kind == "pow" and t.args[1].kind == "number" and str(t.args[1]).startswith("-"):
            seen[str(t.args[0])] = t.args[0]
        for a in (t.args if t.kind in ("add", "mul", "pow") else ()):
            walk(a)
    walk(f)
    out = _e(1)
    for b in seen.values():
        out = out * b
    return out
