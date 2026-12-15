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
integrated or kept in (0, oo); letters must stay off the positive real axis (E_CONTOUR otherwise). An integrand is
integrable when it is linearly reducible in the given order (E_NOT_LINEARLY_REDUCIBLE otherwise; see
wolfsymb.feynman_graph.linear_reducible_orders); divergences at the boundaries raise E_DIVERGENT unless
allow_divergent (then the regularised value is returned).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse

__all__ = ["hyperint", "fibration_basis", "primitive", "g_series"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def hyperint(expr, variables, keep=(), allow_divergent: bool = False, order: str = "given", max_orders: int = 200):
    """int_0^oo ... int_0^oo expr d(variables[0]) ... in that order (a variable given as (x, 0, 1) is integrated over
    (0, 1) instead, through x = t/(1 + t)); the result in the fibration basis of keep (numbers for keep = ()).

    order="auto": if the given order fails (not linearly reducible, or an intermediate letter on the integration path,
    which needs a contour deformation not implemented here), the linearly reducible orders of the polynomials of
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
