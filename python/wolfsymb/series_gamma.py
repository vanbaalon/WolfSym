"""Series of gamma(g(x)) at a finite point (core plan wave 7, W7-1).

The kernel series engine treats gamma as an opaque function with derivative symbols (gamma(0) + x gamma'(0) + ...,
meaningless at the poles, and unevaluated polygamma values elsewhere). Here every gamma(g(x)) whose argument is
analytic at the point with a rational value z0 is replaced before the engine runs, by

* z0 not a pole:    Gamma(z0) exp( sum_{k >= 1} psi^(k-1)(z0) u^k / k! ),            u = g(x) - z0,
* z0 = -m (m >= 0): exp( sum_{k >= 1} psi^(k-1)(1) u^k / k! ) / prod_{j = 0}^{m} (u - j),

(Gamma(u - m) = Gamma(1 + u) / (u (u - 1) ... (u - m)); Taylor series of log Gamma, Abramowitz and Stegun 6.1.33 and
6.4.), with psi^(k)(z0) in closed form at positive integers and half integers (EulerGamma, zeta values: wolfsymb.
summation._polygamma) and polygamma(k, z0) otherwise. The exponent is cut after ``order + 8`` terms, more than any
pole order met in practice reduces; the engine then truncates at the requested order.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

from . import api as _api
from .api import Expr


def _rat(e):
    if isinstance(e, Expr) and e.kind == "number":
        try:
            v = e.to_python()
        except TypeError:
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _walk(e, fn):
    if e.kind in ("number", "symbol", "constant"):
        return fn(e)
    new = [_walk(a, fn) for a in e.args]
    if not all(a is b or a == b for a, b in zip(e.args, new)):
        e = _api._core.rebuild(e, new)
    return fn(e)


@lru_cache(maxsize=4096)
def _psi(m, z0):
    from .summation import _polygamma
    return _polygamma(m, _api.rational(z0.numerator, z0.denominator))


@lru_cache(maxsize=512)
def _taylor_exponent(u, z0, K):
    from math import factorial
    out = _api.number(0)
    for k in range(1, K + 1):
        out = out + _psi(k - 1, z0) * u ** k / factorial(k)
    return out


def gamma_series_rewrite(expr, x, point, order):
    """expr with its analytic gamma(g(x)) replaced as described; None when there is nothing to rewrite."""
    if "Gamma" not in _api._core.function_names(expr):    # the built-in head (parse("gamma(x)") is Gamma too)
        return None
    changed = [False]
    bare = expr.kind == "call" and expr.name == "Gamma"    # nothing else can shift the pole order: a short exponent suffices
    K = order + 8

    def fn(n):
        if n.kind != "call" or n.name != "Gamma" or len(n.args) != 1:
            return n
        g = n.args[0]
        if not _api._core.depends_on(g, x):
            return n
        try:
            z0 = _rat(_api.substitute(g, {x: point}))
        except Exception:  # noqa: BLE001
            return n
        if z0 is None:
            return n
        u = _api.expand(g - _api.rational(z0.numerator, z0.denominator))
        changed[0] = True
        if z0.denominator == 1 and z0 <= 0:
            m = int(-z0)
            Km = order + m + 2 if bare else K
            den = _api.number(1)
            for j in range(m + 1):
                den = den * (u - j)
            return _api.exp(_taylor_exponent(u, Fraction(1), Km)) / den
        from .summation import _gamma_number
        return _gamma_number(z0) * _api.exp(_taylor_exponent(u, z0, order + 2 if bare else K))
    out = _walk(expr, fn)
    return out if changed[0] else None


_SERIES_CACHE: dict = {}


def gamma_series(expr, x, p, order, terms, side):
    """series() of an expression containing gamma at the finite point p: the rewrite, then the kernel engine; the
    finished Series (an immutable value) is memoized, so repeated expansions cost one dictionary lookup.
    None when there is nothing to rewrite."""
    key = (expr, x, p, order, terms, side)
    hit = _SERIES_CACHE.get(key)
    if hit is not None:
        return hit
    g = gamma_series_rewrite(expr, x, p, order if terms is None else terms)
    if g is None:
        return None
    core = _api._core
    if terms is not None:
        out = core.series_terms(g, x, p, False, terms)
    else:
        parts = core.series_parts(g, x, p, False, order, side)
        out = parts[0] if len(parts) == 1 else _api.SeriesSum(parts)
    if len(_SERIES_CACHE) >= 128:
        _SERIES_CACHE.pop(next(iter(_SERIES_CACHE)))
    _SERIES_CACHE[key] = out
    return out
