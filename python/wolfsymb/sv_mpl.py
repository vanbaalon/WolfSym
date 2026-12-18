"""Single-valued multiple polylogarithms with arbitrary constant letters (C++: cpp/polylog/svgpl): the head
svmpl(z, a1, ..., an), PolyLogTools' cG[{a1, ..., an}, z] (C. Duhr, F. Dulat, arXiv:1904.07279, section 9; F. Brown 2004;
V. Del Duca et al., arXiv:1606.08807; O. Schnetz, arXiv:1302.6445).

>>> from wolfsymb import parse
>>> from wolfsymb.sv_mpl import *
>>> sv_expand(parse("svmpl(z, a, b)"))                           # products of G(...; z) and G(...; zbar)
>>> sv_dzbar(parse("svmpl(z, a, b)"), "z")
>>> sv_plane_integral(parse("svmpl(z, 0)*svmpl(z, 1)/(z*conjugate(z)*(z - 1)*(conjugate(z) - 1))"), "z")   # 4 zeta(3)

d/dz svmpl(z, a, w) = svmpl(z, w)/(z - a); svmpl(z, 0, ..., 0) = log(|z|^2)^n/n!; the others vanish at z = 0. The constants
of all expansions are single-valued values svmpl(1, ...) (MZVs for the letters 0, 1). zbar is conjugate(z) unless a
variable is given; the conjugate of a symbolic letter a is conjugate(a).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse

__all__ = ["sv_expand", "sv_dz", "sv_dzbar", "sv_conjugate", "sv_shift", "sv_series", "sv_integrate", "sv_plane_integral",
           "sv_plane_integral_sv", "sv_fibration", "sv_map"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def _o(v):
    return None if v is None else _e(v)


def _point(p):
    inf = str(p) in ("oo", "inf", "infinity")
    return (_e(0) if inf else _e(p)), inf


def sv_expand(expr, zbar=None):
    """Every svmpl/svhpl(z, ...) of expr as a sum of mpl(z, u) mpl(zbar, v)."""
    return _core.svg_expand(_e(expr), _o(zbar))


def sv_dz(expr, z, zbar=None):
    """d/dz of sum R(z, zbar) prod svmpl(z, w)."""
    return _core.svg_dz(_e(expr), _e(z), _o(zbar))


def sv_dzbar(expr, z, zbar=None):
    """d/dzbar of sum R(z, zbar) prod svmpl(z, w)."""
    return _core.svg_dzbar(_e(expr), _e(z), _o(zbar))


def sv_conjugate(expr, z, zbar=None):
    """The complex conjugate of expr, in svmpl(z, ...) again."""
    return _core.svg_conjugate(_e(expr), _e(z), _o(zbar))


def sv_shift(expr, z, point):
    """svmpl(z, w) rewritten in svmpl(z - point, letters - point), or in svmpl(1/z, ...) for point = "oo"."""
    c, inf = _point(point)
    return _core.svg_shift(_e(expr), _e(z), c, inf)


def sv_series(expr, z, point=0, order: int = 2, L="L", zbar=None):
    """The expansion at z = point ("oo": in 1/z) through order in z - point and in its conjugate, with powers of
    L = log|z - point|^2 (log|1/z|^2 at infinity)."""
    c, inf = _point(point)
    return _core.svg_series(_e(expr), _e(z), c, inf, _e(L), int(order), _o(zbar))


def sv_integrate(expr, z, wrt: str = "z", zbar=None):
    """A single-valued primitive of expr in z (wrt="z") or in zbar (wrt="zbar"): PolyLogTools' cGIntegrate."""
    return _core.svg_integrate(_e(expr), _e(z), wrt, _o(zbar))


def sv_plane_integral(expr, z, zbar=None, regularization=None, coefficients: bool = False):
    """int_C d^2z/pi expr, d^2z = dRe(z) dIm(z), by the residue theorem for single-valued primitives (Schnetz); raises
    E_DIVERGENT when the integral does not converge.

    regularization="LogCutoff": the integral over |z - a| > eps (a = 0 and the singular points), |z| < 1/eps, without the
    powers of log(eps); coefficients=True gives the list [finite part, coefficient of log(eps), of log(eps)^2, ...].
    Divergences like powers of 1/eps still raise E_DIVERGENT."""
    if regularization not in (None, "LogCutoff"):
        raise ValueError('regularization is None or "LogCutoff"')
    if regularization is None:
        r = _core.svg_plane_integral(_e(expr), _e(z), _o(zbar))
        return [r] if coefficients else r
    r = _core.svg_plane_integral_cutoff(_e(expr), _e(z), _o(zbar))
    return list(r) if coefficients else r[0]


def sv_fibration(expr, z, zbar=None):
    """Every svmpl(x, a1, ..., an) of expr with x and a_i rational in z, such as svmpl(1, 0, 1, z/(z-1)), written in
    svmpl(z, w) with letters free of z (products shuffled). Exact: total differential in z and the limit z -> 0."""
    return _core.svg_fibration(_e(expr), _e(z), _o(zbar))


def sv_plane_integral_sv(expr, u, z, ubar=None, zbar=None, regularization=None, coefficients: bool = False):
    """int_C d^2u/pi expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z
    (sv_plane_integral followed by sv_fibration)."""
    r = sv_plane_integral(expr, u, ubar, regularization, True)
    r = [sv_fibration(c, z, zbar) for c in r]
    return r if coefficients else r[0]


def sv_map(expr):
    """The single-valued map on functions: mpl, hpl, polyLog, log -> svmpl, zeta(2n+1) -> 2 zeta(2n+1), pi -> 0."""
    return _core.svg_map(_e(expr))
