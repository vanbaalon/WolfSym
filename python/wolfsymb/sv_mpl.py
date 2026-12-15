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
           "sv_map"]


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


def sv_plane_integral(expr, z, zbar=None):
    """int_C d^2z/pi expr, d^2z = dRe(z) dIm(z), by the residue theorem for single-valued primitives (Schnetz); raises
    E_DIVERGENT when the integral does not converge."""
    return _core.svg_plane_integral(_e(expr), _e(z), _o(zbar))


def sv_map(expr):
    """The single-valued map on functions: mpl, hpl, polyLog, log -> svmpl, zeta(2n+1) -> 2 zeta(2n+1), pi -> 0."""
    return _core.svg_map(_e(expr))
