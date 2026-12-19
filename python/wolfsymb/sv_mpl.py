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
           "sv_plane_integral_sv", "sv_fibration", "sv_log", "sv_product",
           "sv_regular_value", "sv_convolve_log", "sv_weight", "sv_map"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def _o(v):
    return None if v is None else _e(v)


def _point(p):
    inf = str(p) in ("oo", "inf", "infinity")
    return (_e(0) if inf else _e(p)), inf


def _radii(log_radii):
    out = []
    for a, l in (log_radii or {}).items():
        a, inf = _point(a)
        out.append((inf, a, _e(l)))
    return out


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


def sv_log(u, a):
    """log|u - a|^2 = svmpl(u, a) + svmpl(a, 0), as a function of u with the letter a (svmpl(u, a) is log|1 - u/a|^2)."""
    u, a = _e(u), _e(a)
    if str(a) == "0":
        return _e(parse(f"svmpl({u}, 0)"))
    r = parse(f"svmpl({u}, {a})")
    return r if str(a) in ("1", "-1") else r + parse(f"svmpl({a}, 0)")


def sv_plane_integral(expr, z, zbar=None, regularization=None, coefficients=False, log_radii=None):
    """int_C d^2z/pi expr, d^2z = dRe(z) dIm(z), by the residue theorem for single-valued primitives (Schnetz); raises
    E_DIVERGENT when the integral does not converge.

    regularization="LogCutoff": the integral over |z - a| > eps (a = 0 and the singular points), |z| < 1/eps, without the
    powers of log(eps); divergences like powers of 1/eps still raise E_DIVERGENT.
    coefficients=True: the list [finite part, coefficient of log(eps), of log(eps)^2, ...], eps the radius (not eps^2),
    summed over all points. coefficients="points": {a: [coefficient of log(eps_a), of log(eps_a)^2, ...]} for 0, every
    singular point and "oo", eps_a the radius at a alone.
    log_radii={a: log(r_a^2)}: the radius at a is eps r_a (a = "oo": |z| < 1/(eps r)), r = 1 at the points left out."""
    return _plane_integral(expr, z, zbar, regularization, coefficients, log_radii)


def _plane_integral(expr, z, zbar, regularization, coefficients, log_radii, ext=None):
    if regularization not in (None, "LogCutoff"):
        raise ValueError('regularization is None or "LogCutoff"')
    if coefficients not in (False, True, "points"):
        raise ValueError('coefficients is False, True or "points"')
    if regularization is None:
        if log_radii or coefficients == "points":
            raise ValueError('log_radii and coefficients="points" need regularization="LogCutoff"')
        r = _core.svg_plane_integral(_e(expr), _e(z), _o(zbar), ext)
        return [r] if coefficients else r
    if coefficients == "points":
        if log_radii:
            raise ValueError('coefficients="points" are those of log(eps_a): leave log_radii out')
        return {("oo" if inf else a): list(cs) for inf, a, cs in _core.svg_plane_integral_points(_e(expr), _e(z), _o(zbar), ext)}
    r = _core.svg_plane_integral_cutoff(_e(expr), _e(z), _o(zbar), _radii(log_radii), ext)
    return list(r) if coefficients else r[0]


def sv_fibration(expr, z, zbar=None):
    """Every svmpl(x, a1, ..., an) of expr with x and a_i rational in z, such as svmpl(1, 0, 1, z/(z-1)), written in
    svmpl(z, w) with letters free of z (products shuffled). Exact: total differential in z and the limit z -> 0."""
    return _core.svg_fibration(_e(expr), _e(z), _o(zbar))


def sv_plane_integral_sv(expr, u, z, ubar=None, zbar=None, regularization=None, coefficients=False, log_radii=None):
    """int_C d^2u/pi expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z
    (sv_plane_integral, same options, followed by sv_fibration; log_radii may depend on z)."""
    r = _plane_integral(expr, u, ubar, regularization, coefficients or True, log_radii, _e(z))
    if isinstance(r, dict):
        return {a: [sv_fibration(c, z, zbar) for c in cs] for a, cs in r.items()}
    r = [sv_fibration(c, z, zbar) for c in r]
    return r if coefficients else r[0]


def sv_product(*factors):
    """The shuffle-reduced product of linear combinations of svmpl (any symbolic coefficients), collected: sum
    (coefficient) svmpl(z, w)."""
    e = _e(1)
    for f in factors:
        e = e * _e(f)
    return _core.svg_shuffle(e, True)


def sv_regular_value(expr, u, point, ubar=None, external=None):
    """The constant term of expr at u = point ("oo": infinity) with log|u - point|^2 -> 0, in svmpl(z, w) with letters free
    of z = external (default: the point when it is a symbol, else the only symbol in the letters)."""
    c, inf = _point(point)
    return _core.svg_regular_value(_e(expr), _e(u), c, inf, _o(ubar), _o(external))


def sv_convolve_log(rho, v, u, vbar=None, log_radii=None, external=None):
    """int_C d^2v/pi log|u - v|^2 rho(v) as a single-valued function of u, in svmpl(u, w); the solution of
    d/du d/dubar C = rho. Cutoff as in sv_plane_integral(..., regularization="LogCutoff"): the finite part of the
    integral over |v - a| > eps r_a (a = 0 and the singular points of rho), |v| < 1/(eps r), log_radii={a: log(r_a^2)}.
    The constants are in svmpl(z, w), z = external (default: the only symbol in the letters of rho)."""
    return _core.svg_convolve_log(_e(rho), _e(v), _e(u), _o(vbar), _radii(log_radii), _o(external))


def sv_weight(expr) -> dict:
    """{weight: part} of expand(expr) by transcendental weight: the length of the words of svmpl, svhpl, mpl, hpl; log and
    pi 1; zeta(n), polyLog(n, x) n; mzv the sum of its indices; symbols and rational functions 0."""
    return dict(_core.svg_weight(_e(expr)))


def sv_map(expr):
    """The single-valued map on functions: mpl, hpl, polyLog, log -> svmpl, zeta(2n+1) -> 2 zeta(2n+1), pi -> 0."""
    return _core.svg_map(_e(expr))
