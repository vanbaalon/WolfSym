"""Elliptic integrals in Carlson's symmetric forms, and Gradshteyn–Ryzhik's conventions (integration plan P1).

WolfSymb follows Mathematica: ellipticF(phi, m), ellipticE(phi, m) and ellipticPi(n, phi, m) take the
parameter m = k^2. Gradshteyn–Ryzhik (8.111) write the modulus k: F(phi, k), E(phi, k), Pi(phi, n, k), with
the same sign of the characteristic n as Mathematica. The helpers in ``GR`` convert once.
"""

from __future__ import annotations

from . import api
from ._core import Expr

__all__ = ["to_carlson", "GR"]


def _carlson_incomplete(name, args):
    # For |Re phi| <= pi/2, with s = sin phi, c = cos phi, d = 1 - m s^2 (DLMF 19.25.5, 19.25.9, 19.25.14):
    # F = s R_F(c^2, d, 1), E = F - (m/3) s^3 R_D(c^2, d, 1), Pi = F + (n/3) s^3 R_J(c^2, d, 1, 1 - n s^2).
    n = args[0] if len(args) == 3 else None
    phi, m = args[-2], args[-1]
    s, c = api.sin(phi), api.cos(phi)
    d = 1 - m * s ** 2
    f = s * api.carlsonRF(c ** 2, d, 1)
    if name == "ellipticF":
        return f
    if name == "ellipticE":
        return f - m / 3 * s ** 3 * api.carlsonRD(c ** 2, d, 1)
    return f + n / 3 * s ** 3 * api.carlsonRJ(c ** 2, d, 1, 1 - n * s ** 2)


def _carlson(e: Expr, args) -> Expr:
    name = e.name
    if name == "ellipticK" and len(args) == 1:
        return api.carlsonRF(0, 1 - args[0], 1)
    if name == "ellipticE" and len(args) == 1:
        m = args[0]
        return api.carlsonRF(0, 1 - m, 1) - m / 3 * api.carlsonRD(0, 1 - m, 1)
    if name == "ellipticPi" and len(args) == 2:
        n, m = args
        return api.carlsonRF(0, 1 - m, 1) + n / 3 * api.carlsonRJ(0, 1 - m, 1, 1 - n)
    if name in ("ellipticF", "ellipticE", "ellipticPi") and len(args) >= 2:
        phi = args[-2]
        half_pi = api.pi / 2
        if phi.is_number():
            # the amplitude reduced to |Re phi| <= pi/2: F(phi + j pi) = F(phi) + 2 j K (likewise E, Pi)
            j = round(float(api.evaluate(api.re(phi) / api.pi, backend="arb", digits=20).real))
            if j:
                inner = args[:-2] + [phi - j * api.pi, args[-1]]
                complete = args[:1] + [args[-1]] if name == "ellipticPi" else [args[-1]]
                k = {"ellipticF": api.ellipticK, "ellipticE": api.ellipticE, "ellipticPi": api.ellipticPi}[name]
                return _carlson_incomplete(name, inner) + 2 * j * _carlson(k(*complete), complete)
            return _carlson_incomplete(name, args)
        return api.piecewise([(_carlson_incomplete(name, args), api.le(api.modulus(api.re(phi)), half_pi))],
                             default=api.rebuild(e, args))
    return api.rebuild(e, args) if args else e


def to_carlson(expr) -> Expr:
    """``expr`` with the Legendre integrals K, E, Pi and F, E, Pi (incomplete) written in R_F, R_D and R_J.
    For a symbolic amplitude the form holds for |Re phi| <= pi/2 (a piecewise keeps the original outside);
    a numerical amplitude is first reduced by the quasi-periodicity."""
    from .calculus import _walk
    return _walk(api._as_expr(expr), lambda e, new: _carlson(e, new) if e.kind == "call" else
                 (api.rebuild(e, new) if new else e), {})


class GR:
    """Gradshteyn–Ryzhik's elliptic integrals (8.111, modulus k) as WolfSymb expressions (parameter k^2)."""

    @staticmethod
    def F(phi, k):
        return api.ellipticF(phi, api._as_expr(k) ** 2)

    @staticmethod
    def E(phi, k):
        return api.ellipticE(phi, api._as_expr(k) ** 2)

    @staticmethod
    def Pi(phi, n, k):
        """Pi(phi, n, k) = int_0^phi da / ((1 - n sin^2 a) sqrt(1 - k^2 sin^2 a)) (8.111.4)."""
        return api.ellipticPi(n, phi, api._as_expr(k) ** 2)

    @staticmethod
    def K(k):
        return api.ellipticK(api._as_expr(k) ** 2)

    @staticmethod
    def Ec(k):
        """The complete integral of the second kind, G&R's E(k) (written Ec here: E is the incomplete one)."""
        return api.ellipticE(api._as_expr(k) ** 2)

    @staticmethod
    def D(phi, k):
        """D(phi, k) = (F(phi, k) - E(phi, k)) / k^2 (8.111.5)."""
        k = api._as_expr(k)
        return (GR.F(phi, k) - GR.E(phi, k)) / k ** 2
