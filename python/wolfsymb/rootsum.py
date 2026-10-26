"""Sums over the roots of a polynomial: the rootSum head (integration plan P4).

>>> x, t = symbols("x t")
>>> root_sum(t**2 + 1, 1/(x - t), t)
2 * x / (x^2 + 1)

``rootSum(p, form, t)`` is the sum of ``form`` over the roots ``t`` of the polynomial ``p``, counted with
multiplicity (Mathematica ``RootSum[Function[t, p], Function[t, form]]``); ``t`` is bound (not a free symbol,
not replaced by ``substitute``). It appears in antiderivatives of rational functions whose logarithmic part
has no compact form in radicals (``integrate(1/(x**3 + x + 1), x)``).
"""

from __future__ import annotations

from . import _core
from ._core import Expr
from .api import _as_expr

__all__ = ["root_sum", "root_sum_explicit"]


def root_sum(p, form, t) -> Expr:
    """The sum of form over the roots t of the polynomial p (with multiplicity); t is bound.

    A form that is a rational function of t (and at most one other symbol) with rational coefficients is
    summed exactly at once (reduction modulo p and Newton's power sums), as are forms free of t
    (deg(p) form) and linear p. Otherwise ``rootSum(p, form, t)`` stays: its numerical value sums form over
    all complex roots (FLINT/Arb), its derivative in x is ``rootSum(p, d form/dx, t)`` (moving roots when p
    depends on x), and :func:`root_sum_explicit` writes it with radicals where that is compact."""
    t = _as_expr(t)
    ctx = t.context
    return _core.builtin_function("rootSum", ctx, 3)(_as_expr(p, ctx), _as_expr(form, ctx), t)


def root_sum_explicit(expr, max_leaves: int = 600) -> Expr:
    """expr with each rootSum replaced by explicit terms where possible: factors of p over Q of degree 1 by
    their root; a form c(t) log(S(t, x)) by Rioboo's real form (logarithms of real polynomials and arctangents
    of polynomials, continuous on the real line) when the roots have radicals (degree <= 2, pure cubics,
    quartics that split over a real quadratic or biquadratic field) and the result has at most max_leaves
    leaves. The real form of the log part equals the rootSum up to a locally constant function (it is an
    equally valid antiderivative); other terms are equal."""
    return _core.root_sum_explicit(_as_expr(expr), max_leaves)
