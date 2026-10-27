"""Pre- and post-passes of ``simplify``: denesting, rationalising denominators, Gamma ratios.

One traversal decides whether any pass can apply (a fractional power or a Gamma-type head); expressions without
either are returned untouched, so ``simplify`` on polynomial, rational and trigonometric input pays only that
traversal.
"""

from __future__ import annotations

from fractions import Fraction

from . import api
from .gammasimp import _HEADS as _GAMMA_HEADS

_FLAGS_CACHE: dict = {}


def scan(e):
    """(has_fractional_power, has_gamma_family_head) in one traversal."""
    rad = gam = False
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k == "pow":
            if not rad:
                ex = x.args[1]
                if ex.kind == "number":
                    try:
                        rad = Fraction(ex.to_python()).denominator != 1
                    except (TypeError, ValueError):
                        pass
            stack.extend(x.args)
        elif k == "call":
            if x.head.name in _GAMMA_HEADS:
                gam = True
            stack.extend(x.args)
        elif k in ("add", "mul"):
            stack.extend(x.args)
        if rad and gam:
            break
    return rad, gam


def pre_simplify(e, *, denest=True, rationalize=None, gamma=True, facts=None):
    """(expression, conditions): the expression after the enabled passes.

    ``denest`` and ``gamma`` are booleans; ``rationalize`` is None or "numeric" (numeric algebraic denominators),
    True or "always" (also symbolic conjugates, with conditions) or False."""
    if rationalize is None:
        rationalize = "numeric"
    if not (denest or gamma or rationalize):
        return e, []
    rad, gam = scan(e)
    conditions: list = []
    if gam and gamma:
        from .gammasimp import gamma_simplify
        e = gamma_simplify(e, facts=facts)
        rad = rad or scan(e)[0]
    if rad and (denest or rationalize):
        from .denest import simplify_pass
        e, conditions = simplify_pass(e, denest_on=bool(denest), rationalize=rationalize)
    return e, conditions
