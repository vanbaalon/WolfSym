"""The C++ Gruntz limit driver (cpp/series/gruntz, core plan wave 10, W10-4) behind a switch.

``wolfsymb.gruntz`` (Gruntz's algorithm: MRV sets, rewriting in w, leading terms by the series engine, recursion) and
``wolfsymb.limitprep`` (dominant exponentials, Stirling) stay the reference implementation. The C++ port follows them
step for step, so both give the same values; the decisions that are not ported are callbacks into Python: the zero test
of a coefficient (``calculus.zero_test``), ``equivalent``, and limits of complex-valued functions
(``gruntz_complex.complex_limit``, branch tracking).

The environment variable ``WOLFSYMB_PY_REFERENCE=1`` (read at import) selects the Python reference, as for the other
wave-10 ports; ``set_enabled(False)`` does the same at run time (the parity tests do).

Credits: D. Gruntz, "On computing limits in a symbolic manipulation system" (PhD thesis, ETH Zurich, 1996); B. Salvy
and J. Shackell, "Symbolic asymptotics: multiseries of inverse functions" (J. Symbolic Comput. 27, 1999); the kernel's
series engine (cpp/series).
"""
from __future__ import annotations

import os

from . import _core

__all__ = ["enabled", "set_enabled", "ON", "one", "asymptotic_terms"]

ON = [os.environ.get("WOLFSYMB_PY_REFERENCE", "").strip().lower() not in ("1", "true", "yes", "on")
      and hasattr(_core, "gruntz_one")]

_READY = [False]


def enabled() -> bool:
    """True when the C++ Gruntz driver is used."""
    return ON[0]


def set_enabled(flag: bool) -> bool:
    """Use the C++ driver (True) or the Python reference (False); returns the previous setting."""
    old = ON[0]
    ON[0] = bool(flag) and hasattr(_core, "gruntz_one")
    return old


def _pair(v):
    """A limit value as the (kind, value) pair of _core.limit."""
    from . import api
    if v is None or v is api.Unknown:
        return ("unknown", None)
    if v is api.oo:
        return ("+oo", None)
    if v is api._minus_oo:
        return ("-oo", None)
    if v is api.zoo:
        return ("zoo", None)
    if v is api.Indeterminate:
        return ("indeterminate", None)
    if isinstance(v, api.DirectedInfinity):
        return ("directed", v.direction)
    return ("finite", v)


def _hooks():
    from . import api, gruntz
    from .calculus import is_zero, zero_test
    from .errors import WolfSymbError

    def zt(e):
        return zero_test(e, True)[0]

    def iz(e):
        return is_zero(e, True)

    def eq(a, b):
        return api.equivalent(a, b)

    def cl(e, x):
        from .gruntz_complex import complex_limit
        return _pair(complex_limit(e, x))       # _Fail propagates (C++: undecided)

    def fl(e, x):
        return _pair(api.limit(e, x, api.oo))

    _core.gruntz_set_hooks(zt, iz, eq, cl, fl, gruntz._Fail, WolfSymbError)
    _READY[0] = True


def one(expr, x):
    """gruntz._one through C++: the limit at x -> +oo (an Expr, oo, -oo, zoo, Indeterminate, DirectedInfinity) or
    None."""
    if not _READY[0]:
        _hooks()
    from . import api
    kind, value = _core.gruntz_one(expr, x)
    if kind == "unknown":
        return None
    return api._limit_value((kind, value))


def asymptotic_terms(expr, x, n):
    """gruntz.gruntz_asymptotic through C++."""
    if not _READY[0]:
        _hooks()
    r = _core.gruntz_asymptotic(expr, x, n)
    return None if r is None else list(r)
