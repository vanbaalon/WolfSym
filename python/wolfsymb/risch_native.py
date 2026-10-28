"""The C++ Risch core (cpp/integrate/risch, core plan wave 10, W10-3) behind a switch.

``wolfsymb.risch`` (Bronstein's transcendental Risch algorithm: Hermite reduction, Rothstein-Trager and
Lazard-Rioboo-Trager logarithmic part, the polynomial part by limited integration, the Risch differential equation;
Risch-Norman parallel integration) stays the reference implementation. The C++ port follows it call for call on the same
kernel operations, so both give the same expressions; ``risch.risch_integrate`` and ``risch.risch_norman`` are replaced
at import by the wrappers below, which run the C++ core and fall back to the Python reference when the core raises an
internal error. The environment variable ``WOLFSYMB_PY_REFERENCE=1`` (read at import) selects the Python reference, as for
the other wave-10 ports; ``set_enabled(False)`` does the same at run time (the parity tests do).

Credits: M. Bronstein, Symbolic Integration I (2nd ed., Springer 2005); M. Rothstein (PhD thesis, Wisconsin 1976);
B. M. Trager (SYMSAC 1976); D. Lazard and R. Rioboo (J. Symbolic Comput. 9, 1990); R. Rioboo (ISSAC 1992);
A. C. Norman and P. M. A. Moore (1977); G. W. Cherry (J. Symbolic Comput. 1, 1985; SIAM J. Comput. 14, 1985).
"""
from __future__ import annotations

import os
import time
from types import SimpleNamespace

from . import _core
from .errors import UnsupportedDomainError

__all__ = ["enabled", "set_enabled", "ON", "install"]

ON = [os.environ.get("WOLFSYMB_PY_REFERENCE", "").strip().lower() not in ("1", "true", "yes", "on")
      and os.environ.get("WOLFSYMB_RISCH_NATIVE", "1") != "0" and hasattr(_core, "risch_integrate_core")]
STRICT = [False]    # parity tests: an internal error of the C++ core raises instead of falling back


def enabled() -> bool:
    """True when the C++ Risch core is used."""
    return ON[0]


def set_enabled(flag: bool) -> bool:
    """Use the C++ core (True) or the Python reference (False); returns the previous setting."""
    old = ON[0]
    ON[0] = bool(flag) and hasattr(_core, "risch_integrate_core")
    return old


def install(mod) -> None:
    """Replace mod.risch_integrate and mod.risch_norman (the reference functions) by the switchable wrappers."""
    ref_integrate, ref_norman = mod.risch_integrate, mod.risch_norman

    def risch_integrate(f, x, deadline=None):
        if not ON[0]:
            return ref_integrate(f, x, deadline)
        f, x = mod._as(f), mod._as(x)
        deadline = deadline or time.monotonic() + 30
        try:
            f = mod.clear_hidden_zeros(f, x)
        except UnsupportedDomainError as e:
            return "undecided", str(e)
        try:
            res = _core.risch_integrate_core(f, x, deadline - time.monotonic())
        except RuntimeError:
            if STRICT[0]:
                raise
            return ref_integrate(f, x, deadline)
        return res[0], res[1]

    def risch_norman(f, x, special=False, deadline=None, max_unknowns=360):
        if not ON[0]:
            return ref_norman(f, x, special, deadline, max_unknowns)
        f, x = mod._as(f), mod._as(x)
        deadline = deadline or time.monotonic() + 30
        try:
            f = mod.clear_hidden_zeros(f, x)
        except UnsupportedDomainError:
            return None
        try:
            res = _core.risch_norman_core(f, x, bool(special), deadline - time.monotonic(), int(max_unknowns))
        except RuntimeError:
            if STRICT[0]:
                raise
            return ref_norman(f, x, special, deadline, max_unknowns)
        if res is None:
            return None
        G, has_tan = res
        if mod._has_i(G):
            G = mod._realify(G)
        tower = SimpleNamespace(kernels=[SimpleNamespace(kind="tan")] if has_tan else [])
        return mod._half_angle_back(G, tower)

    risch_integrate.__doc__, risch_norman.__doc__ = ref_integrate.__doc__, ref_norman.__doc__
    risch_integrate.reference, risch_norman.reference = ref_integrate, ref_norman
    mod.risch_integrate, mod.risch_norman = risch_integrate, risch_norman
