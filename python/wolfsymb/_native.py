"""The switch between the C++ ports of Python hot paths (core plan wave 10) and their Python references.

The C++ code (cpp/zerotest: zero tests, the sign/interval oracle, trigonometric identity decisions, cancellation in sums)
gives the same verdicts as the Python implementations, which stay in place as the reference. Set the environment
variable ``WOLFSYMB_PY_REFERENCE=1`` before importing wolfsymb to run the Python reference everywhere, or call
``set_enabled(False)`` at run time (the parity tests do).

``ON[0]`` is read on the hot paths (a list, so that callers can hold the object). ``Fallback`` is the exception the C++
code raises for a case it does not reproduce; the caller then runs the Python reference.
"""

from __future__ import annotations

import os

from . import _core

__all__ = ["enabled", "set_enabled", "ON", "Fallback"]

ON = [os.environ.get("WOLFSYMB_PY_REFERENCE", "").strip().lower() not in ("1", "true", "yes", "on")
      and hasattr(_core, "zt_zero_test")]
Fallback = getattr(_core, "ZtFallback", ())


def enabled() -> bool:
    """True when the C++ ports are used."""
    return ON[0]


def set_enabled(flag: bool) -> bool:
    """Use the C++ ports (True) or the Python references (False); returns the previous setting."""
    old = ON[0]
    ON[0] = bool(flag) and hasattr(_core, "zt_zero_test")
    return old
