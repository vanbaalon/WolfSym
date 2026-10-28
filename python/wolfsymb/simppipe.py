"""The C++ pipeline of simplify's rule stages (core plan wave 10, W10-1; cpp/simplify).

Ports, each byte-identical to its Python reference (which stays and runs with ``WOLFSYMB_PY_REFERENCE=1`` or
``wolfsymb._native.set_enabled(False)``):

* ``simprules.apply_rules`` (rule database driver: head index, side conditions, expanding rules, atan folding) and
  ``simpsearch.rule_moves`` / ``_extend`` (rule moves at subexpressions, saturation, the search and tidy memos);
* ``powsimp.powsimp``;
* the cheap tests of ``simplifyext`` (``scan``, ``refine_needed``, ``_shape``) and the rational tier of
  ``fast_path``.

The rules stay data: the database is loaded from ``simprules_data`` (through ``simprules._parse_rule``, so rules added
there flow in) and the head index from ``simprules_index`` / ``simprules.rule_table_data``. Side conditions are decided
by the C++ sign/interval oracle of the facts (cpp/zerotest, W10-2) with ``simprules.holds`` as the fallback; the stages
of other modules (``trig.shift_reduce``, ``contiguous.contiguous_simplify``, ``simpsearch.cancel_sums`` and
``radical_pairs``, ``polylogsimp.polylog_normal_form``) are called back in Python.
"""

from __future__ import annotations

import os

from . import _core
from ._native import ON

__all__ = ["active", "apply_rules", "powsimp", "rule_moves", "extend_core", "clear_call_caches", "values_possible"]

_STATE = {"key": None, "mods": None}
# On by default since W10-1's parity checks (0 differences on both corpora, the core gate, the unit suite and 168000 fuzz
# cases). WOLFSYMB_PY_REFERENCE=1 (or wolfsymb._native.set_enabled(False)) selects the Python reference; so does
# WOLFSYMB_SIMP_PIPELINE=0, which switches off only this pipeline.
_HAVE = hasattr(_core, "simp_apply_rules") and os.environ.get("WOLFSYMB_SIMP_PIPELINE", "").strip() != "0"


def _load(which, i, full):
    from .simprules import EXPANDING, RULES, _parse_rule
    from .simprules_data import MOVES
    spec = (RULES, EXPANDING, MOVES)[which][i]
    parsed = _parse_rule(spec)
    if full:
        rhs = parsed.rhs
        when = parsed.when if spec["when"] else []
        return (None if isinstance(rhs, str) else rhs, when)
    rhs_text = spec["rhs"]
    return (spec["name"], parsed.lhs, tuple(spec["vars"]), tuple(parsed.spec["vars"]),
            tuple(spec.get("types", {}).items()), int(spec.get("cost", 0)),
            rhs_text[3:] if rhs_text.startswith("fn:") else "", bool(spec["when"]))


def _configure():
    """Load the database into the kernel (again when the rule lists changed size)."""
    from . import simprules as S
    from . import simprules_data
    from .simprules_data import MOVES
    _STATE["mods"] = (S, simprules_data)
    key = (len(S.RULES), len(S.EXPANDING), len(MOVES))
    if _STATE["key"] == key:
        return
    ix = S._index()
    tab = getattr(ix, "TABLE", None) or S.rule_table_data(ix)
    names = [sp["name"] for sp in S.RULES] + [sp["name"] for sp in S.EXPANDING] + [sp["name"] for sp in MOVES]
    index = (list(ix.TRIGGERS),
             [(tuple(lh), tuple(rh)) for lh, rh, _k in ix.RULES],
             [(tuple(lh), tuple(rh)) for lh, rh, _k in ix.EXPANDING],
             len(MOVES), names,
             {h: list(v) for h, v in tab["by_head"].items()},
             {h: list(v) for h, v in tab["by_kind"].items()},
             [(k, tuple(lh), tuple(rh)) for k, lh, rh in tab["sat"]])
    from .contiguous import contiguous_simplify
    from .trig import shift_reduce
    _core.simp_configure(index, _load, {"holds": S.holds, "ask": S.ask, "bind": S.bind, "unbind": S.unbind,
                                        "shift_reduce": shift_reduce, "contiguous": contiguous_simplify})
    _STATE["key"] = key


def active() -> bool:
    """True when the C++ pipeline runs (the wave-10 switch is on and the kernel has it)."""
    if not (_HAVE and ON[0]):
        return False
    mods = _STATE["mods"]      # the hot check: the rule lists keep their sizes (no imports, no tuple of the key kept)
    if mods is None or _STATE["key"] != (len(mods[0].RULES), len(mods[0].EXPANDING), len(mods[1].MOVES)):
        _configure()
    return True


def apply_rules(e, facts):
    return _core.simp_apply_rules(e, facts)


def powsimp(e, facts, powers=True, logs=True, strict=False):
    return _core.simp_powsimp(e, facts, powers, logs, strict)


def rule_moves(e, facts, lim):
    return _core.simp_rule_moves(e, facts, lim.max_moves)


_SESSION = hasattr(_core, "simp_session")


def session(open_):
    """Open or close the work budget shared by the C++ searches of one simplify call (cpp/tools/simplify.cpp)."""
    if _SESSION:
        _core.simp_session(open_)


def extend_core(e, facts, search, lim, clock, rules_on, equivalence, trace):
    hooks = _HOOKS or _hooks()
    return _core.simp_extend(e, facts, search, (lim.max_states, lim.max_moves, lim.subset, lim.max_tests, lim.seconds,
                                                lim), clock, rules_on, equivalence, trace, *hooks)


_HOOKS: tuple = ()


def _hooks():
    """The Python stages called back by extend_core (bound at the first call: they import this module's neighbours)."""
    global _HOOKS
    from .polylogsimp import polylog_normal_form
    from .simpsearch import cancel_sums, radical_pairs
    _HOOKS = (cancel_sums, radical_pairs, polylog_normal_form)
    return _HOOKS


def clear_call_caches():
    if _HAVE:
        _core.simp_clear_call_caches()



def scan(e, gamma_heads):
    return _core.simp_scan(e, gamma_heads)


def has_complex_number(e):
    """A number leaf with a nonzero imaginary part occurs in ``e`` (cpp/simplify/pipeline.cpp)."""
    return _core.simp_has_complex_number(e)


def radical_pass_possible(e):
    """False when denest.simplify_pass (numeric rationalising and denesting) cannot change ``e`` (cpp/simplify/pipeline.cpp)."""
    return _core.simp_radical_pass_possible(e)


_SV = {"version": None, "heads": None, "ok": False}
_CIRC = ("sin", "cos", "tan", "sec", "csc", "cot")


def _sv_state():
    """(call heads with registered values, whether the circular rules are the built-in ones), kept per registry version.

    The probe of ``values_possible`` is only valid while the rules of sin, cos, ... are the tables of
    specialvalues (``name(pi k/N)``) and the only product rule is the Gamma reflection."""
    from . import specialvalues as sv
    v = sv.registry_version()
    if _SV["version"] != v:
        ok = [r.name for r in sv.rules("mul")] == ["Gamma reflection"]
        for h in _CIRC:
            ok = ok and all(r.name.startswith(h + "(pi k/") for r in sv.rules(h))
        _SV.update(version=v, heads=sv.call_heads(), ok=ok)
    return _SV["heads"], _SV["ok"]


def values_possible(e):
    """(special_values may change e, exact_values may change e): False only when no node can match (valueprobe.hpp)."""
    heads, ok = _sv_state()
    if not (ok and _HAVE and ON[0] and hasattr(_core, "simp_values_possible")):
        return True, True
    return _core.simp_values_possible(e, heads)


# -- the rational pipeline (W11-4) ---------------------------------------------------------------------------------------
RATIONAL = hasattr(_core, "simp_rational") and os.environ.get("WOLFSYMB_SIMP_RATIONAL", "").strip() != "0"


rational = _core.simp_rational if RATIONAL else None


def _rational_configure():
    from . import api
    from .gammasimp import _HEADS
    from .polylogsimp import polylog_normal_form
    from . import simplifyext, simpsearch
    from .simpsearch import _Clock, cancel_sums, radical_pairs

    def inner(x):       # api._simplify_impl_body's `_inner` without assumption symbols
        return api._simplify_search(x, None, None, "leaf_count", None, 40, 32, 15)

    _core.simp_rational_configure(inner, cancel_sums, radical_pairs, polylog_normal_form, _Clock, _HEADS, simpsearch, simplifyext)


if RATIONAL:
    _core.simp_rational_hook(_rational_configure)   # bound lazily: the first call that C++ finds eligible
