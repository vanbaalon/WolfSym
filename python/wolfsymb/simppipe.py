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

__all__ = ["active", "apply_rules", "powsimp", "rule_moves", "extend_core", "clear_call_caches"]

_STATE = {"key": None}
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
    from .simprules_data import MOVES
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
    _configure()
    return True


def apply_rules(e, facts):
    return _core.simp_apply_rules(e, facts)


def powsimp(e, facts, powers=True, logs=True, strict=False):
    return _core.simp_powsimp(e, facts, powers, logs, strict)


def rule_moves(e, facts, lim):
    return _core.simp_rule_moves(e, facts, lim.max_moves)


def extend_core(e, facts, search, lim, clock, rules_on, equivalence, trace):
    from .polylogsimp import polylog_normal_form
    from .simpsearch import cancel_sums, radical_pairs
    return _core.simp_extend(e, facts, search, (lim.max_states, lim.max_moves, lim.subset, lim.max_tests, lim.seconds,
                                                lim), clock, rules_on, equivalence, trace, cancel_sums, radical_pairs,
                             polylog_normal_form)


def clear_call_caches():
    if _HAVE:
        _core.simp_clear_call_caches()



def scan(e, gamma_heads):
    return _core.simp_scan(e, gamma_heads)
