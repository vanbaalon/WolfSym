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


def pre_simplify(e, *, denest=True, rationalize=None, gamma=True, facts=None, powsimp=True, post=False, rules=True):
    """(expression, conditions): the expression after the enabled passes.

    ``denest`` and ``gamma`` are booleans; ``rationalize`` is None or "numeric" (numeric algebraic denominators),
    True or "always" (also symbolic conjugates, with conditions) or False. ``powsimp`` (True) merges powers and
    logs (wolfsymb.powsimp); before the search only when the group shrinks, so that factors that may still cancel stay apart."""
    if rationalize is None:
        rationalize = "numeric"
    if powsimp:
        from .powsimp import powsimp as _powsimp
        e = _powsimp(e, facts, strict=not post)     # before the search only merges that shrink
    if rules:
        from .simprules import apply_rules  # rule database with proved side conditions (wolfsymb.simprules)
        e = apply_rules(e, facts)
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


def modulo_pass(e, equations):
    """``e`` simplified modulo the equations (wolfsymb.modsimp); unchanged when they cannot be used."""
    from .errors import UnsupportedDomainError
    from .modsimp import simplify_modulo
    try:
        return simplify_modulo(e, equations)
    except (UnsupportedDomainError, ValueError):
        return e


# -- cheap exits for the per-call stages (W6-8) -------------------------------------------------------------------------
_REFINE_HEADS = frozenset(("abs", "conjugate", "re", "im", "log", "lt", "le", "eq", "ne", "and", "or", "not", "element"))
_HALF = api.rational(1, 2)


def refine_needed(e):
    """False when ``assumptions._refine`` cannot change ``e``: it rewrites only abs, conjugate, re, im, log, relations and
    logic, and sqrt(u^2) (a power 1/2 of a power); one traversal decides."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k == "call":
            if x.head.name in _REFINE_HEADS:
                return True
            stack.extend(x.args)
        elif k == "pow":
            if x.args[1] == _HALF and x.args[0].kind == "pow":
                return True
            stack.extend(x.args)
        elif k in ("add", "mul"):
            stack.extend(x.args)
    return False


def symbol_subs(e, facts):
    """``assumptions.symbol_substitutions(e, facts)``, skipped (empty) when no symbol of ``e`` can get a flag: it has no
    declared flag, no entry among the facts, and there are no residual predicates that could imply one."""
    if not facts.residual:
        table = facts.facts
        for s in api.free_symbols(e):
            if s.assumptions or s in table:
                break
        else:
            return {}
    from .assumptions import symbol_substitutions
    return symbol_substitutions(e, facts)


# -- fast paths before the search (W6-4) -------------------------------------------------------------------------------
_TRIG_HEADS = frozenset(("sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch"))


def _shape(e):
    """'rational' (numbers, symbols, +, *, integer powers only), 'trig' (those plus circular/hyperbolic calls) or None."""
    kind = "rational"
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k in ("number", "symbol", "constant"):
            continue
        if k == "pow":
            ex = x.args[1]
            if ex.kind != "number" or Fraction(ex.to_python()).denominator != 1:
                return None
        elif k == "call":
            if x.head.name not in _TRIG_HEADS:
                return None
            kind = "trig"
        elif k not in ("add", "mul"):
            return None
        stack.extend(x.args)
    return kind


def _is_polynomial(e):
    stack = [e]
    while stack:
        x = stack.pop()
        if x.kind == "pow" and Fraction(x.args[1].to_python()) < 0:
            return False
        if x.args:
            stack.extend(x.args)
    return True


def fast_path(e):
    """The final value of ``simplify`` for inputs the search cannot improve, found without it, else None.

    (1) A rational function without function heads: when ``cancel`` leaves a polynomial of at most 5 leaves (the smallest
    of its expanded and factored forms), which no search move can shorten. (2) A sum of circular/hyperbolic functions that ``zerotest`` proves zero
    (one Calcium call) is 0. Anything else is left to the search."""
    if e.kind not in ("add", "mul", "pow"):
        return None
    shape = _shape(e)
    if shape is None:
        return None
    if shape == "trig":
        if e.kind == "add" and api.leaf_count(e) <= 80:
            from .zerotest import is_zero
            try:
                if is_zero(e, seconds=2.0) is True:
                    return api.number(0, e.context)
            except Exception:  # noqa: BLE001
                return None
        return None
    try:
        c = api.cancel(e)
        if not _is_polynomial(c):
            return None
        best = c
        for cand in (api.expand(c), api.factor(c)):
            if api.leaf_count(cand) < api.leaf_count(best):
                best = cand
    except Exception:  # noqa: BLE001
        return None
    # a polynomial this small cannot be improved by Horner/collect forms (which the search would still try on larger ones)
    return best if api.leaf_count(best) <= min(5, api.leaf_count(e)) else None


# -- result memo (W6-8) -------------------------------------------------------------------------------------------------
# ``simplify`` and ``fullSimplify`` are deterministic functions of (expression, assumptions, options), so their results
# are kept in a bounded LRU (Mathematica does the same: Simplify caches its results).  The key is
#     (hash-consed input Expr, measure, max_states, max_candidates, patience, denest, rationalize, gamma, powsimp, moves,
#      full)                                  -- built by the caller, every option that changes the result
#   + the active assumptions' fingerprint (``current_assumptions().fingerprint``; for an explicit ``assumptions=`` argument
#     the fingerprint of the combined facts)
#   + the special-value registry version (``specialvalues.registry_version()``; register/unregister bump it).
# Symbol assumption flags are part of the (hash-consed) symbols, so they are part of the Expr key.
# Bypassed (never read, never written): report=True, propose, estimate, modulo, an explicit time budget (the result of a
# bounded run is not reusable), non-Expr input.  A result that took more than _MEMO_MAX_SECONDS is not stored (it may
# have been cut by the default 60 s wall-clock budget, which makes it machine dependent).  Nothing is invalidated
# silently: ``memo_clear()`` empties it and the size is ``memo_size()``.
from collections import OrderedDict as _OrderedDict

_MEMO: "_OrderedDict" = _OrderedDict()
_MEMO_MAX = 2048
_MEMO_MAX_SECONDS = 10.0
_cur = None


def _memo_key(base, assumptions):
    global _cur
    if _cur is None:
        from .assumptions import current_assumptions as _cur_
        _cur = _cur_
    fp = _cur().fingerprint
    if assumptions is not None:
        from .assumptions import Assumptions
        try:
            fp = Assumptions(_cur(), assumptions).fingerprint
        except Exception:  # noqa: BLE001  (invalid assumptions: let the real call raise)
            return None
    from .specialvalues import registry_version
    return (base, fp, registry_version())


def memo_get(base, assumptions=None):
    """(value,) when the memo holds the result for ``base`` under the active assumptions, else None."""
    key = _memo_key(base, assumptions)
    if key is None:
        return None
    hit = _MEMO.get(key)
    if hit is not None:
        _MEMO.move_to_end(key)
    return hit


def memo_put(base, assumptions, value, seconds):
    """Store the result of a completed call (see the block comment above for what is never stored)."""
    if seconds > _MEMO_MAX_SECONDS:
        return
    key = _memo_key(base, assumptions)
    if key is None:
        return
    _MEMO[key] = (value,)
    if len(_MEMO) > _MEMO_MAX:
        _MEMO.popitem(last=False)


def memo_clear():
    _MEMO.clear()


def memo_size():
    return len(_MEMO)
