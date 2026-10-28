"""Pre- and post-passes of ``simplify``: denesting, rationalising denominators, Gamma ratios.

One traversal decides whether any pass can apply (a fractional power or a Gamma-type head); expressions without
either are returned untouched, so ``simplify`` on polynomial, rational and trigonometric input pays only that
traversal.
"""

from __future__ import annotations

from fractions import Fraction

from . import api
from . import simppipe as _pipe
from .gammasimp import _HEADS as _GAMMA_HEADS
from .simprules import (F_CPLX_EXP, F_FRAC_EXP, F_HALF_OF_POW, F_NONINT_EXP, apply_rules, heads,  # rule database with
                        profile)  # proved side conditions and the per-call node profile (wolfsymb.simprules)
from .trig import NOT_CONSTANT, _constant_value, fourier_constant
from .zerotest import proved_zero

_FLAGS_CACHE: dict = {}


def scan(e):
    """(has_fractional_power, has_gamma_family_head) in one traversal."""
    if _pipe.active():          # C++ (cpp/simplify/pipeline.cpp, wave 10)
        return _pipe.scan(e, _GAMMA_HEADS)
    prof = profile(e)
    if prof is not None:
        return bool(prof[1] & F_FRAC_EXP), not prof[0].isdisjoint(_GAMMA_HEADS)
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


_LATE: list = []


def _late():
    """(assumptions, specialvalues, powsimp, denest, gammasimp) modules, bound at the first call (they import api, and a
    function-level import costs about a microsecond per name on the per-call path)."""
    from . import assumptions, denest, gammasimp, powsimp, specialvalues
    _LATE[:] = [assumptions, specialvalues, powsimp, denest, gammasimp]
    return _LATE


def _LATE_A():
    """The assumptions module (bound at the first call)."""
    return (_LATE or _late())[0]


def pre_simplify(e, *, denest=True, rationalize=None, gamma=True, facts=None, powsimp=True, post=False, rules=True):
    """(expression, conditions): the expression after the enabled passes.

    ``denest`` and ``gamma`` are booleans; ``rationalize`` is None or "numeric" (numeric algebraic denominators),
    True or "always" (also symbolic conjugates, with conditions) or False. ``powsimp`` (True) merges powers and
    logs (wolfsymb.powsimp); before the search only when the group shrinks, so that factors that may still cancel stay apart."""
    if rationalize is None:
        rationalize = "numeric"
    if powsimp:
        e = (_LATE or _late())[2].powsimp(e, facts, strict=not post)     # before the search only merges that shrink
    if rules:
        e = apply_rules(e, facts)
    if not (denest or gamma or rationalize):
        return e, []
    rad, gam = scan(e)
    conditions: list = []
    if gam and gamma:
        e = (_LATE or _late())[4].gamma_simplify(e, facts=facts)
        rad = rad or scan(e)[0]
    if rad and (denest or rationalize):
        # denesting and numeric rationalising act only on closed numeric algebraic powers (denest.from_expr): a fractional
        # power of a symbol or of a rational, as in (sqrt(x) + sqrt(3)) (sqrt(x) - sqrt(3)), leaves e as it is
        if rationalize in (True, "always") or not _pipe.active() or _pipe.radical_pass_possible(e):
            e, conditions = (_LATE or _late())[3].simplify_pass(e, denest_on=bool(denest), rationalize=rationalize)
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
    if _pipe.active():
        return api._core.simp_refine_needed(e)
    prof = profile(e)
    if prof is not None:
        return not prof[0].isdisjoint(_REFINE_HEADS) or bool(prof[1] & F_HALF_OF_POW)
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


_SUBS: dict = {}


_PLAIN_REFINE = hasattr(api._core, "simp_refine_needed_plain")


def refine_needed_plain(e):
    """``refine_needed`` for an empty assumption set (no predicates): False also for log, abs and sqrt(u^2) over rational
    functions of plain symbols, which no facts prove real or positive (cpp/simplify/pipeline.cpp, refine_needed_plain)."""
    if _PLAIN_REFINE and _pipe.active():
        return api._core.simp_refine_needed_plain(e)
    return refine_needed(e)


def symbol_subs(e, facts):
    """``assumptions.symbol_substitutions(e, facts)``, skipped (empty) when no symbol of ``e`` can get a flag: it has no
    declared flag, no entry among the facts, and there are no residual predicates that could imply one. The result
    depends on ``e`` only through its free symbols, so it is kept per (symbols, facts object)."""
    syms = api.free_symbols(e)
    if not facts.residual:
        table = facts.facts
        for s in syms:
            if s.assumptions or s in table:
                break
        else:
            return {}
    key = (frozenset(syms), facts)
    got = _SUBS.get(key)
    if got is None:
        got = (_LATE or _late())[0].symbol_substitutions(e, facts)
        if len(_SUBS) > 256:
            _SUBS.clear()
        _SUBS[key] = got
    return dict(got)


# -- fast paths before the search (W6-4) -------------------------------------------------------------------------------
_TRIG_HEADS = frozenset(("sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth", "sech", "csch"))
_CIRCULAR_HEADS = frozenset(("sin", "cos", "tan", "cot", "sec", "csc"))


def _shape(e):
    """'rational' (numbers, symbols, +, *, integer powers only), 'trig' (those plus circular/hyperbolic calls) or None."""
    if _pipe.active():
        return api._core.simp_shape(e)
    prof = profile(e)
    if prof is not None and not prof[1] & F_CPLX_EXP:   # a complex exponent: the traversal below raises, as before
        if prof[1] & F_NONINT_EXP or not prof[0] <= _TRIG_HEADS:
            return None
        return "trig" if prof[0] else "rational"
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
    (one Calcium call) is 0. (3) A rational expression in circular/hyperbolic functions that ``trig._constant_value``
    proves equal to a rational number r (exponential-form identity against its value at a point) is r: no expression
    with fewer leaves has that value, and the search reaches it (W6-11: sin(x)^2 + cos(x)^2 + 3 -> 4 without the
    search). Anything else is left to the search."""
    if e.kind not in ("add", "mul", "pow"):
        return None
    shape = _shape(e)
    if shape is None:
        return None
    if shape == "trig":
        c = trig_constant(e)
        if c is not None:
            return c
        if api.leaf_count(e) <= 80:
            try:
                if e.kind == "add" and proved_zero(e, seconds=2.0):
                    return api.number(0, e.context)
                h = heads(e)
                if h is None or not h <= _CIRCULAR_HEADS:
                    return None     # hyperbolic values at the test points are not algebraic: no constant to find
                if fourier_constant(e) is NOT_CONSTANT:
                    return None     # proved non-constant: _constant_value would not find a value
                c = _constant_value(e)
                if c is not None and c.kind == "number" and isinstance(c.to_python(), (int, Fraction)):
                    return c
            except Exception:  # noqa: BLE001
                return None
        return None
    if _pipe.active():          # the rational tier in C++ (cpp/simplify/pipeline.cpp, wave 10)
        return api._core.simp_fast_path_rational(e)
    try:
        c = api.cancel(e)
        if not _is_polynomial(c):
            return None
        best = c
        if api.leaf_count(c) > 3:   # leaf count <= 3: only an atom is smaller, and expand/factor of c is no atom
            for cand in (api.expand(c), api.factor(c)):
                if api.leaf_count(cand) < api.leaf_count(best):
                    best = cand
    except Exception:  # noqa: BLE001
        return None
    # a polynomial this small cannot be improved by Horner/collect forms (which the search would still try on larger ones)
    return best if api.leaf_count(best) <= min(5, api.leaf_count(e)) else None


_SINH_COSH = frozenset(("sinh", "cosh"))


def _as_circular(e):
    """e with cosh(a) -> cos(a) and sinh(a) -> I sin(a): both sides are the same Laurent polynomial P in exponentials
    (P(exp(a)) and P(exp(i a))), so e is identically r exactly when the image is (the map is an injective ring map)."""
    memo = {}

    def go(x):
        got = memo.get(x)
        if got is not None:
            return got
        out = x
        if x.kind in ("add", "mul", "pow", "call") and x.args:
            args = [go(a) for a in x.args]
            if any(a is not b for a, b in zip(args, x.args)):
                out = api.rebuild(x, args)
            if out.kind == "call" and len(out.args) == 1:
                n = out.head.name
                if n == "cosh":
                    out = api.cos(out.args[0])
                elif n == "sinh":
                    out = api.I * api.sin(out.args[0])
        memo[x] = out
        return out
    return go(e)


def trig_constant(e):
    """The rational number r when ``e`` is identically r and is a polynomial in sin and cos, or a quotient of two
    (trig.fourier_constant), or such an expression in sinh and cosh (through _as_circular); else None."""
    got = fourier_constant(e)
    if got is not None:
        return got if got is not NOT_CONSTANT else None
    h = heads(e)
    if h is None or not h or not h <= _SINH_COSH:
        return None
    try:
        got = fourier_constant(_as_circular(e))
    except Exception:  # noqa: BLE001
        return None
    return got if got is not None and got is not NOT_CONSTANT else None


def early_value(e, facts):
    """``simplify``'s value for an input that is a constant polynomial in sin and cos (trig_constant), found before
    the passes; None otherwise. Only without assumptions (the passes and the search reach the same rational number:
    nothing with fewer leaves has that value)."""
    if facts.predicates or e.kind not in ("add", "mul", "pow"):
        return None
    if _shape(e) != "trig":
        return None
    for s in api.free_symbols(e):
        if s.assumptions:
            return None
    return trig_constant(e)


# -- search patience (W6-11) ---------------------------------------------------------------------------------------------
# patience="auto" (the simplify and fullSimplify default) stops the kernel search at a plateau: after
# max(m, f * lc, K * best_at) expansions without improvement, lc being the leaf count of the input and best_at the
# expansion count when the current best form was found (cpp/tools/simplify.cpp, status "plateau"). The kernel takes it
# as patience = -(10000 m + 100 (10 f) + 10 K). Measured on every kernel search of the two simplify corpora (W6-11):
#   rational functions of the symbols (_core.is_rational_in_symbols): m = 10, f = 0 -- their searches improve within
#     10 expansions of the previous best (the slowest: one search of the two corpora and 8 000 rule-database fuzz cases,
#     a 37-leaf input whose third improvement came 10 expansions after the second; every other one needed 7 or fewer;
#     W11-1 lowered m from 16: the tail of 16 fruitless expansions was most of the time of breit-wigner-sum);
#   anything else: m = 8, f = 1 -- a larger input needs a longer plateau (simp147, 45 leaves with im(...), improves
#     only after 40 expansions without progress);
#   K = 1.5 (no corpus search depends on it).
# With these no row of either corpus changes. An integer keeps the fixed rule (n expansions without improvement; 0 or a
# negative integer never stops, as before).
AUTO_K = 1.5
AUTO_RATIONAL = (10, 0.0)       # (m, f)
AUTO_OTHER = (8, 1.0)


def kernel_patience(patience, e=None) -> int:
    """The kernel's patience argument for ``patience`` (an integer, or "auto" for the search of ``e``)."""
    if isinstance(patience, str):
        if patience != "auto":
            raise ValueError(f"simplify: patience must be an integer or 'auto', not {patience!r}")
        m, f = AUTO_RATIONAL if e is not None and api._core.is_rational_in_symbols(e) else AUTO_OTHER
        return -(10000 * (m if m != 8 else 0) + 100 * int(round(10 * f)) + int(round(10 * AUTO_K)))
    n = int(patience)
    return n if n > 0 else 0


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
    if assumptions is None:
        global _cur
        if _cur is None:
            from .assumptions import current_assumptions as _cur_
            _cur = _cur_
        fp = _cur().fingerprint
    else:
        try:
            fp = facts_for(assumptions).fingerprint
        except Exception:  # noqa: BLE001  (invalid assumptions: let the real call raise)
            return None
    return (base, fp, (_LATE or _late())[1].registry_version())


# ``Assumptions(current_assumptions(), assumptions)`` for an explicit ``assumptions=`` argument, built once per (active
# facts, argument): the object is immutable and a deterministic function of its predicate set, and the argument (strings,
# Exprs, lists of them) is parsed the same way every time. Unhashable arguments are built afresh. Errors (inconsistent
# assumptions) are raised on every call, never stored.
_FACTS: dict = {}


def _facts_key(a):
    if isinstance(a, (str, api.Expr)):
        return (type(a).__name__, a)
    if isinstance(a, (list, tuple)):
        return ("seq",) + tuple(_facts_key(x) for x in a)
    raise TypeError("unhashable assumption")


def facts_for(assumptions):
    """The active facts combined with ``assumptions`` (``current_assumptions()`` itself when it is None)."""
    A = (_LATE or _late())[0]
    Assumptions, current_assumptions = A.Assumptions, A.current_assumptions
    cur = current_assumptions()
    if assumptions is None:
        return cur
    try:
        key = (cur.fingerprint, _facts_key(assumptions))
    except TypeError:
        return Assumptions(cur, assumptions)
    got = _FACTS.get(key)
    if got is None:
        got = Assumptions(cur, assumptions)
        if len(_FACTS) > 256:
            _FACTS.clear()
        _FACTS[key] = got
    return got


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
    _SUBS.clear()
    _clear_call_caches()
    api._core.clear_poly_memo()  # the kernel's canonical-form memo (cpp/poly, W8-1): cold timings stay cold


# -- per-call caches (W6-11) ----------------------------------------------------------------------------------------------
# Sub-results that depend on subexpressions (zero tests at a point, proved side conditions of rules) are memoised for
# the duration of one top-level ``simplify``/``fullSimplify`` call (the pre pass, the kernel result, the post pass and
# the rule search ask the same questions) and dropped when the next top-level call starts, so a fresh expression is
# always timed cold. Every key determines its value completely, so a cache that outlives a call (nested or concurrent
# calls) is never wrong, only kept longer.
_DEPTH = [0]
_CALL_CACHES: list = []


def _clear_call_caches():
    if not _CALL_CACHES:
        from .simprules import _ASKS, _HEADS_MEMO, _HOLDS
        from .trig import _CONSTANTS, _PI_FRACTIONS
        from .zerotest import _NZ_CACHE
        _CALL_CACHES.extend((_HOLDS, _NZ_CACHE, _HEADS_MEMO, _ASKS, _PI_FRACTIONS, _CONSTANTS))
    for d in _CALL_CACHES:
        d.clear()
    _pipe.clear_call_caches()   # the C++ pipeline's per-call memos (cpp/simplify)


class _TopCall:
    __slots__ = ()

    def __enter__(self):
        if _DEPTH[0] == 0:
            _clear_call_caches()
        _DEPTH[0] += 1

    def __exit__(self, *exc):
        _DEPTH[0] -= 1
        return False


top_call = _TopCall()


class scope:
    """``assumptions.assuming(facts)`` for facts that already contain the active ones (built by ``facts_for``):
    ``Assumptions(current, facts)`` would rebuild an object with the same predicate set, so ``facts`` itself is made
    active (the context variable ``assuming`` sets); anything else goes through ``assuming``."""
    __slots__ = ("facts", "_token", "_cm")

    def __init__(self, facts):
        self.facts, self._token, self._cm = facts, None, None

    def __enter__(self):
        from . import assumptions as A
        cur = A.current_assumptions()
        var = getattr(A, "_ACTIVE", None)
        if var is not None and isinstance(self.facts, A.Assumptions) and \
                (cur is self.facts or set(cur.predicates) <= set(self.facts.predicates)):
            self._token = var.set(self.facts)
            return self.facts
        self._cm = A.assuming(self.facts)
        return self._cm.__enter__()

    def __exit__(self, *exc):
        if self._cm is not None:
            return self._cm.__exit__(*exc)
        from .assumptions import _ACTIVE
        _ACTIVE.reset(self._token)
        return False


def memo_size():
    return len(_MEMO)
