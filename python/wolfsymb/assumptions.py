"""Scoped, conservative facts for refinement; no quantifier elimination or branch guessing.

Symbol declarations remain in the native DAG. Rational bounds and residual
predicates live here, outside it. Unknown inference is represented by None.
"""
from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from fractions import Fraction
import json
import math
from types import MappingProxyType

from . import api
from ._native import ON as _NATIVE, Fallback as _Fallback
from .errors import AssumptionError

__all__ = ["Assumptions", "assuming", "refine", "complex_expand", "full_simplify"]
_NO = object()      # "no C++ answer" (Assumptions._native_call)
_ACTIVE = ContextVar("wolfsymb_assumptions", default=None)
_SOURCE_DOMAIN = ContextVar("wolfsymb_source_domain", default=())


def _rational(e):
    if e.kind != "number":
        return None
    try:
        return Fraction(e.to_python())
    except (TypeError, ValueError):
        return None


def condition_from_tree(t, resolve=None):
    """Read predicates before script evaluation can turn equations into values."""
    h, a = t.get("head", ""), t.get("args", [])
    if h in ("&&", "and", "||", "or"):
        return (api.and_ if h in ("&&", "and") else api.or_)(*[condition_from_tree(x, resolve) for x in a])
    if h in ("!", "not"):
        return api.not_(condition_from_tree(a[0], resolve))
    if h in ("element", "Element"):
        items = a[0].get("args", []) if a[0].get("head") in ("list", "List") else [a[0]]
        domain = a[1].get("value", "").lower()
        if not domain:
            raise AssumptionError("element requires a named domain")
        return api.and_(*[api.function("element", 2)(_tree_value(x, resolve), api.symbol(domain)) for x in items])
    if h in ("=", "==", "eq", "!=", "ne", "<", "lt", "<=", "le", ">", ">="):
        fn = {"=": api.eq, "==": api.eq, "eq": api.eq, "!=": api.ne, "ne": api.ne,
              "<": api.lt, "lt": api.lt, "<=": api.le, "le": api.le, ">": api.gt, ">=": api.ge}[h]
        return fn(*[_tree_value(x, resolve) for x in a])
    return _tree_value(t, resolve)


def _tree_value(t, resolve):
    if t.get("head") in ("true", "false") or t.get("value") in ("True", "False", "true", "false"):
        return api.true if t.get("head", t.get("value")).lower() == "true" else api.false
    e = api.parse(api._core.facet_convert(json.dumps(t), "object", "surface"))
    if resolve:
        e = api.substitute(e, {s: resolve(s.name) for s in api.free_symbols(e)})
    return e


def _conditions(value):
    if value is None or value is True:
        return []
    if isinstance(value, Assumptions):
        return list(value.predicates)
    if isinstance(value, (list, tuple)):
        return [p for x in value for p in _conditions(x)]
    if isinstance(value, str):
        value = condition_from_tree(json.loads(api._core.facet_convert(value, "surface", "object")))
    if value is False:
        value = api.false
    value = api._as_expr(value)
    if value == api.true:
        return []
    if value.kind == "call" and value.name == "and":
        return [p for x in value.args for p in _conditions(x)]
    return [value]


@dataclass(frozen=True)
class _Fact:
    real: bool = False
    integer: bool = False
    lo: object = -math.inf
    hi: object = math.inf
    lo_closed: bool = False
    hi_closed: bool = False
    excluded: frozenset = frozenset()


class Assumptions:
    """Immutable conjunction of facts; ask(predicate) returns True, False or None.

    Accept native predicate expressions, strings, or lists. Symbol/rational
    comparisons and element(x, reals|integers|complexes) are inferred. Unsupported
    predicates are retained in residual, never treated as proofs of other facts.
    Contradictions in the supported fragment raise E_ASSUMPTION.
    """
    __slots__ = ("predicates", "residual", "facts", "fingerprint", "_native")

    def __setattr__(self, key, value):
        if hasattr(self, key):
            raise AttributeError("Assumptions is immutable")
        object.__setattr__(self, key, value)

    def __init__(self, *conditions):
        predicates = tuple(sorted(set(_conditions(conditions)), key=lambda e: (api.digest(e), str(e))))
        facts, residual = {}, []
        for p in predicates:
            if p == api.false or api.not_(p) in predicates:
                raise AssumptionError("inconsistent assumptions", data={"condition": str(p)})
            h, args = (p.name, p.args) if p.kind == "call" else ("", ())
            if h == "element" and len(args) == 2 and args[0].kind == "symbol":
                s, domain = args
                if domain.name in ("reals", "integers", "complexes"):
                    f = facts.get(s, self._declared(s))
                    facts[s] = _Fact(f.real or domain.name != "complexes", f.integer or domain.name == "integers",
                                     f.lo, f.hi, f.lo_closed, f.hi_closed, f.excluded)
                    continue
            if h in ("lt", "le", "eq", "ne") and len(args) == 2:
                left, right = args
                reverse = left.kind != "symbol"
                s, q = (right, _rational(left)) if reverse else (left, _rational(right))
                if s.kind == "symbol" and q is not None:
                    f = facts.get(s, self._declared(s))
                    lo, hi, lc, hc, ex = f.lo, f.hi, f.lo_closed, f.hi_closed, f.excluded
                    if h == "ne":
                        ex = ex | {q}
                    elif h == "eq":
                        lo, lc = max(lo, q), (lc if lo > q else True if lo < q else lc)
                        hi, hc = min(hi, q), (hc if hi < q else True if hi > q else hc)
                    elif reverse:
                        if q > lo:
                            lo, lc = q, h == "le"
                        elif q == lo:
                            lc = lc and h == "le"
                    else:
                        if q < hi:
                            hi, hc = q, h == "le"
                        elif q == hi:
                            hc = hc and h == "le"
                    facts[s] = _Fact(f.real or h != "ne", f.integer, lo, hi, lc, hc, ex)
                    continue
            if h in ("lt", "le"):
                for s in args:
                    if s.kind == "symbol":
                        f = facts.get(s, self._declared(s))
                        facts[s] = _Fact(True, f.integer, f.lo, f.hi, f.lo_closed, f.hi_closed, f.excluded)
            residual.append(p)
        for s, f in facts.items():
            bad = f.lo > f.hi or (f.lo == f.hi and (not f.lo_closed or not f.hi_closed or f.lo in f.excluded))
            if f.integer and math.isfinite(f.lo) and math.isfinite(f.hi):
                low = math.ceil(f.lo) + (not f.lo_closed and f.lo == math.ceil(f.lo))
                high = math.floor(f.hi) - (not f.hi_closed and f.hi == math.floor(f.hi))
                bad |= low > high or (high - low < len(f.excluded) and all(Fraction(k) in f.excluded for k in range(low, high + 1)))
            if bad:
                raise AssumptionError(f"inconsistent assumptions for {s}")
        self.predicates, self.residual = predicates, tuple(residual)
        self.facts = MappingProxyType(facts)
        self.fingerprint = tuple(api.digest(p) for p in predicates)
        # Check residual comparisons against the other facts, never against
        # their own asserted truth. This catches, e.g., a real square < 0.
        for p in residual:
            view = object.__new__(Assumptions)
            view.predicates = tuple(q for q in predicates if q != p)
            view.facts, view.residual, view.fingerprint = self.facts, (), ()
            if view.ask(p) is False:
                raise AssumptionError(f"inconsistent assumptions: {p}")

    def _native_core(self):
        """The C++ form of these facts (cpp/zerotest/facts.hpp, wave 10), built once; None when not representable."""
        try:
            return self._native
        except AttributeError:
            pass
        try:
            n = api._core.ZtFacts(list(self.predicates), list(self.residual),
                                  [(s, f.real, f.integer, f.lo, f.hi, f.lo_closed, f.hi_closed, list(f.excluded))
                                   for s, f in self.facts.items()])
        except Exception:  # noqa: BLE001  (another context, an unexpected number type: the Python reference)
            n = None
        object.__setattr__(self, "_native", n)
        return n

    def _native_call(self, method, e):
        """The C++ answer of ``method`` for ``e``, or _NO (switch off, not an expression, a case the port leaves to
        the Python reference)."""
        if not _NATIVE[0] or type(e) is not api.Expr:
            return _NO
        n = self._native_core()
        if n is None:
            return _NO
        try:
            return getattr(n, method)(e)
        except _Fallback:
            return _NO

    @staticmethod
    def _declared(s):
        bits = s.assumptions
        return _Fact(bool(bits & 1), bool(bits & 32), Fraction(0) if bits & (2 | 8) else -math.inf,
                     Fraction(0) if bits & 4 else math.inf, bool(bits & 8 and not bits & 2), False,
                     frozenset({Fraction(0)}) if bits & 16 else frozenset())

    def real(self, e):
        if (got := self._native_call("real", e)) is not _NO:
            return got
        e = api._as_expr(e)
        if _rational(e) is not None:
            return True
        if e.kind == "symbol":
            return self.facts.get(e, self._declared(e)).real
        if e.kind == "constant":
            return e != api.I
        if e.kind in ("add", "mul"):
            return all(self.real(a) for a in e.args)
        if e.kind == "pow":
            b, n = e.args
            return self.real(b) and (_rational(n) is not None and _rational(n).denominator == 1 or self.ask(api.gt(b, 0)) is True)
        if e.kind == "call":
            if e.name in ("re", "im", "abs"):
                return True
            if e.name in ("exp", "sin", "cos", "sinh", "cosh", "conjugate"):
                return all(self.real(a) for a in e.args)
            if e.name == "log":
                return self.ask(api.gt(e.args[0], 0)) is True
        return False  # not proven real; does not assert nonreal

    def interval(self, e):
        """Conservative real enclosure (lo, hi, left_closed, right_closed)."""
        if (got := self._native_call("interval", e)) is not _NO:
            return got
        e = api._as_expr(e)
        q = _rational(e)
        if q is not None:
            return q, q, True, True
        if e.kind == "symbol":
            f = self.facts.get(e, self._declared(e))
            lo, hi = f.lo, f.hi
            lc, hc = f.lo_closed and lo not in f.excluded, f.hi_closed and hi not in f.excluded
            if f.integer:
                if math.isfinite(lo):
                    lo = math.ceil(lo) + (lo == math.ceil(lo) and not lc)
                    while lo in f.excluded:
                        lo += 1
                    lc = True
                if math.isfinite(hi):
                    hi = math.floor(hi) - (hi == math.floor(hi) and not hc)
                    while hi in f.excluded:
                        hi -= 1
                    hc = True
            return (lo, hi, lc, hc) if f.real else None
        if e.kind == "add":
            ranges = []
            for a in e.args:
                r = self.interval(a)
                if r is None:
                    return None
                ranges.append(r)
            return sum(r[0] for r in ranges), sum(r[1] for r in ranges), all(r[2] for r in ranges), all(r[3] for r in ranges)
        if e.kind == "mul":
            result = (Fraction(1), Fraction(1), True, True)
            for a in e.args:
                r = self.interval(a)
                if r is None:
                    return None
                vals = [x * y for x in result[:2] for y in r[:2]]
                closed = [cx and cy for cx in result[2:] for cy in r[2:]]
                if any(isinstance(v, float) and math.isnan(v) for v in vals):
                    # 0 times an infinite endpoint: over-enclose safely.
                    vals = [Fraction(0) if isinstance(v, float) and math.isnan(v) else v for v in vals]
                low, high = min(vals), max(vals)
                def has_zero(v):
                    return v[0] < 0 < v[1] or (v[0] == 0 and v[2]) or (v[1] == 0 and v[3])
                zero_closed = has_zero(result) or has_zero(r)
                lc = zero_closed if low == 0 else any(c for v, c in zip(vals, closed) if v == low)
                hc = zero_closed if high == 0 else any(c for v, c in zip(vals, closed) if v == high)
                result = low, high, lc and math.isfinite(low), hc and math.isfinite(high)
            return result
        if e.kind == "pow":
            base, exp = e.args
            q, r = _rational(exp), self.interval(base)
            if q is not None and q.denominator == 1 and -128 <= q < 0 and r:
                p = self.interval(base ** int(-q))
                if p and (p[0] > 0 or (p[0] == 0 and not p[2]) or p[1] < 0 or (p[1] == 0 and not p[3])):
                    lo = -math.inf if p[1] == 0 else Fraction(0) if not math.isfinite(p[1]) else Fraction(1) / p[1]
                    hi = math.inf if p[0] == 0 else Fraction(0) if not math.isfinite(p[0]) else Fraction(1) / p[0]
                    return lo, hi, p[3] and math.isfinite(p[1]), p[2] and math.isfinite(p[0])
            if q is not None and q.denominator == 1 and 0 < q <= 128 and r:
                lo, hi, lc, hc = r
                n = int(q)
                if n % 2:
                    return lo**n, hi**n, lc, hc
                if lo >= 0:
                    return lo**n, hi**n, lc, hc
                if hi <= 0:
                    return hi**n, lo**n, hc, lc
                return Fraction(0), max(lo**n, hi**n), True, lc or hc
        if e.kind == "call" and e.name == "abs":
            return Fraction(0), math.inf, True, False
        if e.kind == "call" and e.name == "exp" and self.real(e.args[0]):
            return Fraction(0), math.inf, False, False
        return None

    def ask(self, predicate):
        """Three-valued entailment in the supported algebraic/interval fragment."""
        if (got := self._native_call("ask", predicate)) is not _NO:
            return got
        ps = _conditions(predicate)
        if not ps:
            return True
        if len(ps) > 1:
            answers = [self.ask(p) for p in ps]
            return False if False in answers else True if all(a is True for a in answers) else None
        p = ps[0]
        if p == api.false:
            return False
        if p in self.predicates:
            return True
        if api.not_(p) in self.predicates:
            return False
        if p.kind != "call":
            return None
        h, a = p.name, p.args
        if h == "not":
            v = self.ask(a[0]); return None if v is None else not v
        if h == "or":
            vs = [self.ask(x) for x in a]
            return True if True in vs else False if all(x is False for x in vs) else None
        if h == "element":
            if a[1].name == "complexes":
                return True
            if a[1].name == "reals" and self.real(a[0]):
                return True
            if a[1].name in ("reals", "integers") and a[0].kind == "number" and _rational(a[0]) is None:
                return False
            if a[1].name == "integers":
                q = _rational(a[0])
                if q is not None:
                    return q.denominator == 1
                if a[0].kind == "symbol" and self.facts.get(a[0], self._declared(a[0])).integer:
                    return True
        if h not in ("lt", "le", "eq", "ne"):
            return None
        delta = api.expand(a[0] - a[1])
        for known in self.predicates:
            if known.kind != "call" or known.name not in ("lt", "le"):
                continue
            difference = api.expand(known.args[0] - known.args[1])
            same, opposite = delta == difference, delta == api.expand(-difference)
            if same and h == "le":
                return True
            if known.name == "lt":
                if same and h == "lt":
                    return True
                if opposite and h in ("lt", "le"):
                    return False
                if (same or opposite) and h in ("eq", "ne"):
                    return h == "ne"
        if h in ("eq", "ne"):
            for s, q in ((a[0], _rational(a[1])), (a[1], _rational(a[0]))):
                if s.kind == "symbol" and q is not None and q in self.facts.get(s, self._declared(s)).excluded:
                    return h == "ne"
        r = self.interval(a[0] - a[1])
        if delta.kind == "add" and (r is None or (h != "eq" and h != "ne" and r[0] < 0 < r[1])):
            # Interval arithmetic loses the correlation of the symbols (c^2 - v^2 under 0 < v < c): sign rules on
            # the factored difference, each factor decided against the facts and the known comparisons. Only for
            # sums (the other shapes stay with the interval rules, which the simplifier's rule set is tuned to).
            s = self._sign(delta, 0)
            if s is not None:
                r = {"pos": (Fraction(0), math.inf, False, False), "neg": (-math.inf, Fraction(0), False, False),
                     "nonneg": (Fraction(0), math.inf, True, False), "nonpos": (-math.inf, Fraction(0), False, True),
                     "zero": (Fraction(0), Fraction(0), True, True)}[s]
        if r is None:
            return None
        lo, hi, lc, hc = r
        if h == "lt":
            return True if hi < 0 or (hi == 0 and not hc) else False if lo >= 0 else None
        if h == "le":
            return True if hi <= 0 else False if lo > 0 or (lo == 0 and not lc) else None
        zero = True if lo == hi == 0 else False if lo > 0 or hi < 0 or (lo == 0 and not lc) or (hi == 0 and not hc) else None
        return zero if h == "eq" or zero is None else not zero

    _SIGN_MUL = {("pos", "pos"): "pos", ("pos", "neg"): "neg", ("neg", "neg"): "pos", ("pos", "nonneg"): "nonneg",
                 ("pos", "nonpos"): "nonpos", ("neg", "nonneg"): "nonpos", ("neg", "nonpos"): "nonneg",
                 ("nonneg", "nonneg"): "nonneg", ("nonneg", "nonpos"): "nonpos", ("nonpos", "nonpos"): "nonneg"}

    def _sign(self, e, depth):
        """'pos', 'neg', 'nonneg', 'nonpos', 'zero' or None for a real expression: the interval enclosure, a known
        comparison (v < c decides c - v), products and quotients factor by factor, integer powers, and sums whose
        terms share a sign. Sums of several real symbols are put over a common denominator and factored (at most three
        levels deep), so that c^2 - v^2 is decided as (c - v)(c + v)."""
        if _NATIVE[0] and type(e) is api.Expr and (n := self._native_core()) is not None:
            try:
                return n.sign(e, depth)
            except _Fallback:
                pass
        r = self.interval(e)
        if r is not None:
            lo, hi, lc, hc = r
            if lo == hi == 0:
                return "zero"
            if lo > 0 or (lo == 0 and not lc):
                return "pos"
            if hi < 0 or (hi == 0 and not hc):
                return "neg"
            if lo == 0:
                return "nonneg"
            if hi == 0:
                return "nonpos"
        for known in self.predicates:
            if known.kind != "call" or known.name not in ("lt", "le"):
                continue
            difference = api.expand(known.args[1] - known.args[0])      # known: 0 < difference (or <=)
            if e == difference:
                return "pos" if known.name == "lt" else "nonneg"
            if e == api.expand(-difference):
                return "neg" if known.name == "lt" else "nonpos"
        if depth > 3:
            return None
        if e.kind == "mul":
            out = "pos"
            for f in e.args:
                s = self._sign(f, depth + 1)
                if s is None:
                    return None
                if s == "zero":
                    return "zero"
                out = self._SIGN_MUL.get((out, s)) or self._SIGN_MUL.get((s, out))
            return out
        if e.kind == "pow":
            q = _rational(e.args[1])
            if q is not None and q.denominator == 1:
                s = self._sign(e.args[0], depth + 1)
                if s in ("pos", "zero") or s is None:
                    return s if q > 0 or s == "pos" else None
                if q % 2 == 0:
                    return "pos" if s == "neg" else "nonneg"
                if q < 0 and s in ("nonneg", "nonpos"):
                    return None
                return s
            return None
        if e.kind == "add":
            signs = [self._sign(t, depth + 1) for t in e.args]
            if all(s in ("pos", "nonneg", "zero") for s in signs):
                return "pos" if "pos" in signs else "nonneg"
            if all(s in ("neg", "nonpos", "zero") for s in signs):
                return "neg" if "neg" in signs else "nonpos"
            if depth <= 2 and len(api.free_symbols(e)) >= 2 and all(self.real(x) for x in api.free_symbols(e)):
                t = api.together(e)
                if t.kind == "mul" or (t.kind == "pow" and t != e):
                    return self._sign(t, depth + 1)
                f = api.factor(t)
                if f != t and f.kind in ("mul", "pow"):
                    return self._sign(f, depth + 1)
        return None

    def to_json(self):
        """Stable, JSON-compatible predicate/residual description (not executable state)."""
        return {"predicates": [str(p) for p in self.predicates], "residual": [str(p) for p in self.residual],
                "fingerprint": list(self.fingerprint)}


_EMPTY = Assumptions()


def current_assumptions():
    return _ACTIVE.get() or _EMPTY


def symbol_substitutions(expr, facts):
    """Encode only proved facts into native flags (and therefore native cache keys)."""
    substitutions = {}
    table = api._core.assumption_bits()
    originals = set(api.free_symbols(expr))
    used_names = {s.name for s in originals}
    for index, s in enumerate(sorted(originals, key=api.digest)):
        flags = {name: True for name, bit in table.items() if s.assumptions & bit}
        if facts.real(s):
            flags["real"] = True
        for name, pred in (("positive", api.gt(s, 0)), ("negative", api.lt(s, 0)),
                           ("nonnegative", api.ge(s, 0)), ("nonzero", api.ne(s, 0))):
            if facts.ask(pred) is True:
                flags[name] = True
        if facts.facts.get(s, facts._declared(s)).integer:
            flags["integer"] = True
        replacement = api.symbol(s.name, s.context, **flags)
        if replacement != s:
            if replacement in originals or replacement in substitutions.values():
                name = f"assumedSymbol{index}"
                while name in used_names:
                    name += "X"
                used_names.add(name)
                replacement = api.symbol(name, s.context, **flags)
            substitutions[s] = replacement
    return substitutions


@contextmanager
def assuming(*conditions):
    """Temporarily add facts; nested scopes intersect, and reset even after errors."""
    facts = Assumptions(current_assumptions(), *conditions)
    token = _ACTIVE.set(facts)
    try:
        yield facts
    finally:
        _ACTIVE.reset(token)


def _refine(e, facts):
    if not isinstance(e, api.Expr):
        return e
    if e.args:
        e = api.rebuild(e, [_refine(a, facts) for a in e.args])
    if e.kind == "pow":
        b, p = e.args
        if p == api.rational(1, 2) and b.kind == "pow" and b.args[1] == 2 and facts.real(b.args[0]):
            return _refine(api.modulus(b.args[0]), facts)
    if e.kind == "call" and e.args:
        x = e.args[0]
        if e.name == "abs":
            if facts.ask(api.ge(x, 0)) is True:
                return x
            if facts.ask(api.le(x, 0)) is True:
                return -x
        if e.name in ("conjugate", "re", "im") and facts.real(x):
            return api.number(0, e.context) if e.name == "im" else x
        if e.name in ("conjugate", "re", "im"):
            forward = symbol_substitutions(x, facts)
            if forward:
                value = getattr(api, e.name)(api.expand(api.substitute(x, forward)))
                value = api.substitute(value, {v: k for k, v in forward.items()})
                if value != e:
                    return _refine(value, facts)
        if e.name == "log" and x.kind == "call" and x.name == "exp" and facts.real(x.args[0]):
            return x.args[0]
        if e.name == "log" and x.kind == "mul" and all(facts.ask(api.gt(a, 0)) is True for a in x.args):
            return api.add(*[api.log(a) for a in x.args])
        if e.name == "log" and x.kind == "pow" and facts.ask(api.gt(x.args[0], 0)) is True and facts.real(x.args[1]):
            return x.args[1] * api.log(x.args[0])
        if e.name in ("lt", "le", "eq", "ne", "and", "or", "not", "element"):
            value = facts.ask(e)
            if value is not None:
                return api.true if value else api.false
    return e


def _report(value, original, facts, operation, **extra):
    from .domain import domain_info
    domain = domain_info(original)
    required = domain.conditions() + list(_SOURCE_DOMAIN.get())
    return {"value": value, "operation": operation, "assumptions": list(facts.predicates),
            "residual_assumptions": list(facts.residual),
            "required_conditions": [p for p in required if facts.ask(p) is not True],
            "domain": domain.to_json(), **extra}


def script_domain(it, args, env, attrs):
    """Retain source exclusions before evaluating the operand; preserve them for solve."""
    from .errors import UnsupportedDomainError
    predicates = [condition_from_tree(t, lambda n: it.value_of(n, env)) for t in args[0]["args"]]
    facts = current_assumptions()
    if any(facts.ask(p) is False for p in predicates):
        raise UnsupportedDomainError("source expression is undefined on the assumed domain",
                                     data={"conditions": [str(p) for p in predicates]})
    if hasattr(it, "compatibility_domains"):
        it.compatibility_domains.extend({"condition": str(p), "discharged": facts.ask(p) is True,
                                         "provenance": "source"} for p in predicates)
    remaining = [str(p) for p in predicates if facts.ask(p) is not True]
    if remaining:
        it.warn("source-domain conditions retained: " + " && ".join(remaining), "W_REGION")
    token = _SOURCE_DOMAIN.set(_SOURCE_DOMAIN.get() + tuple(predicates))
    try:
        return it.eval(args[1], env)
    finally:
        _SOURCE_DOMAIN.reset(token)


def filter_solutions(rows, facts, conditions=()):
    """Filter proved-false branches and retain undecided conditions per candidate."""
    kept, residuals = [], []
    predicates = tuple(facts.predicates) + tuple(conditions) + _SOURCE_DOMAIN.get()
    for row in rows:
        remaining, valid = [], True
        for p in predicates:
            try:
                q = api.substitute(p, row)
                # Do not assume the candidate satisfies the very predicate being checked.
                answer = _EMPTY.ask(q)
            except (TypeError, ValueError):
                q, answer = p, None  # algebraic-number objects need later spectral support
            if answer is False:
                valid = False
                break
            if answer is None:
                remaining.append(q)
        if valid:
            kept.append(row)
            residuals.append(tuple(dict.fromkeys(remaining)))
    return kept, residuals


def refine(expr, assumptions=None, *, report=False):
    """Principal-branch refinement under scoped facts; unknown rules stay unchanged.

    report=True retains assumptions, residual assumptions and retained input-domain
    restrictions. Already-cancelled restrictions require source metadata.
    """
    e = api._as_expr(expr)
    facts = Assumptions(current_assumptions(), assumptions)
    value = _refine(e, facts)
    return _report(value, e, facts, "refine") if report else value


def refine_value(value):
    """Refine interpreter containers without changing their value types."""
    from .script import Rule
    from .calculus import Equation
    if isinstance(value, api.Expr):
        return refine(value)
    if isinstance(value, Rule):
        return Rule((value[0], refine_value(value[1])))
    if isinstance(value, Equation):
        return Equation(refine_value(value.lhs), refine_value(value.rhs))
    if isinstance(value, list):
        return [refine_value(v) for v in value]
    return value


def script_refine(it, args, env, attrs):
    from .script import _sp_assuming
    if len(args) == 2:
        return _sp_assuming(it, [args[1], {"head": "refine", "args": [args[0]]}], env, attrs)
    if len(args) != 1:
        raise AssumptionError("refine requires an expression and optional conditions")
    return refine_value(it.eval(args[0], env))


def script_complex_expand(it, args, env, attrs):
    from .script import _deep
    if len(args) not in (1, 2):
        raise AssumptionError("complexExpand requires an expression and optional complex-variable list")
    variables = it.eval(args[1], env) if len(args) == 2 else []
    if not isinstance(variables, list):
        raise AssumptionError("complexExpand complex variables must be a list")
    def complex_tree(t):
        if "head" not in t:
            return t
        return {**t, "head": {"re": "mmaRe", "im": "mmaIm", "conjugate": "mmaConjugate"}.get(t["head"], t["head"]),
                "args": [complex_tree(a) for a in t["args"]]}
    return _deep(lambda e: complex_expand(e, variables), it.eval(complex_tree(args[0]), env))


def full_simplify(expr, assumptions=None, *, report=False, budget=None):
    """Refine then search up to 400 states/96 candidates with patience 100.

    Conditional refinement is applied even when it increases expression size.
    The deterministic search is heuristic; it does not promise a global minimum.
    """
    with assuming(assumptions):
        r = api.simplify(expr, max_states=400, max_candidates=96, patience=100, budget=budget, report=True)
    r["profile"] = "full:400/96/100"
    return r if report else r["value"]


def complex_expand(expr, complex_variables=(), *, report=False):
    """Expand using real defaults; explicit complex variables split into re/im.

    Symbol declarations are respected. Unsupported functions and branch-sensitive
    powers remain symbolic; logarithms are never split without sign evidence.
    """
    e = api._as_expr(expr)
    try:
        complex_variables = {api._as_expr(x) for x in complex_variables}
    except TypeError as ex:
        raise AssumptionError("complex_variables must contain symbols") from ex
    if any(x.kind != "symbol" for x in complex_variables):
        raise AssumptionError("complex_variables must be explicit symbols (patterns are unsupported)")
    substitutions, back, predicates = {}, {}, []
    used_names = {s.name for s in api.free_symbols(e)}
    def fresh(prefix, index, flags):
        name = f"{prefix}{index}"
        while name in used_names:
            name += "X"
        used_names.add(name)
        return api.symbol(name, e.context, **flags)
    for index, s in enumerate(sorted(api.free_symbols(e), key=lambda x: (api.digest(x), str(x)))):
        if s in complex_variables and not s.assumptions & 1:
            # Temporary real components are checked against all input symbols.
            u = fresh("complexExpandReal", index, {"real": True})
            v = fresh("complexExpandImag", index, {"real": True})
            substitutions[s] = u + api.I * v
            back[u], back[v] = api.re(s), api.im(s)
        else:
            flags = {k: True for k, bit in api._core.assumption_bits().items() if s.assumptions & bit}
            r = fresh("complexExpandReal", index, {**flags, "real": True})
            substitutions[s], back[r] = r, s
            predicates.append(api.function("element", 2)(s, api.symbol("reals")))
    facts = Assumptions(current_assumptions(), predicates)
    def expand_deep(x):
        x = api.rebuild(x, [expand_deep(a) for a in x.args]) if x.args else x
        if x.kind == "call" and x.name == "exp" and not facts.real(x.args[0]):
            u, v = api.re(x.args[0]), api.im(x.args[0])
            return api.exp(u) * (api.cos(v) + api.I * api.sin(v))
        return api.expand(x) if x.kind in ("add", "mul", "pow") else x
    value = api.substitute(e, substitutions)
    value = _refine(expand_deep(value), facts)
    # Re/Im of an expanded polynomial can now be distributed by the native kernel.
    value = _refine(api.substitute(value, back), facts)
    return _report(value, e, facts, "complex_expand") if report else value
