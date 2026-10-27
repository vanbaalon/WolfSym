"""Rule-based simplification: ``simprules_data.RULES`` applied through the C9 rewriting engine.

Every rule carries a side condition; ``holds`` decides it from the active ``Assumptions`` (three-valued ``ask``,
``real`` and ``interval``, plus bounds that involve ``pi`` and ``im(x)``). A rule fires only when its condition is
*proved*; an undecided condition means no rewrite. A rule never increases the leaf count (``cost`` in the data
allows a bounded growth) and the rule order is the data order, so the result is deterministic.

    from wolfsymb.simprules import apply_rules
    apply_rules(asin(sin(x)), assumptions="-1 < x < 1")     # x
"""

from __future__ import annotations

import math
from fractions import Fraction

from . import api
from .rewrite import Rule, blank, call, rewrite_fixpoint, when
from .simprules_data import EXPANDING, RULES

__all__ = ["apply_rules", "rule_simplify", "holds", "rule_names", "rules_for"]

_PI_LO, _PI_HI = Fraction(314159265358979, 10**14), Fraction(314159265358980, 10**14)
_MAX_STEPS = 64
_MINUS_ONE = api.number(-1)
_SHIFTED = ("sin", "cos", "tan", "cot", "sec", "csc")


# ------------------------------------------------------------------------------------------ deciding conditions

def _rat(e):
    if e.kind != "number":
        return None
    try:
        return Fraction(e.to_python())
    except (TypeError, ValueError):
        return None


def _is_pi(e):
    return e.kind == "constant" and e == api.pi


def _has(e, test):
    stack = [e]
    while stack:
        x = stack.pop()
        if test(x):
            return True
        if x.args:
            stack.extend(x.args)
    return False


def _imag_part(facts, e):
    """A real expression equal to im(e) when e is a sum of real terms and I times real terms; else None."""
    e = api.expand(e)
    total = []
    for t in (e.args if e.kind == "add" else (e,)):
        if facts.real(t):
            continue
        if t.kind == "mul" and api.I in t.args:
            rest = [a for a in t.args if a != api.I]
            r = api.mul(*rest) if rest else api.number(1, e.context)
            if facts.real(r):
                total.append(r)
                continue
        return None
    return api.add(*total) if total else api.number(0, e.context)


def _eliminate_im(facts, e):
    """Replace im(u) by its real expression where u is decomposable; None if some im(u) is not."""
    if e.kind == "call" and e.name == "im":
        return _imag_part(facts, e.args[0])
    if not e.args or not _has(e, lambda x: x.kind == "call" and x.name == "im"):
        return e
    new = [_eliminate_im(facts, a) for a in e.args]
    return None if any(a is None for a in new) else api.rebuild(e, new)


def _split_pi(d):
    """(c0, c1) with d = c0 + c1*pi, c1 rational and c0 free of pi; None if pi occurs otherwise."""
    d = api.expand(d)
    c1, rest = Fraction(0), []
    for t in (d.args if d.kind == "add" else (d,)):
        if _is_pi(t):
            c1 += 1
        elif t.kind == "mul" and any(_is_pi(a) for a in t.args):
            others = [a for a in t.args if not _is_pi(a)]
            if len(t.args) - len(others) != 1 or len(others) != 1 or _rat(others[0]) is None:
                return None
            c1 += _rat(others[0])
        elif _has(t, _is_pi):
            return None
        else:
            rest.append(t)
    return (api.add(*rest) if rest else api.number(0, d.context)), c1


def _difference_interval(facts, d):
    """Enclosure (lo, hi, lo_closed, hi_closed) of d, or None."""
    split = _split_pi(d) if _has(d, _is_pi) else (d, Fraction(0))
    if split is None:
        return None
    c0, c1 = split
    r = facts.interval(c0)
    if r is None:
        return None
    if c1 == 0:
        return r
    a, b = sorted((c1 * _PI_LO, c1 * _PI_HI))
    return r[0] + a, r[1] + b, False, False


def _compare(facts, op, a, b):
    """True if a op b is proved (op in lt, le), else False (not proved)."""
    if facts.ask(getattr(api, op)(a, b)) is True:
        return True
    d = a - b
    if _has(d, lambda x: x.kind == "call" and x.name == "im"):
        d = _eliminate_im(facts, d)
        if d is None:
            return False
        if facts.ask(getattr(api, op)(d, 0)) is True:
            return True
    r = _difference_interval(facts, d)
    if r is None:
        return False
    lo, hi, lc, hc = r
    if op == "lt":
        return bool(hi < 0 or (hi == 0 and not hc))
    return bool(hi <= 0)


def holds(facts, pred) -> bool:
    """True when the predicate expression is proved under ``facts``; never guesses."""
    pred = api._as_expr(pred)
    if pred == api.true:
        return True
    if pred.kind != "call":
        return False
    h, a = pred.name, pred.args
    if h == "and":
        return all(holds(facts, p) for p in a)
    if h == "or":
        return any(holds(facts, p) for p in a)
    if h in ("lt", "le") and len(a) == 2:
        return _compare(facts, h, a[0], a[1])
    if h == "element":
        return facts.ask(pred) is True
    if h in ("eq", "ne"):
        if facts.ask(pred) is True:
            return True
        if h == "ne":
            return _compare(facts, "lt", a[0], a[1]) or _compare(facts, "lt", a[1], a[0])
        return False
    return facts.ask(pred) is True


_TYPES = {
    "real": lambda f, e: holds(f, api.function("element", 2)(e, api.symbol("reals"))),
    "integer": lambda f, e: holds(f, api.function("element", 2)(e, api.symbol("integers"))),
    "positive": lambda f, e: holds(f, api.lt(0, e)),
    "negative": lambda f, e: holds(f, api.lt(e, 0)),
    "nonnegative": lambda f, e: holds(f, api.le(0, e)),
    "nonpositive": lambda f, e: holds(f, api.le(e, 0)),
    "nonzero": lambda f, e: holds(f, api.ne(e, 0)),
}


def _even_literal(f, e):
    q = _rat(e)
    return q is not None and q.denominator == 1 and q != 0 and q % 2 == 0


_TYPES["even"] = _even_literal
_TYPES["literalinteger"] = lambda f, e: _rat(e) is not None and _rat(e).denominator == 1


# ------------------------------------------------------------------------------------------ building the rules

def _minus_one_shift(b):
    """(-1)^(n + k) for an integer k: +-(-1)^n (the kernel would merge the powers again if written symbolically)."""
    k = int(_rat(b["k"]))
    return api.number(1 if k % 2 == 0 else -1, b["n"].context) * (api.number(-1, b["n"].context) ** b["n"])


_FUNCTIONS = {"minusOneShift": _minus_one_shift}


_PARSED: dict = {}


def _parse_rule(spec):
    got = _PARSED.get(spec["name"])
    if got is None:
        syms = {n: api.symbol(n) for n in spec["vars"]}
        lhs = api.parse(spec["lhs"])
        rhs = spec["rhs"] if spec["rhs"].startswith("fn:") else api.parse(spec["rhs"])
        if lhs.kind == "symbol" or (lhs == rhs and not spec.get("nocheck")):  # the parser already evaluated the left side away
            raise ValueError(f"rule {spec['name']}: the left side evaluates to {lhs}")
        got = (lhs, rhs,
               [[api.parse(p) for p in alt] for alt in spec["when"]], syms)
        _PARSED[spec["name"]] = got
    return got


def _build(spec, facts, expanding=False):
    lhs, rhs, alternatives, syms = _parse_rule(spec)
    types = spec.get("types", {})
    tests = {n: (lambda e, _f=_TYPES[t]: _f(facts, e)) for n, t in types.items()}
    blanks = {n: blank(n, test=tests.get(n)) for n in syms}
    budget = spec.get("cost", 0)

    fn = _FUNCTIONS[rhs[3:]] if isinstance(rhs, str) else None

    def make(b):
        return fn(b) if fn else api.substitute(rhs, {syms[n]: b[n] for n in syms})

    def cond(b):
        sub = {syms[n]: b[n] for n in syms}
        if alternatives and not any(all(holds(facts, api.substitute(p, sub)) for p in alt) for alt in alternatives):
            return False
        return expanding or api.leaf_count(make(b)) <= api.leaf_count(api.substitute(lhs, sub)) + budget

    if lhs.kind in ("add", "mul"):
        # a sum or product pattern must also match inside a larger one: the other terms are a sequence
        from .rewrite import Pat, _compile_tree, seq0
        tree = _compile_tree(lhs, blanks)
        pat = Pat((tree[0], list(tree[1]) + [seq0("restOfTerms").tree]))
        op = api.add if lhs.kind == "add" else api.mul

        def combined(b, _make=make):
            rest = list(b["restOfTerms"])
            return op(_make(b), *rest) if rest else _make(b)

        def cond2(b, _cond=cond):
            return _cond(b)
        return Rule(pat, combined, cond2, name=spec["name"], context=lhs.context)
    return Rule(lhs, make, cond, variables=blanks, name=spec["name"], context=lhs.context)


_CACHE: dict = {}


def _rule_sets(facts):
    key = facts.fingerprint
    got = _CACHE.get(key)
    if got is None:
        if len(_CACHE) > 64:
            _CACHE.clear()
        got = _CACHE[key] = ([_build(spec, facts) for spec in RULES],
                             [_build(spec, facts, expanding=True) for spec in EXPANDING])
    return got


def rules_for(facts):
    """The rule list bound to ``facts`` (cached per assumption set)."""
    return _rule_sets(facts)[0]


def rule_names():
    return [spec["name"] for spec in RULES + EXPANDING]


_TRIGGERS = None


def _triggers():
    global _TRIGGERS
    if _TRIGGERS is None:
        heads = set()
        for spec in RULES + EXPANDING:
            e = api.parse(spec["lhs"])
            stack = [e]
            while stack:
                x = stack.pop()
                if x.kind == "call":
                    heads.add(x.name)
                stack.extend(x.args)
        heads.add("atan")
        _TRIGGERS = frozenset(heads)
    return _TRIGGERS


def _relevant(e):
    heads = _triggers()
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call" and x.name in heads:
            return True
        if x.kind == "pow" and (x.args[0].kind == "pow" or x.args[0] == _MINUS_ONE):
            return True
        if x.args:
            stack.extend(x.args)
    return False


def _run(e, rules):
    try:
        return rewrite_fixpoint(e, rules, _MAX_STEPS)
    except Exception as exc:  # a cycle or budget overrun: leave the expression alone
        if "REPLACE_LIMIT" in str(exc) or type(exc).__name__ == "ReplacementLimitError":
            return e
        raise


def apply_rules(expr, facts=None, assumptions=None):
    """``expr`` rewritten by the rule database under the assumptions (an ``Assumptions``, or anything it accepts).

    The ordinary rules never enlarge a match. The expanding rules (``EXPANDING``) are then tried on the whole
    expression and kept only when it ends up smaller. Sums of rational multiples of arctangents of rationals that
    add up to a multiple of pi/4 are folded (Machin's formula)."""
    from .assumptions import Assumptions, current_assumptions
    e = api._as_expr(expr)
    if facts is None or assumptions is not None:
        facts = Assumptions(facts if facts is not None else current_assumptions(), assumptions)
    if not _relevant(e):
        return e
    normal, expanding = _rule_sets(facts)
    if _has(e, _is_pi) and api._has_heads(e, _SHIFTED):
        from .trig import shift_reduce  # multiples of pi/2 in the arguments of sin, cos, tan, ...
        e = shift_reduce(e, facts)
    e = _run(e, normal)
    if "atan" in _heads_of(e):
        e = _atan_linear(e)
    cand = _run(e, expanding)
    if cand != e:
        cand = _run(cand, normal)
        if api.leaf_count(cand) < api.leaf_count(e):
            e = cand
    return e


def _heads_of(e):
    out, stack, seen = set(), [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call":
            out.add(x.name)
        stack.extend(x.args)
    return out


# ------------------------------------------------------------------------------------------ arctangent sums

def _atan_term(t):
    """(c, q) when the term is c*atan(q) with c an integer and q a rational (atan of a negative q is -atan)."""
    c = Fraction(1)
    if t.kind == "mul":
        rest = [a for a in t.args if not (a.kind == "call" and a.name == "atan")]
        atans = [a for a in t.args if a.kind == "call" and a.name == "atan"]
        if len(atans) != 1 or len(rest) != 1 or _rat(rest[0]) is None:
            return None
        c, t = _rat(rest[0]), atans[0]
    if t.kind != "call" or t.name != "atan" or c.denominator != 1:
        return None
    q = _rat(t.args[0])
    return None if q is None else (int(c), q)


def _axis_multiple(terms):
    """k with sum c*atan(q) = k*pi/4, or None. Exact through the Gaussian rational prod (1 + i q)^c."""
    a, b = Fraction(1), Fraction(0)
    val = 0.0
    for c, q in terms:
        for _ in range(abs(c)):
            u, v = (Fraction(1), q) if c > 0 else (Fraction(1), -q)
            a, b = a * u - b * v, a * v + b * u
        val += c * math.atan(float(q))
    k = round(val / (math.pi / 4))
    if abs(val - k * math.pi / 4) > 1e-9:
        return None
    # direction of (a, b) must be that of (1 + i)^k
    ca, cb = Fraction(1), Fraction(0)
    for _ in range(k % 8):
        ca, cb = ca - cb, ca + cb
    # (a + bi) * conj(ca + cb i) must be real and positive
    re, im = a * ca + b * cb, b * ca - a * cb
    return k if im == 0 and re > 0 else None


def _fold_atans(args):
    idx = [(i, _atan_term(t)) for i, t in enumerate(args)]
    idx = [(i, t) for i, t in idx if t is not None]
    if len(idx) < 2:
        return None
    from itertools import combinations
    for size in range(len(idx), 1, -1):
        if size > 5:
            continue
        for sub in combinations(idx, size):
            if sum(abs(t[0]) for _, t in sub) > 12:
                continue
            k = _axis_multiple([t for _, t in sub])
            if k is not None:
                drop = {i for i, _ in sub}
                rest = [t for i, t in enumerate(args) if i not in drop]
                return api.add(*rest, api.number(k, args[0].context) * api.pi / 4)
    return None


def _atan_linear(e):
    if e.kind in ("add", "mul", "pow", "call") and e.args:
        new = [_atan_linear(a) for a in e.args]
        if any(a is not b for a, b in zip(new, e.args)):
            e = api.rebuild(e, new)
    if e.kind == "add":
        got = _fold_atans(list(e.args))
        if got is not None:
            return got
    return e


def rule_simplify(expr, assumptions=None):
    """Apply the rule database to ``expr`` under ``assumptions``; the same pass runs inside ``simplify``."""
    return apply_rules(expr, assumptions=assumptions)
