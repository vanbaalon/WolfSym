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
import threading
from fractions import Fraction

from . import api
from . import simppipe as _pipe
from .rewrite import Rule, blank, call, rewrite_fixpoint, when
from .simprules_data import EXPANDING as _EXPANDING, EXPANDING_W6, RULES as _RULES, RULES_W6

RULES = _RULES + RULES_W6                  # the base database and the wave-6 rules (tested in test_simplify_w6.py)
EXPANDING = _EXPANDING + EXPANDING_W6

__all__ = ["apply_rules", "rule_simplify", "holds", "rule_names", "rules_for"]

_PI_LO, _PI_HI = Fraction(314159265358979, 10**14), Fraction(314159265358980, 10**14)
_MAX_STEPS = 64
_MINUS_ONE = api.number(-1)
_HALF = Fraction(1, 2)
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


_HOLDS: dict = {}      # (facts object, predicate) -> holds; emptied per top-level simplify call (simplifyext.top_call)
_ASKS: dict = {}       # (facts object, predicate) -> facts.ask(predicate); the same lifetime


def ask(facts, pred):
    """``facts.ask(pred)`` memoised for the current top-level simplify call (Assumptions objects are immutable, so the
    answer is a function of the object and the predicate). Exceptions are not stored."""
    key = (facts, pred)
    try:
        return _ASKS[key]
    except KeyError:
        pass
    got = facts.ask(pred)
    if len(_ASKS) > 4096:
        _ASKS.clear()
    _ASKS[key] = got
    return got


def holds(facts, pred) -> bool:
    """True when the predicate expression is proved under ``facts``; never guesses."""
    pred = api._as_expr(pred)
    f = _ACTIVE.stack[-1] if isinstance(facts, _ActiveFacts) else facts
    key = (f, pred)
    got = _HOLDS.get(key)
    if got is None:
        got = _holds(f, pred)
        if len(_HOLDS) > 4096:
            _HOLDS.clear()
        _HOLDS[key] = got
    return got


def _holds(facts, pred) -> bool:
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


def _sqrt_quotient(b):
    """sqrt(p/q) = p/sqrt(p q) for p, q > 0, with the product multiplied out inside the root."""
    return b["p"] / api.sqrt(api.expand(b["p"] * b["q"]))


def _sqrt_sum_squared(b):
    """(sqrt(p) + sqrt(q))^2 = p + q + 2 sqrt(p q) for p, q >= 0."""
    return b["p"] + b["q"] + 2 * api.sqrt(api.expand(b["p"] * b["q"]))


_FUNCTIONS = {"minusOneShift": _minus_one_shift, "sqrtQuotient": _sqrt_quotient, "sqrtSumSquared": _sqrt_sum_squared}


_PARSED: dict = {}


class _Parsed:
    """A rule's parsed text. The left side is parsed on first use (it is what the pattern compiler needs); the right
    side and the side conditions are parsed when a match first needs them: a cold call compiles the rules its head
    index selects (about 70 for sin/cos) and few of them ever match."""
    __slots__ = ("spec", "_syms", "lhs", "_rhs", "_when")

    def __init__(self, spec):
        self.spec = spec
        self._syms = None
        blob = _stored_lhs(spec["lhs"])
        self.lhs = api._core.deserialize(blob, None, 1 << 20) if blob is not None else api.parse(spec["lhs"])
        self._rhs = self._when = None
        if self.lhs.kind == "symbol":   # the parser already evaluated the left side away
            raise ValueError(f"rule {spec['name']}: the left side evaluates to {self.lhs}")

    @property
    def syms(self):
        """The variables as symbols (for substituting bindings), made when a match first needs them."""
        if self._syms is None:
            self._syms = {n: api.symbol(n) for n in self.spec["vars"]}
        return self._syms

    @property
    def rhs(self):
        if self._rhs is None:
            r = self.spec["rhs"]
            self._rhs = r if r.startswith("fn:") else api.parse(r)
            if self.lhs == self._rhs and not self.spec.get("nocheck"):
                raise ValueError(f"rule {self.spec['name']}: the left side evaluates to {self.lhs}")
        return self._rhs

    @property
    def when(self):
        if self._when is None:
            self._when = [[api.parse(p) for p in alt] for alt in self.spec["when"]]
        return self._when

    def __iter__(self):
        return iter((self.lhs, self.rhs, self.when, self.syms))


def _parse_rule(spec):
    got = _PARSED.get(spec["name"])
    if got is None:
        got = _PARSED[spec["name"]] = _Parsed(spec)
    return got


def _build(spec, facts, expanding=False):
    """The engine rule of a database entry. The left side is compiled in one kernel call (RwRule.from_expr: the
    pattern Rule(lhs, variables=blanks) builds, without the Python pattern tree); the variables become symbols, and
    the right side and conditions are parsed, only when a match needs them."""
    parsed = _parse_rule(spec)
    lhs = parsed.lhs
    types = spec.get("types", {})
    tests = {n: (lambda e, _f=_TYPES[t]: _f(facts, e)) for n, t in types.items()}
    variables = [(n, tests.get(n)) for n in spec["vars"]]
    budget = spec.get("cost", 0)
    has_when = bool(spec["when"])
    rhs_text = spec["rhs"]
    fn = _FUNCTIONS[rhs_text[3:]] if rhs_text.startswith("fn:") else None

    def make(b):
        if fn:
            return fn(b)
        syms = parsed.syms
        return api.substitute(parsed.rhs, {syms[n]: b[n] for n in syms})

    def cond(b):
        syms = parsed.syms
        sub = {syms[n]: b[n] for n in syms}
        if has_when and not any(all(holds(facts, api.substitute(p, sub)) for p in alt) for alt in parsed.when):
            return False
        return expanding or api.leaf_count(make(b)) <= api.leaf_count(api.substitute(lhs, sub)) + budget

    if lhs.kind in ("add", "mul"):
        # a sum or product pattern must also match inside a larger one: the other terms are a sequence
        op = api.add if lhs.kind == "add" else api.mul

        def combined(b, _make=make):
            rest = list(b["restOfTerms"])
            return op(_make(b), *rest) if rest else _make(b)

        def cond2(b, _cond=cond):
            return _cond(b)
        return api._core.RwRule.from_expr(lhs, variables, "restOfTerms", combined, cond2, spec["name"])
    return api._core.RwRule.from_expr(lhs, variables, None, make, cond, spec["name"])


_CACHE: dict = {}


class _ActiveFacts:
    """Stands in for ``facts`` in the shared rule sets: attribute access goes to the innermost ``bound`` facts."""
    __slots__ = ()

    def __getattr__(self, name):
        return getattr(_ACTIVE.stack[-1], name)


class _Active(threading.local):
    def __init__(self):
        self.stack = []


_ACTIVE = _Active()
_PROXY = _ActiveFacts()
_SHARED: list = []


def shared_rule(which, i):
    """Rule ``i`` of ``RULES`` (which 0) or ``EXPANDING`` (which 1) built against the active-facts proxy, compiled on
    first use: a cold call compiles only the rules the head index selects (all of them took about 8 ms)."""
    lst = _LAZY[which]
    r = lst[i]
    if r is None:
        r = lst[i] = _build((RULES, EXPANDING)[which][i], _PROXY, expanding=which == 1)
    return r


_LAZY = ([None] * len(RULES), [None] * len(EXPANDING))


def shared_rule_sets():
    """The rule lists built once against the active-facts proxy (the build, not the matching, was the cost of a cold
    call: about 30 pattern compilations per assumption set). Valid only inside ``bound(facts)``."""
    if not _SHARED:
        _SHARED.append(([shared_rule(0, i) for i in range(len(RULES))],
                        [shared_rule(1, i) for i in range(len(EXPANDING))]))
    return _SHARED[0]


def bind(facts):
    """Make ``facts`` the assumptions of the shared rules; undo with ``unbind()`` (a stack: calls may nest)."""
    _ACTIVE.stack.append(facts)


def unbind():
    _ACTIVE.stack.pop()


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
        _TRIGGERS = frozenset(_index().TRIGGERS)
    return _TRIGGERS


def _relevant(e):
    heads = _triggers()
    prof = profile(e)
    if prof is not None:
        return not prof[0].isdisjoint(heads) or bool(prof[1] & (F_POW_BASE_POW | F_POW_BASE_NEG1 | F_HALF_OF_SUM))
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
        if x.kind == "pow" and x.args[0].kind in ("mul", "add") and _rat(x.args[1]) == _HALF:
            return True                 # a square root of a product, quotient or sum (nested-radical rules)
        if x.args:
            stack.extend(x.args)
    return False


# Head index: the rewrite engine tries every rule at every node (about 70 us for the 212 ordinary rules), so a call runs
# only the rules whose left-side function heads can occur in the expression.  A rule is kept when all heads of its left
# side are among the expression's heads plus the heads the kept rules can produce (closed iteratively); the kept rules
# stay in database order, so the first matching rule at a node is the same as in the full list and the result is
# identical.  INDEXED=False runs the full lists (A/B tests in tests/test_simprules.py).
INDEXED = True
_HEADS: dict = {}
_SUBSETS: dict = {}


def _calls_of(e):
    out, stack, seen = set(), [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        if x.kind == "call":
            out.add(x.name)
        stack.extend(x.args)
    return frozenset(out)


def _spec_heads(which):
    got = _HEADS.get(which)
    if got is None:
        ix = _index()
        got = _HEADS[which] = [(frozenset(lh), frozenset(rh)) for lh, rh, _k in (ix.RULES, ix.EXPANDING)[which]]
    return got


def compute_index():
    """The head index of the rule tables computed from the rule text (what ``simprules_index.py`` stores; regenerate
    with ``tools/gen_simprules_index.py``, ``tests/test_simprules_index.py`` checks that it is fresh)."""
    from .simprules_data import MOVES

    def spec_info(spec):
        lhs, rhs, _alts, _syms = _parse_rule(spec)
        return (tuple(sorted(_calls_of(lhs))), () if isinstance(rhs, str) else tuple(sorted(_calls_of(rhs))), lhs.kind)

    trig = set()
    for spec in RULES + EXPANDING:
        e = api.parse(spec["lhs"])
        stack = [e]
        while stack:
            x = stack.pop()
            if x.kind == "call":
                trig.add(x.name)
            stack.extend(x.args)
    trig.add("atan")
    names = {}
    for spec in MOVES + EXPANDING + RULES:      # first occurrence wins
        if spec["name"] not in names:
            names[spec["name"]] = spec_info(spec)[::2] + (spec in EXPANDING,)
    d = {"TRIGGERS": tuple(sorted(trig)),
         "RULES": [spec_info(s) for s in RULES], "EXPANDING": [spec_info(s) for s in EXPANDING],
         "MOVES": [spec_info(s) for s in MOVES], "NAMES": names}
    d["TABLE"] = rule_table_data(d)
    # The left sides, parsed (api.parse) and serialized: a cold process deserializes the few it compiles instead of
    # parsing their text (_Parsed); the freshness test re-parses every one.
    d["LHS"] = {spec["lhs"]: api._core.serialize(api.parse(spec["lhs"])) for spec in RULES + EXPANDING + MOVES}
    return d


def rule_table_data(ix):
    """The static part of simpsearch's rule table over RULES, EXPANDING and MOVES (in that order, index k): which rules
    a node can match by a function head of their left side (``by_head``) or, for left sides without heads, by its kind
    (``by_kind``), and the saturation rules ``sat`` (k, left heads, right heads): the expanding rules and the moves not
    marked single. ``ix`` is the index (a mapping or the stored module)."""
    from .simprules_data import MOVES
    get = ix.get if isinstance(ix, dict) else lambda k: getattr(ix, k)
    names = get("NAMES")
    specs = [(0, i, sp) for i, sp in enumerate(RULES)] + [(1, i, sp) for i, sp in enumerate(EXPANDING)] \
        + [(2, i, sp) for i, sp in enumerate(MOVES)]
    by_head, by_kind, sat = {}, {}, []
    for k, (w, i, sp) in enumerate(specs):
        lh, kind, _exp = names[sp["name"]]
        if lh:
            for h in lh:
                by_head.setdefault(h, []).append(k)
        else:
            by_kind.setdefault(kind, []).append(k)
        if w == 1 or (w == 2 and not sp.get("single")):
            slh, srh, _kind = get(("RULES", "EXPANDING", "MOVES")[w])[i]
            sat.append((k, tuple(slh), tuple(srh)))
    return {"by_head": {h: tuple(v) for h, v in sorted(by_head.items())},
            "by_kind": {h: tuple(v) for h, v in sorted(by_kind.items())}, "sat": sat}


def _stored_lhs(text):
    """The stored serialized left side for this rule text (None when the stored index is missing or stale)."""
    m = _IDX
    if m is None:
        try:
            from . import simprules_index as m
        except ImportError:
            return None
    lhs = getattr(m, "LHS", None)
    return lhs.get(text) if lhs is not None and len(m.RULES) == len(RULES) else None


_IDX = None


def _index():
    """The stored head index (``simprules_index``), or the computed one when the module is missing or stale in size."""
    global _IDX
    if _IDX is None:
        try:
            from . import simprules_index as m
            if not (len(m.RULES) == len(RULES) and len(m.EXPANDING) == len(EXPANDING)):
                raise ImportError("stale")
        except ImportError:
            import types
            m = types.SimpleNamespace(**compute_index())
        _IDX = m
    return _IDX


def _indexed(e, which, rules=None, heads=None):
    """The rules of ``which`` that can apply to ``e`` (all of ``rules`` when not indexed); ``rules=None`` takes the
    shared lazily compiled rules."""
    if not INDEXED:
        return rules if rules is not None else [shared_rule(which, i) for i in range(len(_LAZY[which]))]
    heads = _heads_of(e) if heads is None else heads
    key = (which, heads)
    got = _SUBSETS.get(key)
    if got is None:
        info = _spec_heads(which)
        avail, chosen, changed = set(heads), [False] * len(info), True
        while changed:
            changed = False
            for i, (lh, rh) in enumerate(info):
                if not chosen[i] and lh <= avail:
                    chosen[i], changed = True, True
                    avail |= rh
        if len(_SUBSETS) > 512:
            _SUBSETS.clear()
        got = _SUBSETS[key] = [i for i, c in enumerate(chosen) if c]
    return [rules[i] for i in got] if rules is not None else [shared_rule(which, i) for i in got]


_RAW: dict = {}


class _RawList(list):
    """A list of engine rules (``rewrite._rules`` output), passed to the engine as is."""


def _indexed_raw(e, which, heads=None):
    """``_indexed(e, which)`` as the engine's rule objects, the list kept per (which, heads) (the same rules in the same
    order; ``rewrite._rules`` would rebuild it on every call)."""
    heads = _heads_of(e) if heads is None else heads
    key = (which, heads)
    got = _RAW.get(key)
    if got is None:
        from .rewrite import _rules
        got = _RawList(_rules(_indexed(e, which, heads=heads)))
        if len(_RAW) > 512:
            _RAW.clear()
        _RAW[key] = got
    return got


def _run(e, rules):
    try:
        if type(rules) is _RawList:     # the engine's rule objects already (rewrite_fixpoint without the list rebuild)
            return api._core.rw_rewrite(e, rules, True, _MAX_STEPS)[0]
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
    if _pipe.active():          # the same driver in C++ (cpp/simplify/rules_db.cpp, wave 10)
        return _pipe.apply_rules(e, facts)
    if not _relevant(e):
        return _contiguous(e)
    bind(facts)
    try:
        prof = profile(e)
        if (_has(e, _is_pi) if prof is None else prof[1] & F_PI) and has_heads(e, _SHIFTED):
            from .trig import shift_reduce  # multiples of pi/2 in the arguments of sin, cos, tan, ...
            e = shift_reduce(e, facts)
        e = _run(e, _indexed_raw(e, 0) if INDEXED else _indexed(e, 0))
        heads = _heads_of(e)
        if "atan" in heads:
            e = _atan_linear(e)
            heads = _heads_of(e)
        cand = _run(e, _indexed_raw(e, 1, heads) if INDEXED else _indexed(e, 1, heads=heads))
        if cand != e:
            cand = _run(cand, _indexed_raw(cand, 0) if INDEXED else _indexed(cand, 0))
            lc = api.leaf_count(e)
            if api.leaf_count(cand) >= lc and api.leaf_count(cand) <= 4 * lc:
                try:                   # the expansion may cancel only after the terms are put over a common denominator
                    cand = api.together(cand)
                except Exception:      # noqa: BLE001  (budget or domain: keep the unmerged candidate)
                    pass
            if api.leaf_count(cand) < lc:
                e = cand
    finally:
        unbind()
    return _contiguous(e)


_CONTIGUOUS_HEADS = ("besselJ", "besselY", "besselI", "besselK", "hurwitzZeta", "polygamma")


def _contiguous(e):
    if has_heads(e, _CONTIGUOUS_HEADS):
        from .contiguous import contiguous_simplify
        return contiguous_simplify(e)
    return e


def _heads_of(e):
    h = heads(e)
    return _calls_of(e) if h is None else h


# Function heads and structural flags per node, memoised for one top-level simplify call (simplifyext.top_call empties
# it): the stages ask "does e contain one of these heads / a power of a power / a fractional power ..." many times
# about the same nodes (pre pass, kernel result, rule index, post pass, rule search), each question a traversal of its
# own before (refine_needed, scan, _relevant, has_powsimp_candidates, _shape, _has(e, _is_pi)). ``profile(e)`` answers
# them all from one traversal. None for an expression with an ordered or super product (reserved kinds), where the
# callers keep their own traversal.
_HEADS_MEMO: dict = {}
_NOHEADS = frozenset()
_ATOMS = frozenset(("number", "symbol", "constant"))
_INNER = frozenset(("add", "mul", "pow", "call"))
F_POW_BASE_POW = 1        # a power whose base is a power
F_POW_BASE_NEG1 = 2       # (-1)^...
F_HALF_OF_SUM = 4         # (sum or product)^(1/2)
F_HALF_OF_POW = 8         # (power)^(1/2)
F_FRAC_EXP = 16           # a power with a real non-integer numeric exponent
F_NONINT_EXP = 32         # a power whose exponent is not an integer number (symbolic or fractional)
F_CPLX_EXP = 64           # a power with a non-real numeric exponent
F_POW_BASE_MUL = 128      # (product)^...
F_MUL_TWO_POWS = 256      # a product with at least two power factors
F_MUL_HALF_POW = 512      # a product with a power factor of exponent denominator 2
F_PI = 1024               # the constant pi
_HALF_Q = Fraction(1, 2)
_NOPROF = (_NOHEADS, 0)


_EXP_FLAGS: dict = {}


def _exp_flags(ex):
    """(flags of a power with this exponent, its Fraction or None); kept per exponent (a pure function of it)."""
    got = _EXP_FLAGS.get(ex)
    if got is None:
        if len(_EXP_FLAGS) > 1024:
            _EXP_FLAGS.clear()
        got = _EXP_FLAGS[ex] = _exp_flags_of(ex)
    return got


def _exp_flags_of(ex):
    if ex.kind != "number":
        return F_NONINT_EXP, None
    try:
        v = ex.to_python()
    except (TypeError, ValueError, AttributeError):
        return F_NONINT_EXP | F_CPLX_EXP, None
    if isinstance(v, complex):
        return F_NONINT_EXP | F_CPLX_EXP, None
    q = Fraction(v)
    return (0 if q.denominator == 1 else F_FRAC_EXP | F_NONINT_EXP), q


def profile(e):
    """(heads, flags) of ``e``: the function head names occurring in it and the F_* flags of its nodes; None (see
    above)."""
    memo = _HEADS_MEMO
    got = memo.get(e)
    if got is not None:
        return got
    k = e.kind
    if k in _ATOMS:
        return (_NOHEADS, F_PI) if k == "constant" and e == api.pi else _NOPROF
    if k not in _INNER:
        return None
    if len(memo) > 20000:
        memo.clear()
    stack = [(e, None)]
    while stack:
        x, args = stack.pop()
        if args is None:
            if x in memo:
                continue
            args = x.args
            stack.append((x, args))
            for a in args:
                ka = a.kind
                if ka in _INNER:
                    if a not in memo:
                        stack.append((a, None))
                elif ka not in _ATOMS:
                    return None
        else:
            hs, flags = [], 0
            for a in args:
                got = memo.get(a)
                if got is not None:
                    if got[0]:
                        hs.append(got[0])
                    flags |= got[1]
                elif a.kind == "constant" and a == api.pi:
                    flags |= F_PI
            kx = x.kind
            if kx == "pow":
                b, ex = args
                bk = b.kind
                f, q = _exp_flags(ex)
                flags |= f
                if bk == "pow":
                    flags |= F_POW_BASE_POW
                    if q == _HALF_Q:
                        flags |= F_HALF_OF_POW
                elif bk == "mul":
                    flags |= F_POW_BASE_MUL
                    if q == _HALF_Q:
                        flags |= F_HALF_OF_SUM
                elif bk == "add":
                    if q == _HALF_Q:
                        flags |= F_HALF_OF_SUM
                elif b == _MINUS_ONE:
                    flags |= F_POW_BASE_NEG1
            elif kx == "mul":
                npow = 0
                for a in args:
                    if a.kind == "pow":
                        npow += 1
                        q = _exp_flags(a.args[1])[1]
                        if q is not None and q.denominator == 2:
                            flags |= F_MUL_HALF_POW
                if npow >= 2:
                    flags |= F_MUL_TWO_POWS
            if kx == "call":
                out = frozenset([x.head.name]).union(*hs)
            elif not hs:
                out = _NOHEADS
            elif len(hs) == 1:
                out = hs[0]
            else:
                out = frozenset().union(*hs)
            memo[x] = (out, flags)
    return memo[e]


def heads(e):
    """The set of function head names occurring in ``e`` (frozenset), or None (see above)."""
    p = profile(e)
    return None if p is None else p[0]


TRIG_HEADS = frozenset(("sin", "cos", "tan", "sinh", "cosh", "tanh", "exp", "sec", "csc", "cot", "sech", "csch", "coth"))


def has_heads(e, names):
    """``api._has_heads(e, names)`` through the per-call head memo."""
    h = heads(e)
    return api._has_heads(e, names) if h is None else not h.isdisjoint(names)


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
