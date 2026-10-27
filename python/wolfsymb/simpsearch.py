"""The second stage of ``simplify``: rule-database moves and equivalence-based cancellation (core plan C3 part 4).

The kernel search (``api._simplify_search``) only knows algebraic moves. This stage runs on its result and adds

* **rule moves**: every rule of ``simprules`` (the ordinary ones and the expanding ones) as a move at any
  subexpression, inside a bounded best-first search whose cost is the leaf count. An expanding rule may enlarge the
  expression for a step; the kernel search that follows each move (``search``) then cancels what the expansion
  exposed, and the state is kept only if it was worth it. Priority is (cost, move number); the search stops after
  ``max_states`` expanded states, so the result does not depend on the machine (only the cooperative ``seconds``
  limit can cut it short, and it never makes a result wrong);
* **equivalence moves**: for a sum, subsets of terms whose sum is proved zero are dropped. The proof is
  ``zerotest.is_zero`` on the subset, tried also after exact normalising rewrites (Beta, Pochhammer, factorial and
  binomial through Gamma, erfc through erf, ``abs`` of a product, odd symmetry of erf) and, for
  a pair, by squaring: ``a`` and ``b`` with equal squares and signs proved from the assumptions are equal or
  opposite. A numeric check never makes a step valid.

Credits. The search follows the equality-saturation view of simplification: Willsey, Nandi, Wang, Flatt, Tatlock,
Panchekha, "egg: Fast and Extensible Equality Saturation" (POPL 2021) for applying all matches of the expanding rules
in one round (the ``saturate`` move) and extracting the smallest term by a cost function (leaf count); Zhang, Wang,
Willsey, Tatlock, "Better Together: Unifying Datalog and Equality Saturation" (PLDI 2023) for conditional rewrites whose
side conditions are proved by an analysis (here the assumption model). A full e-graph (hash-consing, congruence
rebuilding; design in cpp/rewrite/pattern.hpp, C9b) is not implemented in the kernel; the bounded best-first search with
a saturation move solved the corpus cases that needed it (measured in tests/differential/simplify). Zero proofs go
through the Calcium-based ladder of ``zerotest`` (Johansson, "Calcium: computing in exact real and complex fields",
ISSAC 2021). The trigonometric addition moves are the building blocks of Fu, Zhong, Zeng, "Automated and readable
simplification of trigonometric expressions" (Math. Comput. Modelling 2006), whose rule-sequencing is ``trig_simplify``;
the overall structure (moves, cost, acceptance) is the one discussed in Carette, "Understanding expression
simplification" (ISSAC 2004).

>>> from wolfsymb import parse, simplify
>>> simplify(parse('sqrt((1 + b)/(1 - b)) - (1 + b)/sqrt(1 - b^2)'), assumptions='b > 0 && b < 1')
0
"""

from __future__ import annotations

import heapq
import time
from itertools import combinations

from . import api

__all__ = ["extend", "full_simplify", "SearchLimits"]


class SearchLimits:
    """Bounds of the second stage: expanded states, successors per state, cooperative seconds, subset size."""

    def __init__(self, max_states=24, max_moves=40, seconds=2.0, subset=3, max_tests=60):
        self.max_states, self.max_moves, self.seconds = max_states, max_moves, seconds
        self.subset, self.max_tests = subset, max_tests


SIMPLE = SearchLimits()
FULL = SearchLimits(max_states=80, max_moves=96, seconds=6.0, subset=4, max_tests=160)


class _Clock:
    def __init__(self, seconds):
        self.end = time.monotonic() + seconds

    def left(self):
        return self.end - time.monotonic()

    def expired(self):
        return self.left() <= 0


# ------------------------------------------------------------------------------------------ exact normalisers

_GAMMA_FORMS = frozenset(("beta", "pochhammer", "factorial", "binomial"))


def _walk(e, fn, memo):
    """Bottom-up rewrite: fn(node) -> node or None."""
    got = memo.get(e)
    if got is not None:
        return got
    out = e
    if e.args and e.kind in ("add", "mul", "pow", "call"):
        new = [_walk(a, fn, memo) for a in e.args]
        if any(a is not b for a, b in zip(new, e.args)):
            out = api.rebuild(e, new)
    r = fn(out)
    out = out if r is None else r
    memo[e] = out
    return out


def _gamma_form(x):
    if x.kind != "call":
        return None
    n, a = x.name, x.args
    g = api.gamma
    if n == "beta" and len(a) == 2:
        return g(a[0]) * g(a[1]) / g(a[0] + a[1])
    if n == "pochhammer" and len(a) == 2:
        return g(a[0] + a[1]) / g(a[0])
    if n == "factorial" and len(a) == 1:
        return g(a[0] + 1)
    if n == "binomial" and len(a) == 2:
        return g(a[0] + 1) / (g(a[1] + 1) * g(a[0] - a[1] + 1))
    return None


def _erf_form(x):
    if x.kind == "call" and x.name == "erfc" and len(x.args) == 1:
        return 1 - api.function("erf", 1)(x.args[0])
    if x.kind == "call" and x.name == "erf" and len(x.args) == 1:
        a = x.args[0]
        if a.kind == "mul" and a.args[0].kind == "number" and a.args[0].to_python() < 0:
            return -api.function("erf", 1)(-a)
    return None


def _abs_form(x):
    if x.kind == "call" and x.name == "abs" and len(x.args) == 1 and x.args[0].kind == "mul":
        facts = [a for a in x.args[0].args]
        if all(not (a.kind == "number" and a.to_python() == 0) for a in facts):
            return api.mul(*[api.function("abs", 1)(a) if not a.is_number() else api.number(abs(a.to_python()), a.context)
                             for a in facts])
    return None


def _normalise_all(d, forms):
    def fn(x):
        for f in forms:
            r = f(x)
            if r is not None:
                return r
        return None
    for _ in range(3):      # a rewrite may create nodes that another one applies to
        d2 = _walk(d, fn, {})
        if d2 == d:
            break
        d = d2
    return d


def _has_head(e, names):
    return api._has_heads(e, names)


# ------------------------------------------------------------------------------------------ zero proofs

def _sign(e, facts):
    """+1, -1 when the sign of the real expression e is proved from the facts, else None."""
    if e.kind == "number":
        try:
            v = e.to_python()
        except (TypeError, ValueError):
            return None
        if isinstance(v, complex):
            return None
        return 1 if v > 0 else -1 if v < 0 else None
    try:
        if facts.ask(api.lt(0, e)) is True:
            return 1
        if facts.ask(api.lt(e, 0)) is True:
            return -1
    except Exception:  # noqa: BLE001
        pass
    if e.kind == "mul":
        s = 1
        for a in e.args:
            t = _sign(a, facts)
            if t is None:
                return None
            s *= t
        return s
    if e.kind == "pow":
        b, k = e.args
        sb = _sign(b, facts)
        if sb == 1 and k.kind == "number":
            return 1
        if sb is not None and k.kind == "number":
            v = k.to_python()
            if isinstance(v, int) and not isinstance(v, bool):
                return sb if v % 2 else 1
    if e.kind == "add":
        signs = [_sign(a, facts) for a in e.args]
        if all(s == 1 for s in signs):
            return 1
        if all(s == -1 for s in signs):
            return -1
    return None


def _zero(d, seconds):
    from .zerotest import is_zero
    return is_zero(d, max(0.05, seconds)) is True


def _sum_value(terms, facts, clock, step, search):
    """An expression proved equal to the sum of ``terms`` and smaller than it (0 when the sum is proved zero), or None."""
    d = api.add(*terms)
    if _zero(d, min(step, clock.left())):
        return api.number(0, d.context)
    if clock.expired():
        return None
    forms = []
    if _has_head(d, _GAMMA_FORMS):
        forms.append(_gamma_form)
    if _has_head(d, ("erfc", "erf")):
        forms.append(_erf_form)
    if _has_head(d, ("abs",)):
        forms.append(_abs_form)
    if forms:
        d2 = _normalise_all(d, forms)
        if d2 != d:
            if _has_head(d2, ("gamma",)):
                try:
                    from .gammasimp import gamma_simplify
                    d2 = gamma_simplify(d2, facts=facts)
                except Exception:  # noqa: BLE001
                    pass
            if _zero(d2, min(step, clock.left())):
                return api.number(0, d.context)
            # the rewrites are identities, so any simpler form of d2 is a simpler form of d
            d3 = search(d2)
            if _lc(d3) < _lc(d):
                return d3
    if len(terms) == 2:
        a, b = terms
        sa, sb = _sign(a, facts), _sign(b, facts)
        if sa is not None and sb is not None and sa == -sb and not clock.expired():
            # a + b = 0  <=>  a^2 = b^2 when the signs are opposite
            if _zero(api.expand(a * a - b * b), min(step, clock.left())) or \
               _zero(a * a - b * b, min(step, clock.left())):
                return api.number(0, d.context)
    return None


def _cancel_node(node, facts, clock, lim, tests, search):
    """The sum with subsets of terms replaced by a proved smaller equal value (the node itself when none)."""
    changed = True
    terms = list(node.args)
    while changed and len(terms) >= 2 and not clock.expired():
        changed = False
        for size in range(2, min(lim.subset, len(terms)) + 1):
            for idx in combinations(range(len(terms)), size):
                if tests[0] >= lim.max_tests or clock.expired():
                    return api.add(*terms)
                sub = [terms[i] for i in idx]
                if size > 2 and not api.free_symbols(api.add(*sub)):
                    continue
                tests[0] += 1
                v = _sum_value(sub, facts, clock, 0.4, search)
                if v is not None:
                    terms = [t for i, t in enumerate(terms) if i not in idx] + ([v] if v != 0 else [])
                    changed = True
                    break
            if changed:
                break
    if not terms:
        return api.number(0, node.context)
    return api.add(*terms) if len(terms) != len(node.args) or any(a is not b for a, b in zip(terms, node.args)) else node


def cancel_sums(e, facts, clock, lim, search):
    """``e`` with provably cancelling terms removed in every sum (bounded by the limits)."""
    tests = [0]
    memo = {}

    def go(x):
        got = memo.get(x)
        if got is not None:
            return got
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [go(a) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = api.rebuild(x, new)
        if out.kind == "add" and 2 <= len(out.args) <= 10:
            out = _cancel_node(out, facts, clock, lim, tests, search)
        memo[x] = out
        return out
    return go(e)


# ------------------------------------------------------------------------------------------ rule moves

_RULE_INFO: dict = {}


_SPECS: dict = {}


def _rule_heads(rule_name):
    got = _RULE_INFO.get(rule_name)
    if got is None:
        from .simprules import EXPANDING, RULES, _parse_rule
        from .simprules_data import MOVES
        if not _SPECS:
            _SPECS.update((s["name"], s) for s in MOVES + EXPANDING + RULES)    # first occurrence wins, as next() did
        spec = _SPECS[rule_name]
        lhs = _parse_rule(spec)[0]
        heads, kinds = set(), set()
        stack = [lhs]
        while stack:
            x = stack.pop()
            if x.kind == "call":
                heads.add(x.name)
            kinds.add(x.kind)
            stack.extend(x.args)
        got = _RULE_INFO[rule_name] = (frozenset(heads), lhs.kind, spec in EXPANDING)
    return got


def _node_heads(e, memo):
    got = memo.get(e)
    if got is None:
        s = set()
        if e.kind == "call":
            s.add(e.name)
        for a in e.args:
            s |= _node_heads(a, memo)
        got = memo[e] = frozenset(s)
    return got


def _paths(e, cap=48):
    """Distinct (path, node) pairs, root first, breadth first, capped."""
    out, seen = [], set()
    queue = [((), e)]
    while queue and len(out) < cap:
        p, x = queue.pop(0)
        if x in seen:
            continue
        seen.add(x)
        out.append((p, x))
        for i, a in enumerate(x.args):
            if x.kind in ("add", "mul", "pow", "call") and a.kind not in ("number", "symbol", "constant"):
                queue.append((p + (i,), a))
    return out


_TABLE: list = []


def _rule_table():
    """(normal, expanding, extra rules, per-rule (rule, name, heads, kind) for all of them), built once against the
    shared active-facts proxy (simprules.shared_rule_sets); every use is inside simprules.bind(facts)."""
    if not _TABLE:
        from .simprules import EXPANDING, RULES, _calls_of, _parse_rule
        from .simprules_data import MOVES
        specs = [(0, i, sp) for i, sp in enumerate(RULES)] + [(1, i, sp) for i, sp in enumerate(EXPANDING)] \
            + [(2, i, sp) for i, sp in enumerate(MOVES)]
        # rules are compiled on first use (_rule_at): a cold call compiles only those its expression can reach
        info = [_LazyRule(w, i, sp["name"], *_rule_heads(sp["name"])[:2]) for w, i, sp in specs]
        sat = []                            # saturation rules with (lhs heads, rhs heads) for the closure in _sat_rules
        for k, (w, i, sp) in enumerate(specs):
            if w == 1 or (w == 2 and not sp.get("single")):
                lhs, rhs, _alts, _syms = _parse_rule(sp)
                sat.append((k, _calls_of(lhs), frozenset() if isinstance(rhs, str) else _calls_of(rhs)))
        by_head, by_kind = {}, {}           # which rules a node can match: by a function head it shares, or by its kind
        for i, r in enumerate(info):
            if r.heads:
                for h in r.heads:
                    by_head.setdefault(h, []).append(i)
            else:
                by_kind.setdefault(r.kind, []).append(i)
        _TABLE.append((info, sat, by_head, by_kind))
    return _TABLE[0]


class _LazyRule:
    __slots__ = ("which", "index", "name", "heads", "kind", "_rule")

    def __init__(self, which, index, name, heads, kind):
        self.which, self.index, self.name, self.heads, self.kind, self._rule = which, index, name, heads, kind, None

    @property
    def rule(self):
        if self._rule is None:
            from .simprules import _PROXY, _build, shared_rule
            if self.which < 2:
                self._rule = shared_rule(self.which, self.index)
            else:
                from .simprules_data import MOVES
                self._rule = _build(MOVES[self.index], _PROXY, expanding=True)
        return self._rule


_SAT_SUBSETS: dict = {}


def _sat_rules(e, info, sat):
    """The saturation rules that can apply to ``e`` and to what they produce (closure over left-side and produced
    function heads, as simprules._indexed), in database order: the fixpoint is the same as with all of them."""
    from .simprules import _heads_of
    heads = _heads_of(e)
    got = _SAT_SUBSETS.get(heads)
    if got is None:
        avail, chosen, changed = set(heads), [False] * len(sat), True
        while changed:
            changed = False
            for j, (_k, lh, rh) in enumerate(sat):
                if not chosen[j] and lh <= avail:
                    chosen[j], changed = True, True
                    avail |= rh
        if len(_SAT_SUBSETS) > 512:
            _SAT_SUBSETS.clear()
        got = _SAT_SUBSETS[heads] = [sat[j][0] for j, c in enumerate(chosen) if c]
    return [info[k].rule for k in got]


def rule_moves(e, facts, lim):
    """Successor expressions of ``e`` by one rule at one subexpression, in a fixed order."""
    from .rewrite import rewrite
    from .simprules import bind, unbind
    info, sat_info, by_head, by_kind = _rule_table()
    memo = {}
    out, seen = [], {e}
    bind(facts)
    try:
        # a saturation round: all expanding rules at all their sites at once (egg applies every match per iteration)
        try:
            from .rewrite import rewrite_fixpoint
            sat = rewrite_fixpoint(e, _sat_rules(e, info, sat_info), 8)
        except Exception:  # noqa: BLE001
            sat = e
        if sat != e:
            seen.add(sat)
            out.append(("saturate", sat))
        for p, node in _paths(e):
            hs = _node_heads(node, memo)
            idx = set(by_kind.get(node.kind, ()))
            for h in hs:
                idx.update(by_head.get(h, ()))
            for i in sorted(idx):               # database order, as a scan of all rules would visit them
                rule, name = info[i].rule, info[i].name
                try:
                    new = rewrite(node, [rule])
                except Exception:  # noqa: BLE001
                    continue
                if new == node:
                    continue
                cand = new if not p else api.replace_at(e, p, new)
                if cand not in seen:
                    seen.add(cand)
                    out.append((name, cand))
                    if len(out) >= lim.max_moves:
                        return out
    finally:
        unbind()
    return out


# ------------------------------------------------------------------------------------------ the search

def extend(e, facts, search, lim: SearchLimits = SIMPLE, rule_moves_on=True, equivalence=True, trace=None):
    """The simplest form found from ``e`` by rule moves and equivalence cancellations.

    ``search(expr) -> expr`` is the kernel search with the assumption symbols in place; it runs after every move. Never
    returns something larger than ``e``."""
    clock = _Clock(lim.seconds)
    from .assumptions import assuming
    try:
        with assuming(facts):
            return _extend(e, facts, search, lim, clock, rule_moves_on, equivalence, trace)
    except (ValueError, TypeError, ArithmeticError, KeyError, IndexError):
        return e        # an unsupported shape: the second stage is optional, the first stage's result stands


def _lc(x):
    return api.leaf_count(x)


def _extend(e, facts, search, lim, clock, rules_on, equivalence, trace):
    def tidy(x):
        if equivalence:
            y = cancel_sums(x, facts, clock, lim, search)
            if y is not x and y != x:
                x = search(y) if not clock.expired() else y
        return x

    start = tidy(e)
    best, best_cost = start, _lc(start)
    if not rules_on or best_cost <= 1 or clock.expired():
        return best
    heap = [(best_cost, 0, start)]
    seen = {start}
    counter = 1
    expanded = 0
    while heap and expanded < lim.max_states and not clock.expired():
        cost, _, cur = heapq.heappop(heap)
        expanded += 1
        for name, cand in rule_moves(cur, facts, lim):
            if clock.expired():
                break
            nxt = tidy(search(cand))
            if nxt in seen:
                continue
            seen.add(nxt)
            c = _lc(nxt)
            if c < best_cost or (c == best_cost and str(nxt) < str(best) and False):
                best, best_cost = nxt, c
                if trace is not None:
                    trace.append({"action": "rule:" + name, "result": nxt})
                if c <= 1:
                    return best
            if c <= best_cost + 40:
                heapq.heappush(heap, (c, counter, nxt))
                counter += 1
    return best


# ------------------------------------------------------------------------------------------ fullSimplify

def full_simplify(expr, assumptions=None, *, report=False, budget=None):
    """``simplify`` with the larger budget: 400 states/96 candidates/patience 100 in the kernel search, 80 states of
    rule moves and subsets of up to four terms for the equivalence cancellation.

    Conditional refinement is applied even when it increases expression size. The deterministic search is heuristic;
    it does not promise a global minimum."""
    from .assumptions import assuming
    memo = not report and budget is None and isinstance(expr, api.Expr)
    if memo:
        from .simplifyext import memo_get, memo_put
        import time
        if assumptions is None and (_hit := memo_get(("full", expr))) is not None:
            return _hit[0]                 # the common warm call skips the assuming() scope
    with assuming(assumptions):
        if memo:
            _hit = memo_get(("full", expr))
            if _hit is not None:
                return _hit[0]
            _t0 = time.perf_counter()
            _v = api._simplify_impl(expr, None, None, "leaf_count", None, 400, 96, 100, True, None, True, None, True, True,
                                    None, True, True, value_only=True)
            memo_put(("full", expr), None, _v, time.perf_counter() - _t0)
            return _v
        r = api.simplify(expr, max_states=400, max_candidates=96, patience=100, budget=budget, report=True, full=True)
    r["profile"] = "full:400/96/100+rules80"
    return r if report else r["value"]
