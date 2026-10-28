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
rebuilding, extraction; cpp/rewrite/egraph.hpp, C9b, wave 7) is available to the kernel search as an optional stage
(``_core.simplify(..., egraph=1)``); measured on every kernel call of both corpora it is not faster than the memoised
best-first search at equal quality (it misses chains of moves through forms that are not the cheapest), so it is off by
default. Further equivalence moves: sums sqrt(u) + sqrt(v) squared out under proved signs (``radical_pairs``:
sqrt(3 - sqrt(5)) + sqrt(3 + sqrt(5)) = sqrt(10), corpus 2 simp010 and simp012), and the weight-2 symbol normal form of
dilogarithm combinations (wolfsymb.polylogsimp; Duhr, Gangl, Rhodes, arXiv:1110.0458). Zero proofs go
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

from . import _core, api
from . import simppipe as _pipe
from ._native import ON as _NATIVE, Fallback as _Fallback
from .simprules import ask, has_heads, heads
from .zerotest import _generic_point, proved_zero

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
    return has_heads(e, names)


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
        if ask(facts, api.lt(0, e)) is True:
            return 1
        if ask(facts, api.lt(e, 0)) is True:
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
    return proved_zero(d, max(0.05, seconds))


def _sum_value(terms, facts, clock, step, search, signs=None, nonzero=False):
    """An expression proved equal to the sum of ``terms`` and smaller than it (0 when the sum is proved zero), or None.
    ``signs`` (a dict) memoises ``_sign`` per term for the call (the facts are fixed); ``nonzero`` (the sum is proved
    nonzero at a point, _TermBalls) skips the zero test of the sum itself, which could not succeed."""
    d = api.add(*terms)
    if not nonzero and _zero(d, min(step, clock.left())):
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
            if _has_head(d2, ("Gamma",)):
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
        if signs is None:
            signs = {}
        sa = signs[a] if a in signs else signs.setdefault(a, _sign_of(a, facts))
        sb = None if sa is None else signs[b] if b in signs else signs.setdefault(b, _sign_of(b, facts))
        # sign 0 also stands for "unknown" (_real_radicals stores `or 0`): 0 == -0 must not count as opposite signs,
        # or u, v equal but unmerged would give sqrt(u) + sqrt(v) = 0 from u = v; truly zero terms are caught above
        if sa and sb and sa == -sb and not clock.expired():
            # a + b = 0  <=>  a^2 = b^2 when the signs are opposite
            if _zero(api.expand(a * a - b * b), min(step, clock.left())) or \
               _zero(a * a - b * b, min(step, clock.left())):
                return api.number(0, d.context)
    return None


_UNSIGNED_HEADS = frozenset(("sin", "cos", "tan", "sinh", "cosh", "tanh", "exp", "log"))


def _sign_of(e, facts):
    """``_sign(e, facts)``, without asking when the answer is None anyway: ``e`` has free symbols, all of them without
    flags or facts (complex unknowns), no residual predicate, and no head that can make a complex argument real or
    signed (abs, re, im, conjugate, ...): only rational operations, powers and the functions of _UNSIGNED_HEADS."""
    if e.kind == "symbol":
        if not e.assumptions and not facts.residual and e not in facts.facts:
            return None
        return _sign(e, facts)
    if e.kind != "number" and not facts.residual:
        h = heads(e)
        if h is not None and h <= _UNSIGNED_HEADS:
            syms = api.free_symbols(e)
            table = facts.facts
            if syms and all(not s.assumptions and s not in table for s in syms):
                return None
    return _sign(e, facts)


class _TermBalls:
    """Arb balls of the terms of a sum at one generic point of its symbols (zerotest._generic_point), so that a subset
    whose sum is proved nonzero there skips its zero test: a proved identity would vanish at every point of the domain.
    The subset sum is formed in doubles from the midpoints with the radii and a rounding allowance added; a pole, an
    unevaluable term or a ball containing zero gives no conclusion."""

    def __init__(self, node):
        syms = tuple(sorted(api.free_symbols(node), key=lambda s: s.name))
        self.point = _generic_point(syms) if syms else {}
        self.balls = {}

    def ball(self, t):
        got = self.balls.get(t, False)
        if got is False:
            got = None
            if self.point is not None:
                try:
                    v = _core.evaluate_arb(api.substitute(t, self.point) if self.point else t, 15)
                    if v[5] and v[4] == v[4] and v[2] == v[2] and v[3] == v[3] and v[4] != float("inf"):
                        got = (v[2], v[3], v[4])
                except Exception:  # noqa: BLE001
                    got = None
            self.balls[t] = got
        return got

    def nonzero(self, sub):
        re = im = rad = mag = 0.0
        for t in sub:
            b = self.ball(t)
            if b is None:
                return False
            re += b[0]
            im += b[1]
            rad += b[2]
            mag += abs(b[0]) + abs(b[1])
        rad += 1e-15 * (len(sub) + 2) * mag
        return max(abs(re), abs(im)) > 2 * rad and (re != 0 or im != 0)


def _cancel_node(node, facts, clock, lim, tests, search, signs=None):
    """The sum with subsets of terms replaced by a proved smaller equal value (the node itself when none)."""
    changed = True
    terms = list(node.args)
    balls = _TermBalls(node)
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
                v = _sum_value(sub, facts, clock, 0.4, search, signs, balls.nonzero(sub))
                if v is not None:
                    terms = [t for i, t in enumerate(terms) if i not in idx] + ([v] if v != 0 else [])
                    changed = True
                    break
            if changed:
                break
    if not terms:
        return api.number(0, node.context)
    return api.add(*terms) if len(terms) != len(node.args) or any(a is not b for a, b in zip(terms, node.args)) else node


_HALF = None
_POLYLOG = frozenset(("polyLog",))


def _sqrt_term(t):
    """(coefficient, radicand) when the sum term ``t`` is c * sqrt(u) with a rational c, else None."""
    global _HALF
    if _HALF is None:
        _HALF = api.rational(1, 2)
    c = 1
    if t.kind == "mul" and len(t.args) == 2 and t.args[0].kind == "number":
        c, t = t.args[0], t.args[1]
    if t.kind == "pow" and t.args[1] == _HALF and t.args[0].kind != "number":
        return c, t.args[0]
    return None


def _real_radicals(e, facts, signs):
    """True when every square root inside ``e`` has a radicand proved >= 0 (so ``e`` is real for real symbols)."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen or not x.args:
            continue
        seen.add(x)
        if x.kind == "pow" and x.args[1].kind == "number":
            b = x.args[0]
            k = x.args[1].to_python()
            if not isinstance(k, int):
                s = signs.get(b)
                if s is None:
                    s = signs[b] = _sign(b, facts) or _sign(api.factor(b), facts) or 0
                if s != 1:
                    return False
        stack.extend(x.args)
    return True


def _two_roots(e):
    """True when some sum of ``e`` has two square-root terms (the gate of ``radical_pairs``)."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen or not x.args:
            continue
        seen.add(x)
        if x.kind == "add" and sum(1 for t in x.args if _sqrt_term(t) is not None) >= 2:
            return True
        if x.kind in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


def radical_pairs(e, facts, search, signs=None):
    """Sums sqrt(u) + sqrt(v) (equal rational coefficients) replaced by sqrt(u + v + 2 sqrt(u v)) when that is smaller.

    Valid when u and v are real and >= 0: then sqrt(u) sqrt(v) = sqrt(u v) and sqrt(u) + sqrt(v) >= 0 is the principal
    root of its square. Real: every square root inside u, v has a radicand proved >= 0 (``_real_radicals``); >= 0: the
    sign of each is proved, or u + v > 0 and u v >= 0 (two reals with positive sum and nonnegative product are both
    nonnegative). u v and sqrt(u v) are simplified by ``search`` (the kernel search with the assumption symbols), which
    is where the gain comes from: sqrt((a + s)/2) + sqrt((a - s)/2) with s = sqrt(a^2 - b^2), a > b > 0, is sqrt(a + b)
    (corpus 2 simp012)."""
    signs = {} if signs is None else signs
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
        if out.kind == "add" and len(out.args) <= 8:
            out = _pair_node(out, facts, search, signs)
        memo[x] = out
        return out
    return go(e)


def _pair_node(node, facts, search, signs):
    terms = list(node.args)
    roots = [(i, _sqrt_term(t)) for i, t in enumerate(terms)]
    roots = [(i, r) for i, r in roots if r is not None]
    if len(roots) < 2:
        return node
    for (i, (ci, u)), (j, (cj, v)) in combinations(roots, 2):
        if ci != cj:
            continue
        try:
            if not (_real_radicals(u, facts, signs) and _real_radicals(v, facts, signs)):
                continue
            su, sv = _sign(u, facts), _sign(v, facts)
            uv = search(api.expand(api.mul(u, v)))
            if not (su == 1 and sv == 1):
                if _sign(search(api.add(u, v)), facts) != 1:
                    continue
                if not (uv.kind == "number" and uv.to_python() >= 0) and _sign(uv, facts) != 1 \
                        and _sign(api.factor(uv), facts) != 1:
                    continue
            w = search(api.add(u, v, api.mul(2, search(api.sqrt(uv)))))
            cand = api.mul(ci, api.sqrt(w)) if ci != 1 else api.sqrt(w)
            old = api.add(terms[i], terms[j])
            if api.leaf_count(cand) < api.leaf_count(old):
                rest = [t for k, t in enumerate(terms) if k not in (i, j)]
                return api.add(*rest, cand) if rest else cand
        except (ValueError, TypeError, ArithmeticError):
            continue
    return node


def _forms_value(d, facts, clock, step, search):
    """The normalising-rewrite step of ``_sum_value`` for the sum ``d`` (the C++ cancel_sums calls it when d has one of
    the heads): a proved smaller equal value, or None."""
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
            if _has_head(d2, ("Gamma",)):
                try:
                    from .gammasimp import gamma_simplify
                    d2 = gamma_simplify(d2, facts=facts)
                except Exception:  # noqa: BLE001
                    pass
            if _zero(d2, min(step, clock.left())):
                return api.number(0, d.context)
            d3 = search(d2)
            if _lc(d3) < _lc(d):
                return d3
    return None


def cancel_sums(e, facts, clock, lim, search, signs=None):
    """``e`` with provably cancelling terms removed in every sum (bounded by the limits). ``signs``: a per-call memo
    of term signs under ``facts`` (shared by the calls of one ``extend``)."""
    signs = {} if signs is None else signs
    if _NATIVE[0]:          # the same traversal and zero proofs in C++ (cpp/zerotest/cancel.cpp, wave 10)
        native = getattr(facts, "_native_core", None)
        native = native() if native is not None else None
        if native is not None:
            try:
                return _core.zt_cancel_sums(e, native, lim.subset, lim.max_tests, clock.left(), signs,
                                            lambda d: _forms_value(d, facts, clock, 0.4, search))
            except _Fallback:
                pass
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
            out = _cancel_node(out, facts, clock, lim, tests, search, signs)
        memo[x] = out
        return out
    return go(e)


# ------------------------------------------------------------------------------------------ rule moves

_RULE_INFO: dict = {}


def _rule_heads(rule_name):
    """(function heads of the left side, its kind, whether the first rule of that name is an expanding one)."""
    got = _RULE_INFO.get(rule_name)
    if got is None:
        from .simprules import _index
        lh, kind, exp = _index().NAMES[rule_name]
        got = _RULE_INFO[rule_name] = (frozenset(lh), kind, exp)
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


class _Infos:
    """The rules of the table by index (RULES, EXPANDING, MOVES), each a _LazyRule made on first access."""
    __slots__ = ("specs", "items")

    def __init__(self, specs):
        self.specs, self.items = specs, [None] * len(specs)

    def __len__(self):
        return len(self.specs)

    def __getitem__(self, k):
        r = self.items[k]
        if r is None:
            w, i, sp = self.specs[k]
            r = self.items[k] = _LazyRule(w, i, sp["name"])
        return r


def _rule_table():
    """(rules by index, saturation rules (index, lhs heads, rhs heads), by_head, by_kind) over RULES, EXPANDING and
    MOVES, built once against the shared active-facts proxy (simprules.shared_rule_sets); every use is inside
    simprules.bind(facts). The static part is stored in the rule index (simprules.rule_table_data)."""
    if not _TABLE:
        from .simprules import EXPANDING, RULES, _index, rule_table_data
        from .simprules_data import MOVES
        ix = _index()
        specs = [(0, i, sp) for i, sp in enumerate(RULES)] + [(1, i, sp) for i, sp in enumerate(EXPANDING)] \
            + [(2, i, sp) for i, sp in enumerate(MOVES)]
        tab = getattr(ix, "TABLE", None) or rule_table_data(ix)
        # rules are compiled on first use (_LazyRule.rule): a cold call compiles only those its expression can reach
        info = _Infos(specs)
        sat = [(k, frozenset(lh), frozenset(rh)) for k, lh, rh in tab["sat"]]
        _TABLE.append((info, sat, tab["by_head"], tab["by_kind"]))
    return _TABLE[0]


class _LazyRule:
    __slots__ = ("which", "index", "name", "_rule")

    def __init__(self, which, index, name):
        self.which, self.index, self.name, self._rule = which, index, name, None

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
        got = _SAT_SUBSETS[heads] = [info[sat[j][0]].rule for j, c in enumerate(chosen) if c]
    return got


def _live_rules(e, rules, cand):
    """The indices in ``cand`` (sorted) of the rules that fire somewhere in ``e`` -- a superset when unsure.

    ``rewrite`` is ReplaceAll: a rule with no application at the root run matches at no position of ``e``, and the
    positions of a run at a subexpression (``rule_moves``' paths: the arguments as ``Expr.args`` lists them) are among
    those of the root run (cpp/rewrite/pattern.cpp: sums are visited through their scaled terms, or through the bare
    terms when every root is a call, power or sum, which a product node cannot match). So such a rule gives no move at
    any path. One run of all candidates together decides the common case (none fires); otherwise the groups are
    halved. A run that raises keeps its rules (the caller then tries them one by one, as before). Returns
    {index: result of the single-rule run at the root, or None when that run raised}."""
    from .rewrite import rewrite
    live = {}

    def split(group):
        st = {}
        try:
            out = rewrite(e, [rules[i] for i in group], st)
        except Exception:  # noqa: BLE001
            if len(group) == 1:
                live[group[0]] = None
                return
            st = {"applications": 1}
        if not st.get("applications"):
            return
        if len(group) == 1:
            live[group[0]] = out
            return
        h = len(group) // 2
        split(group[:h])
        split(group[h:])
    if cand:
        split(cand)
    return live


_SITE_RULES: dict = {}      # (node kind, node heads) -> the rule indices a node can match, sorted (static)
_BATCHES: dict = {}         # (saturation subset, candidate indices) -> the engine rules of both, for _no_moves


def _site_rules(kind, hs, by_kind, by_head):
    key = (kind, hs)
    got = _SITE_RULES.get(key)
    if got is None:
        idx = set(by_kind.get(kind, ()))
        for h in hs:
            idx.update(by_head.get(h, ()))
        if len(_SITE_RULES) > 4096:
            _SITE_RULES.clear()
        got = _SITE_RULES[key] = tuple(sorted(idx))  # database order, as a scan of all rules would visit them
    return got


def _no_moves(e, sat_rules, order, info):
    """True when neither a saturation rule nor a candidate rule applies anywhere in ``e`` (one engine run of all of
    them, see _live_rules): then the saturation round leaves ``e`` unchanged and no rule gives a move."""
    key = (tuple(id(r) for r in sat_rules), order)
    raw = _BATCHES.get(key)
    if raw is None:
        from .rewrite import _rules
        raw = _rules(list(sat_rules) + [info[i].rule for i in order])
        if len(_BATCHES) > 1024:
            _BATCHES.clear()
        _BATCHES[key] = raw
    try:
        return _core.rw_rewrite(e, raw, False, 0)[2] == 0
    except Exception:  # noqa: BLE001
        return False


def rule_moves(e, facts, lim):
    """Successor expressions of ``e`` by one rule at one subexpression, in a fixed order."""
    if _pipe.active():          # the same moves in C++ (cpp/simplify/rules_db.cpp, wave 10)
        return _pipe.rule_moves(e, facts, lim)
    from .rewrite import rewrite
    from .simprules import bind, unbind
    info, sat_info, by_head, by_kind = _rule_table()
    memo = {}
    out, seen = [], {e}
    sites = []
    every = set()
    for p, node in _paths(e):
        hs = heads(node)
        if hs is None:
            hs = _node_heads(node, memo)
        idx = _site_rules(node.kind, hs, by_kind, by_head)
        sites.append((p, node, idx))
        every.update(idx)
    order = tuple(sorted(every))
    bind(facts)
    try:
        sat_rules = _sat_rules(e, info, sat_info)
        if _no_moves(e, sat_rules, order, info):
            return out
        # a saturation round: all expanding rules at all their sites at once (egg applies every match per iteration)
        try:
            from .rewrite import rewrite_fixpoint
            sat = rewrite_fixpoint(e, sat_rules, 8)
        except Exception:  # noqa: BLE001
            sat = e
        if sat != e:
            seen.add(sat)
            out.append(("saturate", sat))
        live = _live_rules(e, {i: info[i].rule for i in order}, list(order))
        for p, node, idx in sites:
            for i in idx:
                if i not in live:
                    continue
                rule, name = info[i].rule, info[i].name
                if not p:
                    new = live[i]           # the root run of _live_rules is this very call
                    if new is None:
                        continue
                else:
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
    from . import simplifyext as _X
    try:
        if facts is _X._LATE_A().current_assumptions():      # already the active scope (assuming would rebuild the same facts)
            return _extend(e, facts, search, lim, clock, rule_moves_on, equivalence, trace)
        with _X.scope(facts):
            return _extend(e, facts, search, lim, clock, rule_moves_on, equivalence, trace)
    except (ValueError, TypeError, ArithmeticError, KeyError, IndexError):
        return e        # an unsupported shape: the second stage is optional, the first stage's result stands


def _lc(x):
    return api.leaf_count(x)


def _extend(e, facts, search, lim, clock, rules_on, equivalence, trace):
    if _pipe.active():          # the same search in C++ (cpp/simplify/pipeline.cpp, wave 10)
        return _pipe.extend_core(e, facts, search, lim, clock, rules_on, equivalence, trace)
    # search and tidy are deterministic functions of their argument within one call (only the cooperative clock can cut
    # them short), and different states often produce the same candidate: each is computed once per argument
    signs, searched, tidied = {}, {}, {}
    _search = search

    def search(x):
        got = searched.get(x)
        if got is None:
            got = searched[x] = _search(x)
        return got

    def tidy(x):
        got = tidied.get(x)
        if got is not None:
            return got
        x0 = x
        if equivalence:
            y = cancel_sums(x, facts, clock, lim, search, signs)
            if y is not x and y != x:
                x = search(y) if not clock.expired() else y
            if _two_roots(x):
                y = radical_pairs(x, facts, search, signs)
                if y is not x and y != x:
                    y = search(y) if not clock.expired() else y
                    if _lc(y) < _lc(x):
                        x = y
            if has_heads(x, _POLYLOG):
                from .polylogsimp import polylog_normal_form   # weight-2 symbols (Duhr-Gangl-Rhodes)
                y = polylog_normal_form(x, facts)
                if y is not None and y != x:
                    y = search(y) if not clock.expired() else y
                    if _lc(y) < _lc(x):
                        x = y
        tidied[x0] = x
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
            if c < best_cost:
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
    """``simplify`` with the larger budget: 400 states/96 candidates in the kernel search (patience "auto", see
    ``simplify``; it was a fixed 100 until W6-11, and the plateau rule changes no result of the two corpora), 80 states of
    rule moves and subsets of up to four terms for the equivalence cancellation.

    Conditional refinement is applied even when it increases expression size. The deterministic search is heuristic;
    it does not promise a global minimum."""
    from .assumptions import assuming
    memo = not report and budget is None and isinstance(expr, api.Expr)
    if memo:
        from .simplifyext import facts_for, memo_get, memo_put, scope, top_call
        import time
        if assumptions is None and (_hit := memo_get(("full", expr))) is not None:
            return _hit[0]                 # the common warm call skips the assuming() scope
    # assuming(assumptions) makes Assumptions(current, assumptions) active: facts_for builds that same object (cached)
    with (scope(facts_for(assumptions)) if memo else assuming(assumptions)):
        if memo:
            _hit = memo_get(("full", expr))
            if _hit is not None:
                return _hit[0]
            _t0 = time.perf_counter()
            with top_call:
                _v = api._simplify_impl(expr, None, None, "leaf_count", None, 400, 96, "auto", True, None, True, None, True,
                                        True, None, True, True, value_only=True)
                _fn = api._core.function_names(expr)
                if "Gamma" in _fn or "gammaRegularized" in _fn:    # the closed forms of Gamma(n, z) when strictly smaller
                    _v = api._incomplete_gamma_if_smaller(expr, _v, None, None, "leaf_count", None, 400, 96, "auto", True, None,
                                                          True, None, True, True, None, True, True, value_only=True)
            memo_put(("full", expr), None, _v, time.perf_counter() - _t0)
            return _v
        r = api.simplify(expr, max_states=400, max_candidates=96, patience="auto", budget=budget, report=True, full=True)
    r["profile"] = "full:400/96/auto+rules80"
    return r if report else r["value"]
