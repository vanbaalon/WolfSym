"""Rules and rewriting in C++ (core plan C9): patterns, ``rewrite`` and ``rewrite_fixpoint``.

A pattern is built from blanks and ordinary expressions::

    from wolfsymb.rewrite import blank, seq, call, Rule, rewrite, rewrite_fixpoint
    a = blank("a")
    rule = Rule(call("sin", a) ** 2, 1 - call("cos", a) ** 2)       # sin(a_)^2 -> 1 - cos(a_)^2
    rewrite(sin(x)**2 + sin(y)**2, [rule])                             # 2 - cos(x)^2 - cos(y)^2

or by marking the symbols of an expression as variables: ``Rule(sin(t)**2, 1 - cos(t)**2, variables=["t"])``.

- ``blank(name, type=, kind=, head=, test=)``: one expression; ``type`` is one of ``integer``, ``rational``,
  ``real``, ``number``, ``positive``, ``negative``, ``nonnegative``, ``nonzero``, ``symbol``, ``atom``,
  ``nonnumber``; ``kind`` a structural kind (``add``, ``mul``, ``pow``, ``call``, ``symbol``, ...); ``head`` a
  function name; ``test`` a predicate on the matched expression.
- ``seq(name, min=1)`` and ``seq0(name)``: a run of call arguments, or the leftover terms of a sum or product.
- ``+``, ``*``, ``**`` and ``call(head, ...)`` build sums, products (orderless and flat), powers and calls.
  A variable used twice binds structurally equal subexpressions.
- ``when(pattern, test)`` or ``Rule(..., cond=test)``: a condition on the bindings, a dict name -> expression
  (a list of expressions for a sequence variable).

``rewrite(e, rules)`` applies the rules once, outermost first (Mathematica ``ReplaceAll``); at a node the first
rule with a match satisfying its condition fires and the result is not searched again.
``rewrite_fixpoint(e, rules, max_steps)`` repeats until nothing changes (``ReplaceRepeated``) and raises
``ReplacementLimitError`` (E_REPLACE_LIMIT) on a cycle or when the step budget runs out. Conditions and
callable right-hand sides must be pure functions of their bindings: results are memoised per node.

This module does not replace ``patterns.py`` (the pattern matcher behind ``/.`` in scripts); the script functions
``rewrite`` and ``rewriteFixpoint`` take the same rules as ``/.`` and run them here.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Callable, Iterable, Mapping, Sequence

from . import _core
from ._core import Expr

__all__ = ["Pat", "Pattern", "Rule", "blank", "seq", "seq0", "lit", "call", "when", "pattern", "rewrite",
           "rewrite_fixpoint", "matches", "match_q", "script_rules"]

_NOSPEC = (None, None, None, None)


def _spec(type, kind, head, test):
    if head is not None and not isinstance(head, str):
        head = head.name if hasattr(head, "name") and not isinstance(head, Expr) else head
    return (type, kind, head, test)


class Pat:
    """A pattern tree node; combine with ``+``, ``-``, ``*``, ``/``, ``**`` and unary ``-``."""

    __slots__ = ("tree",)

    def __init__(self, tree):
        self.tree = tree

    def __repr__(self):
        return f"Pat{self.tree!r}"

    def _bin(self, other, f):
        return Pat(f(self.tree, _tree(other)))

    def __add__(self, o):
        return Pat(("add", [self.tree, _tree(o)]))

    def __radd__(self, o):
        return Pat(("add", [_tree(o), self.tree]))

    def __mul__(self, o):
        return Pat(("mul", [self.tree, _tree(o)]))

    def __rmul__(self, o):
        return Pat(("mul", [_tree(o), self.tree]))

    def __neg__(self):
        return Pat(("mul", [_tree(-1), self.tree]))

    def __sub__(self, o):
        return self + (-Pat(_tree(o)))

    def __rsub__(self, o):
        return Pat(_tree(o)) + (-self)

    def __truediv__(self, o):
        return Pat(("mul", [self.tree, ("pow", _tree(o), _tree(-1))]))

    def __rtruediv__(self, o):
        return Pat(("mul", [_tree(o), ("pow", self.tree, _tree(-1))]))

    def __pow__(self, o):
        return Pat(("pow", self.tree, _tree(o)))

    def __rpow__(self, o):
        return Pat(("pow", _tree(o), self.tree))


def _tree(x):
    if isinstance(x, Pat):
        return x.tree
    if isinstance(x, tuple) and x and isinstance(x[0], str):
        return x
    if isinstance(x, (int, Fraction)) and not isinstance(x, bool):
        return ("lit", _core.number(x, None))
    if isinstance(x, Expr):
        return ("lit", x)
    raise TypeError(f"cannot use {type(x).__name__} in a pattern")


def lit(e) -> Pat:
    """A literal expression (matched by structural equality)."""
    return Pat(_tree(e))


def blank(name: str | None = None, *, type: str | None = None, kind: str | None = None, head=None,
          test: Callable[[Expr], bool] | None = None) -> Pat:
    """One expression, bound to ``name`` (anonymous when None), optionally constrained."""
    return Pat(("blank", name or "", _spec(type, kind, head, test)))


def seq(name: str | None = None, *, min: int = 1, type: str | None = None, kind: str | None = None,
        head=None, test: Callable[[Expr], bool] | None = None) -> Pat:
    """A sequence of at least ``min`` (0 or 1) expressions among the arguments of a call, sum or product."""
    return Pat(("seq", name or "", min, _spec(type, kind, head, test)))


def seq0(name: str | None = None, **kw) -> Pat:
    """A possibly empty sequence."""
    return seq(name, min=0, **kw)


def call(head, *args) -> Pat:
    """A call of the function ``head`` (a name or a FunctionHead) with these argument patterns. A name with
    sequence arguments matches calls of any arity."""
    if hasattr(head, "name") and not isinstance(head, (str, Expr)):
        h = head
    else:
        h = str(head)
    return Pat(("call", h, [_tree(a) for a in args]))


def when(p, test: Callable[[Mapping], bool]) -> Pat:
    """The pattern ``p`` where ``test(bindings)`` holds."""
    return Pat(("cond", _tree(p), test))


def _vars_table(variables) -> dict:
    if variables is None:
        return {}
    if isinstance(variables, Mapping):
        out = {}
        for k, v in variables.items():
            t = _tree(v) if v is not None else ("blank", k, _NOSPEC)
            out[k] = t
        return out
    return {k: ("blank", k, _NOSPEC) for k in variables}


def _from_expr(e: Expr, table: dict):
    kind = e.kind
    if kind == "symbol" and e.name in table:
        t = table[e.name]
        return (t[0], e.name) + t[2:] if t[0] == "blank" else (t[0], e.name) + t[2:]
    if kind in ("add", "mul"):
        return (kind, [_from_expr(a, table) for a in e.args])
    if kind == "pow":
        return ("pow", _from_expr(e.args[0], table), _from_expr(e.args[1], table))
    if kind == "call":
        return ("call", e.head, [_from_expr(a, table) for a in e.args])
    return ("lit", e)


def _compile_tree(x, variables):
    if isinstance(x, Expr) and variables:
        return _from_expr(x, _vars_table(variables))
    return _tree(x)


def _find_context(tree):
    stack = [tree]
    while stack:
        t = stack.pop()
        if isinstance(t, Expr):
            return t.context
        if isinstance(t, (tuple, list)):
            stack.extend(t)
    return None


class Pattern:
    """A compiled pattern: ``matches(e)`` lists every match as a dict of bindings (in a fixed order)."""

    def __init__(self, p, variables=None, context=None):
        self.tree = _compile_tree(p, variables)
        self.context = context or _find_context(self.tree)
        self._p = _core.RwPattern(self.tree, self.context)

    @property
    def names(self) -> list[str]:
        return list(self._p.names)

    def matches(self, e: Expr, limit: int | None = None) -> list[dict]:
        """All matches of the pattern against ``e`` itself (not its subexpressions), at most ``limit``."""
        return self._p.matches(e, limit or 0)

    def first(self, e: Expr) -> dict | None:
        m = self._p.matches(e, 1)
        return m[0] if m else None

    def match_q(self, e: Expr) -> bool:
        return self._p.match_q(e)


def pattern(p, variables=None, context=None) -> Pattern:
    """Compile a pattern (a Pat, or an expression whose ``variables`` become blanks)."""
    return p if isinstance(p, Pattern) else Pattern(p, variables, context)


def matches(p, e: Expr, limit: int | None = None, variables=None) -> list[dict]:
    return pattern(p, variables).matches(e, limit)


def match_q(p, e: Expr, variables=None) -> bool:
    return pattern(p, variables).match_q(e)


class Rule:
    """``lhs -> rhs`` with an optional condition. ``rhs`` is a pattern or expression over the variables of
    ``lhs``, or a callable taking the bindings dict and returning an expression."""

    def __init__(self, lhs, rhs, cond: Callable[[Mapping], bool] | None = None, *, variables=None, name: str = "",
                 context=None):
        ltree = _compile_tree(lhs, variables)
        ctx = context or _find_context(ltree)
        if callable(rhs) and not isinstance(rhs, (Pat, Expr)):
            def fn(b, _f=rhs):
                v = _f(b)
                return v if isinstance(v, Expr) else _core.number(v, ctx)
            r = fn
        else:
            r = _compile_tree(rhs, variables)
            if ctx is None:
                ctx = _find_context(r)
        self.lhs, self.rhs, self.cond, self.name, self.context = ltree, r, cond, name, ctx
        self._r = _core.RwRule(ltree, r, cond, name, ctx)

    def __repr__(self):
        return f"Rule({self.name or self.lhs!r})"


def _rules(rules) -> list:
    if isinstance(rules, (Rule, _core.RwRule)):
        rules = [rules]
    return [r._r if isinstance(r, Rule) else r for r in rules]


def _run(e, rules, fixpoint, max_steps, stats):
    out, steps, apps = _core.rw_rewrite(e, _rules(rules), fixpoint, max_steps)
    if stats is not None:
        stats.update(steps=steps, applications=apps)
    return out


def rewrite(e: Expr, rules, stats: dict | None = None) -> Expr:
    """Apply the rules once, outermost first (ReplaceAll). ``stats``, a dict, receives the pass and rule counts."""
    return _run(e, rules, False, 0, stats)


def rewrite_fixpoint(e: Expr, rules, max_steps: int = 65536, stats: dict | None = None) -> Expr:
    """Rewrite until the result no longer changes (ReplaceRepeated); ``ReplacementLimitError`` (E_REPLACE_LIMIT)
    on a cycle or after ``max_steps`` passes."""
    return _run(e, rules, True, max_steps, stats)


# ---------------------------------------------------------------- the script bridge (.ws rewrite, rewriteFixpoint)

def _script_tree(t, rule):
    """A FacetIR pattern tree (patterns.py's form) as a pattern tree."""
    from .patterns import has_meta
    from .script import ScriptError, _num
    if not isinstance(t, dict):
        raise ScriptError("rewrite: unsupported pattern")
    if not has_meta(t):
        v = _num(rule.evaluate(t, rule.env))
        if not isinstance(v, Expr):
            raise ScriptError("rewrite: a literal part of a pattern must be an expression")
        return ("lit", v)
    head = t["head"]
    args = t["args"]
    if head == "meta":
        name = args[0]["value"]
        name = "" if name == "_" else name
        k = (t.get("attrs") or {}).get("kind")
        k = k["value"] if isinstance(k, dict) and "value" in k else "one"
        if k == "seq":
            return ("seq", name, 1, _NOSPEC)
        if k == "seq?":
            return ("seq", name, 0, _NOSPEC)
        return ("blank", name, _NOSPEC)
    if head == "cond":
        from .script import Scope
        from .patterns import Sequence

        def test(b, _t=args[1]):
            env = {k: (Sequence(v) if isinstance(v, list) else v) for k, v in b.items()}
            ok = rule.evaluate(_t, Scope(rule.env, env))
            return ok is True or (isinstance(ok, Expr) and ok == 1)
        return ("cond", _script_tree(args[0], rule), test)
    sub = [_script_tree(a, rule) for a in args]
    if head == "+":
        return ("add", sub)
    if head == "*":
        return ("mul", sub)
    if head == "^":
        return ("pow", sub[0], sub[1])
    if head == "neg":
        return ("mul", [("lit", _core.number(-1, None)), sub[0]])
    if head == "-" and len(sub) == 2:
        return ("add", [sub[0], ("mul", [("lit", _core.number(-1, None)), sub[1]])])
    if head == "/" and len(sub) == 2:
        return ("mul", [sub[0], ("pow", sub[1], ("lit", _core.number(-1, None)))])
    if head == "list":
        raise ScriptError("rewrite: list patterns are not supported (use cases for lists)")
    return ("call", head, sub)


def script_rules(rules) -> list:
    """Script values (patterns rules ``f(?x) -> g(x)``, plain rules ``a -> b``, lists of them) as engine rules."""
    from .patterns import PatternRule
    from .script import Rule as ScriptRule, ScriptError, Scope, _num
    flat = []

    def walk(r):
        if isinstance(r, list) and not isinstance(r, ScriptRule):
            for x in r:
                walk(x)
        else:
            flat.append(r)
    walk(rules)
    out = []
    for r in flat:
        if isinstance(r, PatternRule):
            lhs = _script_tree(r.lhs, r)

            def rhs(b, _r=r):
                from .patterns import Sequence
                env = {k: (Sequence(v) if isinstance(v, list) else v) for k, v in b.items()}
                v = _num(_r.evaluate(_r.rhs, Scope(_r.env, env)))
                if not isinstance(v, Expr):
                    raise ScriptError("rewrite: a right-hand side must evaluate to an expression")
                return v
            out.append(_core.RwRule(lhs, rhs, None, "", _find_context(lhs)))
        elif isinstance(r, ScriptRule):
            lhs, val = _num(r[0]), _num(r[1])
            if not isinstance(lhs, Expr) or not isinstance(val, Expr):
                raise ScriptError("rewrite takes rules between expressions")
            out.append(_core.RwRule(("lit", lhs), ("lit", val), None, "", lhs.context))
        else:
            raise ScriptError("rewrite takes rules lhs -> rhs")
    return out


def script_rewrite(e, *rules):
    """rewrite(e, rule) and rewrite(e, {rules})."""
    from .script import _num
    return rewrite(_num(e), script_rules(list(rules)))


def script_rewrite_fixpoint(e, rules, *budget):
    """rewriteFixpoint(e, rules) and rewriteFixpoint(e, rules, maxSteps)."""
    from .script import _int, _num
    return rewrite_fixpoint(_num(e), script_rules(rules), _int(budget[0]) if budget else 65536)


def script_builtins() -> dict:
    """The .ws functions added by this module."""
    return {"rewrite": script_rewrite, "rewriteFixpoint": script_rewrite_fixpoint}
