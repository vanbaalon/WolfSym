"""Bounded Mathematica compatibility operations; native rule syntax is unchanged.

These special forms retain held arguments until their compatibility contract is
checked. They are also emitted into converted scripts, so CLI execution and the
persistent Mathematica bridge use the same behavior.
"""
from __future__ import annotations

import json

from .errors import CompatibilityError, ReplacementLimitError


def unsupported(it, args, env, attrs):
    operation = it.eval(args[0], env)
    detail = it.eval(args[1], env) if len(args) > 1 else "unsupported semantics"
    try:
        data = json.loads(detail)
    except (ValueError, TypeError):
        data = {"reason": detail}
    raise CompatibilityError(f"Mathematica compatibility: {operation} is unsupported",
                             data={"operation": operation, "detail": data},
                             hint="Inspect convert_report() or `wolfsymb convert --report FILE`; no mathematical option is discarded.")


def _metas(t):
    if not isinstance(t, dict):
        return set()
    if t.get("head") == "meta":
        name = t["args"][0]["value"]
        return {name} if name not in ("", "_") else set()
    return set().union(*(_metas(a) for a in t.get("args", [])))


def make_rule(delayed):
    def rule(it, args, env, attrs):
        from . import api
        from .patterns import PatternRule, Sequence, has_meta, _rebuild
        from .script import Rule, Scope, PatternValue
        if len(args) != 2:
            raise CompatibilityError("a replacement rule requires two arguments")
        lhs, rhs = args
        if lhs.get("atom") == "sym":
            bound = it.lookup(lhs["value"], env)
            if isinstance(bound, PatternValue):
                lhs = bound.tree
        names = _metas(lhs)
        if not has_meta(lhs) and not delayed:
            return Rule((it.eval(lhs, env), it.eval(rhs, env)))

        # Freeze literal pieces of the left-hand side when the rule is made.
        # Pattern names shadow bindings in the surrounding scope.
        scope = Scope(env, {n: api.symbol(n) for n in names})
        literals = {}

        def freeze(t):
            if not has_meta(t):
                literals[id(t)] = it.eval(t, scope)
            elif t.get("head") == "cond":
                freeze(t["args"][0])  # a condition is evaluated with the matched bindings
            elif t.get("head") != "meta":
                for a in t["args"]:
                    freeze(a)
        freeze(lhs)

        def bind(v, bindings):
            if isinstance(v, api.Expr):
                if v.kind == "symbol" and v.name in names:
                    return bindings[v.name]
                if v.args:
                    children = [bind(a, bindings) for a in v.args]
                    children = [y for x in children for y in (x if isinstance(x, Sequence) else [x])]
                    return _rebuild(v, children)
            if isinstance(v, list):
                children = [bind(a, bindings) for a in v]
                return [y for x in children for y in (x if isinstance(x, Sequence) else [x])]
            return v

        marker = {"atom": "compatRhs"}
        frozen = None if delayed else it.eval(rhs, scope)
        if not delayed and not isinstance(frozen, (api.Expr, list, str, bool, int, type(None))):
            raise CompatibilityError("immediate pattern-rule RHS of this value type is unsupported")

        def evaluate(t, current):
            if t is marker:
                return it.eval(rhs, current) if delayed else bind(frozen, current)
            if id(t) in literals:
                return literals[id(t)]
            return it.eval(t, current)
        return PatternRule(lhs, marker, env, evaluate)
    return rule


def _apply(value, rules):
    from .patterns import PatternRule, replace_all
    from .script import Rule, Scope, UserFunction, Operator, _substitute
    from .calculus import Equation
    from .numerics.values import NumericValue
    from .numerics.ode_script import ODEExpression
    if isinstance(value,ODEExpression):return _substitute(value,[rules] if isinstance(rules,Rule) else rules)
    if isinstance(value, NumericValue):return value
    if isinstance(rules, Rule) or isinstance(rules, PatternRule):
        rules = [rules]
    if not isinstance(rules, list):
        raise CompatibilityError("replacement requires a rule or a list of rules")
    if rules and all(isinstance(r, list) and not isinstance(r, Rule) for r in rules):
        return [_apply(value, r) for r in rules]
    if not all(isinstance(r, (Rule, PatternRule)) for r in rules):
        raise CompatibilityError("replacement contains a value that is not a rule")
    if isinstance(value, Equation):
        return Equation(_apply(value.lhs, rules), _apply(value.rhs, rules))
    if any(isinstance(r, Rule) and (callable(r[1]) or isinstance(r[1], (UserFunction, Operator, NumericValue))) for r in rules):
        return _substitute(value, rules)  # existing function-head/derivative replacement
    return replace_all(value, rules, lambda r, b: r.evaluate(r.rhs, Scope(r.env, b)))


def replace_all(it, args, env, attrs):
    if len(args) != 2:
        raise CompatibilityError("ReplaceAll requires an expression and rules")
    return _apply(it.eval(args[0], env), it.eval(args[1], env))


def replace_repeated(it, args, env, attrs):
    from . import api
    from .script import _int, Rule
    from .patterns import PatternRule, _equal
    if len(args) not in (2, 3):
        raise CompatibilityError("ReplaceRepeated requires expression, rules, and optional iteration limit")
    limit = _int(it.eval(args[2], env)) if len(args) == 3 else 65536
    if limit < 0 or limit > 1000000:
        raise CompatibilityError("MaxIterations must be an integer from 0 to 1000000")
    value, rules = it.eval(args[0], env), it.eval(args[1], env)
    # Lists of rule sets are independent fixed-point calculations.
    sets = rules if isinstance(rules, list) and rules and all(isinstance(r, list) and not isinstance(r, Rule) for r in rules) else None

    def run(v, rs):
        # Cycles can be transient when a delayed rule changes external state.
        flat = rs if isinstance(rs, list) and not isinstance(rs, Rule) else [rs]
        stateful = any(isinstance(r, PatternRule) for r in flat)
        seen = set()
        def key(x):
            if isinstance(x, list):
                return tuple(key(y) for y in x)
            try:
                hash(x)
                return x
            except TypeError:
                return repr(x)
        for iteration in range(limit):
            api.check_abort()
            if not stateful:
                k = key(v)
                if k in seen:
                    raise ReplacementLimitError("ReplaceRepeated entered a cycle",
                                                data={"reason": "cycle", "iterations": iteration})
                seen.add(k)
            new = _apply(v, rs)
            if _equal(new, v):
                return new
            v = new
        raise ReplacementLimitError("ReplaceRepeated reached MaxIterations without a fixed point",
                                    data={"reason": "iteration_limit", "iterations": limit})
    return [run(value, r) for r in sets] if sets is not None else run(value, rules)


SPECIAL = {"mmaUnsupported": unsupported, "mmaRule": make_rule(False),
           "mmaRuleDelayed": make_rule(True), "mmaReplaceAll": replace_all,
           "replaceRepeated": replace_repeated}
