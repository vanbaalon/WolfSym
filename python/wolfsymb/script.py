"""WolfSymb scripts (``.ws``): derivations written as FacetIR Surface statements.

    wolfsymb run derivation.ws        (or: python -m wolfsymb derivation.ws)

A script is a sequence of statements, one per line (a statement continues while brackets are
open or the line ends with an operator or a comma); ``#`` starts a comment.

    "text"                  narration, printed as it is
    name := expr            binds a value (an expression, list, metric, algebra, ...)
    f(x, y) := expr         defines a function (the body is evaluated at each call)
    expr                    evaluated and printed
    check(lhs = rhs)        verified: the difference must simplify to zero (a failure is
                            reported and makes the run fail); check(cond) for true/false
    show(a, b, ...)         prints values

Expressions use the FacetIR Surface syntax: ``x^2``, ``diff[x](f)``, ``integrate[x : 0 .. inf](f)``,
``sum[k : 1 .. 4](f)``, ``table[k : 0 .. 3](f)``, ``series[x -> 0](f) @ need(order(4))``,
``lim[x -> 0](f)``, ``e @ subst(x -> 1, A(r) -> 1 - 2*M/r)``, ``x |-> x^2``, ``L[0, 1]``
(indices from 0), ``list(a, b)``. As everywhere in FacetIR, unary minus binds to a primary:
``-x^2`` is ``(-x)^2``, so write ``-(x^2)``. A name that is not bound is a symbol; an unbound name applied
to arguments, like ``A(r)``, is an unknown function. Identifiers have no underscores (FacetIR
reads ``a_k`` as a subscript), so built-in functions are written in camel case
(``eulerLagrange``, ``ricciScalar``).

``wolfsymb.script.BUILTINS`` lists the vocabulary; ``wolfsymb help`` prints it.
"""

from __future__ import annotations

import json
import sys
import time

from . import _core, api, calculus, geometry, tensor, trig
from ._core import Expr, FunctionHead
from .algebra import Algebra, anticommutator, commutator
from .calculus import Equation, is_zero, simplify_full
from .errors import UnsupportedDomainError, WolfSymbError

__all__ = ["run_script", "run_text", "main", "BUILTINS", "ScriptError"]


class ScriptError(Exception):
    """An error in a script, with the statement's line number."""


class Rule(tuple):
    """lhs -> rhs."""

    def __repr__(self):
        return f"{_show(self[0])} -> {_show(self[1])}"


class UserFunction:
    def __init__(self, name, params, body, env):
        self.name, self.params, self.body, self.env = name, params, body, env

    def __repr__(self):
        return f"{self.name}({', '.join(self.params)})"


# ---------------------------------------------------------------- statements

def _statements(text: str):
    """(line number, statement text) pairs: a statement continues while brackets are open or
    the line ends with an operator or a comma."""
    out, buf, start, depth = [], [], 0, 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        line, in_str, i = [], False, 0
        while i < len(raw):
            ch = raw[i]
            if ch == '"' and (i == 0 or raw[i - 1] != "\\"):
                in_str = not in_str
            if ch == "#" and not in_str:
                break
            if not in_str:
                depth += ch in "([{"
                depth -= ch in ")]}"
            line.append(ch)
            i += 1
        line = "".join(line).rstrip()
        if not line.strip() and not buf:
            continue
        if not buf:
            start = lineno
        buf.append(line)
        cont = depth > 0 or line.endswith(("+", "-", "*", "/", "^", "=", ",", ":=", "|->", "@", "(", "["))
        if not cont:
            stmt = " ".join(s.strip() for s in buf).strip()
            if stmt:
                out.append((start, stmt))
            buf, depth = [], 0
    if buf:
        out.append((start, " ".join(s.strip() for s in buf).strip()))
    return out


# ---------------------------------------------------------------- values

def _show(v) -> str:
    if isinstance(v, str):
        return v
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)) and not isinstance(v, Rule):
        return "list(" + ", ".join(_show(x) for x in v) + ")"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{_show(k)}: {_show(x)}" for k, x in v.items()) + "}"
    return str(v)


def _int(v) -> int:
    if isinstance(v, bool):
        raise ScriptError("expected an integer")
    if isinstance(v, int):
        return v
    if isinstance(v, Expr) and v.is_number():
        s = str(v)
        if s.lstrip("-").isdigit():
            return int(s)
    raise ScriptError(f"expected an integer, got {_show(v)}")


def _num(v):
    """Python ints become exact expressions."""
    if isinstance(v, bool):
        return v
    if isinstance(v, int):
        return api.number(v)
    return v


def _broadcast(op, a, b):
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise ScriptError("lists of different lengths")
        return [_broadcast(op, x, y) for x, y in zip(a, b)]
    if isinstance(a, list):
        return [_broadcast(op, x, b) for x in a]
    if isinstance(b, list):
        return [_broadcast(op, a, y) for y in b]
    a, b = _num(a), _num(b)
    if op == "+":
        return a + b
    if op == "-":
        return a - b
    if op == "*":
        return a * b
    if op == "/":
        return a / b
    if op == "^":
        if isinstance(a, (Expr,)) or not isinstance(b, Expr):
            return a ** b
        return a ** _int(b)
    raise ScriptError(f"unknown operator {op}")


def _is_inf(v) -> bool:
    return not isinstance(v, Expr) and str(v) in ("oo", "-oo")


def _reassociate(t):
    """``@`` binds more loosely than ``:=``, ``=`` and ``|->`` in FacetIR, so ``a := e @ subst(...)``
    reads as ``(a := e) @ subst(...)``, ``e @ subst(...) = 0`` as ``e @ (subst(...) = 0)`` and
    ``s |-> e @ subst(s)`` as ``(s |-> e) @ subst(s)``. Scripts mean the substitution to apply to
    the expression next to it: these trees are rearranged."""
    if not isinstance(t, dict) or "head" not in t:
        return t
    head, args = t["head"], t["args"]
    if head == "@" and len(args) == 2:
        left, right = args
        if left.get("head") in (":=", "=", "->"):
            # (a := e) @ ctx  ->  a := (e @ ctx)
            return _reassociate({"head": left["head"], "args": [left["args"][0],
                                                                {"head": "@", "args": [left["args"][1], right]}]})
        rotated = _rotate(left, right)
        if rotated is not None:
            return _reassociate(rotated)
    t = {**t, "args": [_reassociate(a) for a in args]}
    args = t["args"]
    if head == "subst" and args and args[0].get("head") == "lam":
        lam = args[0]
        return {"head": "lam", "args": [lam["args"][0],
                                        _reassociate({"head": "subst", "args": [lam["args"][1]] + args[1:]})]}
    if head == "subst" and args and args[0].get("head") in (":=", "=", "->"):
        inner = args[0]
        return {"head": inner["head"], "args": [inner["args"][0],
                                                _reassociate({"head": "subst", "args": [inner["args"][1]] + args[1:]})]}
    return t


_OPERATORS = ("+", "-", "*", "/", "^", "=", "->", ":=")


def _rotate(e, r):
    """e @ (subst(rules) op x ...): the context belongs to e, the leftmost operand."""
    if r.get("head") == "subst":
        return {"head": "subst", "args": [e] + r["args"]}
    if r.get("head") in _OPERATORS and r.get("args"):
        inner = _rotate(e, r["args"][0])
        if inner is not None:
            return {**r, "args": [inner] + r["args"][1:]}
    return None


# ---------------------------------------------------------------- the interpreter

class Interpreter:
    def __init__(self, out=None, echo: bool = True):
        self.out = out if out is not None else sys.stdout
        self.echo = echo
        self.env = {}
        self.assumed = {}
        self.passed = 0
        self.failed = []

    def emit(self, text: str = ""):
        print(text, file=self.out)

    # ------------------------------------------------------------ running

    def run(self, text: str, name: str = "<script>"):
        started = time.perf_counter()
        for lineno, stmt in _statements(text):
            try:
                tree = _reassociate(json.loads(_core.facet_convert(stmt, "surface", "object")))
            except Exception as ex:
                raise ScriptError(f"{name}:{lineno}: cannot parse: {stmt}\n  {ex}") from None
            try:
                self.statement(tree, stmt)
            except ScriptError as ex:
                raise ScriptError(f"{name}:{lineno}: {ex}\n  in: {stmt}") from None
            except Exception as ex:  # noqa: BLE001 - reported with the statement
                raise ScriptError(f"{name}:{lineno}: {type(ex).__name__}: {ex}\n  in: {stmt}") from None
        self.elapsed = time.perf_counter() - started
        return self

    def statement(self, t, src: str):
        if "atom" in t and t["atom"] == "str":
            self.emit(t["value"])
            return
        head = t.get("head")
        if head == ":=":
            self.assign(t["args"][0], t["args"][1])
            return
        if head == "check":
            self.check(t, src)
            return
        v = self.eval(t, self.env)
        if head in ("show", "print", "assume", "declare", "indices", "algebra") or v is None:
            return
        if self.echo:
            self.emit(f"  » {src}")
            self.emit(f"    {_show(v)}")

    def assign(self, lhs, rhs):
        if lhs.get("atom") == "sym":
            self.env[lhs["value"]] = self.eval(rhs, self.env)
            return
        if "head" in lhs and all(a.get("atom") == "sym" for a in lhs["args"]):
            name = lhs["head"]
            self.env[name] = UserFunction(name, [a["value"] for a in lhs["args"]], rhs, self.env)
            return
        raise ScriptError("the left side of := must be a name or f(x, ...)")

    def check(self, t, src):
        args = t["args"]
        if len(args) != 1:
            raise ScriptError("check takes one equation or condition")
        ok, detail = self.truth(self.eval(args[0], self.env))
        if ok:
            self.passed += 1
            self.emit(f"  ✓ {src}")
        else:
            self.failed.append(src)
            self.emit(f"  ✗ {src}" + (f"   (difference: {_show(detail)})" if detail is not None else ""))

    def truth(self, v):
        if isinstance(v, bool):
            return v, None
        if isinstance(v, Equation):
            return self.equal(v.lhs, v.rhs)
        if isinstance(v, list):
            for x in v:
                ok, d = self.truth(x)
                if not ok:
                    return ok, d
            return True, None
        if isinstance(v, Expr):
            return is_zero(v), (None if is_zero(v) else simplify_full(v))
        raise ScriptError(f"check: cannot decide {_show(v)}")

    def equal(self, a, b):
        if isinstance(a, list) or isinstance(b, list):
            if not (isinstance(a, list) and isinstance(b, list)):
                b = [b] * len(a) if isinstance(a, list) else b
                a = [a] * len(b) if isinstance(b, list) and not isinstance(a, list) else a
            if len(a) != len(b):
                return False, "lists of different lengths"
            for x, y in zip(a, b):
                ok, d = self.equal(x, y)
                if not ok:
                    return ok, d
            return True, None
        if isinstance(a, Rule) and isinstance(b, Rule):
            ok1, d1 = self.equal(a[0], b[0])
            ok2, d2 = self.equal(a[1], b[1])
            return ok1 and ok2, d1 if not ok1 else d2
        a, b = _num(a), _num(b)
        if isinstance(a, tensor.TensorExpr) or isinstance(b, tensor.TensorExpr):
            d = a - b
            z = tensor.canonicalize_indices(d) if isinstance(d, tensor.TensorExpr) else d
            ok = (not z.terms) if isinstance(z, tensor.TensorExpr) else z == 0
            return ok, None if ok else z
        if isinstance(a, Expr) and isinstance(b, Expr):
            d = simplify_full(a - b)
            return d == 0, (None if d == 0 else d)
        ok = a == b
        return bool(ok), None if ok else f"{_show(a)} != {_show(b)}"

    # ------------------------------------------------------------ evaluation

    def lookup(self, name, env):
        if name in env:
            return env[name]
        if name in self.env:
            return self.env[name]
        if name in CONSTANTS:
            return CONSTANTS[name]()
        if name in self.assumed:
            return self.assumed[name]
        return api.symbol(name)

    def eval(self, t, env):
        if "atom" in t:
            kind, value = t["atom"], t["value"]
            if kind == "int":
                return api.number(int(value))
            if kind == "rat":
                p, q = value.split("/")
                return api.rational(int(p), int(q))
            if kind == "str":
                return value
            if kind == "real":
                raise ScriptError(f"inexact number {value}: write it as a fraction")
            return self.lookup(value, env)
        head, args = t["head"], t["args"]
        attrs = t.get("attrs", {})
        special = SPECIAL.get(head)
        if special is not None:
            return special(self, args, env, attrs)
        if head in env or head in self.env:
            f = self.lookup(head, env)
            return self.apply(f, [self.eval(a, env) for a in args], head)
        if head in BUILTINS:
            vals = [self.eval(a, env) for a in args]
            return BUILTINS[head](*vals)
        vals = [self.eval(a, env) for a in args]
        if all(isinstance(v, (Expr, int)) for v in vals):
            return api.function(head, len(vals))(*[_num(v) for v in vals])
        raise ScriptError(f"unknown function {head}")

    def apply(self, f, vals, name="function"):
        if isinstance(f, UserFunction):
            if len(vals) != len(f.params):
                raise ScriptError(f"{f.name} takes {len(f.params)} arguments")
            local = dict(f.env) if f.env is not self.env else {}
            local.update(zip(f.params, vals))
            return self.eval(f.body, local)
        if callable(f):
            return f(*vals)
        if isinstance(f, Expr) and f.kind == "symbol":
            return api.function(f.name, len(vals))(*[_num(v) for v in vals])
        raise ScriptError(f"{name} is not a function")


# ---------------------------------------------------------------- special forms

def _binder(t):
    """(variable name, domain tree) of a FacetIR binder."""
    if t.get("head") != "binder":
        raise ScriptError("expected a binder such as [x : a .. b] or [x -> a]")
    return t["args"][0]["value"], t["args"][1]


def _sp_arith(op):
    def f(it, args, env, attrs):
        vals = [it.eval(a, env) for a in args]
        if op == "neg":
            return _negate(vals[0])
        out = vals[0]
        for v in vals[1:]:
            out = _broadcast(op, out, v)
        return out
    return f


def _deep(f, v):
    """f applied to every expression in nested lists (and both sides of equations)."""
    if isinstance(v, list):
        return [_deep(f, x) for x in v]
    if isinstance(v, Equation):
        return Equation(_deep(f, v.lhs), _deep(f, v.rhs))
    return f(_num(v))


def _negate(v):
    return [_negate(x) for x in v] if isinstance(v, list) else -_num(v)


def _sp_equation(it, args, env, attrs):
    return Equation(it.eval(args[0], env), it.eval(args[1], env))


def _sp_rule(it, args, env, attrs):
    return Rule((it.eval(args[0], env), it.eval(args[1], env)))


def _sp_list(it, args, env, attrs):
    return [it.eval(a, env) for a in args]


def _sp_at(it, args, env, attrs):
    v = it.eval(args[0], env)
    for a in args[1:]:
        v = v[_int(it.eval(a, env))]
    return v


def _sp_lambda(it, args, env, attrs):
    name, _ = _binder(args[0])
    body = args[1]
    return UserFunction("lambda", [name], body, {**it.env, **env} if env else it.env)


def _sp_subst(it, args, env, attrs):
    e = it.eval(args[0], env)
    rules = [it.eval(a, env) for a in args[1:]]
    return _substitute(e, rules)


def _substitute(e, rules):
    if isinstance(e, list):
        return [_substitute(x, rules) for x in e]
    if isinstance(e, Equation):
        return Equation(_substitute(e.lhs, rules), _substitute(e.rhs, rules))
    e = _num(e)
    plain = {}
    for r in rules:
        if isinstance(r, list):  # a list of rules (e.g. a solution)
            e = _substitute(e, r)
            continue
        if not isinstance(r, Rule):
            raise ScriptError("subst takes rules lhs -> rhs")
        lhs, rhs = _num(r[0]), r[1]
        if isinstance(lhs, Expr) and lhs.kind == "symbol":
            if isinstance(rhs, UserFunction):
                raise ScriptError("a function replacement needs the function applied: A(r) -> ...")
            plain[lhs] = _num(rhs)
        elif isinstance(lhs, Expr) and lhs.kind == "call" and not lhs.head.is_builtin and not any(lhs.head.orders or []):
            e = calculus.substitute_function(e, lhs, _num(rhs))
        else:
            e = api.replace(e, lhs, _num(rhs))
    if plain:
        if isinstance(e, Expr):
            e = api.substitute(e, plain)
        else:
            raise ScriptError("subst: not an expression")
    return e


def _sp_diff(it, args, env, attrs):
    """diff(f, x), diff(f, x, n), diff(f, x, y, ...) and diff[x, y](f): a number after a
    variable is its order (0 leaves f unchanged)."""
    out = it.eval(args[0], env)
    plan = []
    for a in args[1:]:
        v = it.eval(a, env)
        if isinstance(v, (int, Expr)) and (isinstance(v, int) or v.is_number()):
            if not plan:
                raise ScriptError("diff: an order must follow a variable")
            plan[-1][1] = _int(v)
        else:
            plan.append([v, 1])
    for var, k in plan:
        for _ in range(k):
            out = _diff(out, var)
    return out


def _diff(f, x):
    if isinstance(f, list):
        return [_diff(g, x) for g in f]
    if isinstance(f, Equation):
        return Equation(_diff(f.lhs, x), _diff(f.rhs, x))
    return api.diff(_num(f), x)


def _range(it, dom, env):
    if dom.get("head") != "range":
        raise ScriptError("expected a range a .. b")
    return it.eval(dom["args"][0], env), it.eval(dom["args"][1], env)


def _sp_integrate(it, args, env, attrs):
    if args and args[0].get("head") == "binder":
        name, dom = _binder(args[0])
        x = api.symbol(name)
        body = it.eval(args[1], {**env, name: x})
        if dom.get("head") == "range":
            a, b = _range(it, dom, env)
            return calculus.integrate(body, x, a, b)
        return calculus.integrate(body, x)
    vals = [it.eval(a, env) for a in args]
    return calculus.integrate(*vals)


def _iterate(it, args, env):
    name, dom = _binder(args[0])
    a, b = _range(it, dom, env)
    for k in range(_int(a), _int(b) + 1):
        yield it.eval(args[1], {**env, name: api.number(k)})


def _sp_sum(it, args, env, attrs):
    total = api.number(0)
    for v in _iterate(it, args, env):
        total = _broadcast("+", total, v)
    return total


def _sp_product(it, args, env, attrs):
    total = api.number(1)
    for v in _iterate(it, args, env):
        total = _broadcast("*", total, v)
    return total


def _sp_table(it, args, env, attrs):
    return list(_iterate(it, args, env))


def _approach(it, dom, env):
    if dom.get("head") != "approach":
        raise ScriptError("expected x -> a")
    return it.eval(dom["args"][0], env)


def _sp_series(it, args, env, attrs):
    name, dom = _binder(args[0])
    x = api.symbol(name)
    point = _approach(it, dom, env)
    order = 6
    need = attrs.get("need")
    if need is not None and need.get("head") == "order":
        order = _int(it.eval(need["args"][0], env))
    s = api.series(it.eval(args[1], {**env, name: x}), x, point, order)
    return s


def _sp_lim(it, args, env, attrs):
    name, dom = _binder(args[0])
    x = api.symbol(name)
    point = _approach(it, dom, env)
    return api.limit(it.eval(args[1], {**env, name: x}), x, point)


def _sp_show(it, args, env, attrs):
    for a in args:
        v = it.eval(a, env)
        it.emit(f"    {_show(v)}")
    return None


def _sp_assume(it, args, env, attrs):
    """assume(r > 0, M > 0): the names become positive symbols."""
    for a in args:
        if a.get("head") not in (">", ">=") or a["args"][0].get("atom") != "sym":
            raise ScriptError("assume takes conditions name > 0")
        name = a["args"][0]["value"]
        it.assumed[name] = api.symbol(name, positive=True)
        it.env.pop(name, None)
    return None


def _sp_algebra(it, args, env, attrs):
    """algebra(list(gens...), list(relations...)): a noncommutative algebra; the generator
    names become bound to its generators."""
    if len(args) != 2 or args[0].get("head") != "list" or args[1].get("head") != "list":
        raise ScriptError("algebra(list(generators), list(relations))")
    names = [g["value"] for g in args[0]["args"]]
    rels = [_core.facet_convert(json.dumps(r), "object", "surface") for r in args[1]["args"]]
    alg = Algebra(names, rels, dialect="surface")
    for n in names:
        it.env[n] = alg.gen(n)
    return alg


def _sp_indices(it, args, env, attrs):
    """indices(L, a, b, c): binds the names to index labels of the space L."""
    space = it.eval(args[0], env)
    for a in args[1:]:
        name = a["value"]
        it.env[name] = space.indices(name)
    return None


def _sp_if(it, args, env, attrs):
    cond = it.eval(args[0], env)
    ok, _ = it.truth(cond)
    return it.eval(args[1], env) if ok else (it.eval(args[2], env) if len(args) > 2 else None)


def _compare(op):
    def f(it, args, env, attrs):
        a, b = _num(it.eval(args[0], env)), _num(it.eval(args[1], env))
        if op == "!=":
            return not it.equal(a, b)[0]
        d = simplify_full(a - b)
        if not d.is_number():
            raise ScriptError(f"cannot compare {_show(a)} and {_show(b)}")
        v = float(api.evaluate(d, backend="arb", digits=20).real) if "I" not in str(d) else None
        if v is None:
            raise ScriptError("cannot compare complex numbers")
        return {"<": v < 0, ">": v > 0, "<=": v <= 0, ">=": v >= 0}[op]
    return f


SPECIAL = {
    "+": _sp_arith("+"), "-": _sp_arith("-"), "*": _sp_arith("*"), "/": _sp_arith("/"), "^": _sp_arith("^"),
    "neg": _sp_arith("neg"), "=": _sp_equation, "->": _sp_rule, "list": _sp_list, "set": _sp_list, "at": _sp_at,
    "lam": _sp_lambda, "subst": _sp_subst, "diff": _sp_diff, "integrate": _sp_integrate, "sum": _sp_sum,
    "product": _sp_product, "table": _sp_table, "series": _sp_series, "lim": _sp_lim, "show": _sp_show,
    "print": _sp_show, "assume": _sp_assume, "algebra": _sp_algebra, "indices": _sp_indices, "if": _sp_if,
    "<": _compare("<"), ">": _compare(">"), "<=": _compare("<="), ">=": _compare(">="), "!=": _compare("!="),
}


# ---------------------------------------------------------------- the vocabulary

def _builtin(name):
    f = getattr(api, name)
    return lambda *a: f(*[_num(x) for x in a])


def _lhs(eq):
    if isinstance(eq, Rule):
        return eq[0]
    return eq.lhs if isinstance(eq, Equation) else eq


def _rhs(eq):
    if isinstance(eq, Rule):
        return eq[1]
    return eq.rhs if isinstance(eq, Equation) else eq


def _solve(eqs, unknowns):
    """Solutions as a list of lists of rules (one list per solution)."""
    eqs = eqs if isinstance(eqs, list) else [eqs]
    unknowns = unknowns if isinstance(unknowns, list) else [unknowns]
    forms = [calculus._as_zero_form(e) for e in eqs]
    if len(forms) == 1 and len(unknowns) == 1:
        u = unknowns[0]
        if u.kind == "call":
            s = api.symbol("wsSolveUnknown")
            roots = calculus._solve_for(api.replace(forms[0], u, s), s)
        else:
            try:
                roots = calculus._solve_for(forms[0], u)
            except UnsupportedDomainError:
                roots = None
        if roots is not None:
            return [[Rule((u, simplify_full(r)))] for r in roots]
    from .algebra import solve_linear
    lin = solve_linear(forms, unknowns)
    return [[Rule((u, simplify_full(lin[u]))) for u in unknowns]]


def _partial(e, node):
    """d e / d node for any subexpression (a derivative such as diff[s](t(s)), or a symbol)."""
    if isinstance(e, list):
        return [_partial(x, node) for x in e]
    s = api.symbol("wsPartial")
    return api.substitute(api.diff(api.replace(_num(e), node, s), s), {s: node})


def _numeric(e, digits):
    """A certified numerical enclosure (a ball) of an exact expression."""
    return api.evaluate(_num(e), backend="arb", digits=_int(digits))


def _coefficient(e, x, n=None):
    return api.coeff(_num(e), x, None if n is None else _int(n))


def _power_recurrence(eq, f):
    return {api.number(k): v for k, v in calculus.power_recurrence(eq, f).items()}


def _at_key(d, k):
    return d[_num(k)]


def _length(v):
    return api.number(len(v))


def _map(f, xs):
    return [f(x) if not isinstance(f, UserFunction) else _CURRENT.apply(f, [x]) for x in xs]


def _dot(a, b):
    """Matrix-matrix, matrix-vector or vector-vector product of nested lists."""
    a_mat = bool(a) and isinstance(a[0], list)
    b_mat = bool(b) and isinstance(b[0], list)
    if a_mat and b_mat:
        return [[simplify_full(api.add(*[_num(a[i][k]) * _num(b[k][j]) for k in range(len(b))]))
                 for j in range(len(b[0]))] for i in range(len(a))]
    if a_mat:
        return [simplify_full(api.add(*[_num(a[i][k]) * _num(b[k]) for k in range(len(b))])) for i in range(len(a))]
    if b_mat:
        return [simplify_full(api.add(*[_num(a[k]) * _num(b[k][j]) for k in range(len(a))])) for j in range(len(b[0]))]
    return simplify_full(api.add(*[_num(x) * _num(y) for x, y in zip(a, b)]))


def _metric(g, coords):
    return geometry.Metric(g, coords)


def _taylor_coefficient(e, x, a, n):
    return api.series(_num(e), x, _num(a), _int(n)).coefficient(_int(n))


def _normal(s):
    return s.normal() if hasattr(s, "normal") else s


def _tensor_head(name, slots, symmetry=None):
    return tensor.tensor_head(name, slots, symmetry)


def _space(name, dim=None):
    return tensor.index_space(name, dim)


BUILTINS = {
    # elementary functions
    "sin": api.sin, "cos": api.cos, "tan": api.tan, "exp": api.exp, "log": api.log, "sqrt": api.sqrt,
    "sinh": api.sinh, "cosh": api.cosh, "tanh": api.tanh, "asin": api.asin, "acos": api.acos, "atan": api.atan,
    "gamma": api.gamma, "zeta": api.zeta,
    # algebra
    "expand": lambda e, *a: _deep(lambda x: api.expand(x, *a), e), "together": lambda e, *a: _deep(lambda x: api.together(x, *a), e), "cancel": lambda e, *a: _deep(lambda x: api.cancel(x, *a), e),
    "factor": lambda e, *a: _deep(lambda x: api.factor(x, *a), e), "apart": lambda e, x=None: api.apart(_num(e), x) if x is not None else api.apart(_num(e)),
    "simplify": lambda e: _deep(simplify_full, e),
    "numerator": _builtin("numerator"), "denominator": _builtin("denominator"),
    "collect": lambda e, x: api.collect(_num(e), x, "together"), "coefficient": _coefficient,
    "solve": _solve, "lhs": _lhs, "rhs": _rhs, "zeroForm": lambda eq: calculus._as_zero_form(eq),
    # calculus
    "dsolve": lambda eq, f: calculus.dsolve(eq, f), "eulerLagrange": lambda L, *fs: calculus.euler_lagrange(
        L, fs[0] if len(fs) == 1 else list(fs)),
    "powerRecurrence": _power_recurrence, "limit": lambda e, x, a, d="both": api.limit(_num(e), x, a, d),
    "taylorCoefficient": _taylor_coefficient, "normal": _normal,
    "powerExpand": lambda e: _deep(calculus.power_expand, e),
    "partial": lambda e, node: _partial(e, node), "N": lambda e, d=20: _numeric(e, d),
    "factorial": lambda n: api.number(__import__("math").factorial(_int(n))),
    # trigonometry
    "trigReduce": lambda e: trig.trig_reduce(_num(e)), "trigExpand": lambda e: trig.trig_expand(_num(e)),
    "trigSimplify": lambda e: trig.trig_simplify(_num(e)), "trigToExp": lambda e: trig.trig_to_exp(_num(e)),
    "expToTrig": lambda e: trig.exp_to_trig(_num(e)),
    # metrics in components
    "metric": _metric, "diag": geometry.diag, "matrix": geometry.matrix, "inverse": geometry.inverse,
    "det": lambda m: geometry._det(m) if isinstance(m, list) else m.det(),
    "christoffel": lambda g: g.christoffel(), "riemann": lambda g: g.riemann(), "ricci": lambda g: g.ricci(),
    "ricciScalar": lambda g: g.ricci_scalar(), "einstein": lambda g: g.einstein(),
    "kretschmann": lambda g: g.kretschmann(), "laplacian": lambda g, f: g.laplacian(f),
    "sqrtDet": lambda g: g.sqrt_det(), "geodesics": lambda g, curve: g.geodesic_equations(curve),
    "components": lambda g: g.g,
    # noncommutative algebra
    "comm": lambda a, b: commutator(a, b), "anticomm": lambda a, b: anticommutator(a, b),
    # indexed tensors
    "indexSpace": _space, "tensorHead": _tensor_head,
    "symmetric": lambda n, slots=None: tensor.symmetric(_int(n), None if slots is None else [_int(k) for k in slots]),
    "antisymmetric": lambda n, slots=None: tensor.antisymmetric(_int(n), None if slots is None else [_int(k) for k in slots]),
    "riemannSymmetry": tensor.riemann_symmetry,
    "riemannTensor": lambda L, name="R": tensor.riemann_tensor(L, name),
    "nabla": tensor.covariant_derivative, "covariantDerivative": tensor.covariant_derivative,
    "tensorReduce": lambda e: tensor.tensor_reduce(e), "canonicalize": tensor.canonicalize_indices,
    "metricTensor": lambda L: L.metric, "delta": lambda L: L.delta,
    "leviCivita": lambda L, s: tensor.levi_civita(L, _int(s)),
    "tensorBasis": lambda heads, **kw: tensor.tensor_basis(heads),
    # matrices (lists of rows)
    "dot": lambda a, b: _dot(a, b), "transpose": lambda m: [list(r) for r in zip(*m)],
    "trace": lambda m: api.add(*[m[i][i] for i in range(len(m))]) if m else api.number(0),
    "identity": lambda n: geometry.diag(*([1] * _int(n))),
    # lists
    "length": _length, "map": lambda f, xs: _map(f, xs), "get": _at_key, "first": lambda v: v[0],
    "last": lambda v: v[-1], "flatten": lambda v: [y for x in v for y in (x if isinstance(x, list) else [x])],
}

CONSTANTS = {"I": lambda: api.I, "pi": lambda: api.pi, "E": lambda: api.E, "inf": lambda: api.oo,
             "oo": lambda: api.oo, "true": lambda: True, "false": lambda: False}

_CURRENT = None


# ---------------------------------------------------------------- entry points

def run_text(text: str, out=None, name: str = "<script>", echo: bool = True) -> Interpreter:
    """Runs script text; returns the interpreter (``passed``, ``failed``, ``env``). Unknown
    functions are declared in the default context, as with ``function()``: scripts run in one
    process share those declarations (the command line runs each file in its own process)."""
    global _CURRENT
    it = Interpreter(out, echo)
    _CURRENT = it
    return it.run(text, name)


def run_script(path: str, out=None, echo: bool = True) -> Interpreter:
    """Runs a ``.ws`` file."""
    with open(path, encoding="utf-8") as fh:
        return run_text(fh.read(), out, path, echo)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "run":
        argv = argv[1:]
    if not argv or argv[0] in ("-h", "--help", "help"):
        print(__doc__)
        print("Built-in functions:", ", ".join(sorted(set(BUILTINS) | set(SPECIAL) - set("+-*/^"))))
        return 0
    if len(argv) > 1:
        # Function declarations live in the process's default context, so independent scripts
        # run in separate processes.
        import subprocess
        status = 0
        for path in argv:
            sys.stdout.flush()
            code = subprocess.call([sys.executable, "-m", "wolfsymb", path])
            status = max(status, code)
        return status
    path = argv[0]
    try:
        it = run_script(path)
    except ScriptError as ex:
        sys.stdout.flush()
        print(f"error: {ex}", file=sys.stderr)
        return 2
    summary = f"== {path}: {it.passed} checks passed"
    status = 0
    if it.failed:
        summary += f", {len(it.failed)} FAILED"
        status = 1
    print(summary + f" ({it.elapsed:.1f} s)")
    return status


if __name__ == "__main__":
    sys.exit(main())
