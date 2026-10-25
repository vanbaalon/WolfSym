"""Bounded multi-variable/multi-output numerical programs for offline plots."""

from __future__ import annotations

import cmath
import math
from .. import api
from .._core import Expr
from ..catalogue import function_catalogue

UNARY = {
    "exp",
    "log",
    "sin",
    "cos",
    "tan",
    "sinh",
    "cosh",
    "tanh",
    "asin",
    "acos",
    "atan",
    "asinh",
    "acosh",
    "atanh",
}
ARITY = {
    **{
        op: 1
        for op in UNARY
        | {"re", "im", "conjugate", "abs", "arg", "not", "floor", "ceil", "sign"}
    },
    **{op: 2 for op in ("pow", "lt", "le", "gt", "ge", "eq", "ne", "atan2")},
    "select": 3,
}
VARIADIC = {"add", "mul", "and", "or", "min", "max"}


def compile_program(
    expressions, variables, parameters=(), *, complex=False, _node_map=None
):
    variables = list(variables)
    expressions = list(expressions)
    if not variables or not all(
        isinstance(v, Expr) and v.is_symbol() for v in variables
    ):
        raise ValueError("declare native spatial/parameter variables")
    context = variables[0].context
    declared = {v: api.digest(v) for v in [*variables, *parameters]}
    if (
        len(declared) != len(variables) + len(parameters)
        or any(v.context != context for v in declared)
        or context.characteristic != 0
    ):
        raise ValueError(
            "program symbols must be distinct in one characteristic-zero context"
        )
    catalogue = function_catalogue()
    used_heads = set()
    instructions = []
    memo = {}
    guards = []
    sources = []

    def emit(e, depth=0):
        e = api._as_expr(e, context)
        if e.context != context:
            raise ValueError("mixed expression contexts")
        if e in memo:
            return memo[e]
        if depth > 48 or len(instructions) >= 480:
            raise ValueError("plot program exceeds budget")
        if e in declared:
            node = {"op": "input", "id": declared[e]}
        elif e.kind == "number":
            try:
                value = e.to_python()
            except TypeError:
                value = builtins_complex(
                    float(api.re(e).to_python()), float(api.im(e).to_python())
                )
            real = (
                float(value.real)
                if isinstance(value, builtins_complex)
                else float(value)
            )
            imag = float(value.imag) if isinstance(value, builtins_complex) else 0.0
            if not all(math.isfinite(v) and abs(v) <= 1e100 for v in (real, imag)) or (
                imag and not complex
            ):
                raise ValueError("unsupported numeric domain")
            node = {
                "op": "number",
                "value": [real, imag],
                "exact": api.to_text(e, "core"),
            }
        elif e.kind == "constant":
            name = api.to_text(e, "core")
            values = {"pi": math.pi, "E": math.e, "EulerGamma": 0.5772156649015329}
            if name not in values:
                raise ValueError("unsupported constant: " + name)
            node = {"op": "number", "value": [values[name], 0], "exact": name}
        elif e.kind in ("add", "mul", "pow", "call"):
            op = e.head.name if e.kind == "call" else e.kind
            if e.kind == "call":
                reserved_variadic = op in (
                    "and",
                    "or",
                    "piecewise",
                    "min",
                    "max",
                ) and e.head == api.function(op, -1, context)
                supported = UNARY | {
                    "re",
                    "im",
                    "conjugate",
                    "abs",
                    "arg",
                    "atan2",
                    "floor",
                    "ceil",
                    "sign",
                    "min",
                    "max",
                    "lt",
                    "le",
                    "eq",
                    "ne",
                    "not",
                    "and",
                    "or",
                    "true",
                    "false",
                    "piecewise",
                }
                if op not in supported or not (e.head.is_builtin or reserved_variadic):
                    info = catalogue.get(op, {}) if e.head.is_builtin else {}
                    suffix = (
                        "; implemented in the core, but browser lowering is unavailable"
                        if any(
                            info.get("evaluators", {}).get(k)
                            for k in ("arb_real", "arb_complex")
                        )
                        else ""
                    )
                    raise ValueError("no offline plot evaluator for " + op + suffix)
                used_heads.add(op)
                if op in ("true", "false"):
                    node = {
                        "op": "number",
                        "value": [int(op == "true"), 0],
                        "exact": op,
                    }
                elif op == "piecewise":
                    args = [emit(a, depth + 1) for a in e.args]
                    result = args[-1]
                    for i in range(len(args) - 3, -1, -2):
                        instructions.append(
                            {"op": "select", "args": [args[i + 1], args[i], result]}
                        )
                        result = len(instructions) - 1
                    memo[e] = result
                    return result
                else:
                    node = {"op": op, "args": [emit(a, depth + 1) for a in e.args]}
            else:
                node = {"op": op, "args": [emit(a, depth + 1) for a in e.args]}
        else:
            raise ValueError("undeclared/unsupported expression: " + api.to_text(e))
        index = len(instructions)
        instructions.append(node)
        memo[e] = index
        if e.kind == "pow" and e.args[1].kind == "number":
            try:
                power = e.args[1].to_python()
            except TypeError:
                power = builtins_complex(
                    float(api.re(e.args[1]).to_python()),
                    float(api.im(e.args[1]).to_python()),
                )
            if not isinstance(power, builtins_complex):
                if power < 0:
                    guards.append(
                        {"node": node["args"][0], "kind": "nonzero", "owner": index}
                    )
                if not complex and getattr(power, "denominator", 1) != 1:
                    guards.append(
                        {"node": node["args"][0], "kind": "nonnegative", "owner": index}
                    )
        elif e.kind == "call" and e.head.name == "log" and not complex:
            guards.append({"node": node["args"][0], "kind": "positive", "owner": index})
        return index

    outputs = []
    for expression in expressions:
        e = api._as_expr(expression, context)
        outputs.append(emit(e))
        sources.append(
            {
                "expression": api.to_text(e, "core"),
                "latex": api.latex(e),
                "expression_hash": api.digest(e),
                "context_hash": context.id,
                "symbols": [
                    {"id": api.digest(v), "name": v.name, "assumptions": v.assumptions}
                    for v in sorted(api.free_symbols(e), key=api.digest)
                ],
            }
        )
    if _node_map is not None:
        _node_map.update(memo)
    return {
        "function_semantics": [
            {
                "head": name,
                "arity": catalogue[name]["arity"],
                "domain": catalogue[name]["domain"],
                "branch": catalogue[name]["branch"],
                "trust": catalogue[name]["trust"],
                "native_evaluators": catalogue[name]["evaluators"],
                "browser_evaluator": "float64",
            }
            for name in sorted(used_heads)
            if name in catalogue
        ],
        "dtype": "complex" if complex else "real",
        "instructions": instructions,
        "outputs": outputs,
        "variables": [
            {"id": declared[v], "name": v.name, "latex": api.latex(v)}
            for v in variables
        ],
        "guards": guards,
        "sources": sources,
        "branch": "principal; negative real axis approached from +i0",
    }


builtins_complex = complex


def validate_program(program, parameter_ids):
    if isinstance(program,dict) and program.get("backend","javascript") not in ("javascript","wasm"):
        raise ValueError("unsupported numeric backend")
    if not isinstance(program, dict) or program.get("dtype") not in ("real", "complex"):
        raise ValueError("invalid numerical program")
    variables = program["variables"]
    instructions = program["instructions"]
    outputs = program["outputs"]
    if (
        not isinstance(variables, list)
        or not 1 <= len(variables) <= 3
        or not isinstance(instructions, list)
        or not 1 <= len(instructions) <= 512
    ):
        raise ValueError("program budget")
    from .spec import _text, _finite

    ids = set(parameter_ids)
    for v in variables:
        for k in ("id", "name", "latex"):
            _text(v[k], 128 if k == "id" else 4096)
        if v["id"] in ids:
            raise ValueError("duplicate numerical input")
        ids.add(v["id"])
    depths = []
    for i, node in enumerate(instructions):
        op = node["op"]
        args = node.get("args", [])
        if (
            not isinstance(args, list)
            or len(args) > 64
            or any(type(a) is not int or not 0 <= a < i for a in args)
        ):
            raise ValueError("invalid program references")
        if op == "number":
            value = node["value"]
            if not isinstance(value, list) or len(value) != 2 or args:
                raise ValueError("invalid complex number")
            for v in value:
                _finite(v)
            if program["dtype"] == "real" and value[1] != 0:
                raise ValueError("complex literal in real program")
        elif op == "input":
            if node["id"] not in ids or args:
                raise ValueError("unknown numerical input")
        elif op in VARIADIC:
            if not args:
                raise ValueError("empty operator")
        elif op not in ARITY or len(args) != ARITY[op]:
            raise ValueError("unsupported numerical operator")
        depths.append(1 + max((depths[a] for a in args), default=0))
        if depths[-1] > 64:
            raise ValueError("program depth exceeded")
    if (
        not isinstance(outputs, list)
        or not 1 <= len(outputs) <= 8
        or any(type(i) is not int or not 0 <= i < len(instructions) for i in outputs)
    ):
        raise ValueError("invalid program outputs")
    if (
        not isinstance(program["sources"], list)
        or not 1 <= len(program["sources"]) <= 8
    ):
        raise ValueError("missing numerical sources")
    for source in program["sources"]:
        for key in ("expression", "latex", "expression_hash", "context_hash"):
            _text(source[key])
    if not isinstance(program["guards"], list) or len(program["guards"]) > 64:
        raise ValueError("guard budget")
    for guard in program["guards"]:
        if "owner" in guard and (
            type(guard["owner"]) is not int
            or not 0 <= guard["owner"] < len(instructions)
        ):
            raise ValueError("invalid guard owner")
        if (
            guard["kind"] not in ("nonzero", "positive", "nonnegative")
            or type(guard["node"]) is not int
            or not 0 <= guard["node"] < len(instructions)
        ):
            raise ValueError("invalid numerical guard")
    _text(program["branch"])


def evaluate_program(program, values):
    """Creation-time range estimates only; browser executes the retained program."""
    cache = {}

    def at(i):
        if i in cache:
            return cache[i]
        node = program["instructions"][i]
        op = node["op"]
        args = node.get("args", [])
        if op == "number":
            v = builtins_complex(*node["value"])
        elif op == "input":
            v = builtins_complex(values[node["id"]])
        elif op in ("and", "or"):
            unknown = False
            v = 1 if op == "and" else 0
            for arg in args:
                try:
                    value = at(arg)
                    if value.imag:
                        raise ValueError("nonreal Boolean")
                    truth = value.real != 0
                except (ValueError, OverflowError, ZeroDivisionError):
                    unknown = True
                    continue
                if (op == "and" and not truth) or (op == "or" and truth):
                    v = int(truth)
                    unknown = False
                    break
            if unknown:
                raise ValueError("undecided Boolean")
        elif op == "select":
            v = at(args[1] if at(args[0]).real else args[2])
        else:
            a = [at(j) for j in args]
            if op == "add":
                v = sum(a)
            elif op == "mul":
                v = math.prod(a)
            elif op == "pow":
                v = a[0] ** a[1]
            elif op in UNARY:
                v = getattr(cmath, op)(a[0])
            elif op == "re":
                v = a[0].real
            elif op == "im":
                v = a[0].imag
            elif op == "conjugate":
                v = a[0].conjugate()
            elif op == "abs":
                v = abs(a[0])
            elif op == "arg":
                v = cmath.phase(a[0]) if a[0] else float("nan")
            elif op == "atan2":
                v = (
                    math.atan2(a[0].real, a[1].real)
                    if any(a) and not any(z.imag for z in a)
                    else float("nan")
                )
            elif op in ("floor", "ceil"):
                v = getattr(math, op)(a[0].real) if not a[0].imag else float("nan")
            elif op == "sign":
                v = (a[0].real > 0) - (a[0].real < 0) if not a[0].imag else float("nan")
            elif op in ("min", "max"):
                v = (
                    getattr(__import__("builtins"), op)(z.real for z in a)
                    if not any(z.imag for z in a)
                    else float("nan")
                )
            elif op == "not":
                v = not a[0].real
            elif op in ("lt", "le", "gt", "ge", "eq", "ne"):
                if op not in ("eq", "ne") and any(z.imag for z in a):
                    raise ValueError("ordered complex predicate")
                v = {
                    "lt": lambda: a[0].real < a[1].real,
                    "le": lambda: a[0].real <= a[1].real,
                    "gt": lambda: a[0].real > a[1].real,
                    "ge": lambda: a[0].real >= a[1].real,
                    "eq": lambda: a[0] == a[1],
                    "ne": lambda: a[0] != a[1],
                }[op]()
            else:
                raise ValueError("unsupported creation-time operator")
        v = builtins_complex(v)
        if (
            not math.isfinite(v.real)
            or not math.isfinite(v.imag)
            or (program["dtype"] == "real" and abs(v.imag) > 1e-12)
        ):
            raise ValueError("invalid value")
        cache[i] = v
        return v

    try:
        outputs = [at(i) for i in program["outputs"]]
        for guard in program["guards"]:
            v = (
                cache.get(guard["node"], 1)
                if guard.get("owner") is None or guard["owner"] in cache
                else 1
            )
            if (
                (guard["kind"] == "nonzero" and not v)
                or (guard["kind"] == "positive" and (v.imag or v.real <= 0))
                or (guard["kind"] == "nonnegative" and (v.imag or v.real < 0))
            ):
                return None
        return outputs
    except (ValueError, OverflowError, ZeroDivisionError):
        return None


def function_support():
    """Native catalogue plus graphics-owned browser Float64 coverage by stable head name."""
    supported = UNARY | {
        "re",
        "im",
        "conjugate",
        "abs",
        "arg",
        "atan2",
        "floor",
        "ceil",
        "sign",
        "min",
        "max",
        "lt",
        "le",
        "eq",
        "ne",
        "not",
        "and",
        "or",
        "true",
        "false",
        "piecewise",
    }
    return {
        name: {**entry, "browser_float64": name in supported}
        for name, entry in function_catalogue().items()
    }
