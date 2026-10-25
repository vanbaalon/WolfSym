"""WolfSymb DAG -> allowlisted numeric instructions. Never parses display text."""
from __future__ import annotations

import math
from .. import api
from .._core import Expr

FUNCTIONS = {'sin', 'cos', 'tan', 'exp', 'log', 'abs', 'asin', 'acos', 'atan',
             'sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh'}


def compile_curve(expr, variable, inputs):
    expr = api._as_expr(expr, variable.context)
    if expr.context != variable.context or expr.context.characteristic != 0:
        raise ValueError('graphics require a shared characteristic-zero context')
    nodes, memo, guards = [], {}, []

    def emit(e, depth=0):
        if e in memo:
            return memo[e]
        if depth > 48 or len(nodes) >= 480:
            raise ValueError('expression exceeds browser evaluator budget')
        kind = e.kind
        if kind == 'number':
            value = float(e.to_python())
            if not math.isfinite(value) or abs(value) > 1e100:
                raise ValueError('number outside browser float64 range')
            node = {'op': 'number', 'value': value, 'exact': api.to_text(e, 'core')}
        elif e in inputs:
            node = {'op': 'input', 'id': inputs[e]}
        elif kind == 'constant':
            name = api.to_text(e, 'core')
            if name not in ('pi', 'E', 'EulerGamma'):
                raise ValueError(f'unsupported real constant: {name}')
            node = {'op': 'number', 'value': {'pi': math.pi, 'E': math.e, 'EulerGamma': 0.5772156649015329}[name], 'exact': name}
        elif kind in ('add', 'mul', 'pow', 'call'):
            op = e.head.name if kind == 'call' else kind
            if kind == 'call' and (not e.head.is_builtin or op not in FUNCTIONS):
                from ..catalogue import function_catalogue
                entry=function_catalogue().get(op,{}) if e.head.is_builtin else {}
                native=any(entry.get('evaluators',{}).get(k) for k in ('arb_real','arb_complex'))
                suffix='; available in the core, but browser lowering is unavailable' if native else ''
                raise ValueError(f'no kernel-free evaluator for {op}'+suffix)
            args = list(e.args)
            refs = [emit(a, depth+1) for a in args]
            node = {'op': op, 'args': refs}
        else:
            raise ValueError(f'undeclared or unsupported expression: {api.to_text(e)}')
        idx = len(nodes)
        nodes.append(node); memo[e] = idx
        if kind == 'pow' and e.args[1].kind == 'number':
            power = e.args[1].to_python()
            if power < 0:
                guards.append((e.args[0], 'nonzero'))
            if getattr(power, 'denominator', 1) != 1:
                guards.append((e.args[0], 'nonnegative'))
        elif kind == 'call' and e.head.name == 'log':
            guards.append((e.args[0], 'positive'))
        elif kind == 'call' and e.head.name == 'tan':
            guards.append((api.cos(e.args[0]), 'nonzero'))
        return idx

    output = emit(expr)
    # Affine guards get a parameter-dependent root expression. Other guards
    # remain explicit predicates; completeness is never claimed.
    def affine(e, depth=0):
        if depth > 48:
            return None
        if e == variable:
            return api.number(0, context=e.context), api.number(1, context=e.context)
        if variable not in api.free_symbols(e):
            return e, api.number(0, context=e.context)
        if e.kind == 'add':
            pairs = [affine(a, depth+1) for a in e.args]
            if any(p is None for p in pairs):
                return None
            return sum(p[0] for p in pairs), sum(p[1] for p in pairs)
        if e.kind == 'mul':
            c, slope = api.number(1, context=e.context), api.number(0, context=e.context)
            for a in e.args:
                p = affine(a, depth+1)
                if p is None or (slope != 0 and p[1] != 0):
                    return None
                c, slope = c*p[0], slope*p[0]+c*p[1]
            return c, slope
        return None

    domain_guards = []
    # emit() may discover guards while compiling roots; only inspect original guards.
    for base, kind in list(guards):
        root = None
        p = affine(base)
        if p is not None and p[1] != 0:
            root = emit(-p[0]/p[1])
        domain_guards.append({'node': emit(base), 'kind': kind, 'root': root})
    return {
        'program': nodes, 'output': output, 'guards': domain_guards,
        'source': {
            'expression': api.to_text(expr, 'core'), 'latex': api.latex(expr),
            'expression_hash': api.digest(expr), 'context_hash': expr.context.id,
            'context': {'characteristic': expr.context.characteristic, 'conventions': dict(expr.context.conventions)},
            'symbols': [{'id': api.digest(s), 'name': s.name, 'assumptions': s.assumptions}
                        for s in sorted(api.free_symbols(expr), key=api.digest)],
        },
    }
