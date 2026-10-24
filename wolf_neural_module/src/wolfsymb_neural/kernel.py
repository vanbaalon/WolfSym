"""The sole import boundary to the independently installed parent package."""

import base64
import hashlib
from math import gcd,lcm
from functools import lru_cache
from fractions import Fraction
from pathlib import Path

import wolfsymb as ws

from .errors import ResourceLimit, UnsupportedFragment


def parse(text, dialect="surface"):
    return ws.parse(text, dialect=dialect)


def text(expr):
    return ws.to_text(expr, "surface")


def fullform(expr):
    return ws.to_mathematica(expr, full_form=True)


def core_text(expr):
    return ws.to_text(expr, "core")


def canonical_rational(expr):
    return ws.cancel(expr)


def differentiate(expr, variable, order=1):
    return ws.diff(expr, variable, order)


def series_coefficient(expr, variable, order):
    return ws.series(expr, variable, point=0, order=order).coefficient(order)


def jacobian_entry(expr, variable):
    return ws.jacobian([expr], [variable])[0][0]


@lru_cache(maxsize=1)
def provenance():
    return {"version": version(), "api_sha256": hashlib.sha256(Path(ws.api.__file__).read_bytes()).hexdigest(),
            "binary_sha256": hashlib.sha256(Path(ws._core.__file__).read_bytes()).hexdigest()}


def encode(expr):
    return base64.b64encode(ws.serialize(expr)).decode("ascii")


def decode(encoded, max_bytes=4 << 20):
    if not isinstance(encoded, str) or len(encoded) > 4 * ((max_bytes + 2) // 3):
        raise ValueError("invalid or oversized expression encoding")
    raw = base64.b64decode(encoded, validate=True)
    return ws.deserialize(raw, max_bytes=max_bytes)


def digest(expr):
    # CBOR includes characteristic, conventions and symbol assumption bits.
    return hashlib.sha256(ws.serialize(expr)).hexdigest()


def equivalent(a, b):
    evidence = ws.equivalent(a, b, evidence=True)
    # The newer parent names its exact kernel proof "certified". Preserve
    # the module's versioned "exact" operation status; this does not certify
    # a garden shard, learned policy, or independently sampled check.
    if evidence.get('value') is True and evidence.get('trust') == 'certified':
        evidence = {**evidence, 'trust': 'exact'}
    return evidence


def apply_operation(expr, operation, *, max_terms):
    if operation == "expand":
        return ws.expand(expr, max_terms=max_terms)
    if operation == "factor":
        return ws.factor(expr)
    if operation == "cancel":
        return ws.cancel(expr)
    if operation == "together":
        return ws.together(expr)
    raise ValueError(f"unsupported operation: {operation}")


def replace(expr, target, value):
    return ws.replace(expr, target, value)


def operation_error_types():
    return (ws.errors.UnsupportedDomainError, ws.errors.ExpansionBudgetExceeded)


def node_stats(expr):
    # Avoid describe(): it also renders the entire expression to make a preview.
    return ws._core.node_stats(expr)


def form_satisfied(expr, goal):
    return goal.required_form is None or expr == ws.factor(ws.cancel(expr))


def factor_content(expr):
    """Extract numerical and symbol-monomial content of this sum only."""
    if expr.kind!='add': return expr
    common=None; numerator=0; denominator=1; leading=None
    for term in expr.args:
        coefficient=Fraction(1); powers={}
        for factor in (term.args if term.kind=='mul' else (term,)):
            if factor.kind=='number': coefficient*=rational_value(factor)
            elif factor.kind=='symbol': powers[factor]=1
            elif factor.kind=='pow' and factor.args[0].kind=='symbol':
                powers[factor.args[0]]=int(rational_value(factor.args[1]))
        numerator=gcd(numerator,coefficient.numerator)
        denominator=lcm(denominator,coefficient.denominator)
        if leading is None and term.kind!='number': leading=coefficient
        common=powers if common is None else {base:min(power,powers[base]) for base,power in common.items() if base in powers}
    content=Fraction(numerator,denominator)
    if leading is not None and leading<0: content=-content
    divisor=ws.number(content,context=expr.context)
    for base,power in (common or {}).items(): divisor*=base**power
    if divisor==1: return expr
    return divisor*sum(term/divisor for term in expr.args)


def polynomial_degree(expr, variable, maximum, *, nodes=None, deadline=None):
    """Structural polynomial eligibility, without expansion or cancellation."""
    from .contracts import Budget
    if variable.context != expr.context or variable.kind != 'symbol':
        raise UnsupportedFragment('Horner requires a symbol in the target context')
    nodes = nodes if nodes is not None else validate(expr, Budget())
    degrees = {}
    for node in nodes:
        if deadline:
            deadline()
        if node == variable:
            degree = 1
        elif node.kind == 'add':
            degree = max((degrees[c] for c in node.args), default=0)
        elif node.kind == 'mul':
            degree = sum(degrees[c] for c in node.args)
        elif node.kind == 'pow':
            base, exponent = node.args
            power = int(rational_value(exponent))
            if degrees[base] and power < 0:
                raise UnsupportedFragment('Horner requires polynomial dependence on its variable')
            degree = degrees[base] * max(0, power)
        else:
            degree = 0
        if degree > maximum:
            raise ResourceLimit('Horner degree exceeds max_power')
        degrees[node] = degree
    return degrees[expr]


def horner(expr, variable, *, max_terms=10_000, max_degree=256, budget=None, deadline=None):
    """Bounded sparse Horner form over rational functions in other symbols."""
    from .contracts import Budget
    budget = budget or Budget(max_terms=max_terms, max_power=max_degree)
    max_terms = min(max_terms, budget.max_terms)
    max_degree = min(max_degree, budget.max_power)
    nodes = validate(expr, budget, deadline)
    polynomial_degree(expr, variable, max_degree, nodes=nodes, deadline=deadline)
    if variable not in nodes:
        raise ValueError('variable is absent from target')
    expanded = ws.expand(expr, max_terms=max_terms)
    terms = expanded.args if expanded.kind == 'add' else (expanded,)
    if len(terms) > max_terms:
        raise ResourceLimit('Horner expansion exceeds max_terms')
    groups = {}
    for term in terms:
        if deadline:
            deadline()
        degree, rest = 0, ws.number(1, context=expr.context)
        for factor in (term.args if term.kind == 'mul' else (term,)):
            if factor == variable:
                degree += 1
            elif factor.kind == 'pow' and factor.args[0] == variable:
                degree += int(rational_value(factor.args[1]))
            else:
                rest *= factor
        groups.setdefault(degree, []).append(rest)
    powers = sorted(groups, reverse=True)
    coefficients = {k: sum(v, ws.number(0, context=expr.context)) for k, v in groups.items()}
    previous = powers[0]
    result = coefficients[previous]
    for power in powers[1:]:
        if deadline:
            deadline()
        result = result * variable ** (previous - power) + coefficients[power]
        previous = power
    result *= variable ** previous
    validate(result, budget, deadline)
    return result


def transform(expr, operation, arguments, max_terms, *, max_degree=256, budget=None, deadline=None):
    if operation in {"factor", "cancel", "together", "expand"}:
        return apply_operation(expr, operation, max_terms=max_terms)
    if operation == "factor_content":
        return factor_content(expr)
    if operation == "merge_terms":
        if expr.kind != "add" or max(arguments.subset) >= len(expr.args):
            raise ValueError("subset is outside the target sum")
        return ws.merge_terms(expr, arguments.subset, "together")
    if operation in {"num", "den"}:
        numerator, denominator = ws.fraction(expr)
        value = numerator if operation == "num" else denominator
        value = transform(value, arguments.inner_op, type(arguments)(), max_terms)
        return value / denominator if operation == "num" else numerator / value
    variables = {digest(symbol): symbol for symbol in symbols(expr)}
    if arguments.variable not in variables:
        raise ValueError("variable is absent from target")
    variable = variables[arguments.variable]
    if operation == "collect":
        return ws.collect(expr, variable, coeff_transform=arguments.coeff_op)
    if operation == "apart":
        return ws.apart(expr, variable)
    if operation == "horner":
        return horner(expr, variable, max_terms=max_terms, max_degree=max_degree, budget=budget, deadline=deadline)
    raise ValueError("unsupported transformation")


def term_count(expr):
    return ws.term_count(expr)


def symbols(expr):
    return sorted(ws.free_symbols(expr), key=lambda s: (s.name, s.assumptions))


def rational_value(expr):
    try:
        return Fraction(expr.to_python())
    except TypeError as error:
        raise UnsupportedFragment("this increment supports real rational coefficients only") from error


def postorder(expr, budget, deadline=None):
    """Bounded DAG traversal through args (includes stored scalar coefficients)."""
    seen, output, active = set(), [], set()
    stack = [(expr, False, 0)]
    while stack:
        if deadline:
            deadline()
        node, done, depth = stack.pop()
        if node in seen:
            continue
        if depth > 256:
            raise ResourceLimit("expression depth exceeds 256")
        if done:
            active.discard(node)
            seen.add(node)
            output.append(node)
            continue
        if node in active:
            raise UnsupportedFragment("cyclic expression")
        if len(seen) + len(active) >= budget.max_nodes:
            raise ResourceLimit("expression exceeds max_nodes")
        active.add(node)
        stack.append((node, True, depth))
        stack.extend((child, False, depth + 1) for child in reversed(node.args))
    return output


def validate(expr, budget, deadline=None):
    if not isinstance(expr, ws.Expr):
        raise TypeError("expected a WolfSymb Expr")
    if expr.context.characteristic != 0:
        raise UnsupportedFragment("only characteristic zero is supported")
    nodes = postorder(expr, budget, deadline)
    for node in nodes:
        if deadline:
            deadline()
        if node.kind == "number":
            value = rational_value(node)
            if max(value.numerator.bit_length(), value.denominator.bit_length()) > budget.max_coefficient_bits:
                raise ResourceLimit("coefficient exceeds max_coefficient_bits")
        elif node.kind == "pow":
            exponent = node.args[1]
            if exponent.kind != "number":
                raise UnsupportedFragment("only integer powers are supported")
            power = rational_value(exponent)
            if power.denominator != 1:
                raise UnsupportedFragment("only integer powers are supported")
            if abs(power) > budget.max_power:
                raise ResourceLimit("exponent exceeds max_power")
        elif node.kind not in {"symbol", "add", "mul"}:
            raise UnsupportedFragment(f"unsupported rational-function node: {node.kind}")
    return nodes


def conditions(expr, budget):
    """Retain denominator definedness before any macro-operation can erase it."""
    result = {}
    for node in validate(expr, budget):
        if node.kind == "pow" and rational_value(node.args[1]) < 0:
            base = node.args[0]
            if base.kind != "number":
                key = digest(base)
                result[key] = {"kind": "nonzero", "expression": text(base),
                               "expression_cbor": encode(base), "digest": key}
    return tuple(result[key] for key in sorted(result))


def domain_implied(before,after,budget,conditions=(),deadline=None):
    """Prove new denominator guards from the recorded rational input domain.

    Repeated polynomial GCD removes factors supported by known nonzero
    numerators. Agreement at sample points cannot establish this implication.
    Failure or resource exhaustion never admits a more restrictive endpoint.
    """
    allowed={c['digest']:decode(c['expression_cbor']) for c in conditions}
    allowed.update((c['digest'],decode(c['expression_cbor'])) for c in globals()['conditions'](before,budget))
    required=globals()['conditions'](after,budget)
    numerators=None
    for c in required:
        if deadline:deadline()
        if c['digest'] in allowed:continue
        remaining=ws.fraction(ws.cancel(decode(c['expression_cbor'])))[0]
        if remaining==0:return False
        if numerators is None:numerators=[ws.fraction(ws.cancel(g))[0] for g in allowed.values()]
        for known in numerators:
            for _ in range(budget.max_nodes):
                if deadline:deadline()
                if not symbols(remaining):break
                common=ws.gcd_poly(remaining,known)
                if not symbols(common):break
                remaining=ws.cancel(remaining/common)
                validate(remaining,budget,deadline)
            else:raise ResourceLimit('domain implication degree bound')
            if not symbols(remaining):break
        if symbols(remaining) or remaining==0:return False
    return True


def version():
    return ws.__version__


def capability_report():
    required = ("parse", "serialize", "deserialize", "replace", "equivalent", "expand",
                "cancel", "together", "factor", "free_symbols", "to_mathematica")
    capabilities = {name: callable(getattr(ws, name, None)) for name in required}
    capabilities["_core.node_stats"] = callable(getattr(ws._core, "node_stats", None))
    capabilities["Expr.to_python"] = callable(getattr(ws.Expr, "to_python", None))
    smoke = False
    if all(capabilities.values()):
        x = ws.symbol("wsnSmokeX")
        smoke = ws.equivalent(ws.cancel((x**2 - 1)/(x - 1)), x + 1) is True
    return {"version": version(), "capabilities": capabilities, "smoke_passed": smoke,
            "available": all(capabilities.values()) and smoke}
