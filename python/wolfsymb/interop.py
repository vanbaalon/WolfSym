"""Interchange with SymPy and FORM (V1 milestone M5).

* ``to_sympy(e)`` and ``from_sympy(s)`` convert expressions (numbers,
  symbols, constants, sums, products, powers, the built-in functions, user
  functions and their derivatives).
* ``to_form(e)`` writes a FORM program (declarations and ``Local F = ...;``)
  and ``from_form(text)`` reads FORM output. FORM's ``i_`` and ``pi_`` map to
  ``I`` and ``pi``; functions are declared as commuting functions.
"""

from __future__ import annotations

import re
from fractions import Fraction

from . import _core
from ._core import Expr

__all__ = ["to_sympy", "from_sympy", "to_form", "from_form"]

_TO_SYMPY = {
    "exp": "exp", "log": "log", "sin": "sin", "cos": "cos", "tan": "tan", "sinh": "sinh", "cosh": "cosh",
    "tanh": "tanh", "asin": "asin", "acos": "acos", "atan": "atan", "asinh": "asinh", "acosh": "acosh",
    "atanh": "atanh", "Gamma": "gamma", "zeta": "zeta", "polygamma": "polygamma", "stieltjesGamma": "stieltjes",
    # complex parts, real helpers and special functions (same conventions in SymPy)
    "re": "re", "im": "im", "conjugate": "conjugate", "abs": "Abs", "arg": "arg", "atan2": "atan2",
    "floor": "floor", "ceil": "ceiling", "sign": "sign", "erf": "erf", "erfc": "erfc",
    "besselJ": "besselj", "besselY": "bessely", "besselI": "besseli", "besselK": "besselk",
    "airyAi": "airyai", "airyBi": "airybi", "airyAiPrime": "airyaiprime", "airyBiPrime": "airybiprime",
    "ellipticK": "elliptic_k", "ellipticE": "elliptic_e", "expIntegralEi": "Ei", "expIntegralE": "expint",
    "ellipticF": "elliptic_f", "ellipticPi": "elliptic_pi",  # parameter m, as Mathematica
    "sinIntegral": "Si", "cosIntegral": "Ci", "sinhIntegral": "Shi", "coshIntegral": "Chi", "logIntegral": "li",
    "erfi": "erfi", "fresnelS": "fresnels", "fresnelC": "fresnelc", "polyLog": "polylog",
    "legendreP": "legendre", "legendreQ": "legendre_q",
    "sec": "sec", "csc": "csc", "cot": "cot", "sech": "sech", "csch": "csch", "coth": "coth",
}
_FROM_SYMPY = {v: k for k, v in _TO_SYMPY.items()}


def _hyper_parts(name, args):
    """(upper, lower, z, regularized) of a hypergeometric head (SymPy arguments), or None."""
    reg = name.endswith("Regularized")
    base = name[:-len("Regularized")] if reg else name
    if base == "hypergeometricPFQ":
        p, q = int(args[0]), int(args[1])
        return list(args[2:2 + p]), list(args[2 + p:-1]), args[-1], reg
    shape = {"hypergeometric0F1": (0, 1), "hypergeometric1F1": (1, 1), "hypergeometric2F1": (2, 1)}.get(base)
    if shape is None:
        return None
    p = shape[0]
    return list(args[:p]), list(args[p:-1]), args[-1], reg
# round (ties to even), truncate and fractionalPart (x - truncate x) have no SymPy function with the same
# convention: they travel as undefined functions of those names.
_RELATIONS = {"lt": "StrictLessThan", "le": "LessThan", "eq": "Equality", "ne": "Unequality"}


def to_sympy(e: Expr):
    """The expression as a SymPy expression."""
    import sympy as sp

    memo = {}

    def conv(n: Expr):
        if n in memo:
            return memo[n]
        k = n.kind
        if k == "number":
            try:
                v = n.to_python()
            except TypeError:  # a Gaussian rational: re + im*I
                v = None
            if v is None:
                r = sp.sympify(_core.to_text(n, "surface").replace(" ", ""))
            elif isinstance(v, Fraction):
                r = sp.Rational(v.numerator, v.denominator)
            else:
                r = sp.Integer(v)
        elif k == "symbol":
            r = sp.Symbol(n.name)
        elif k == "constant":
            r = {"pi": sp.pi, "EulerGamma": sp.EulerGamma, "Catalan": sp.Catalan}[_core.to_text(n, "surface")]
        elif k == "add":
            r = sp.Add(*[conv(a) for a in n.args])
        elif k == "mul":
            r = sp.Mul(*[conv(a) for a in n.args])
        elif k == "pow":
            b, ex = n.args
            r = sp.Pow(conv(b), conv(ex))
        elif k == "call":
            h = n.head
            args = [conv(a) for a in n.args]
            if h.orders:  # derivative of a user function, at its arguments
                dummies = [sp.Dummy(f"xi{i}") for i in range(len(args))]
                base = sp.Function(h.name)(*dummies)
                spec = [(d, o) for d, o in zip(dummies, h.orders) if o]
                r = sp.Subs(sp.Derivative(base, *spec), dummies, args)
                if all(a.is_Symbol for a in args) and len(set(args)) == len(args):
                    r = r.doit()
            elif h.is_builtin and h.name in _RELATIONS:
                r = getattr(sp, _RELATIONS[h.name])(*args, evaluate=False)
            elif h.is_builtin and h.name in ("true", "false", "not", "unitStep"):
                r = {"true": lambda: sp.true, "false": lambda: sp.false, "not": lambda: sp.Not(*args),
                     "unitStep": lambda: sp.Heaviside(args[0], 1)}[h.name]()
            elif h.name.startswith("hypergeometric") and h.name != "hypergeometricU" and _hyper_parts(h.name, args):
                up, lo, z, reg = _hyper_parts(h.name, args)  # SymPy hyper (HG-02); regularized / prod gamma(b)
                r = sp.hyper(up, lo, z)
                if reg:
                    r = r / sp.Mul(*[sp.gamma(b) for b in lo])
            elif h.is_builtin and h.name in _TO_SYMPY:
                r = getattr(sp, _TO_SYMPY[h.name])(*args)
            elif h.name in ("and", "or", "min", "max"):
                r = {"and": sp.And, "or": sp.Or, "min": sp.Min, "max": sp.Max}[h.name](*args)
            elif h.name == "piecewise":
                pairs = [(args[i], args[i + 1]) for i in range(0, len(args) - 1, 2)]
                r = sp.Piecewise(*pairs, (args[-1], True))
            elif h.name == "ncmul":
                r = sp.Mul(*[sp.Symbol(str(a), commutative=False) for a in args])
            else:
                r = sp.Function(h.name)(*args)
        else:
            raise ValueError(f"to_sympy: unsupported node kind {k}")
        memo[n] = r
        return r

    return conv(e)


def from_sympy(s, context=None) -> Expr:
    """A SymPy expression as a WolfSymb expression (floats are rejected)."""
    import sympy as sp

    from . import api

    def conv(t):
        if t.is_Integer:
            return api.number(int(t), context)
        if t.is_Rational:
            return api.rational(int(t.p), int(t.q), context)
        if t.is_Float:
            from .errors import ExactnessError
            raise ExactnessError("from_sympy: floating-point numbers are not exact; use Rational")
        if t is sp.I:
            return api.I
        if t is sp.pi:
            return api.pi
        if t is sp.E:
            return api.E
        if t is sp.EulerGamma:
            return api.EulerGamma
        if t is sp.Catalan:
            return api.Catalan
        if t.is_Symbol:
            return api.symbol(t.name, context)
        if t.is_Add:
            return api.add(*[conv(a) for a in t.args], context=context)
        if t.is_Mul:
            return api.mul(*[conv(a) for a in t.args], context=context)
        if t.is_Pow:
            return conv(t.base) ** conv(t.exp)
        if isinstance(t, sp.Subs):
            inner = conv(t.expr)
            return _core.substitute(inner, [(conv(v), conv(p)) for v, p in zip(t.variables, t.point)])
        if isinstance(t, sp.Derivative):
            e = conv(t.expr)
            for v, k in t.variable_count:
                e = api.diff(e, conv(v), int(k))
            return e
        if isinstance(t, sp.core.function.AppliedUndef):
            f = api.function(t.func.__name__, len(t.args), context)
            return f(*[conv(a) for a in t.args])
        if t is sp.true or t is sp.false:
            return api.true if t is sp.true else api.false
        if isinstance(t, sp.Piecewise):
            pairs, default = [], api.number(0, context)
            for v, c in t.args:
                if c is sp.true:
                    default = conv(v)
                    break
                pairs.append((conv(v), conv(c)))
            return api.piecewise(pairs, default=default)
        if isinstance(t, (sp.And, sp.Or)):
            return (api.and_ if isinstance(t, sp.And) else api.or_)(*[conv(a) for a in t.args])
        if isinstance(t, sp.Not):
            return api.not_(conv(t.args[0]))
        if isinstance(t, (sp.Min, sp.Max)):
            return (api.minimum if isinstance(t, sp.Min) else api.maximum)(*[conv(a) for a in t.args])
        if isinstance(t, sp.Heaviside) and (len(t.args) == 1 or t.args[1] == 1):
            return api.unitStep(conv(t.args[0]))
        rel = {sp.StrictLessThan: api.lt, sp.LessThan: api.le, sp.StrictGreaterThan: api.gt,
               sp.GreaterThan: api.ge, sp.Equality: api.eq, sp.Unequality: api.ne}.get(type(t))
        if rel is not None:
            return rel(conv(t.lhs), conv(t.rhs))
        if isinstance(t, sp.hyper):
            return api.hypergeometricPFQ([conv(a) for a in t.ap], [conv(b) for b in t.bq], conv(t.argument))
        name = t.func.__name__
        if name in _FROM_SYMPY:
            # function() returns the built-in head for built-in names.
            args = [conv(a) for a in t.args]
            return api.function(_FROM_SYMPY[name], len(args), context)(*args)
        raise ValueError(f"from_sympy: unsupported object {t!r}")

    return conv(sp.sympify(s))


def _form_text(e: Expr) -> str:
    text = _core.to_text(e, "surface")
    text = re.sub(r"\bI\b", "i_", text)
    text = re.sub(r"\bpi\b", "pi_", text)
    return text.replace(" ", "")


def to_form(e: Expr, name: str = "F") -> str:
    """A FORM program that defines ``Local name = e;`` and prints it."""
    syms = sorted(str(s) for s in _core.free_symbols(e))
    funcs = sorted({n.head.name for n in _calls(e)})
    lines = []
    if syms:
        lines.append("Symbols " + ",".join(syms) + ";")
    if funcs:
        lines.append("CFunctions " + ",".join(funcs) + ";")
    lines.append(f"Local {name} = {_form_text(e)};")
    lines.append("Print;")
    lines.append(".end")
    return "\n".join(lines) + "\n"


def _calls(e: Expr):
    seen, out, stack = set(), [], [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call":
            out.append(n)
        if n.kind != "number":
            stack.extend(n.args if n.kind in ("add", "mul", "pow", "call") else [])
    return out


def from_form(text: str, context=None) -> Expr:
    """Read a FORM result: ``F = expression;`` (or just the expression)."""
    from . import api

    body = text.strip()
    m = re.search(r"=\s*(.*?);?\s*$", body, re.S)
    if m and not body.lstrip().startswith("("):
        body = m.group(1)
    body = body.rstrip(";").replace("\n", " ")
    body = re.sub(r"\bi_\b", "I", body)
    body = re.sub(r"\bpi_\b", "pi", body)
    return api.parse(body, "surface", context=context)
