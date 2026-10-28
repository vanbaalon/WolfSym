"""Table-driven special values of named functions (core plan track C4).

A REGISTRY of exact values, applied by the explicit operation ``special_values(expr)`` (script name
``specialValues``). It is not an L0 rule and it is not wired into ``functionExpand``: those call
``special_value`` themselves where they want it. ``simplify`` calls ``special_values`` on expressions that contain
a head with registered values.

Registry API
------------
``register(head, matcher, value_fn, condition=None, source="DLMF x.y.z", samples=(), name=None) -> Rule``
    ``head``      native head name as in ``catalogue.function_catalogue()`` ("zeta", "polyLog", "besselJ",
                  "ellipticK", "Gamma", ...), or the pseudo head ``"mul"`` for rules on a product (the
                  factors are the arguments; ``value_fn`` returns the replacement of the WHOLE product).
    ``matcher``   ``matcher(args) -> bool``; ``args`` is the tuple of argument Exprs. Must be cheap and must
                  not raise on unrelated input (return False).
    ``value_fn``  ``value_fn(args) -> Expr | None``; ``None`` declines (the next rule is tried). The value is
                  exact and valid for every argument the matcher accepts, on the principal branch.
    ``condition`` ``None``; a string (documentation of the domain, e.g. "n a positive integer"); or a
                  callable ``condition(args) -> bool`` (an extra guard evaluated after ``matcher``).
    ``source``    the reference ("DLMF 25.6.2"), shown by ``rule.source``.
    ``samples``   argument tuples (Exprs or exact Python numbers) at which the rule is exercised;
                  ``tests/unit/test_specialvalues.py`` checks every sample against Arb at 50 digits and, where
                  mpmath is installed, against mpmath. A rule without samples is rejected.
``table(head, rows, source="", name=None)``
    Registers one rule per row ``{args_tuple: value}`` (exact argument match); the samples are the rows.
``special_value(expr) -> Expr | None``
    The value of ``expr`` (a call, or a product) by the first applicable rule, one step, arguments untouched;
    ``None`` when no rule applies.
``special_values(expr, report=False)``
    Rewrites every subexpression with a known value, bottom-up, and re-applies to the produced values
    (Li_2(1) -> zeta(2) -> pi^2/6). ``report=True`` returns ``{"value", "applied"}`` with
    ``applied = [(old, new, source), ...]``.
``rules(head=None) -> list[Rule]``, ``heads() -> list[str]``.

Keep the rules exact and unconditional on their matched arguments; a value valid only on part of the domain
belongs in ``condition`` (and the matcher must then not accept the rest). Values that the kernel already folds
when an expression is built (zeta(1/2) stays, but erf(0), ellipticK(0), Li_1(1/2) and the trigonometric values at
denominators 1, 2, 3, 4, 6) are not repeated here; the nested radicals at the denominators 5, 8, 10, 12 are the
tables of ``wolfsymb.trig`` (reused), the rest are computed here.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd
from typing import Callable

from . import api
from .api import I, Catalan, _as_expr, expand, gamma, log, number, pi, rational, sqrt

__all__ = ["Rule", "register", "table", "special_value", "special_values", "rules", "heads", "call_heads", "unregister"]


@dataclass
class Rule:
    head: str
    matcher: Callable
    value_fn: Callable
    condition: object = None
    source: str = ""
    samples: tuple = ()
    name: str = ""

    def applies(self, args) -> bool:
        try:
            if not self.matcher(args):
                return False
            return not callable(self.condition) or bool(self.condition(args))
        except Exception:      # a matcher must not break a rewrite; treat as no match
            return False


_RULES: dict[str, list[Rule]] = {}
_VERSION = [0]


def registry_version() -> int:
    """Bumped by every register/unregister (a key part of the simplify memo, wolfsymb.simplifyext)."""
    return _VERSION[0]


def register(head, matcher, value_fn, condition=None, source="DLMF", samples=(), name=None):
    """Add a rule to the registry (see the module docstring). Returns the Rule."""
    samples = tuple(tuple(s) if isinstance(s, (tuple, list)) else (s,) for s in samples)
    if not samples:
        raise ValueError("register: a rule needs samples (the test suite checks each against Arb)")
    rule = Rule(head, matcher, value_fn, condition, source, samples, name or f"{head}#{len(_RULES.get(head, ()))}")
    _RULES.setdefault(head, []).append(rule)
    _VERSION[0] += 1
    return rule


def unregister(rule: Rule) -> None:
    _RULES[rule.head].remove(rule)
    _VERSION[0] += 1


def table(head, rows, source="", name=None):
    """One rule per row {args: value}, matching the arguments exactly."""
    out = []
    for args, value in rows.items():
        args = tuple(_as_expr(a) for a in (args if isinstance(args, tuple) else (args,)))
        value = _as_expr(value)
        out.append(register(head, lambda a, k=args: tuple(a) == k, lambda a, v=value: v, None, source,
                            samples=[args], name=name))
    return out


def rules(head=None):
    return list(_RULES.get(head, ())) if head else [r for rs in _RULES.values() for r in rs]


def heads():
    return sorted(h for h, rs in _RULES.items() if rs)


def call_heads():
    """The native function heads with registered values (not the pseudo head "mul")."""
    return frozenset(h for h, rs in _RULES.items() if rs and h != "mul")


def special_value(expr):
    """The special value of a call (or product) by the first applicable rule, else None."""
    e = _as_expr(expr)
    if e.kind == "call":
        key = e.head.name
    elif e.kind == "mul":
        key = "mul"
    else:
        return None
    args = tuple(e.args)
    for rule in _RULES.get(key, ()):
        if rule.applies(args):
            v = rule.value_fn(args)
            if v is not None:
                return v
    return None


def _source_of(expr):
    e = _as_expr(expr)
    key = e.head.name if e.kind == "call" else "mul"
    args = tuple(e.args)
    for rule in _RULES.get(key, ()):
        if rule.applies(args) and rule.value_fn(args) is not None:
            return rule.source
    return ""


def special_values(expr, report=False):
    """expr with every subexpression of known value replaced (bottom-up, to a fixed point)."""
    from .api import rebuild
    e = _as_expr(expr)
    applied, memo = [], {}

    def walk(x, depth=0):
        if x in memo:
            return memo[x]
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(a, depth) for a in x.args]
            if any(a is not b for a, b in zip(new, x.args)):
                out = rebuild(x, new)
        if out.kind in ("call", "mul") and depth < 8:
            v = special_value(out)
            if v is not None:
                if report:
                    applied.append((out, v, _source_of(out)))
                out = walk(v, depth + 1)
        memo[x] = out
        return out

    value = walk(e)
    return {"value": value, "applied": applied} if report else value


# ---------------------------------------------------------------------------------------------------------
# helpers

def _rat(e):
    """The exact rational value of a number Expr, else None (non-real Gaussian numbers give None)."""
    if e.kind != "number":
        return None
    try:
        v = e.to_python()
    except TypeError:
        return None
    return Fraction(v) if isinstance(v, (int, Fraction)) else None


def _int(e):
    q = _rat(e)
    return int(q) if q is not None and q.denominator == 1 else None


_BERNOULLI: list = []


def _bernoulli(n: int) -> Fraction:
    """B_n with B_1 = -1/2."""
    while len(_BERNOULLI) <= n:
        m = len(_BERNOULLI)
        if m == 0:
            _BERNOULLI.append(Fraction(1))
        else:
            from math import comb
            _BERNOULLI.append(-sum(comb(m + 1, k) * _BERNOULLI[k] for k in range(m)) / (m + 1))
    return _BERNOULLI[n]


def _fact(n: int) -> int:
    from math import factorial
    return factorial(n)


def _same(a, b) -> bool:
    """a equals the closed constant b (structurally, else by expansion for symbol-free expressions)."""
    if a == b:
        return True
    if a.kind in ("add", "mul", "pow") and not api.free_symbols(a):
        try:
            return expand(a - b) == 0
        except Exception:
            return False
    return False


# ---------------------------------------------------------------------------------------------------------
# zeta (DLMF 25.6)

def _zeta_even(a):
    n = _int(a[0])
    return n is not None and n >= 2 and n % 2 == 0 and n <= 400


register("zeta", _zeta_even,
         lambda a: (lambda n: rational(*(((-1) ** (n // 2 + 1) * _bernoulli(n) * 2 ** n
                                          / (2 * _fact(n))).as_integer_ratio())) * pi ** n)(_int(a[0])),
         "s an even integer >= 2", "DLMF 25.6.2", samples=[2, 4, 6, 8, 10, 12, 20, 50], name="zeta even")

register("zeta", lambda a: _int(a[0]) == 0, lambda a: rational(-1, 2), None, "DLMF 25.6.3 (zeta(1-n) = -B_n/n; "
         "zeta(0) = -1/2)", samples=[0], name="zeta 0")


def _zeta_neg(a):
    n = _int(a[0])
    return n is not None and -400 <= n < 0


def _zeta_neg_value(a):
    n = -_int(a[0])            # zeta(-n) = (-1)^n B_{n+1}/(n+1), n >= 1
    return rational(*((-1) ** n * _bernoulli(n + 1) / (n + 1)).as_integer_ratio())


register("zeta", _zeta_neg, _zeta_neg_value, "s a negative integer: zeta(-n) = (-1)^n B_(n+1)/(n+1) "
         "(0 for even n)", "DLMF 25.6.3", samples=[-1, -2, -3, -4, -5, -7, -9, -11, -20], name="zeta negative")


# ---------------------------------------------------------------------------------------------------------
# polylogarithm (DLMF 25.12; Lewin, Polylogarithms and Associated Functions, 1981)

def _eq(x, v):
    return x == _as_expr(v)


# Li_s(1) = zeta(s) (DLMF 25.12.1) is folded by the kernel when the call is built: not repeated here.

register("polyLog", lambda a: _int(a[0]) is not None and _int(a[0]) >= 2 and _eq(a[1], -1),
         lambda a: rational(*(Fraction(2) ** (1 - _int(a[0])) - 1).as_integer_ratio()) * api.zeta(a[0]),
         "s an integer >= 2: Li_s(-1) = -eta(s) = (2^(1-s) - 1) zeta(s)", "DLMF 25.12.1 and 25.2.3",
         samples=[(2, -1), (3, -1), (4, -1), (7, -1)], name="Li_s(-1)")


def _golden():
    s5 = sqrt(5)
    return (1 + s5) / 2, (s5 - 1) / 2, (3 - s5) / 2


def _golden_rule(value_fn, arg_fn, label):
    def matcher(a):
        return _eq(a[0], 2) and _same(a[1], arg_fn())
    register("polyLog", matcher, lambda a: value_fn(), None, "Lewin 1981, 1.7 (golden-ratio dilogarithm values)",
             samples=[(2, arg_fn())], name=label)


_lg = lambda: log(_golden()[0])  # noqa: E731

register("polyLog", lambda a: _eq(a[0], 2) and _eq(a[1], rational(1, 2)),
         lambda a: pi ** 2 / 12 - log(2) ** 2 / 2, None, "DLMF 25.12.? (Euler's dilogarithm at 1/2); Lewin 1981, 1.2",
         samples=[(2, rational(1, 2))], name="Li_2(1/2)")
register("polyLog", lambda a: _eq(a[0], 3) and _eq(a[1], rational(1, 2)),
         lambda a: rational(7, 8) * api.zeta(3) - pi ** 2 * log(2) / 12 + log(2) ** 3 / 6, None,
         "Landen's trilogarithm value; Lewin 1981, 6.4", samples=[(3, rational(1, 2))], name="Li_3(1/2)")
_golden_rule(lambda: pi ** 2 / 10 - _lg() ** 2, lambda: _golden()[1], "Li_2(1/phi)")
_golden_rule(lambda: pi ** 2 / 15 - _lg() ** 2, lambda: _golden()[2], "Li_2(1/phi^2)")
_golden_rule(lambda: -pi ** 2 / 15 + _lg() ** 2 / 2, lambda: -_golden()[1], "Li_2(-1/phi)")
_golden_rule(lambda: -pi ** 2 / 10 - _lg() ** 2, lambda: -_golden()[0], "Li_2(-phi)")
register("polyLog", lambda a: _eq(a[0], 2) and a[1] == I, lambda a: -pi ** 2 / 48 + I * Catalan, None,
         "DLMF 25.12.? with Cl_2(pi/2) = Catalan (DLMF 25.12(ii))", samples=[(2, I)], name="Li_2(i)")
register("polyLog", lambda a: _eq(a[0], 2) and a[1] == -I, lambda a: -pi ** 2 / 48 - I * Catalan, None,
         "conjugate of Li_2(i)", samples=[(2, -I)], name="Li_2(-i)")


# ---------------------------------------------------------------------------------------------------------
# Bessel functions of half-integer order (DLMF 10.49(i), 10.47.? and 10.39.? by the recurrences 10.6.1, 10.29.1)

def _half_order(a, limit=30):
    q = _rat(a[0])
    if q is None or q.denominator != 2 or abs(q) > limit:
        return None
    return int(q - Fraction(1, 2))          # nu = n + 1/2


def _bessel_ok(a):
    return _half_order(a) is not None and a[1] != number(0)


def _step(c, nu2, sign):
    """c(z) -> nu*2/z * c, with the Laurent coefficients as {power of 1/z: Fraction}."""
    return {k + 1: v * nu2 * sign for k, v in c.items()}


def _sub(x, y):
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, 0) - v
    return {k: v for k, v in out.items() if v != 0}


def _add(x, y):
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def _orders(first_lo, first_hi, n, kind):
    """(A_nu, B_nu) pairs, nu = n + 1/2, from those at -1/2 and 1/2 by the three-term recurrence of `kind`
    ("J", "Y": c_{nu+1} = (2 nu/z) c_nu - c_{nu-1}; "I", "K": c_{nu+1} = c_{nu-1} -+ (2 nu/z) c_nu)."""
    sgn = 1 if kind in ("J", "Y") else -1
    lo, hi = first_lo, first_hi            # nu = -1/2 and 1/2, each a pair (A, B) of coefficient dicts
    if n >= 0:
        for m in range(0, n):               # advance nu = m + 1/2 -> m + 3/2
            nu2 = 2 * m + 1                 # 2 nu
            nxt = tuple(_sub(_step(h, nu2, 1), lo_c) if sgn == 1 else _add(lo_c, _step(h, nu2, -1))
                        for h, lo_c in zip(hi, lo))
            lo, hi = hi, nxt
        return hi
    cur_lo, cur_hi = lo, hi
    for m in range(0, -n - 1):
        # c_{nu_lo - 1} from c_{nu_lo} and c_{nu_lo + 1}: J, Y: (2 nu_lo/z) c_{nu_lo} - c_{nu_lo + 1};
        # I, K: c_{nu_lo + 1} + (2 nu_lo/z) c_{nu_lo}  (from c_{nu+1} = c_{nu-1} - (2 nu/z) c_nu)
        k2 = 2 * (Fraction(-1, 2) - m)
        nxt = tuple(_sub(_step(c0, k2, 1), c1) if sgn == 1 else _add(c1, _step(c0, k2, 1))
                    for c0, c1 in zip(cur_lo, cur_hi))
        cur_lo, cur_hi = nxt, cur_lo
    return cur_lo


def _laurent_expr(c, z):
    out = number(0)
    for k, v in sorted(c.items()):
        out = out + rational(*Fraction(v).as_integer_ratio()) * z ** (-k)
    return out


def _bessel_value(kind):
    def value(a):
        n = _half_order(a)
        z = a[1]
        one, zero = {0: Fraction(1)}, {}
        if kind == "J":
            lo, hi = (zero, one), (one, zero)             # (coeff of sin z, coeff of cos z)
        elif kind == "Y":
            lo, hi = (one, zero), (zero, {0: Fraction(-1)})  # Y_{-1/2} = J_{1/2}, Y_{1/2} = -J_{-1/2}
        elif kind == "I":
            lo, hi = (zero, one), (one, zero)             # (sinh z, cosh z)
        else:
            lo, hi = (one, zero), (one, zero)             # K: exp(-z) times a polynomial in 1/z
        if kind == "K":
            nn = n if n >= 0 else -n - 1                  # K_{-nu} = K_nu
            c = _bessel_k_poly(nn)
            return sqrt(pi / 2) * z ** rational(-1, 2) * api.exp(-z) * _laurent_expr(c, z)
        A, B = _orders(lo, hi, n, kind)
        s, c_ = (api.sin, api.cos) if kind in ("J", "Y") else (api.sinh, api.cosh)
        return sqrt(2) * pi ** rational(-1, 2) * z ** rational(-1, 2) * (_laurent_expr(A, z) * s(z)
                                                                          + _laurent_expr(B, z) * c_(z))
    return value


def _bessel_k_poly(n):
    """The polynomial P_n in 1/z with K_{n+1/2}(z) = sqrt(pi/(2 z)) exp(-z) P_n(1/z): P_0 = 1, then
    K_{nu+1} = K_{nu-1} + (2 nu/z) K_nu, with K_{-1/2} = K_{1/2}."""
    lo, hi = {0: Fraction(1)}, {0: Fraction(1)}
    for m in range(n):
        lo, hi = hi, _add(lo, _step(hi, 2 * m + 1, 1))
    return hi


_BESSEL_SAMPLES = [(rational(1, 2), rational(7, 5)), (rational(3, 2), 2), (rational(5, 2), rational(-3, 2)),
                   (rational(-1, 2), 3), (rational(-3, 2), 1 + 2 * I), (rational(7, 2), rational(9, 4)),
                   (rational(-7, 2), rational(5, 3)), (rational(11, 2), 2 * I), (rational(-11, 2), -2 - I),
                   (rational(21, 2), rational(13, 5))]
for _k, _name, _src in (("J", "besselJ", "DLMF 10.49.3, 10.49.6 (J = sqrt(2 z/pi) j_n; recurrence DLMF 10.6.1)"),
                        ("Y", "besselY", "DLMF 10.49.4, 10.49.7 (Y = sqrt(2 z/pi) y_n; recurrence DLMF 10.6.1)"),
                        ("I", "besselI", "DLMF 10.49.12 and 10.47.? (I_{n+1/2}; recurrence DLMF 10.29.1)"),
                        ("K", "besselK", "DLMF 10.49.12 (K_{n+1/2} = sqrt(pi/(2 z)) e^-z sum; DLMF 10.47.? )")):
    register(_name, _bessel_ok, _bessel_value(_k), "order nu = n + 1/2, n an integer, |nu| <= 30; z != 0",
             _src, samples=_BESSEL_SAMPLES, name=f"{_name} half-integer")


# ---------------------------------------------------------------------------------------------------------
# gamma at half-integers; reflection products (DLMF 5.4.6, 5.4.7, 5.5.3)

def _gamma_half(a):
    q = _rat(a[0]) if len(a) == 1 else None             # Gamma(a, z), the incomplete function, has 2 arguments
    return q is not None and q.denominator == 2 and abs(q) < 200


def _gamma_half_value(a):
    k = int(_rat(a[0]) - Fraction(1, 2))               # argument k + 1/2
    if k >= 0:
        c = Fraction(_fact(2 * k), 4 ** k * _fact(k))
    else:
        m = -k
        c = Fraction((-4) ** m * _fact(m), _fact(2 * m))
    return rational(*c.as_integer_ratio()) * sqrt(pi)


register("Gamma", _gamma_half, _gamma_half_value, "argument n + 1/2, n an integer",
         "DLMF 5.4.6 (n >= 0) and 5.4.7 (n < 0)",
         samples=[rational(1, 2), rational(3, 2), rational(5, 2), rational(-1, 2), rational(-3, 2),
                  rational(-9, 2), rational(21, 2)], name="Gamma half-integer")


def _gamma_factors(args):
    """{a: exponent} for the factors Gamma(a)^e (a rational non-integer, e a non-zero integer); rest as list."""
    found, rest = {}, []
    for f in args:
        base, e = (f.args[0], _int(f.args[1])) if f.kind == "pow" else (f, 1)
        if (e and base.kind == "call" and base.head.name == "Gamma" and len(base.args) == 1 and _rat(base.args[0]) is not None
                and _rat(base.args[0]).denominator != 1 and e is not None):
            found[_rat(base.args[0])] = found.get(_rat(base.args[0]), 0) + e
        else:
            rest.append(f)
    return found, rest


def _reflection_pairs(found):
    return [(a, 1 - a) for a in sorted(found) if a < Fraction(1, 2) and (1 - a) in found
            and found[a] * found[1 - a] > 0]


def _reflection_ok(args):
    found, _ = _gamma_factors(args)
    return bool(_reflection_pairs(found))


def _reflection_value(args):
    found, rest = _gamma_factors(args)
    out = number(1)
    for f in rest:
        out = out * f
    for a, b in _reflection_pairs(found):
        ea, eb = found[a], found[b]
        m = min(ea, eb) if ea > 0 else max(ea, eb)
        out = out * (pi / api.sin(pi * rational(a.numerator, a.denominator))) ** m
        found[a], found[b] = ea - m, eb - m
    for a, e in found.items():
        if e:
            out = out * gamma(rational(a.numerator, a.denominator)) ** e
    return out


register("mul", _reflection_ok, _reflection_value, "Gamma(a)^m Gamma(1-a)^m with a rational, not an integer",
         "DLMF 5.5.3 (Gamma(z) Gamma(1-z) = pi/sin(pi z))",
         samples=[(gamma(rational(1, 3)), gamma(rational(2, 3))), (gamma(rational(1, 4)), gamma(rational(3, 4))),
                  (gamma(rational(1, 6)), gamma(rational(5, 6))), (gamma(rational(1, 5)), gamma(rational(4, 5)),
                                                                   number(3)),
                  (gamma(rational(1, 3)) ** 2, gamma(rational(2, 3)) ** 2),
                  (gamma(rational(-1, 3)), gamma(rational(4, 3)))], name="Gamma reflection")


# ---------------------------------------------------------------------------------------------------------
# Airy functions at 0 (DLMF 9.2.3-9.2.6)

def _airy0(name, value):
    register(name, lambda a: a[0] == number(0), lambda a: value(), None, "DLMF 9.2.3-9.2.6", samples=[0],
             name=f"{name}(0)")


_G13, _G23 = gamma(rational(1, 3)), gamma(rational(2, 3))
_airy0("airyAi", lambda: 1 / (rational(3, 1) ** rational(2, 3) * _G23))
_airy0("airyBi", lambda: 1 / (rational(3, 1) ** rational(1, 6) * _G23))
_airy0("airyAiPrime", lambda: -1 / (rational(3, 1) ** rational(1, 3) * _G13))
_airy0("airyBiPrime", lambda: rational(3, 1) ** rational(1, 6) / _G13)


# ---------------------------------------------------------------------------------------------------------
# complete elliptic integrals K(m), E(m): the parameter m = k^2 (DLMF 19.6, 19.7.5)

def _g14():
    return gamma(rational(1, 4))


_K_HALF = lambda: _g14() ** 2 / (4 * sqrt(pi))                                      # noqa: E731
_E_HALF = lambda: pi ** rational(3, 2) / _g14() ** 2 + _g14() ** 2 / (8 * sqrt(pi))  # noqa: E731

register("ellipticK", lambda a: _eq(a[0], rational(1, 2)), lambda a: _K_HALF(), None,
         "DLMF 19.6.1 (lemniscatic case k = 1/sqrt 2)", samples=[rational(1, 2)], name="K(1/2)")
register("ellipticE", lambda a: len(a) == 1 and _eq(a[0], rational(1, 2)), lambda a: _E_HALF(), None,
         "DLMF 19.6.1 and Legendre's relation (k = 1/sqrt 2)", samples=[rational(1, 2)], name="E(1/2)")
register("ellipticK", lambda a: _eq(a[0], -1), lambda a: _K_HALF() / sqrt(2), None,
         "DLMF 19.7.5 (K(-m) = K(m/(1+m))/sqrt(1+m), m = 1)", samples=[-1], name="K(-1)")
register("ellipticE", lambda a: len(a) == 1 and _eq(a[0], -1), lambda a: sqrt(2) * _E_HALF(), None,
         "DLMF 19.7.5 (E(-m) = sqrt(1+m) E(m/(1+m)), m = 1)", samples=[-1], name="E(-1)")
register("ellipticK", lambda a: _same(a[0], (2 - sqrt(3)) / 4),
         lambda a: 3 ** rational(1, 4) * gamma(rational(1, 3)) ** 3 / (2 ** rational(7, 3) * pi), None,
         "DLMF 19.5? singular value k_3 = (sqrt 6 - sqrt 2)/4; Borwein & Borwein, Pi and the AGM, 1987, 1.6",
         samples=[(2 - sqrt(3)) / 4], name="K(k_3)")
register("ellipticK", lambda a: _same(a[0], 3 - 2 * sqrt(2)),
         lambda a: sqrt(sqrt(2) + 1) * gamma(rational(1, 8)) * gamma(rational(3, 8))
         / (2 ** rational(13, 4) * sqrt(pi)), None,
         "singular value k_2 = sqrt 2 - 1; Borwein & Borwein, Pi and the AGM, 1987, 1.6",
         samples=[3 - 2 * sqrt(2)], name="K(k_2)")
register("ellipticF", lambda a: len(a) == 2 and a[0] == pi / 2, lambda a: api.ellipticK(a[1]), None,
         "DLMF 19.2.8 (F(pi/2, k) = K(k))", samples=[(pi / 2, rational(1, 3)), (pi / 2, rational(-2, 5))],
         name="F(pi/2|m)")
register("ellipticE", lambda a: len(a) == 2 and a[0] == pi / 2, lambda a: api.ellipticE(a[1]), None,
         "DLMF 19.2.8 (E(pi/2, k) = E(k))", samples=[(pi / 2, rational(1, 3)), (pi / 2, rational(-2, 5))],
         name="E(pi/2|m)")


# ---------------------------------------------------------------------------------------------------------
# sin, cos, tan, sec, csc, cot at rational multiples of pi (DLMF 4.23.? and the minimal polynomials of
# 2 cos(2 pi/n)); denominators 5, 8, 10, 12 reuse wolfsymb.trig, 15, 16, 20, 24, 30, 60 are built here

def _base(Q, a):
    """(cos, sin) of a pi/Q for Q in {2, 3, 4, 5, 8, 16} and 0 <= a <= Q/2."""
    if Q == 2:
        return {0: (number(1), number(0)), 1: (number(0), number(1))}[a]
    if Q == 3:
        return {0: (number(1), number(0)), 1: (rational(1, 2), sqrt(3) / 2)}[a]
    if Q == 5:
        s5 = sqrt(5)
        return {0: (number(1), number(0)), 1: ((1 + s5) / 4, sqrt(10 - 2 * s5) / 4),
                2: ((s5 - 1) / 4, sqrt(10 + 2 * s5) / 4)}[a]
    if Q == 4:
        r = sqrt(2) / 2
        return {0: (number(1), number(0)), 1: (r, r), 2: (number(0), number(1))}[a]
    if Q == 8:
        t = {0: (number(1), number(0)), 1: (sqrt(2 + sqrt(2)) / 2, sqrt(2 - sqrt(2)) / 2),
             2: (sqrt(2) / 2, sqrt(2) / 2)}
        if a <= 2:
            return t[a]
        c, s = t[4 - a] if a < 4 else (number(1), number(0))
        return (s, c)
    if Q == 16:
        t = {0: (number(1), number(0)), 1: (sqrt(2 + sqrt(2 + sqrt(2))) / 2, sqrt(2 - sqrt(2 + sqrt(2))) / 2),
             2: (sqrt(2 + sqrt(2)) / 2, sqrt(2 - sqrt(2)) / 2),
             3: (sqrt(2 + sqrt(2 - sqrt(2))) / 2, sqrt(2 - sqrt(2 - sqrt(2))) / 2), 4: (sqrt(2) / 2, sqrt(2) / 2)}
        if a <= 4:
            return t[a]
        c, s = t[8 - a] if a < 8 else (number(1), number(0))
        return (s, c)
    raise ValueError(Q)


def _rot(Q, a):
    """(cos, sin) of a pi/Q, any integer a."""
    if Q == 1:
        return (number(1), number(0)) if a % 2 == 0 else (number(-1), number(0))
    a %= 2 * Q
    if a <= Q / 2:
        return _base(Q, a)
    if a <= Q:
        c, s = _base(Q, Q - a)
        return (-c, s)
    c, s = _rot(Q, 2 * Q - a)
    return (c, -s)


_COSSIN: dict = {}


def _cos_sin_pi(q: Fraction):
    """(cos(q pi), sin(q pi)) as radicals for a reduced q whose denominator divides 240 (via CRT into 16, 3, 5)."""
    key = q % 2
    if key in _COSSIN:
        return _COSSIN[key]
    N, k = key.denominator, key.numerator
    parts, rem = [], N
    for p in (2, 3, 5):
        qi = 1
        while rem % p == 0:
            qi, rem = qi * p, rem // p
        parts.append(qi)
    if rem != 1 or parts[0] > 16 or parts[1] > 3 or parts[2] > 5:
        _COSSIN[key] = None
        return None
    total, a_s = Fraction(0), []
    for qi in parts:
        M = N // qi
        a_i = 0 if qi == 1 else (k * pow(M, -1, qi)) % qi
        a_s.append((a_i, qi))
        total += Fraction(a_i, qi)
    m = key - total                                    # an integer
    assert m.denominator == 1
    c, s = number(1), number(0)
    for a_i, qi in a_s:
        if qi == 1:
            continue
        c2, s2 = _rot(qi, a_i)
        c, s = expand(c * c2 - s * s2), expand(s * c2 + c * s2)
    if int(m) % 2:
        c, s = -c, -s
    _COSSIN[key] = (c, s)
    return _COSSIN[key]


_TRIG_DENOMS = (5, 8, 10, 12, 15, 16, 20, 24, 30, 60)
_REUSED = (5, 8, 10, 12)
_NAMES = ("sin", "cos", "tan", "sec", "csc", "cot")


def _pi_q(a):
    from .trig import _pi_fraction
    try:
        return _pi_fraction(a[0])
    except Exception:
        return None


def _trig_value(name, q):
    q = q % 2
    if q.denominator in _REUSED:
        from .trig import _circular_value
        v = _circular_value(name, q)
        if v is not None:
            return v
    cs = _cos_sin_pi(q)
    if cs is None:
        return None
    c, s = cs
    zero = lambda x: x == number(0)   # noqa: E731
    if name == "sin":
        return s
    if name == "cos":
        return c
    if name == "tan":
        return None if zero(c) else s / c
    if name == "sec":
        return None if zero(c) else 1 / c
    if name == "csc":
        return None if zero(s) else 1 / s
    return None if zero(s) else c / s


def _trig_rule(name, N):
    def matcher(a):
        q = _pi_q(a)
        return q is not None and q.denominator == N

    def value(a):
        return _trig_value(name, _pi_q(a))

    samples = []
    for k in range(1, 2 * N):
        if gcd(k, N) != 1:
            continue
        if name in ("tan", "sec") and 2 * k % N == 0 and (2 * k // N) % 2 == 1:
            continue                                      # poles at pi/2 + n pi (never with a coprime k for N > 2)
        samples.append(pi * rational(k, N))
    register(name, matcher, value, f"argument q pi, q rational with denominator {N}",
             "DLMF 4.23 (algebraic values); radicals as Gauss, Disquisitiones 1801, art. 354, via the angle "
             "addition formulas" if N not in _REUSED else "DLMF 4.23 (tables of wolfsymb.trig.exact_values)",
             samples=samples[:24], name=f"{name}(pi k/{N})")


for _n in _NAMES:
    for _N in _TRIG_DENOMS:
        _trig_rule(_n, _N)


# ---------------------------------------------------------------------------------------------------------
# polygamma and the Dirichlet eta function (W6-4, core plan C3: closed forms at integers and half-integers)
#
# psi^(m)(n) and psi^(m)(n + 1/2) from the recurrence psi^(m)(z + 1) = psi^(m)(z) + (-1)^m m!/z^(m+1) (DLMF 5.15.1)
# and the values at 1 and 1/2 (DLMF 5.4.14-5.4.16, 5.15.2, 5.15.3); eta(s) = (1 - 2^(1-s)) zeta(s) (DLMF 25.2.3).

_PG_LIMIT = 60


def _pg_args(a):
    m = _int(a[0])
    if m is None or not 0 <= m <= 12:
        return None
    q = _rat(a[1])
    if q is None or q.denominator not in (1, 2) or not 0 < q <= _PG_LIMIT:
        return None
    return m, q


def _pg_matcher(a):
    return len(a) == 2 and _pg_args(a) is not None


def _pg_value(a):
    m, q = _pg_args(a)
    sign = -1 if m % 2 == 0 else 1                       # (-1)^(m+1)
    k = int(q) - 1 if q.denominator == 1 else int(q - Fraction(1, 2))      # q = k + 1 or k + 1/2
    if q.denominator == 1:
        tail = sum(Fraction(1, j ** (m + 1)) for j in range(1, k + 1))
        if m == 0:
            return rational(*tail.as_integer_ratio()) - api.EulerGamma
        return sign * _fact(m) * (api.zeta(m + 1) - rational(*tail.as_integer_ratio()))
    odd = sum(Fraction(1, (2 * j - 1) ** (m + 1)) for j in range(1, k + 1))
    if m == 0:
        return -api.EulerGamma - 2 * log(2) + 2 * rational(*odd.as_integer_ratio())
    return sign * _fact(m) * ((2 ** (m + 1) - 1) * api.zeta(m + 1) - 2 ** (m + 1) * rational(*odd.as_integer_ratio()))


register("polygamma", _pg_matcher, _pg_value, "order m in 0..12 and argument a positive integer or half-integer <= 60",
         "DLMF 5.15.1, 5.4.14-16, 5.15.2-3", samples=[(0, 1), (0, 2), (0, 7), (1, 1), (1, 3), (2, 1), (2, 4), (3, 1),
                                                       (0, rational(1, 2)), (0, rational(5, 2)), (1, rational(1, 2)),
                                                       (1, rational(7, 2)), (2, rational(1, 2)), (4, rational(3, 2))],
         name="polygamma integer/half-integer")


def _eta_matcher(a):
    n = _int(a[0])
    return n is not None and (n in (0, 1) or (n >= 2 and n % 2 == 0 and n <= 400))


def _eta_value(a):
    n = _int(a[0])
    if n == 0:
        return rational(1, 2)
    if n == 1:
        return log(2)
    return rational(*(1 - Fraction(1, 2 ** (n - 1))).as_integer_ratio()) * api.zeta(n)


register("dirichletEta", _eta_matcher, _eta_value, "s = 0, 1 or an even integer >= 2 (eta(s) = (1 - 2^(1-s)) zeta(s))",
         "DLMF 25.2.3, 25.6.2", samples=[2, 4, 6, 10], name="dirichletEta integers")
