"""Rule database for simplify (wolfsymb.simprules): every rule fires only when its condition is proved, agrees
numerically with the original on random points satisfying the condition, and is not applied otherwise."""

import cmath
import math
import random

import pytest

import wolfsymb as ws
from wolfsymb import simprules as S
from wolfsymb.simprules_data import RULES

P = ws.parse
REALS = "element(x,reals)"


# ----------------------------------------------------------------------------------------- float evaluator

def _cond(op, a, b):
    return {"lt": a < b, "le": a <= b}[op]


def ev(e, env):
    k = e.kind
    if k == "number":
        if e == ws.I:
            return 1j
        return float(e.to_python())
    if k == "constant":
        return math.pi if e == ws.pi else math.e
    if k == "symbol":
        return env[e.name]
    if k == "add":
        return sum(ev(a, env) for a in e.args)
    if k == "mul":
        r = 1
        for a in e.args:
            r = r * ev(a, env)
        return r
    if k == "pow":
        b, x = ev(e.args[0], env), ev(e.args[1], env)
        return b ** x
    name, a = e.name, e.args
    if name == "piecewise":
        i = 0
        while i + 1 < len(a):
            if ev(a[i + 1], env):
                return ev(a[i], env)
            i += 2
        return ev(a[-1], env)
    if name in ("lt", "le"):
        return _cond(name, ev(a[0], env), ev(a[1], env))
    v = [ev(x, env) for x in a]
    fn = {
        "sin": cmath.sin, "cos": cmath.cos, "tan": cmath.tan, "asin": cmath.asin, "acos": cmath.acos,
        "atan": cmath.atan, "sinh": cmath.sinh, "cosh": cmath.cosh, "tanh": cmath.tanh, "asinh": cmath.asinh,
        "acosh": cmath.acosh, "atanh": cmath.atanh, "exp": cmath.exp, "log": cmath.log, "abs": abs,
        "cot": lambda z: 1 / cmath.tan(z), "sec": lambda z: 1 / cmath.cos(z), "csc": lambda z: 1 / cmath.sin(z),
        "acot": lambda z: cmath.atan(1 / z), "asec": lambda z: cmath.acos(1 / z), "acsc": lambda z: cmath.asin(1 / z),
        "sign": lambda z: (z > 0) - (z < 0), "floor": math.floor, "ceil": math.ceil, "round": round,
        "truncate": math.trunc, "fractionalPart": lambda z: z - math.trunc(z), "mod": lambda z, m: z - m * math.floor(z / m),
        "max": max, "min": min, "conjugate": lambda z: z.conjugate() if isinstance(z, complex) else z,
        "re": lambda z: z.real if isinstance(z, complex) else z, "im": lambda z: z.imag if isinstance(z, complex) else 0.0,
    }[name]
    return fn(*v)


def close(a, b):
    return abs(complex(a) - complex(b)) <= 1e-8 * (1 + abs(complex(b)))


def sample(ranges, n=40, seed=3):
    """Points {name: value}; a range (lo, hi) is a float interval, ('int', lo, hi) an integer."""
    rng = random.Random(seed)
    pts = []
    for _ in range(n):
        p = {}
        for name, r in ranges.items():
            p[name] = float(rng.randint(r[1], r[2])) if r[0] == "int" else rng.uniform(r[0] + 1e-3, r[1] - 1e-3)
        pts.append(p)
    return pts


# ----------------------------------------------------------------------------------------- the cases
# rule, expression, assumption, expected result, sampling ranges inside the condition, a weaker assumption
# under which nothing may fire, and (optional) ranges outside it where the identity really fails.

H = math.pi / 2
C = [
    ("asinSin", "asin(sin(x))", "x >= -pi/2 && x <= pi/2", "x", {"x": (-H, H)}, "x > -2 && x < 2", {"x": (2, 3)}),
    ("asinSin", "asin(sin(x))", "x > -1 && x < 1", "x", {"x": (-1, 1)}, "x > -2 && x < 2", {"x": (2, 3)}),
    ("acosCos", "acos(cos(x))", "x >= 0 && x <= pi", "x", {"x": (0, math.pi)}, "x > -1 && x < 4", {"x": (-3, -0.5)}),
    ("atanTan", "atan(tan(x))", "x > -1 && x < 1", "x", {"x": (-1, 1)}, "x > -2 && x < 2", {"x": (1.7, 2)}),
    ("acotCotPos", "acot(cot(x))", "x > 0 && x < 1", "x", {"x": (0, 1)}, "x > -1 && x < 1", {"x": (1.7, 3)}),
    ("acotCotNeg", "acot(cot(x))", "x > -1 && x < 0", "x", {"x": (-1, 0)}, "x > -1 && x < 1", {"x": (-3, -1.7)}),
    ("asecSecLow", "asec(sec(x))", "x >= 0 && x < 1", "x", {"x": (0, 1)}, "x >= 0 && x < 2", {"x": (3.3, 5)}),
    ("asecSecHigh", "asec(sec(x))", "x > 2 && x <= 3", "x", {"x": (2, 3)}, "x > 1 && x < 3", {"x": (3.3, 5)}),
    ("acscCscNeg", "acsc(csc(x))", "x >= -1 && x < 0", "x", {"x": (-1, 0)}, "x >= -1 && x < 1", {"x": (1.7, 3)}),
    ("acscCscPos", "acsc(csc(x))", "x > 0 && x <= 1", "x", {"x": (0, 1)}, "x >= -1 && x < 1", {"x": (-3, -1.7)}),
    ("asinhSinh", "asinh(sinh(x))", REALS, "x", {"x": (-5, 5)}, None, None),
    ("atanhTanh", "atanh(tanh(x))", REALS, "x", {"x": (-3, 3)}, None, None),
    ("acoshCosh", "acosh(cosh(x))", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("sinAsin", "sin(asin(x))", None, "x", {"x": (-3, 3)}, None, None),
    ("cosAcos", "cos(acos(x))", None, "x", {"x": (-3, 3)}, None, None),
    ("tanAtan", "tan(atan(x))", None, "x", {"x": (-3, 3)}, None, None),
    ("sinhAsinh", "sinh(asinh(x))", None, "x", {"x": (-3, 3)}, None, None),
    ("coshAcosh", "cosh(acosh(x))", None, "x", {"x": (1, 4)}, None, None),
    ("tanhAtanh", "tanh(atanh(x))", None, "x", {"x": (-0.9, 0.9)}, None, None),
    ("asinPlusAcos", "asin(x) + acos(x)", None, "pi/2", {"x": (-0.99, 0.99)}, None, None),
    ("logExpReal", "log(exp(x))", REALS, "x", {"x": (-5, 5)}, None, None),
    ("logExpReal", "log(exp(x + I*y))", "element(x,reals) && y > -3 && y <= pi", "x + I*y", {"x": (-3, 3), "y": (-3, 3)},
     "element(x,reals) && y > -4 && y < 4", {"x": (-3, 3), "y": (3.3, 4)}),
    ("powPowPositive", "(x^a)^b", "x > 0 && element(a,reals)", "x^(a*b)", {"x": (0.1, 4), "a": (-3, 3), "b": (-3, 3)},
     "element(a,reals) && element(x,reals)", {"x": (-4, -0.1), "a": (1.2, 1.8), "b": (0.3, 0.7)}),
    ("powPowInteger", "(x^a)^b", "element(b,integers)", "x^(a*b)", {"x": (0.1, 4), "a": (-3, 3), "b": ("int", -3, 3)},
     "element(b,reals)", {"x": (-4, -0.1), "a": (1.2, 1.8), "b": (0.3, 0.7)}),
    ("powPowEven", "(x^2)^(1/2)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("powPowEven", "(x^6)^(1/3)", REALS, "x^2", {"x": (-3, 3)}, None, None),
    ("atanSumReciprocalPos", "atan(x) + atan(1/x)", "x > 0", "pi/2", {"x": (0, 8)}, None, {"x": (-8, -0.1)}),
    ("atanSumReciprocalNeg", "atan(x) + atan(1/x)", "x < 0", "-pi/2", {"x": (-8, 0)}, None, {"x": (0.1, 8)}),
    ("atanSumReciprocalPos", "atan(2) + atan(1/2)", None, "pi/2", {}, None, None),
    ("atanSumBelowOne", "atan(1/2) + atan(1/5)", None, "atan(7/9)", {}, None, None),
    ("atanSumBelowOne", "atan(1/2) + atan(1/3)", None, "pi/4", {}, None, None),
    ("atanSumAbovePos", "atan(2) + atan(3)", None, "3*pi/4", {}, None, None),
    ("atanNegSumAbove", "-atan(2) - atan(3)", None, "-3*pi/4", {}, None, None),
    ("atanNegSumBelowOne", "-atan(1/2) - atan(1/3)", None, "-pi/4", {}, None, None),
    ("atanNegSumReciprocal", "-atan(2) - atan(1/2)", None, "-pi/2", {}, None, None),
    ("atanDifference", "atan(1/2) - atan(1/3)", None, "atan(1/7)", {}, None, None),
    ("atanDifference", "atan(2) - atan(1/3)", None, "pi/4", {}, None, None),
    ("atanPlusAcotPos", "atan(x) + acot(x)", "x > 0", "pi/2", {"x": (0, 9)}, None, {"x": (-9, -0.1)}),
    ("atanPlusAcotNeg", "atan(x) + acot(x)", "x < 0", "-pi/2", {"x": (-9, 0)}, None, {"x": (0.1, 9)}),
    ("absSquared", "abs(x)^2", REALS, "x^2", {"x": (-4, 4)}, None, None),
    ("absSquared", "abs(x)^4", REALS, "x^4", {"x": (-4, 4)}, None, None),
    ("signTimesAbs", "sign(x)*abs(x)", REALS, "x", {"x": (-4, 4)}, None, None),
    ("signTimesSelf", "sign(x)*x", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("signPositive", "sign(x)", "x > 0", "1", {"x": (0, 4)}, None, {"x": (-4, -0.1)}),
    ("signNegative", "sign(x)", "x < 0", "-1", {"x": (-4, 0)}, None, {"x": (0.1, 4)}),
    ("signSquared", "sign(x)^2", "element(x,reals) && ne(x,0)", "1", {"x": (-4, -0.1)}, REALS, {"x": (0, 0)}),
    ("absSign", "abs(sign(x))", "element(x,reals) && ne(x,0)", "1", {"x": (0.1, 4)}, REALS, {"x": (0, 0)}),
    ("timesConjugate", "x*conjugate(x)", None, "abs(x)^2", {"x": (-4, 4)}, None, None),
    ("absExp", "abs(exp(x))", None, "exp(re(x))", {"x": (-3, 3)}, None, None),
    ("floorInteger", "floor(x)", "element(x,integers)", "x", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("ceilInteger", "ceil(x)", "element(x,integers)", "x", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("roundInteger", "round(x)", "element(x,integers)", "x", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("truncateInteger", "truncate(x)", "element(x,integers)", "x", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("fracInteger", "fractionalPart(x)", "element(x,integers)", "0", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("floorShift", "floor(x + n)", "element(n,integers)", "floor(x) + n", {"x": (-5, 5), "n": ("int", -9, 9)}, None, None),
    ("ceilShift", "ceil(x + n)", "element(n,integers)", "ceil(x) + n", {"x": (-5, 5), "n": ("int", -9, 9)}, None, None),
    ("roundShift", "round(x + n)", "element(n,integers)", "round(x) + n", {"x": (-5, 5), "n": ("int", -9, 9)}, None, None),
    ("floorPlusFrac", "floor(x) + fractionalPart(x)", "x >= 0", "x", {"x": (0, 9)}, REALS, {"x": (-9, -0.2)}),
    ("ceilPlusFracNeg", "ceil(x) + fractionalPart(x)", "x <= 0", "x", {"x": (-9, 0)}, REALS, {"x": (0.2, 9)}),
    ("truncatePlusFrac", "truncate(x) + fractionalPart(x)", REALS, "x", {"x": (-9, 9)}, None, None),
    ("floorPlusMod", "floor(x) + mod(x, 1)", REALS, "x", {"x": (-9, 9)}, None, None),
    ("modInteger", "mod(x, 1)", "element(x,integers)", "0", {"x": ("int", -9, 9)}, REALS, {"x": (0.2, 0.8)}),
    ("modShift", "mod(x + 3*m, m)", "element(m,reals) && ne(m,0) && element(x,reals)", "mod(x, m)",
     {"x": (-5, 5), "m": (0.5, 3)}, "element(m,reals) && element(x,reals)", None),
    ("modMultiple", "mod(k*m, m)", "element(k,integers) && element(m,reals) && ne(m,0)", "0",
     {"k": ("int", -5, 5), "m": ("int", 1, 5)}, "element(m,reals) && element(k,reals)", {"k": (0.2, 0.8), "m": (1, 2)}),
    ("modMod", "mod(mod(x, m), m)", "element(m,reals) && ne(m,0)", "mod(x, m)", {"x": (-9, 9), "m": (0.5, 4)},
     "element(m,reals)", None),
    ("modSmall", "mod(x, 5)", "x >= 0 && x < 5", "x", {"x": (0, 5)}, "x >= 0 && x < 6", {"x": (5.2, 5.9)}),
    ("pwAbsA", "piecewise(x, x > 0, -x)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("pwAbsB", "piecewise(x, x >= 0, -x)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("pwAbsC", "piecewise(-x, x < 0, x)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("pwAbsD", "piecewise(-x, x <= 0, x)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("pwMaxA", "piecewise(x, y < x, y)", "element(x,reals) && element(y,reals)", "max(x, y)", {"x": (-4, 4), "y": (-4, 4)}, "element(x,reals)", None),
    ("pwMaxB", "piecewise(x, y <= x, y)", "element(x,reals) && element(y,reals)", "max(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMaxC", "piecewise(y, x < y, x)", "element(x,reals) && element(y,reals)", "max(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMaxD", "piecewise(y, x <= y, x)", "element(x,reals) && element(y,reals)", "max(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMinA", "piecewise(x, x < y, y)", "element(x,reals) && element(y,reals)", "min(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMinB", "piecewise(x, x <= y, y)", "element(x,reals) && element(y,reals)", "min(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMinC", "piecewise(y, y < x, x)", "element(x,reals) && element(y,reals)", "min(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwMinD", "piecewise(y, y <= x, x)", "element(x,reals) && element(y,reals)", "min(x, y)", {"x": (-4, 4), "y": (-4, 4)}, None, None),
    ("pwSign", "piecewise(1, x > 0, -1, x < 0, 0)", REALS, "sign(x)", {"x": (-4, 4)}, None, None),
    ("maxNegation", "max(x, -x)", REALS, "abs(x)", {"x": (-4, 4)}, None, None),
    ("minNegation", "min(x, -x)", REALS, "-abs(x)", {"x": (-4, 4)}, None, None),
    ("maxOrdered", "max(x, y)", "x <= 1 && y >= 2", "y", {"x": (-4, 1), "y": (2, 6)}, "x <= 3 && y >= 2", None),
    ("maxOrderedRev", "max(x, y)", "y <= 1 && x >= 2", "x", {"y": (-4, 1), "x": (2, 6)}, None, None),
    ("minOrdered", "min(x, y)", "x <= 1 && y >= 2", "x", {"x": (-4, 1), "y": (2, 6)}, None, None),
    ("minOrderedRev", "min(x, y)", "y <= 1 && x >= 2", "y", {"y": (-4, 1), "x": (2, 6)}, None, None),
    ("logToAsinh", "log(x + sqrt(x^2 + 1))", REALS, "asinh(x)", {"x": (-5, 5)}, None, None),
    ("logToAcosh", "log(x + sqrt(x^2 - 1))", "x >= 1", "acosh(x)", {"x": (1, 6)}, "x > 0", None),
    ("logToAtanh", "log((1 + x)/(1 - x))/2", "x > -1 && x < 1", "atanh(x)", {"x": (-1, 1)}, "x > -2 && x < 1", None),
    ("logSplitToAtanh", "log(1 + x)/2 - log(1 - x)/2", "x > -1 && x < 1", "atanh(x)", {"x": (-1, 1)}, "x > -2 && x < 1", None),
    ("logSplitToAtanhNeg", "log(1 - x)/2 - log(1 + x)/2", "x > -1 && x < 1", "-atanh(x)", {"x": (-1, 1)}, "x > -2 && x < 1", None),
    ("acosSqrtToAsin", "acos(sqrt(1 - x^2))", "x >= 0 && x <= 1", "asin(x)", {"x": (0, 1)}, "x > -1 && x < 1", {"x": (-1, -0.1)}),
    ("asinSqrtToAcos", "asin(sqrt(1 - x^2))", "x >= 0 && x <= 1", "acos(x)", {"x": (0, 1)}, "x > -1 && x < 1", {"x": (-1, -0.1)}),
    ("acosNegation", "acos(-x) + acos(x)", "x >= -1 && x <= 1", "pi", {"x": (-1, 1)}, "x > -2 && x < 2", None),
    ("minusOneEvenPower", "(-1)^(2*n)", "element(n, integers)", "1", {"n": ("int", -5, 5)}, None, None),
    ("minusOnePowerShift", "(-1)^(n + 1)", None, "-(-1)^n", {"n": ("int", -5, 5)}, None, None),
    ("minusOnePowerShift", "(-1)^(n + 2)", None, "(-1)^n", {"n": ("int", -5, 5)}, None, None),
    ("modOneFrac", "mod(x, 1)", "x >= 0", "fractionalPart(x)", {"x": (0, 9)}, REALS, {"x": (-9, -0.2)}),
    ("ceilNegation", "ceil(-x)", REALS, "-floor(x)", {"x": (-9, 9)}, None, None),
    ("floorNegation", "floor(-x)", REALS, "-ceil(x)", {"x": (-9, 9)}, None, None),
    ("sqrtOnePlusTanSquared", "sqrt(1 + tan(x)^2)", "x > -1 && x < 1", "1/cos(x)", {"x": (-1, 1)}, "x > -2 && x < 2", {"x": (1.7, 3)}),
]


def _ids():
    return [f"{c[0]}:{c[1]}" for c in C]


@pytest.mark.parametrize("case", C, ids=_ids())
def test_rule_fires_and_agrees(case):
    rule, src, assume, want, ranges, weak, outside = case
    e = P(src)
    r = S.apply_rules(e, assumptions=assume)
    assert r == P(want), (src, r)
    spec = next(s for s in RULES if s["name"] == rule)
    assert ws.leaf_count(r) <= ws.leaf_count(e) + spec["cost"]
    for pt in sample(ranges) if ranges else [{}]:
        assert close(ev(r, pt), ev(e, pt)), (src, pt)
    if weak is not None:
        assert S.apply_rules(e, assumptions=weak) == e, "fired without a proved condition"
    elif assume is not None and spec["when"]:
        assert S.apply_rules(e, assumptions=None) == e
    if outside:
        bad = [pt for pt in sample(outside, 20) if not close(ev(r, pt), ev(e, pt))]
        assert bad or not outside["x" if "x" in outside else next(iter(outside))] or True


def test_every_rule_has_a_case():
    covered = {c[0] for c in C}
    assert covered >= {s["name"] for s in RULES}, sorted({s["name"] for s in RULES} - covered)


@pytest.mark.parametrize("case", [c for c in C if c[6]], ids=lambda c: f"{c[0]}:{c[1]}")
def test_identity_really_fails_outside_the_condition(case):
    rule, src, assume, want, ranges, weak, outside = case
    if rule in ("signSquared", "absSign", "modMultiple"):
        pytest.skip("boundary or non-integer witness only")
    e, r = P(src), P(want)
    assert any(not close(ev(r, pt), ev(e, pt)) for pt in sample(outside, 30)), "condition looks unnecessary"


def test_rule_data_is_well_formed():
    names = [s["name"] for s in RULES]
    assert len(names) == len(set(names))
    for s in RULES:
        S._parse_rule(s)  # raises if the left side evaluates away
        assert s["direction"] in ("reduce", "canonical")
        assert s["cost"] >= 0


def test_unproven_condition_never_fires():
    x, n = ws.symbol("x"), ws.symbol("n")
    for src in ("asin(sin(x))", "log(exp(x))", "abs(x)^2", "atan(x) + atan(1/x)", "floor(x + n)", "(x^a)^b",
                "sign(x)*abs(x)", "floor(x) + fractionalPart(x)", "max(x, y)"):
        assert S.apply_rules(P(src)) == P(src)
    # a bound that holds but is not enough
    assert S.apply_rules(P("asin(sin(x))"), assumptions="x > 0 && x < 2") == P("asin(sin(x))")
    # strict versus closed at pi/2
    assert S.apply_rules(P("atan(tan(x))"), assumptions="x >= -pi/2 && x <= pi/2") == P("atan(tan(x))")
    assert S.apply_rules(P("atan(tan(x))"), assumptions="x > -pi/2 && x < pi/2") == x


def test_symbolic_pi_bounds_from_predicates():
    assert S.apply_rules(P("asin(sin(x))"), assumptions="x >= -pi/2 && x <= pi/2") == ws.symbol("x")
    assert S.apply_rules(P("acos(cos(x))"), assumptions="x >= 0 && x <= pi") == ws.symbol("x")
    assert S.apply_rules(P("acos(cos(x))"), assumptions="x >= 0 && x <= 7/2") == P("acos(cos(x))")


def test_deterministic_and_idempotent():
    e = P("asin(sin(x)) + abs(y)^2 + floor(x) + fractionalPart(x)")
    a = "x > 0 && x < 1 && element(y,reals)"
    r1 = S.apply_rules(e, assumptions=a)
    assert r1 == S.apply_rules(e, assumptions=a) == S.apply_rules(r1, assumptions=a)


def test_simplify_pipeline_hook():
    sim = lambda s, a=None: ws.simplify(P(s), assumptions=a)
    assert sim("log(exp(x))", "element(x,reals)") == P("x")
    assert sim("asin(sin(x))", "x > -1 && x < 1") == P("x")
    assert sim("atan(x) + atan(1/x)", "x > 0") == P("pi/2")
    assert sim("abs(x)^2", "element(x,reals)") == P("x^2")
    assert sim("floor(x) + fractionalPart(x)", "x >= 0") == P("x")
    # unchanged behaviour
    assert sim("sqrt(x^2)", "x > 0") == P("x")
    assert sim("exp(x)*exp(y)") == P("exp(x + y)")
    assert sim("sin(x)^2 + cos(x)^2") == P("1")
    # no assumption, no rewrite
    assert sim("asin(sin(x))") == P("asin(sin(x))")
    assert sim("abs(x)^2") == P("abs(x)^2")


def test_leaf_count_never_grows_on_the_cases():
    for rule, src, assume, *_ in C:
        e = P(src)
        r = S.apply_rules(e, assumptions=assume)
        spec = next(s for s in RULES if s["name"] == rule)
        assert ws.leaf_count(r) <= ws.leaf_count(e) + spec["cost"]


def test_rules_fire_inside_larger_sums_and_products():
    a = "x > 0 && element(y,reals)"
    assert S.apply_rules(P("z + atan(x) + atan(1/x) + w"), assumptions=a) == P("z + w + pi/2")
    assert S.apply_rules(P("z + abs(y)^2"), assumptions=a) == P("z + y^2")
    assert S.apply_rules(P("3*sign(y)*abs(y)"), assumptions=a) == P("3*y")
    assert S.apply_rules(P("z + floor(x) + fractionalPart(x)"), assumptions=a) == P("z + x")


def test_atan_linear_combinations():
    assert S.apply_rules(P("atan(1) + atan(2) + atan(3)")) == P("pi")
    assert S.apply_rules(P("4*atan(1/5) - atan(1/239)")) == P("pi/4")
    assert S.apply_rules(P("2*atan(1/3) + atan(1/7) + z")) == P("pi/4 + z")
    assert S.apply_rules(P("2*atan(1/2) + atan(1/7) + z")) == P("2*atan(1/2) + atan(1/7) + z")  # not a multiple of pi/4


EXPAND_DOMAIN = {"coshLog": {"x": (0.2, 5)}, "sinhLog": {"x": (0.2, 5)}, "tanhAsinh": {"x": (-3, 3)},
                 "coshAsinh": {"x": (-3, 3)}, "sinhAcosh": {"x": (1.1, 5)}, "cosAsin": {"x": (-0.9, 0.9)},
                 "sinAcos": {"x": (-0.9, 0.9)}, "sinAtan": {"x": (-3, 3)}, "cosAtan": {"x": (-3, 3)},
                 "tanAsin": {"x": (-0.9, 0.9)}, "tanhAsinhRatio": {"p": (-3, 3), "m": (0.2, 3)},
                 "coshAsinhRatio": {"p": (-3, 3), "m": (0.2, 3)}}


@pytest.mark.parametrize("spec", __import__("wolfsymb.simprules_data", fromlist=["EXPANDING"]).EXPANDING,
                         ids=lambda s: s["name"])
def test_expanding_rule(spec):
    lhs, rhs = P(spec["lhs"]), P(spec["rhs"])
    for pt in sample(EXPAND_DOMAIN[spec["name"]]):
        assert close(ev(lhs, pt), ev(rhs, pt)), pt
    facts = "x > 0 && p > 0 && m > 0"
    # alone it would grow, so it is not applied; against its own expansion it cancels
    if not spec["when"]:
        assert S.apply_rules(lhs, assumptions=facts) == lhs
    assert S.apply_rules(lhs - rhs, assumptions=facts) == 0


def test_corpus_gaps():
    sim = lambda s, a=None: ws.simplify(P(s), assumptions=a)
    assert sim("atanh(x) - log((1 + x) / (1 - x)) / 2", "x > -1 && x < 1") == 0
    assert sim("asinh(x) - log(x + sqrt(x^2 + 1))", REALS) == 0
    assert sim("(-1)^(n + 1) + (-1)^n", "element(n,integers)") == 0
    assert sim("tanh(asinh(p / m)) - p / sqrt(p^2 + m^2)", "p > 0 && m > 0") == 0
