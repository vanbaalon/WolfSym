"""The simplification rule database (data only; ``simprules`` applies it).

Each rule is a dict with

- ``name``, ``family``: for reports and tests;
- ``lhs``, ``rhs``: strings in expression syntax. The names in ``vars`` are pattern variables (one expression
  each); everything else is literal. ``piecewise(value, condition, ..., default)`` lists the value first, as the
  kernel does;
- ``types``: optional ``{var: kind}`` constraint on one variable, decided when matching. A kind is ``real``,
  ``integer``, ``even`` (an even integer literal), ``positive``, ``negative``, ``nonnegative``, ``nonpositive`` or
  ``nonzero``;
- ``when``: the side condition, a list of alternatives, each a list of predicates over the variables; the rule may
  fire if every predicate of one alternative is proved (predicates: ``element(x, reals|integers)``, ``x < y``,
  ``x <= y``, ``eq(x, y)``, ``ne(x, y)``; ``im(x)`` and ``pi`` may occur in comparisons). An empty ``when`` means
  the identity holds for every value of the variables;
- ``cost``: the largest leaf-count growth the rule may cause at a match (0 when omitted: a rule never makes an
  expression larger). Every rule is a one-way rewrite lhs -> rhs;
- ``direction``: ``reduce`` (the right side is smaller) or ``canonical`` (equal size, picks the preferred form);
- ``mma``: what Mathematica's ``Simplify`` does under the same assumptions, for the audit table in the tests.

A condition that cannot be proved from the assumptions never fires a rule.
"""

_PI2 = "pi/2"


def _r(name, family, lhs, rhs, vars, when=(), types=None, direction="reduce", cost=0, mma="same", nocheck=False, single=False):
    d = dict(name=name, family=family, lhs=lhs, rhs=rhs, vars=tuple(vars), when=[list(a) for a in when],
             direction=direction, cost=cost, mma=mma, nocheck=nocheck, single=single)
    if types:
        d["types"] = dict(types)
    return d


RULES = [
    # -- inverse trigonometric functions of trigonometric functions, on the principal intervals
    _r("asinSin", "inverse", "asin(sin(x))", "x", "x", [["-pi/2 <= x", "x <= pi/2"]]),
    _r("acosCos", "inverse", "acos(cos(x))", "x", "x", [["0 <= x", "x <= pi"]]),
    _r("atanTan", "inverse", "atan(tan(x))", "x", "x", [["-pi/2 < x", "x < pi/2"]]),
    _r("acotCotPos", "inverse", "acot(cot(x))", "x", "x", [["0 < x", "x <= pi/2"]]),
    _r("acotCotNeg", "inverse", "acot(cot(x))", "x", "x", [["-pi/2 < x", "x < 0"]]),
    _r("asecSecLow", "inverse", "asec(sec(x))", "x", "x", [["0 <= x", "x < pi/2"]]),
    _r("asecSecHigh", "inverse", "asec(sec(x))", "x", "x", [["pi/2 < x", "x <= pi"]]),
    _r("acscCscNeg", "inverse", "acsc(csc(x))", "x", "x", [["-pi/2 <= x", "x < 0"]]),
    _r("acscCscPos", "inverse", "acsc(csc(x))", "x", "x", [["0 < x", "x <= pi/2"]]),
    # -- inverse hyperbolic functions of hyperbolic functions
    _r("asinhSinh", "inverse", "asinh(sinh(x))", "x", "x", [["element(x, reals)"]]),
    _r("atanhTanh", "inverse", "atanh(tanh(x))", "x", "x", [["element(x, reals)"]]),
    _r("acoshCosh", "inverse", "acosh(cosh(x))", "abs(x)", "x", [["element(x, reals)"]], mma="Abs[x]"),
    # -- functions of their inverses (valid for every complex argument)
    _r("sinAsin", "inverse", "sin(asin(x))", "x", "x"),
    _r("cosAcos", "inverse", "cos(acos(x))", "x", "x"),
    _r("tanAtan", "inverse", "tan(atan(x))", "x", "x"),
    _r("sinhAsinh", "inverse", "sinh(asinh(x))", "x", "x"),
    _r("coshAcosh", "inverse", "cosh(acosh(x))", "x", "x"),
    _r("tanhAtanh", "inverse", "tanh(atanh(x))", "x", "x"),
    _r("asinPlusAcos", "inverse", "asin(x) + acos(x)", "pi/2", "x"),
    # -- exp and log (exp(log x), floor(floor x), abs(abs x) etc. already evaluate automatically)
    _r("logExpReal", "explog", "log(exp(x))", "x", "x", [["element(x, reals)"], ["-pi < im(x)", "im(x) <= pi"]]),
    # -- powers of powers and roots
    _r("powPowPositive", "power", "(x^a)^b", "x^(a*b)", "xab", [["0 < x", "element(a, reals)"]]),
    _r("powPowInteger", "power", "(x^a)^b", "x^(a*b)", "xab", [["element(b, integers)"]]),
    _r("powPowEven", "power", "(x^a)^b", "abs(x)^(a*b)", "xab", [["element(x, reals)", "element(b, reals)"]],
       types={"a": "even"}),
    # -- arctangent sums
    _r("atanSumReciprocalPos", "atan", "atan(x) + atan(y)", "pi/2", "xy", [["0 < x", "eq(x*y, 1)"]]),
    _r("atanSumReciprocalNeg", "atan", "atan(x) + atan(y)", "-pi/2", "xy", [["x < 0", "eq(x*y, 1)"]]),
    _r("atanSumBelowOne", "atan", "atan(x) + atan(y)", "atan((x + y)/(1 - x*y))", "xy",
       [["x*y < 1", "element(x, reals)", "element(y, reals)"]]),
    _r("atanSumAbovePos", "atan", "atan(x) + atan(y)", "pi + atan((x + y)/(1 - x*y))", "xy",
       [["1 < x*y", "0 < x"]]),
    # atan of a negative literal evaluates to -atan, so the negated forms occur as -atan(x) - atan(y)
    _r("atanNegSumReciprocal", "atan", "-atan(x) - atan(y)", "-pi/2", "xy", [["0 < x", "eq(x*y, 1)"]]),
    _r("atanNegSumBelowOne", "atan", "-atan(x) - atan(y)", "-atan((x + y)/(1 - x*y))", "xy",
       [["x*y < 1", "element(x, reals)", "element(y, reals)"]]),
    _r("atanNegSumAbove", "atan", "-atan(x) - atan(y)", "-pi - atan((x + y)/(1 - x*y))", "xy",
       [["1 < x*y", "0 < x"]]),
    _r("atanDifference", "atan", "atan(x) - atan(y)", "atan((x - y)/(1 + x*y))", "xy",
       [["-1 < x*y", "element(x, reals)", "element(y, reals)"]]),
    _r("atanPlusAcotPos", "atan", "atan(x) + acot(x)", "pi/2", "x", [["0 < x"]]),
    _r("atanPlusAcotNeg", "atan", "atan(x) + acot(x)", "-pi/2", "x", [["x < 0"]]),
    # -- inverse hyperbolic functions and logarithms
    _r("logToAsinh", "invhyp", "log(x + sqrt(x^2 + 1))", "asinh(x)", "x", [["element(x, reals)"]]),
    _r("logToAcosh", "invhyp", "log(x + sqrt(x^2 - 1))", "acosh(x)", "x", [["1 <= x"]]),
    _r("logToAtanh", "invhyp", "log((1 + x)/(1 - x))/2", "atanh(x)", "x", [["-1 < x", "x < 1"]]),
    _r("logSplitToAtanh", "invhyp", "log(1 + x)/2 - log(1 - x)/2", "atanh(x)", "x", [["-1 < x", "x < 1"]]),
    _r("logSplitToAtanhNeg", "invhyp", "log(1 - x)/2 - log(1 + x)/2", "-atanh(x)", "x", [["-1 < x", "x < 1"]]),
    # -- inverse trigonometric algebra on [0, 1] and [-1, 1]
    _r("acosSqrtToAsin", "inverse", "acos(sqrt(1 - x^2))", "asin(x)", "x", [["0 <= x", "x <= 1"]]),
    _r("asinSqrtToAcos", "inverse", "asin(sqrt(1 - x^2))", "acos(x)", "x", [["0 <= x", "x <= 1"]]),
    _r("acosNegation", "inverse", "acos(-x) + acos(x)", "pi", "x", [["-1 <= x", "x <= 1"]]),
    # -- odd and even integer shifts of (-1)^n, floor and ceil of a negation, mod 1
    _r("minusOnePowerShift", "floor", "(-1)^(n + k)", "fn:minusOneShift", "nk", types={"k": "literalinteger"},
       direction="canonical", cost=2, nocheck=True),
    _r("minusOneEvenPower", "floor", "(-1)^(2*k)", "1", "k", [["element(k, integers)"]]),
    _r("modOneFrac", "floor", "mod(x, 1)", "fractionalPart(x)", "x", [["0 <= x"]], direction="canonical"),
    _r("ceilNegation", "floor", "ceil(-x)", "-floor(x)", "x", [["element(x, reals)"]], direction="canonical"),
    _r("floorNegation", "floor", "floor(-x)", "-ceil(x)", "x", [["element(x, reals)"]], direction="canonical"),
    # -- secant
    _r("sqrtOnePlusTanSquared", "inverse", "sqrt(1 + tan(x)^2)", "sec(x)", "x", [["-pi/2 < x", "x < pi/2"]]),
    _r("sqrtSecSquared", "inverse", "sqrt(sec(x)^2)", "sec(x)", "x", [["-pi/2 < x", "x < pi/2"]]),
    # -- abs, sign, conjugate under real facts
    _r("absSquared", "abs", "abs(x)^n", "x^n", "xn", [["element(x, reals)"]], types={"n": "even"}),
    _r("signTimesAbs", "abs", "sign(x)*abs(x)", "x", "x", [["element(x, reals)"]]),
    _r("signTimesSelf", "abs", "sign(x)*x", "abs(x)", "x", [["element(x, reals)"]]),
    _r("signPositive", "abs", "sign(x)", "1", "x", [["0 < x"]]),
    _r("signNegative", "abs", "sign(x)", "-1", "x", [["x < 0"]]),
    _r("signSquared", "abs", "sign(x)^2", "1", "x", [["element(x, reals)", "ne(x, 0)"]]),
    _r("absSign", "abs", "abs(sign(x))", "1", "x", [["element(x, reals)", "ne(x, 0)"]]),
    _r("timesConjugate", "abs", "x*conjugate(x)", "abs(x)^2", "x", direction="canonical", mma="Abs[x]^2"),
    _r("absExp", "abs", "abs(exp(x))", "exp(re(x))", "x", direction="canonical"),
    # -- floor, ceiling, round, truncate, fractional part, mod
    _r("floorInteger", "floor", "floor(x)", "x", "x", [["element(x, integers)"]]),
    _r("ceilInteger", "floor", "ceil(x)", "x", "x", [["element(x, integers)"]]),
    _r("roundInteger", "floor", "round(x)", "x", "x", [["element(x, integers)"]]),
    _r("truncateInteger", "floor", "truncate(x)", "x", "x", [["element(x, integers)"]]),
    _r("fracInteger", "floor", "fractionalPart(x)", "0", "x", [["element(x, integers)"]]),
    _r("floorShift", "floor", "floor(x + n)", "floor(x) + n", "xn", [["element(n, integers)"]],
       types={"n": "integer"}, direction="canonical"),
    _r("ceilShift", "floor", "ceil(x + n)", "ceil(x) + n", "xn", [["element(n, integers)"]],
       types={"n": "integer"}, direction="canonical"),
    _r("roundShift", "floor", "round(x + n)", "round(x) + n", "xn", [["element(n, integers)"]],
       types={"n": "integer"}, direction="canonical"),
    _r("floorPlusFrac", "floor", "floor(x) + fractionalPart(x)", "x", "x", [["0 <= x"]]),
    _r("ceilPlusFracNeg", "floor", "ceil(x) + fractionalPart(x)", "x", "x", [["x <= 0"]]),
    _r("truncatePlusFrac", "floor", "truncate(x) + fractionalPart(x)", "x", "x", [["element(x, reals)"]]),
    _r("floorPlusMod", "floor", "floor(x) + mod(x, 1)", "x", "x", [["element(x, reals)"]]),
    _r("modInteger", "floor", "mod(x, 1)", "0", "x", [["element(x, integers)"]]),
    _r("modShift", "floor", "mod(x + k*m, m)", "mod(x, m)", "xkm",
       [["element(k, integers)", "element(m, reals)", "ne(m, 0)"]], types={"k": "integer"}),
    _r("modMultiple", "floor", "mod(k*m, m)", "0", "km",
       [["element(k, integers)", "element(m, reals)", "ne(m, 0)"]], types={"k": "integer"}),
    _r("modMod", "floor", "mod(mod(x, m), m)", "mod(x, m)", "xm", [["element(m, reals)", "ne(m, 0)"]]),
    _r("modSmall", "floor", "mod(x, m)", "x", "xm", [["0 <= x", "x < m"]]),
    # -- piecewise, max, min
    _r("pwAbsA", "piecewise", "piecewise(x, 0 < x, -x)", "abs(x)", "x", [["element(x, reals)"]]),
    _r("pwAbsB", "piecewise", "piecewise(x, 0 <= x, -x)", "abs(x)", "x", [["element(x, reals)"]]),
    _r("pwAbsC", "piecewise", "piecewise(-x, x < 0, x)", "abs(x)", "x", [["element(x, reals)"]]),
    _r("pwAbsD", "piecewise", "piecewise(-x, x <= 0, x)", "abs(x)", "x", [["element(x, reals)"]]),
    _r("pwMaxA", "piecewise", "piecewise(x, y < x, y)", "max(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMaxB", "piecewise", "piecewise(x, y <= x, y)", "max(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMaxC", "piecewise", "piecewise(y, x < y, x)", "max(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMaxD", "piecewise", "piecewise(y, x <= y, x)", "max(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMinA", "piecewise", "piecewise(x, x < y, y)", "min(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMinB", "piecewise", "piecewise(x, x <= y, y)", "min(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMinC", "piecewise", "piecewise(y, y < x, x)", "min(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwMinD", "piecewise", "piecewise(y, y <= x, x)", "min(x, y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    _r("pwSign", "piecewise", "piecewise(1, 0 < x, -1, x < 0, 0)", "sign(x)", "x", [["element(x, reals)"]]),
    _r("maxNegation", "piecewise", "max(x, -x)", "abs(x)", "x", [["element(x, reals)"]]),
    _r("minNegation", "piecewise", "min(x, -x)", "-abs(x)", "x", [["element(x, reals)"]]),
    _r("maxOrdered", "piecewise", "max(x, y)", "y", "xy", [["x <= y"]]),
    _r("maxOrderedRev", "piecewise", "max(x, y)", "x", "xy", [["y <= x"]]),
    _r("minOrdered", "piecewise", "min(x, y)", "x", "xy", [["x <= y"]]),
    _r("minOrderedRev", "piecewise", "min(x, y)", "y", "xy", [["y <= x"]]),
]


# Rules that enlarge their match; they are tried on the whole expression and kept only when the result has fewer
# leaves than before (for example when the expansion cancels against another term).
EXPANDING = [
    _r("tanhAsinhRatio", "hyperbolic", "tanh(asinh(p/m))", "p/sqrt(p^2 + m^2)", "pm", [["0 < m"]]),
    _r("coshAsinhRatio", "hyperbolic", "cosh(asinh(p/m))", "sqrt(p^2 + m^2)/m", "pm", [["0 < m"]]),
    _r("coshLog", "hyperbolic", "cosh(log(x))", "(x + 1/x)/2", "x"),
    _r("sinhLog", "hyperbolic", "sinh(log(x))", "(x - 1/x)/2", "x"),
    _r("tanhAsinh", "hyperbolic", "tanh(asinh(x))", "x/sqrt(1 + x^2)", "x"),
    _r("coshAsinh", "hyperbolic", "cosh(asinh(x))", "sqrt(1 + x^2)", "x"),
    _r("sinhAcosh", "hyperbolic", "sinh(acosh(x))", "sqrt(x - 1)*sqrt(x + 1)", "x"),
    _r("cosAsin", "inverse", "cos(asin(x))", "sqrt(1 - x^2)", "x"),
    _r("sinAcos", "inverse", "sin(acos(x))", "sqrt(1 - x^2)", "x"),
    _r("sinAtan", "inverse", "sin(atan(x))", "x/sqrt(1 + x^2)", "x"),
    _r("cosAtan", "inverse", "cos(atan(x))", "1/sqrt(1 + x^2)", "x"),
    _r("tanAsin", "inverse", "tan(asin(x))", "x/sqrt(1 - x^2)", "x"),
    _r("cosDoubleAcos", "inverse", "cos(2*acos(x))", "2*x^2 - 1", "x"),
    _r("cosDoubleAsin", "inverse", "cos(2*asin(x))", "1 - 2*x^2", "x"),
    _r("sinDoubleAsin", "inverse", "sin(2*asin(x))", "2*x*sqrt(1 - x^2)", "x"),
    _r("sinDoubleAcos", "inverse", "sin(2*acos(x))", "2*x*sqrt(1 - x^2)", "x"),
    _r("cosDoubleAtan", "inverse", "cos(2*atan(x))", "(1 - x^2)/(1 + x^2)", "x"),
    _r("sinDoubleAtan", "inverse", "sin(2*atan(x))", "2*x/(1 + x^2)", "x"),
    _r("tanDoubleAtan", "inverse", "tan(2*atan(x))", "2*x/(1 - x^2)", "x"),
]


# Moves for the search only (``simpsearch``): they enlarge their match and are never applied by the greedy pass.
MOVES = [
    # -- addition theorems, as moves only: the search takes the larger form when it cancels against other terms
    _r("cosSum", "trigAddition", "cos(x + y)", "cos(x)*cos(y) - sin(x)*sin(y)", "xy"),
    _r("cosDifference", "trigAddition", "cos(x - y)", "cos(x)*cos(y) + sin(x)*sin(y)", "xy"),
    _r("sinSum", "trigAddition", "sin(x + y)", "sin(x)*cos(y) + cos(x)*sin(y)", "xy"),
    _r("sinDifference", "trigAddition", "sin(x - y)", "sin(x)*cos(y) - cos(x)*sin(y)", "xy"),
]


# -- trigonometric and hyperbolic rules (core plan C3, W4-4) ---------------------------------------------------------
#
# The rules of Fu, Zhong, Zeng, "Automated and readable simplification of trigonometric expressions" (Math. Comput.
# Modelling 44, 2006), written as data. Their TR numbers: TR1 (sec, csc through cos, sin) is the reverse direction of the
# product rules below; TR2 (tan = sin/cos) and its inverse are the product rules; TR5/TR6 and TR7 (powers) are
# the Pythagorean forms; TR8 (products to sums) and TR9/TR10 (sums to products, addition theorems) are the folds
# and, as search moves, MOVES; TR11 (double angle) and TR12 (tan of a sum) are the double-angle and tan-sum rules;
# TR13 (tan a tan b) is not needed. The hyperbolic rules follow from the circular ones by Osborn's rule
# (cos -> cosh, sin^2 -> -sinh^2 in a product of two sines; Osborn, Math. Gazette 1902). All identities hold for
# every complex argument at which both sides are defined; each rule is a reduction (or the equal-size canonical
# choice) under the leaf-count measure.

def _trig_rules():
    out = []
    add = out.append
    for fam, c in (("trig", ""), ("hyp", "h")):
        s, k, t, ct, se, cs = (f"sin{c}", f"cos{c}", f"tan{c}", f"cot{c}", f"sec{c}", f"csc{c}")
        N = lambda n: n[0].upper() + n[1:]
        f = lambda n, a="x": f"{n}({a})"
        sec, csc = (f"sech" if c else "sec"), (f"csch" if c else "csc")
        if not c:
            # Pythagorean forms
            add(_r("oneMinusSinSq", fam, "1 - sin(x)^2", "cos(x)^2", "x"))
            add(_r("oneMinusCosSq", fam, "1 - cos(x)^2", "sin(x)^2", "x"))
            add(_r("onePlusTanSq", fam, "1 + tan(x)^2", "sec(x)^2", "x"))
            add(_r("onePlusCotSq", fam, "1 + cot(x)^2", "csc(x)^2", "x"))
            add(_r("secSqMinusOne", fam, "sec(x)^2 - 1", "tan(x)^2", "x"))
            add(_r("cscSqMinusOne", fam, "csc(x)^2 - 1", "cot(x)^2", "x"))
            add(_r("oneMinusSecSq", fam, "1 - sec(x)^2", "-tan(x)^2", "x"))
            add(_r("oneMinusCscSq", fam, "1 - csc(x)^2", "-cot(x)^2", "x"))
            add(_r("secSqMinusTanSq", fam, "sec(x)^2 - tan(x)^2", "1", "x"))
            add(_r("cscSqMinusCotSq", fam, "csc(x)^2 - cot(x)^2", "1", "x"))
            add(_r("tanSqMinusSecSq", fam, "tan(x)^2 - sec(x)^2", "-1", "x"))
            add(_r("cotSqMinusCscSq", fam, "cot(x)^2 - csc(x)^2", "-1", "x"))
            # quotients (TR2 reversed) and a function times a reciprocal-related one
            add(_r("sinOverCos", fam, "sin(x)/cos(x)", "tan(x)", "x"))
            add(_r("cosOverSin", fam, "cos(x)/sin(x)", "cot(x)", "x"))
            add(_r("tanTimesCos", fam, "tan(x)*cos(x)", "sin(x)", "x"))
            add(_r("cotTimesSin", fam, "cot(x)*sin(x)", "cos(x)", "x"))
            add(_r("secTimesSin", fam, "sec(x)*sin(x)", "tan(x)", "x"))
            add(_r("cscTimesCos", fam, "csc(x)*cos(x)", "cot(x)", "x"))
            add(_r("cscTimesTan", fam, "csc(x)*tan(x)", "sec(x)", "x"))
            add(_r("secTimesCot", fam, "sec(x)*cot(x)", "csc(x)", "x"))
            # double angle and addition theorems read from right to left
            add(_r("sinDouble", fam, "2*sin(x)*cos(x)", "sin(2*x)", "x"))
            add(_r("cosDoubleA", fam, "cos(x)^2 - sin(x)^2", "cos(2*x)", "x"))
            add(_r("cosDoubleB", fam, "2*cos(x)^2 - 1", "cos(2*x)", "x"))
            add(_r("cosDoubleC", fam, "1 - 2*sin(x)^2", "cos(2*x)", "x"))
            add(_r("tanDouble", fam, "2*tan(x)/(1 - tan(x)^2)", "tan(2*x)", "x"))
            add(_r("sinFoldSum", fam, "sin(x)*cos(y) + cos(x)*sin(y)", "sin(x + y)", "xy"))
            add(_r("sinFoldDiff", fam, "sin(x)*cos(y) - cos(x)*sin(y)", "sin(x - y)", "xy"))
            add(_r("cosFoldSum", fam, "cos(x)*cos(y) - sin(x)*sin(y)", "cos(x + y)", "xy"))
            add(_r("cosFoldDiff", fam, "cos(x)*cos(y) + sin(x)*sin(y)", "cos(x - y)", "xy"))
            add(_r("tanFoldSum", fam, "(tan(x) + tan(y))/(1 - tan(x)*tan(y))", "tan(x + y)", "xy"))
            add(_r("tanFoldDiff", fam, "(tan(x) - tan(y))/(1 + tan(x)*tan(y))", "tan(x - y)", "xy"))
            add(_r("cotFoldSum", fam, "(cot(x)*cot(y) - 1)/(cot(x) + cot(y))", "cot(x + y)", "xy"))
            add(_r("cotFoldDiff", fam, "(cot(x)*cot(y) + 1)/(cot(y) - cot(x))", "cot(x - y)", "xy"))
            # half angle
            add(_r("halfTanA", fam, "sin(x)/(1 + cos(x))", "tan(x/2)", "x"))
            add(_r("halfTanB", fam, "(1 - cos(x))/sin(x)", "tan(x/2)", "x"))
            add(_r("halfCotA", fam, "sin(x)/(1 - cos(x))", "cot(x/2)", "x"))
            add(_r("halfCotB", fam, "(1 + cos(x))/sin(x)", "cot(x/2)", "x"))
            add(_r("halfTanSq", fam, "(1 - cos(x))/(1 + cos(x))", "tan(x/2)^2", "x"))
            add(_r("halfCotSq", fam, "(1 + cos(x))/(1 - cos(x))", "cot(x/2)^2", "x"))
        else:
            add(_r("coshSqMinusOne", fam, "cosh(x)^2 - 1", "sinh(x)^2", "x"))
            add(_r("onePlusSinhSq", fam, "1 + sinh(x)^2", "cosh(x)^2", "x"))
            add(_r("oneMinusCoshSq", fam, "1 - cosh(x)^2", "-sinh(x)^2", "x"))
            add(_r("oneMinusTanhSq", fam, "1 - tanh(x)^2", "sech(x)^2", "x"))
            add(_r("cothSqMinusOne", fam, "coth(x)^2 - 1", "csch(x)^2", "x"))
            add(_r("oneMinusCothSq", fam, "1 - coth(x)^2", "-csch(x)^2", "x"))
            add(_r("oneMinusSechSq", fam, "1 - sech(x)^2", "tanh(x)^2", "x"))
            add(_r("cschSqPlusOne", fam, "csch(x)^2 + 1", "coth(x)^2", "x"))
            add(_r("sechSqPlusTanhSq", fam, "sech(x)^2 + tanh(x)^2", "1", "x"))
            add(_r("cothSqMinusCschSq", fam, "coth(x)^2 - csch(x)^2", "1", "x"))
            add(_r("sinhOverCosh", fam, "sinh(x)/cosh(x)", "tanh(x)", "x"))
            add(_r("coshOverSinh", fam, "cosh(x)/sinh(x)", "coth(x)", "x"))
            add(_r("tanhTimesCosh", fam, "tanh(x)*cosh(x)", "sinh(x)", "x"))
            add(_r("cothTimesSinh", fam, "coth(x)*sinh(x)", "cosh(x)", "x"))
            add(_r("sechTimesSinh", fam, "sech(x)*sinh(x)", "tanh(x)", "x"))
            add(_r("cschTimesCosh", fam, "csch(x)*cosh(x)", "coth(x)", "x"))
            add(_r("cschTimesTanh", fam, "csch(x)*tanh(x)", "sech(x)", "x"))
            add(_r("sechTimesCoth", fam, "sech(x)*coth(x)", "csch(x)", "x"))
            add(_r("sinhDouble", fam, "2*sinh(x)*cosh(x)", "sinh(2*x)", "x"))
            add(_r("coshDoubleA", fam, "cosh(x)^2 + sinh(x)^2", "cosh(2*x)", "x"))
            add(_r("coshDoubleB", fam, "2*cosh(x)^2 - 1", "cosh(2*x)", "x"))
            add(_r("coshDoubleC", fam, "1 + 2*sinh(x)^2", "cosh(2*x)", "x"))
            add(_r("tanhDouble", fam, "2*tanh(x)/(1 + tanh(x)^2)", "tanh(2*x)", "x"))
            add(_r("sinhFoldSum", fam, "sinh(x)*cosh(y) + cosh(x)*sinh(y)", "sinh(x + y)", "xy"))
            add(_r("sinhFoldDiff", fam, "sinh(x)*cosh(y) - cosh(x)*sinh(y)", "sinh(x - y)", "xy"))
            add(_r("coshFoldSum", fam, "cosh(x)*cosh(y) + sinh(x)*sinh(y)", "cosh(x + y)", "xy"))
            add(_r("coshFoldDiff", fam, "cosh(x)*cosh(y) - sinh(x)*sinh(y)", "cosh(x - y)", "xy"))
            add(_r("tanhFoldSum", fam, "(tanh(x) + tanh(y))/(1 + tanh(x)*tanh(y))", "tanh(x + y)", "xy"))
            add(_r("tanhFoldDiff", fam, "(tanh(x) - tanh(y))/(1 - tanh(x)*tanh(y))", "tanh(x - y)", "xy"))
            add(_r("halfTanhA", fam, "sinh(x)/(1 + cosh(x))", "tanh(x/2)", "x"))
            add(_r("halfTanhB", fam, "(cosh(x) - 1)/sinh(x)", "tanh(x/2)", "x"))
            add(_r("halfTanhSq", fam, "(cosh(x) - 1)/(cosh(x) + 1)", "tanh(x/2)^2", "x"))
    return out


def _reciprocal_rules():
    out = []
    for f, g in (("sec", "cos"), ("csc", "sin"), ("sech", "cosh"), ("csch", "sinh"), ("tan", "cot"), ("cot", "tan"),
                 ("tanh", "coth"), ("coth", "tanh")):
        for k in ("", "^2"):
            out.append(_r(f"recip{f[0].upper()}{f[1:]}{'Sq' if k else ''}", "trig", f"1/{f}(x){k}", f"{g}(x){k}", "x"))
    return out


RULES += _trig_rules()
RULES += [
    # absolute values of trigonometric functions on the interval where the sign is fixed
    _r("absCosCentral", "abs", "abs(cos(x))", "cos(x)", "x", [["-pi/2 <= x", "x <= pi/2"]]),
    _r("absSinPositive", "abs", "abs(sin(x))", "sin(x)", "x", [["0 <= x", "x <= pi"]]),
    _r("absSinNegative", "abs", "abs(sin(x))", "-sin(x)", "x", [["-pi <= x", "x <= 0"]], cost=1),
    _r("absCoshAlways", "abs", "abs(cosh(x))", "cosh(x)", "x", [["element(x, reals)"]]),
    _r("absSechAlways", "abs", "abs(sech(x))", "sech(x)", "x", [["element(x, reals)"]]),
    # principal branch of the Lambert function: W(x e^x) = x for x >= -1
    _r("lambertWExp", "special", "productLog(x*exp(x))", "x", "x", [["-1 <= x"]]),
    # acot(y) = atan(1/y) is how the converter writes ArcCot; 1/cot(x) -> tan(x) first, then atanTan applies
    _r("atanCot", "inverse", "atan(cot(x))", "pi/2 - x", "x", [["0 < x", "x < pi"]], cost=6),
]


RULES += _reciprocal_rules()

# Products to sums and sums to products (TR8 and TR9 of Fu, Zhong, Zeng) as search moves: they enlarge the match, and
# the search takes them only when the result cancels against other terms. ``single`` moves are tried one site at a time
# and are left out of the saturation round (they undo each other). The hyperbolic forms follow by Osborn's rule.
MOVES += [
    _r("sinSinToSum", "trigProduct", "sin(x)*sin(y)", "(cos(x - y) - cos(x + y))/2", "xy", single=True),
    _r("cosCosToSum", "trigProduct", "cos(x)*cos(y)", "(cos(x - y) + cos(x + y))/2", "xy", single=True),
    _r("sinCosToSum", "trigProduct", "sin(x)*cos(y)", "(sin(x + y) + sin(x - y))/2", "xy", single=True),
    _r("sinhSinhToSum", "trigProduct", "sinh(x)*sinh(y)", "(cosh(x + y) - cosh(x - y))/2", "xy", single=True),
    _r("coshCoshToSum", "trigProduct", "cosh(x)*cosh(y)", "(cosh(x + y) + cosh(x - y))/2", "xy", single=True),
    _r("sinhCoshToSum", "trigProduct", "sinh(x)*cosh(y)", "(sinh(x + y) + sinh(x - y))/2", "xy", single=True),
    _r("sinPlusSin", "trigSum", "sin(x) + sin(y)", "2*sin((x + y)/2)*cos((x - y)/2)", "xy", single=True),
    _r("sinMinusSin", "trigSum", "sin(x) - sin(y)", "2*cos((x + y)/2)*sin((x - y)/2)", "xy", single=True),
    _r("cosPlusCos", "trigSum", "cos(x) + cos(y)", "2*cos((x + y)/2)*cos((x - y)/2)", "xy", single=True),
    _r("cosMinusCos", "trigSum", "cos(x) - cos(y)", "-2*sin((x + y)/2)*sin((x - y)/2)", "xy", single=True),
    _r("sinhPlusSinh", "trigSum", "sinh(x) + sinh(y)", "2*sinh((x + y)/2)*cosh((x - y)/2)", "xy", single=True),
    _r("sinhMinusSinh", "trigSum", "sinh(x) - sinh(y)", "2*cosh((x + y)/2)*sinh((x - y)/2)", "xy", single=True),
    _r("coshPlusCosh", "trigSum", "cosh(x) + cosh(y)", "2*cosh((x + y)/2)*cosh((x - y)/2)", "xy", single=True),
    _r("coshMinusCosh", "trigSum", "cosh(x) - cosh(y)", "2*sinh((x + y)/2)*sinh((x - y)/2)", "xy", single=True),
    _r("sinDoubleExpand", "trigAddition", "sin(2*x)", "2*sin(x)*cos(x)", "x", single=True),
    _r("cosDoubleExpand", "trigAddition", "cos(2*x)", "2*cos(x)^2 - 1", "x", single=True),
    _r("sinhDoubleExpand", "trigAddition", "sinh(2*x)", "2*sinh(x)*cosh(x)", "x", single=True),
    _r("coshDoubleExpand", "trigAddition", "cosh(2*x)", "2*cosh(x)^2 - 1", "x", single=True),
]


# -- W6-4 (core plan C3, second corpus): functional equations, branch rules and recognisers --------------------------
#
# Polylogarithm functional equations of weight 2 (Lewin, Polylogarithms and Associated Functions, 1981, ch. 1; Zagier,
# "The dilogarithm function", 2007): reflection Li2(x) + Li2(1-x), inversion Li2(-x) + Li2(-1/x) and the duplication
# Li2(x) + Li2(-x) = Li2(x^2)/2 hold on the real intervals stated; they enlarge their match and are therefore expanding
# rules (kept only when the whole expression shrinks, i.e. when the pieces cancel against other terms).
# Hurwitz zeta shift, Li_{-n} closed forms, the Lambert W identities and the logarithm rules below are one-line
# consequences of their defining relations (DLMF 25.11.3, 25.12.?, 4.13.?); each carries its real or positivity domain.
EXPANDING_W6 = [
    _r("li2Reflection", "polylog", "polyLog(2, x) + polyLog(2, y)", "pi^2/6 - log(x)*log(y)", "xy",
       [["0 < x", "x < 1", "eq(x + y, 1)"]]),
    _r("li2ReflectionNeg", "polylog", "-polyLog(2, x) - polyLog(2, y)", "log(x)*log(y) - pi^2/6", "xy",
       [["0 < x", "x < 1", "eq(x + y, 1)"]]),
    _r("li2Inversion", "polylog", "polyLog(2, x) + polyLog(2, y)", "-pi^2/6 - log(-x)^2/2", "xy",
       [["x < 0", "eq(x*y, 1)"]]),
    _r("li2InversionNeg", "polylog", "-polyLog(2, x) - polyLog(2, y)", "pi^2/6 + log(-x)^2/2", "xy",
       [["x < 0", "eq(x*y, 1)"]]),
    _r("li2Duplication", "polylog", "polyLog(2, x) + polyLog(2, y)", "polyLog(2, x^2)/2", "xy",
       [["-1 <= x", "x <= 1", "eq(x + y, 0)"]]),
    _r("li2DuplicationNeg", "polylog", "-polyLog(2, x) - polyLog(2, y)", "-polyLog(2, x^2)/2", "xy",
       [["-1 <= x", "x <= 1", "eq(x + y, 0)"]]),
    _r("hurwitzShift", "polylog", "hurwitzZeta(s, x) - hurwitzZeta(s, y)", "x^(-s)", "sxy",
       [["0 < x", "eq(y, x + 1)"]]),
    _r("hurwitzShiftNeg", "polylog", "hurwitzZeta(s, y) - hurwitzZeta(s, x)", "-x^(-s)", "sxy",
       [["0 < x", "eq(y, x + 1)"]]),
    _r("lambertWExpRatio", "special", "exp(productLog(x))", "x/productLog(x)", "x", [["ne(x, 0)"]]),
    _r("sphericalBessel0", "special", "sphericalBesselJ(0, x)", "sin(x)/x", "x", [["ne(x, 0)"]]),
    _r("sphericalBesselY0", "special", "sphericalBesselY(0, x)", "-cos(x)/x", "x", [["ne(x, 0)"]]),
    _r("logTanhSplit", "logbranch", "log(tanh(x))", "log(sinh(x)) - log(cosh(x))", "x", [["0 < x"]]),
    _r("logCothSplit", "logbranch", "log(coth(x))", "log(cosh(x)) - log(sinh(x))", "x", [["0 < x"]]),
    _r("logTanSplit", "logbranch", "log(tan(x))", "log(sin(x)) - log(cos(x))", "x", [["0 < x", "x < pi/2"]]),
    _r("logCotSplit", "logbranch", "log(cot(x))", "log(cos(x)) - log(sin(x))", "x", [["0 < x", "x < pi/2"]]),
    _r("sinhAtanh", "hyperbolic", "sinh(atanh(x))", "x/sqrt(1 - x^2)", "x", [["-1 < x", "x < 1"]]),
    _r("coshAtanh", "hyperbolic", "cosh(atanh(x))", "1/sqrt(1 - x^2)", "x", [["-1 < x", "x < 1"]]),
    _r("sqrtQuotientPositive", "nested", "sqrt(p/q)", "fn:sqrtQuotient", "pq", [["0 < p", "0 < q"]]),
    _r("sqrtSumSquared", "nested", "(sqrt(p) + sqrt(q))^2", "fn:sqrtSumSquared", "pq", [["0 <= p", "0 <= q"]]),
    _r("acoshReciprocal", "invhyp", "acosh(1/x)", "log((1 + sqrt(1 - x^2))/x)", "x", [["0 < x", "x <= 1"]]),
    _r("fibonacciCassini", "special", "fibonacci(p)*fibonacci(q)", "fibonacci((p + q)/2)^2 + (-1)^((p + q)/2)",
       "pq", [["element((p + q)/2, integers)", "eq(p - q, 2)"]]),
]

RULES_W6 = [
    _r("polyLogMinus1", "polylog", "polyLog(-1, x)", "x/(x - 1)^2", "x", cost=4),
    _r("polyLogMinus2", "polylog", "polyLog(-2, x)", "-x*(1 + x)/(x - 1)^3", "x", cost=8),
    _r("erfImaginary", "special", "erf(I*x)", "I*erfi(x)", "x", direction="canonical"),
    _r("expPowerInteger", "power", "exp(x)^n", "exp(n*x)", "xn", [["element(n, integers)"]]),
    _r("logExpOverExp", "logbranch", "log(exp(x) + 1) + log(1/(exp(y) + 1))", "x", "xy",
       [["element(x, reals)", "eq(x + y, 0)"]]),
    _r("logExpQuotient", "logbranch", "log((exp(x) + 1)/(exp(y) + 1))", "x", "xy",
       [["element(x, reals)", "eq(x + y, 0)"]]),
    _r("logExpOverExpB", "logbranch", "log(exp(x) + 1) - log(exp(y) + 1)", "x", "xy",
       [["element(x, reals)", "eq(x + y, 0)"]]),
    _r("powLogSwap", "logbranch", "x^log(y) - y^log(x)", "0", "xy", [["0 < x", "0 < y"]]),
    _r("sqrtExpReal", "logbranch", "sqrt(exp(x))", "exp(x/2)", "x", [["element(x, reals)"]]),
    _r("expTimesLogPositive", "logbranch", "exp(a*log(x))", "x^a", "xa", [["0 < x"]]),
    _r("logToAtanhRatio", "invhyp", "log((1 - x)/(1 + x))", "-2*atanh(x)", "x", [["-1 < x", "x < 1"]]),
    _r("logToAtanhApart", "invhyp", "log(2/(x + 1) - 1)", "-2*atanh(x)", "x", [["-1 < x", "x < 1"]]),
    _r("logPlusLambertW", "special", "log(productLog(x)) + productLog(x)", "log(x)", "x", [["0 < x"]]),
    _r("sqrtPerfectSquareSurd", "nested", "sqrt(a^2 + 2*a*sqrt(b) + b)", "a + sqrt(b)", "ab",
       [["0 <= a", "0 <= b"]]),
    _r("sqrtPerfectSquareSurdNeg", "nested", "sqrt(a^2 - 2*a*sqrt(b) + b)", "abs(a - sqrt(b))", "ab",
       [["element(a, reals)", "0 <= b"]], cost=2),
    _r("sqrtTanhSquared", "hyperbolic", "sqrt(tanh(x)^2)", "tanh(x)", "x", [["0 <= x"]]),
    _r("sqrtTanhSquaredNeg", "hyperbolic", "sqrt(tanh(x)^2)", "-tanh(x)", "x", [["x <= 0"]], cost=1),
    _r("oneMinusInvCoshSq", "hyperbolic", "1 - 1/cosh(x)^2", "tanh(x)^2", "x"),
    _r("absSinhPositive", "abs", "abs(sinh(x))", "sinh(x)", "x", [["0 <= x"]]),
    _r("absSinhNegative", "abs", "abs(sinh(x))", "-sinh(x)", "x", [["x <= 0"]], cost=1),
    _r("absPowerInteger", "abs", "abs(x^n)", "abs(x)^n", "xn", [["element(n, integers)"]], direction="canonical"),
    _r("halfAngleTanCot", "trig", "tan(x/2) + cot(x/2)", "2*csc(x)", "x"),
    _r("halfAngleTanCotDiff", "trig", "tan(x/2) - cot(x/2)", "-2*cot(x)", "x"),
    _r("cosDoubleOverDiff", "trig", "cos(2*x)/(cos(x) - sin(x))", "cos(x) + sin(x)", "x"),
    _r("cosDoubleOverSum", "trig", "cos(2*x)/(cos(x) + sin(x))", "cos(x) - sin(x)", "x"),
]

# Wave 9 (W9-5): the corpus-1 rows still above Mathematica's leaf count. Plain lhs -> rhs rules of the existing kinds.
RULES_W6 += [
    # |x||y| = |x y| for every complex x, y; log of a product of nonnegative reals (log 0 = -oo on both sides)
    _r("logAbsSum", "explog", "log(abs(x)) + log(abs(y))", "log(abs(x*y))", "xy"),
    # |x^a| = x^a for x > 0 and real a (abs(sqrt(x)) with x > 0)
    _r("absRealPowerPositive", "abs", "abs(x^a)", "x^a", "xa", [["0 < x", "element(a, reals)"]]),
    # theta = acos(1/x) lies in [0, pi/2) for x >= 1 and tan(theta) = sqrt(x^2 - 1)
    _r("atanSqrtToAcos", "inverse", "atan(sqrt(x^2 - 1))", "acos(1/x)", "x", [["1 <= x"]]),
    # fractionalPart(x) = x - truncate(x) (Mathematica's FractionalPart): x itself on (-1, 1)
    _r("fracUnitInterval", "floor", "fractionalPart(x)", "x", "x", [["-1 < x", "x < 1"]]),
    _r("maxMinusMin", "piecewise", "max(x, y) - min(x, y)", "abs(x - y)", "xy",
       [["element(x, reals)", "element(y, reals)"]]),
    # H(z + 1) = H(z) + 1/(z + 1) (DLMF 25.11 via psi(z + 2) = psi(z + 1) + 1/(z + 1))
    _r("harmonicShift", "special", "harmonicNumber(x + 1) - harmonicNumber(x)", "1/(x + 1)", "x"),
]

# W10-17: the upper incomplete gamma function Gamma(a, z) (DLMF 8.4.15, 8.8.1, 8.2.4); Mathematica evaluates
# Gamma[a, 0] = Gamma[a] under Re[a] > 0 and keeps Gamma[a + 1, z] unevaluated
RULES_W6 += [
    _r("gammaIncZero", "special", "gamma(a, 0)", "gamma(a)", "a", [["0 < a"]]),
    _r("gammaRegZero", "special", "gammaRegularized(a, 0)", "1", "a", [["0 < a"]]),
    _r("gammaIncShift", "special", "gamma(a + 1, z) - a*gamma(a, z)", "z^a*exp(-z)", "az"),
]
