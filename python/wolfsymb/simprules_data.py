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


def _r(name, family, lhs, rhs, vars, when=(), types=None, direction="reduce", cost=0, mma="same", nocheck=False):
    d = dict(name=name, family=family, lhs=lhs, rhs=rhs, vars=tuple(vars), when=[list(a) for a in when],
             direction=direction, cost=cost, mma=mma, nocheck=nocheck)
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
    _r("sqrtOnePlusTanSquared", "inverse", "sqrt(1 + tan(x)^2)", "1/cos(x)", "x", [["-pi/2 < x", "x < pi/2"]]),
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
]


# Moves for the search only (``simpsearch``): they enlarge their match and are never applied by the greedy pass.
MOVES = [
    # -- addition theorems, as moves only: the search takes the larger form when it cancels against other terms
    _r("cosSum", "trigAddition", "cos(x + y)", "cos(x)*cos(y) - sin(x)*sin(y)", "xy"),
    _r("cosDifference", "trigAddition", "cos(x - y)", "cos(x)*cos(y) + sin(x)*sin(y)", "xy"),
    _r("sinSum", "trigAddition", "sin(x + y)", "sin(x)*cos(y) + cos(x)*sin(y)", "xy"),
    _r("sinDifference", "trigAddition", "sin(x - y)", "sin(x)*cos(y) - cos(x)*sin(y)", "xy"),
]
