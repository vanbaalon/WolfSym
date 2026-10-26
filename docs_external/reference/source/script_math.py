"""Reference sources: mathematics, matrices, geometry and strings in .ws scripts."""

from build_reference import entry

G = ["script-math"]


def ws(*lines):
    return "%ws\n" + "\n".join(lines)


SPH = "g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})"
PLANE = "w := metric({{1, 0}, {0, 1}}, {x, y})"

GUIDE = dict(
    name="script-math",
    title="Scripts: mathematics, matrices and geometry",
    summary="""
The numerical, polynomial, matrix, metric and string verbs of the `.ws` script language. Integers are exact
(`binomial`, `gcd`, `mod`); polynomials are inspected with `coefficient`, `coefficientList`, `exponent` and
`variables`; series are read with `seriesCoefficient` and `taylorCoefficient`. Matrices are lists of rows
(`{{1, 2}, {3, 4}}`) and the usual verbs (`det`, `inverse`, `dot`, `trace`, `transpose`, `matrixExp`) act on them.
A metric is built with `metric(components, coordinates)`; `christoffel`, `riemann`, `ricci`, `ricciScalar`,
`einstein`, `kretschmann`, `laplacian` and `geodesics` follow the conventions of Misner, Thorne and Wheeler (the
unit sphere has R = +2), with index positions upstairs-first: `riemann(g)[a][b][c][d]` is R^a_bcd.
Everything is exact: no floating-point numbers appear unless `N` is asked for them.
""",
    sections=[
        ("Numbers and number theory", ["N", "binomial", "factorial", "pochhammer", "gcd", "lcm", "mod", "quotient",
                                       "evenQ", "oddQ", "integerQ", "numberQ", "signature", "chop", "clamp", "clip", "rationalize"]),
        ("Polynomials and series", ["coefficient", "coefficientList", "exponent", "variables", "expandNumerator",
                                    "normal", "seriesCoefficient", "taylorCoefficient", "solveFor", "zeroForm",
                                    "frobenius"]),
        ("Operators", ["comm", "anticomm", "partial"]),
        ("Matrices", ["matrix", "diag", "diagonalMatrix", "det", "inverse", "dot", "trace", "transpose",
                      "matrixExp", "epsilon", "delta"]),
        ("Metrics and curvature", ["metricTensor", "components", "sqrtDet", "christoffel", "riemann", "ricci",
                                   "ricciScalar", "einstein", "kretschmann", "laplacian", "geodesics",
                                   "raise", "lower", "mixed", "changeCoordinates"]),
        ("Strings", ["stringJoin", "stringReplace", "stringRiffle", "toString"]),
    ],
)

ENTRIES = [
    # ------------------------------------------------------------ numbers
    entry("N", [("N(e)", "e as a certified numerical enclosure with 20 digits (symbolic parts stay exact)."),
                ("N(e, digits)", "the same with the given number of digits."),
                ("N({e1, e2, ...}, digits)", "N applied to each element of a list.")],
          module="wolfsymb.script", aliases=["N"],
          details=["Mathematica: `N[e, digits]`. A number or constant expression without free symbols is evaluated by "
                   "interval arithmetic (a ball), and the result prints with the requested digits.",
                   "An expression that still contains symbols is returned unchanged (`N(x + pi)` is `pi + x`); there is "
                   "no partial numerical evaluation of the constant parts, unlike Mathematica.",
                   "Lists are mapped. The default precision is 20 digits, not machine precision."],
          examples={"Basic examples": [ws("N(pi)", "N(sqrt(2), 40)")],
                    "Scope": [ws("N(1/3, 10)", "N({pi, 1/3}, 8)", "N(x + pi)")]},
          related=["rational", "evaluate", "pi"], guides=G),

    entry("binomial", [("binomial(n, k)", "the binomial coefficient n choose k (n any expression; k an integer, or symbolic and left unevaluated).")],
          module="wolfsymb.script", aliases=["Binomial"],
          details=["Mathematica: `Binomial[n, k]`.",
                   "With integer n and k the result is exact (zero when k > n). A symbolic n and an integer k give the "
                   "falling-factorial polynomial n (n - 1) ... (n - k + 1) / k!. Negative and rational n work through "
                   "that polynomial (`binomial(-3, 2)` is 6, `binomial(1/2, 2)` is -1/8), and a negative integer k "
                   "follows Mathematica's convention (`binomial(-3, -5)` is 6). A symbolic k stays unevaluated: "
                   "`binomial(n, k)`."],
          examples={"Basic examples": [ws("binomial(5, 2)", "binomial(5, 7)")],
                    "Scope": [ws("binomial(n, 3)", "expand(binomial(n, 2))", "binomial(-3, 2)", "binomial(1/2, 2)", "binomial(-3, -5)", "binomial(n, k)")]},
          related=["factorial", "pochhammer", "expand"], guides=G),

    entry("factorial", [("factorial(n)", "n! for a non-negative integer n; Gamma(n + 1) for a rational n.")],
          module="wolfsymb.script", aliases=["Factorial"],
          details=["Mathematica: `Factorial[n]` or `n!`. A non-negative integer gives an exact big integer. A half-integer "
                   "gives a closed form (`factorial(1/2)` is sqrt(pi)/2), another rational the unevaluated Gamma(x + 1). "
                   "A symbolic n stays `factorial(n)`; a negative integer is an error (a pole of Gamma)."],
          examples={"Basic examples": [ws("factorial(5)", "factorial(20)")],
                    "Scope": [ws("f(0) := 1", "f(n) := n f(n - 1)", "f(6) = factorial(6)", "factorial(1/2)", "factorial(-1/2)", "factorial(1/3)", "factorial(n)")]},
          related=["binomial", "pochhammer", "gamma"], guides=G),

    entry("pochhammer", [("pochhammer(a, n)", "the rising factorial a (a + 1) ... (a + n - 1); for a negative integer n, 1/((a - |n|) ... (a - 1)).")],
          module="wolfsymb.script", aliases=["Pochhammer"],
          details=["Mathematica: `Pochhammer[a, n]`. The argument a may be symbolic or numeric; for an explicit integer n the "
                   "product is written out term by term (not in expanded form).",
                   "`pochhammer(a, 0)` is 1, and a negative n gives the reciprocal product, `pochhammer(x, -2)` = "
                   "1/((x - 2)(x - 1)). A symbolic n stays `pochhammer(x, n)`."],
          examples={"Basic examples": [ws("pochhammer(3, 4)", "pochhammer(x, 3)")],
                    "Scope": [ws("pochhammer(1, 5) = factorial(5)", "expand(pochhammer(x, 3))", "pochhammer(x, -2)", "pochhammer(x, n)")]},
          related=["factorial", "binomial", "gamma"], guides=G),

    entry("gcd", [("gcd(a, b, ...)", "the greatest common divisor of integers or rationals.")],
          module="wolfsymb.script", aliases=["GCD"],
          details=["Mathematica: `GCD[a, b, ...]`. Arguments are integers or rationals (`gcd(1/2, 1/3)` is 1/6); "
                   "a symbolic argument leaves the call unevaluated. For polynomials use `gcd_poly` from the Python API.",
                   "The result is non-negative."],
          examples={"Basic examples": [ws("gcd(12, 18)", "gcd(12, 18, 30)")],
                    "Scope": [ws("gcd(-4, 6)", "gcd(0, 5)", "gcd(1/2, 1/3)", "gcd(x, 2)")]},
          related=["lcm", "mod", "gcd_poly"], guides=G),

    entry("lcm", [("lcm(a, b, ...)", "the least common multiple of integers or rationals.")],
          module="wolfsymb.script", aliases=["LCM"],
          details=["Mathematica: `LCM[a, b, ...]`. Arguments are integers or rationals; a symbolic argument leaves "
                   "the call unevaluated. The result is non-negative and 0 if any argument is 0."],
          examples={"Basic examples": [ws("lcm(4, 6)", "lcm(4, 6, 10)")],
                    "Scope": [ws("lcm(3, 0)", "gcd(12, 18) lcm(12, 18) = 12 18", "lcm(1/2, 1/3)")]},
          related=["gcd", "mod"], guides=G),

    entry("mod", [("mod(a, b)", "a modulo b for integers or rationals, with the sign of b (floor convention).")],
          module="wolfsymb.script", aliases=["Mod"],
          details=["Mathematica: `Mod[a, b]`. Same floor convention: `mod(-7, 5)` is 3 and `mod(7, -5)` is -3; "
                   "`quotient(a, b)` is the matching floor quotient, so a = b quotient(a, b) + mod(a, b).",
                   "Rationals work (`mod(7/2, 2)` is 3/2); symbolic arguments stay an unevaluated call, `mod(x, 2)`. "
                   "`mod(a, 0)` is an error (ZeroDivisionError)."],
          examples={"Basic examples": [ws("mod(17, 5)", "mod(-7, 5)")],
                    "Scope": [ws("mod(7, -5)", "5 quotient(-7, 5) + mod(-7, 5) = -7", "mod(7/2, 2)", "mod(x, 2)")]},
          related=["quotient", "gcd", "evenQ"], guides=G),

    entry("quotient", [("quotient(a, b)", "the floor of a/b for integers or rationals.")],
          module="wolfsymb.script", aliases=["Quotient"],
          details=["Mathematica: `Quotient[a, b]` (floor). `quotient(-7, 5)` is -2. Rationals work (`quotient(7/2, 2)` is 1); symbolic arguments "
                   "stay an unevaluated call. Division by zero is an error."],
          examples={"Basic examples": [ws("quotient(17, 5)", "quotient(-7, 5)")],
                    "Scope": [ws("5 quotient(17, 5) + mod(17, 5)", "quotient(7/2, 2)", "quotient(x, 2)")]},
          related=["mod", "floor"], guides=G),

    entry("evenQ", [("evenQ(n)", "true if n is an even integer; false for any non-number.")],
          module="wolfsymb.script", aliases=["EvenQ"],
          details=["Mathematica: `EvenQ[n]`. A symbolic argument gives false (no assumptions are consulted), "
                   "and so does a non-integer rational (`evenQ(1/2)`).",
                   "Usable as a condition in `cond` guards."],
          examples={"Basic examples": [ws("evenQ(4)", "evenQ(7)", "evenQ(x)")],
                    "Scope": [ws("evenQ(10)", "evenQ(-6)", "evenQ(1/2)")]},
          related=["oddQ", "mod"], guides=G),

    entry("oddQ", [("oddQ(n)", "true if n is an odd integer; false for any non-number.")],
          module="wolfsymb.script", aliases=["OddQ"],
          details=["Mathematica: `OddQ[n]`. Negative odd integers are odd (`oddQ(-3)` is true). A symbol gives false, and so does a "
                   "non-integer rational."],
          examples={"Basic examples": [ws("oddQ(7)", "oddQ(-3)", "oddQ(x)")],
                    "Scope": [ws("oddQ(10)", "oddQ(2^10 + 1)", "oddQ(1/2)")]},
          related=["evenQ", "mod"], guides=G),

    entry("integerQ", [("integerQ(e)", "true when e is an exact integer.")],
          module="wolfsymb.script", aliases=["IntegerQ"],
          details=["Mathematica: `IntegerQ[e]`. False for rationals that are not integers, for symbols and for any other "
                   "expression (no assumptions are consulted): `integerQ(4/2)` is true because 4/2 is 2, and a numerical enclosure is not an exact integer (`integerQ(N(2))` is false).",
                   "Usable as a condition in `cond` guards and as a test in patterns, `cond(?n, integerQ(n))`."],
          examples={"Basic examples": [ws("integerQ(4)", "integerQ(1/2)", "integerQ(x)")],
                    "Scope": [ws("integerQ(4/2)", "integerQ(N(2))", "integerQ(sqrt(2))")],
                    "Properties and relations": [ws("select({1, 1/2, 2, x, 3}, integerQ)", "count({1, 1/2, 2, x}, cond(?n, integerQ(n)))")]},
          related=["numberQ", "evenQ", "oddQ", "listQ"], guides=G),

    entry("numberQ", [("numberQ(e)", "true when e is an exact number or a numerical enclosure.")],
          module="wolfsymb.script", aliases=["NumberQ"],
          details=["Mathematica: `NumberQ[e]`. True for integers, rationals, Gaussian numbers and the balls produced by "
                   "`N`; false for symbols and for constants such as `pi` or `sqrt(2)` that are exact but not numbers "
                   "(`numberQ(N(pi))` is true, `numberQ(pi)` false). Gaussian numbers count (`numberQ(2 + 3 I)`)."],
          examples={"Basic examples": [ws("numberQ(3)", "numberQ(1/2)", "numberQ(x)")],
                    "Scope": [ws("numberQ(N(pi))", "numberQ(pi)", "numberQ(2 + 3 I)")],
                    "Properties and relations": [ws("select({1, x, 1/2, N(pi), pi}, numberQ)")]},
          related=["integerQ", "N", "listQ"], guides=G),

    entry("signature", [("signature(perm)", "the sign (+1, -1 or 0) of a list of integers read as a permutation.")],
          module="wolfsymb.script", aliases=["Signature"],
          details=["Mathematica: `Signature[list]`. The list entries are integers; repeated entries give 0. The sign is "
                   "that of the sorting permutation, so it works for any distinct integers (`{0, 2, 1}` and `{1, 3, 2}` "
                   "are both -1). `epsilon(i, j, k)` is the same thing with the entries as arguments."],
          examples={"Basic examples": [ws("signature({2, 1, 3})", "signature({3, 1, 2})", "signature({1, 1, 2})")],
                    "Scope": [ws("signature({0, 2, 1})", "epsilon(0, 2, 1)")]},
          related=["epsilon", "delta"], guides=G),

    entry("chop", [("chop(x)", "x with numerically tiny real and imaginary parts replaced by 0."),
                ("chop(x, tol)", "the same with tolerance tol (default 10^-10).")],
          module="wolfsymb.script", aliases=["Chop"],
          details=["Mathematica: `Chop[x]` and `Chop[x, tol]`. The real and the imaginary part of an approximate number "
                   "(a numerical ball from `N`) whose magnitude is below tol become 0. Exact values are never changed, "
                   "including exact tiny numbers such as 10^-20; lists are threaded.",
                   "Arithmetic of a ball with an exact number may give back an exact rational, which `chop` then leaves "
                   "alone: apply `chop` to the direct result of `N`."],
          examples={"Basic examples": [ws("chop(N(exp(-40) + I))", "chop(N(exp(-40)))")],
                    "Scope": [ws("chop({N(exp(-40)), 1, N(exp(-5))})", "chop(N(exp(-40) + I), 10^-20)", "chop(x + 1/3)")]},
          related=["N", "rationalize"], guides=G),

    entry("clamp", [("clamp(x, lo, hi)", "x limited to the interval [lo, hi]: min(hi, max(lo, x)).")],
          module="wolfsymb.script",
          details=["Mathematica: `Clip[x, {lo, hi}]`; see `clip` for that spelling. For a number the result is the "
                   "number; for a symbolic x the nested min/max expression is returned."],
          examples={"Basic examples": [ws("clamp(5, 0, 3)", "clamp(-1, 0, 3)")],
                    "Scope": [ws("clamp(2, 0, 3)", "clamp(x, 0, 3)")]},
          related=["clip", "minimum"], guides=G),

    entry("clip", [("clip(x, {lo, hi})", "x limited to the interval [lo, hi] (Mathematica's argument layout).")],
          module="wolfsymb.script", aliases=["Clip"],
          details=["Mathematica: `Clip[x, {min, max}]`. The same as `clamp(x, lo, hi)`. Only the two-element bounds form "
                   "is accepted (no replacement values `{lo, hi, vlo, vhi}`)."],
          examples={"Basic examples": [ws("clip(5, {0, 3})", "clip(2, {0, 3})")],
                    "Scope": [ws("clip(-7, {-1, 1})", "clip(y, {0, 1})")]},
          related=["clamp", "minimum"], guides=G),

    entry("rationalize", [("rationalize(x)", "a rational p/q with |x - p/q| < 10^-4/q^2 if one exists, else x unchanged."),
                      ("rationalize(x, dx)", "the rational with the smallest denominator within dx of x; dx = 0 converts exactly.")],
          module="wolfsymb.script", aliases=["Rationalize"],
          details=["Mathematica: `Rationalize[x]` and `Rationalize[x, dx]`. The input is an approximate number, a numerical "
                   "ball such as `N(pi)` (decimal literals are rejected by the parser). `rationalize(x)` follows "
                   "Mathematica's rule: a rational within 10^-4/q^2 exists only if the number really is close to a simple "
                   "fraction, so `rationalize(N(pi))` stays as it is while `rationalize(N(1/3))` is 1/3.",
                   "`rationalize(x, dx)` gives the fraction of smallest denominator in [x - dx, x + dx]: "
                   "`rationalize(N(pi), 1/100)` is 22/7. With dx = 0 the ball is converted exactly. Exact "
                   "arguments are returned unchanged."],
          examples={"Basic examples": [ws("rationalize(N(1/3))", "rationalize(N(pi), 1/100)", "rationalize(N(sqrt(2)), 1/100)")],
                    "Scope": [ws("rationalize(N(pi))", "rationalize(N(pi), 0)", "rationalize(1/3)", "rationalize(sqrt(2))")]},
          related=["chop", "N", "rational"], guides=G),

    # ------------------------------------------------------------ polynomials and series
    entry("coefficient", [("coefficient(e, x, n)", "the coefficient of x^n in the expanded e (a polynomial in x)."),
                          ("coefficient(e, x)", "the coefficient of x^1.")],
          module="wolfsymb.script", aliases=["Coefficient"],
          details=["Mathematica: `Coefficient[e, x, n]`; the exponent defaults to 1 in both. e is expanded first, the "
                   "other symbols stay in the result. A bare name that has a value is still taken as the symbol (with a "
                   "warning). `coefficient(e, x, 0)` is the part of e free of x."],
          examples={"Basic examples": [ws("p := (x + 1)^3 (y - 2)", "coefficient(p, x, 2)", "coefficient(p, x, 0)")],
                    "Scope": [ws("coefficient(a x^2 + b x + c, x)", "coefficient(a x^2 + b x + c, x, 3)")]},
          related=["coefficientList", "exponent", "coeff", "coefficients"], guides=G),

    entry("coefficientList", [("coefficientList(e, x)", "the list {c0, c1, ..., cn} of coefficients of x^0 ... x^n in e.")],
          module="wolfsymb.script", aliases=["CoefficientList"],
          details=["Mathematica: `CoefficientList[e, x]` (one variable only). Missing powers give 0 entries, the zero "
                   "polynomial gives `{0}`; e is expanded first.",
                   "Negative powers of x are an error (`coefficientList: negative powers`)."],
          examples={"Basic examples": [ws("coefficientList(x^3 + 2x + 5, x)", "coefficientList((x + 1)^3, x)")],
                    "Scope": [ws("coefficientList(x^2 y + y^3, y)", "coefficientList(0, x)")]},
          related=["coefficient", "exponent", "coefficients"], guides=G),

    entry("exponent", [("exponent(e, x)", "the highest power of x in the expanded polynomial e (0 for e = 0 or free of x).")],
          module="wolfsymb.script", aliases=["Exponent"],
          details=["Mathematica: `Exponent[e, x]` (the degree). Mathematica gives `-Infinity` for 0; here it is 0, and "
                   "there is no third argument (`Min`)."],
          examples={"Basic examples": [ws("exponent(x^3 + 2x, x)", "exponent(y, x)")],
                    "Scope": [ws("exponent((x + 1)^5 (x - 1), x)", "exponent(x^2 y^3, y)")]},
          related=["coefficientList", "degree"], guides=G),

    entry("variables", [("variables(e)", "the list of free symbols of e, sorted by name."),
                        ("variables({e1, e2, ...})", "the symbols of all the expressions of a list.")],
          module="wolfsymb.script", aliases=["Variables"],
          details=["Mathematica: `Variables[e]`. Function applications such as sin(z) contribute their argument symbols; "
                   "constants like `pi` are not variables. The order is alphabetical, as in Mathematica."],
          examples={"Basic examples": [ws("variables(x^2 y + sin(z))")],
                    "Scope": [ws("variables({x + y, z})", "variables(pi + 2)")]},
          related=["free_symbols", "coefficientList"], guides=G),

    entry("expandNumerator", [("expandNumerator(e)", "e with the numerator of each rational part expanded, denominator kept as is.")],
          module="wolfsymb.script", aliases=["ExpandNumerator"],
          details=["Mathematica: `ExpandNumerator[e]`. Applied inside lists, equations and other containers. The "
                   "denominator is not expanded (compare `expand`)."],
          examples={"Basic examples": [ws("expandNumerator((x + 1)^2/(x - 1)^2)")],
                    "Scope": [ws("expandNumerator({(x + 1)^2/y, (a - b)^2})")]},
          related=["expand", "numerator", "denominator", "together"], guides=G),

    entry("normal", [("normal(s)", "materializes packed matrices and sparse arrays, or removes a series O term.")],
          module="wolfsymb", aliases=["Normal"],
          details=["Mathematica: `Normal[series]`. Turns the result of `series[x -> a](e)` into a plain expression "
                   "without the O term. PackedMatrix and SparseArray become ordinary nested lists. Lists are processed recursively; values without a normal conversion are unchanged."],
          examples={"Basic examples": [ws("s := series[x -> 0](exp(x))", "normal(s)")],
                    "Scope": [ws("normal(series[x -> 0](1/(1 - x)))", "normal(x + 1)")]},
          related=["series", "seriesCoefficient", "taylorCoefficient"], guides=G),

    entry("seriesCoefficient", [("seriesCoefficient(e, {x, a, n})", "the coefficient of (x - a)^n in the Taylor expansion of e about x = a.")],
          module="wolfsymb.script", aliases=["SeriesCoefficient"],
          details=["Mathematica: `SeriesCoefficient[e, {x, a, n}]`; only the Taylor case of a non-negative integer n "
                   "is supported (no Puiseux or negative orders). Equivalent to `taylorCoefficient(e, x, a, n)`."],
          examples={"Basic examples": [ws("seriesCoefficient(exp(x), {x, 0, 3})", "seriesCoefficient(1/(1 - x), {x, 0, 5})")],
                    "Scope": [ws("seriesCoefficient(sin(x), {x, 0, 3})", "seriesCoefficient(log(x), {x, 1, 2})")]},
          related=["taylorCoefficient", "series", "normal"], guides=G),

    entry("taylorCoefficient", [("taylorCoefficient(e, x, a, n)", "the coefficient of (x - a)^n in the Taylor series of e at x = a.")],
          module="wolfsymb.script", aliases=["SeriesCoefficient"],
          details=["The same as `seriesCoefficient(e, {x, a, n})` with the arguments spread out. The coefficient is "
                   "exact: `taylorCoefficient(exp(x), x, 1, 2)` is e/2."],
          examples={"Basic examples": [ws("taylorCoefficient(sin(x), x, 0, 3)", "taylorCoefficient(exp(x), x, 1, 2)")],
                    "Scope": [ws("taylorCoefficient(1/(1 + x^2), x, 0, 4)")]},
          related=["seriesCoefficient", "series", "normal"], guides=G),

    entry("solveFor", [("solveFor(eq, u)", "the solution of the equation eq for u: a single value, or a list of values if there are several.")],
          module="wolfsymb.script", aliases=["Solve"],
          details=["Like Mathematica's `u /. First[Solve[eq, u]]`, but returning the value itself rather than a rule "
                   "list. One solution is returned bare, several as a list (`solveFor(x^2 = 4, x)` is `{2, -2}`). "
                   "No solution is an error. The right side may be omitted by writing the equation in zero form.",
                   "Equations are solved by `solve`; the other symbols stay as parameters."],
          examples={"Basic examples": [ws("solveFor(2x + 3 = 7, x)", "solveFor(a x + b = c, x)")],
                    "Scope": [ws("solveFor(x^2 = 4, x)", "solveFor(x + y = 3, y)")]},
          related=["solve", "zeroForm", "dsolve"], guides=G),

    entry("zeroForm", [("zeroForm(eq)", "the expression lhs - rhs of an equation (an expression is returned as is).")],
          module="wolfsymb.script", aliases=["Subtract"],
          details=["The zero form of an equation, as used by `check` and `solve`: `zeroForm(x = y)` is `x - y`."],
          examples={"Basic examples": [ws("zeroForm(x = y)", "zeroForm(x^2 = 4)")],
                    "Scope": [ws("zeroForm(x + 1)")]},
          related=["solveFor", "solve"], guides=G),

    entry("frobenius", [("frobenius(eq, y(x), n)", "the Frobenius series solutions of a linear ODE about x = 0, up to order n (default 6).")],
          module="wolfsymb.script", aliases=[],
          details=["Mathematica has no direct equivalent (`DSolve` returns closed forms). The equation is the left-hand "
                   "side set to zero, with a regular singular point at x = 0. The result is a list of solutions "
                   "(one per indicial root), each truncated; powers are exact, e.g. `sqrt(x)` for root 1/2.",],
          examples={"Basic examples": [ws("frobenius(x^2 diff[x, x](y(x)) + x diff[x](y(x)) + (x^2 - 1/4) y(x), y(x), 4)")],
                    "Scope": [ws("frobenius(diff[x, x](y(x)) + y(x), y(x), 5)")]},
          related=["dsolve", "power_recurrence", "series"], guides=G),

    # ------------------------------------------------------------ operators
    entry("comm", [("comm(a, b)", "the commutator a b - b a of algebra elements or operators; a symbolic comm(a, b) for plain expressions.")],
          module="wolfsymb.script", aliases=["Commutator"],
          details=["Mathematica: `Commutator[a, b]` (with NonCommutativeMultiply). For elements of an `algebra(...)` "
                   "the product is reduced by the defining relations, so `comm(P, Q)` gives the relation's value. "
                   "For operators built with `op(...)` it is the operator a b - b a.",
                   "For ordinary commuting expressions `comm(a, b)` stays as an unevaluated call; it is what "
                   "relations of an algebra are written with, e.g. `comm(P, Q) = I`."],
          examples={"Basic examples": [ws("algebra({P, Q}, {comm(P, Q) = I})", "comm(P, Q)", "comm(Q, P)")],
                    "Scope": [ws("comm(a, b)", "algebra({A, B, C}, {comm(A, B) = C, comm(A, C) = 0, comm(B, C) = 0})",
                                 "comm(A, B^2)")]},
          related=["anticomm", "commutator", "algebra"], guides=G),

    entry("anticomm", [("anticomm(a, b)", "the anticommutator a b + b a of algebra elements or operators; symbolic for plain expressions.")],
          module="wolfsymb.script", aliases=["AntiCommutator"],
          details=["Mathematica: `AntiCommutator[a, b]`. Same rules as `comm`: reduced by the relations for generators of "
                   "an `algebra(...)`, unevaluated `anticomm(a, b)` for commuting expressions."],
          examples={"Basic examples": [ws("algebra({P, Q}, {comm(P, Q) = I})", "anticomm(P, Q)")],
                    "Scope": [ws("anticomm(a, b)", "algebra({P, Q}, {comm(P, Q) = I})", "anticomm(P, P)")]},
          related=["comm", "anticommutator", "algebra"], guides=G),

    entry("partial", [("partial(e, node)", "the partial derivative of e with respect to any subexpression node (a symbol or a derivative).")],
          module="wolfsymb.script", aliases=["D"],
          details=["Derivative treating the given subexpression `node` as an independent variable: this is the "
                   "derivative needed for Lagrangians, where one differentiates with respect to `diff[s](t(s))`. "
                   "Mathematica: `D[e, node]` after replacing node by a dummy symbol.",
                   "A list is mapped elementwise. Compare `diff[x](e)`, which is the total derivative by x."],
          examples={"Basic examples": [ws("partial(x^2 y, x)", "partial(diff[s](t(s))^2, diff[s](t(s)))")],
                    "Scope": [ws("partial({x^2, x y}, x)", "partial(t(s)^3 + diff[s](t(s))^2, t(s))")]},
          related=["diff", "euler_lagrange", "gradient"], guides=G),

    # ------------------------------------------------------------ matrices
    entry("matrix", [("matrix(row1, row2, ...)", "a matrix from rows given as separate list arguments."),
                   ("matrix({row1, row2, ...})", "the same from one list of rows.")],
          module="wolfsymb.script", aliases=["MatrixForm"],
          details=["Matrices in scripts are plain lists of rows, `{{1, 2}, {3, 4}}`, so `matrix` is rarely needed. "
                   "It takes the rows as separate arguments, `matrix({1, 2}, {3, 4})`, or as one list of rows, "
                   "`matrix({{1, 2}, {3, 4}})`; both give the same matrix."],
          examples={"Basic examples": [ws("matrix({1, 2}, {3, 4})", "det(matrix({a, b}, {c, d}))")],
                    "Scope": [ws("matrix({1, 0}, {0, 1}) = identity(2)", "matrix({{1, 2}, {3, 4}})")]},
          related=["diag", "diagonalMatrix", "det"], guides=G),

    entry("diag", [("diag(a1, a2, ...)", "the diagonal matrix with the given entries.")],
          module="wolfsymb.script",
          details=["Mathematica: `DiagonalMatrix[{a1, a2, ...}]`, but the entries are separate arguments. Used for "
                   "diagonal metrics: `metric(diag(-1, 1, 1), {t, x, y})`. See `diagonalMatrix` for a list argument."],
          examples={"Basic examples": [ws("diag(1, 2, 3)", "det(diag(a, b, c))")],
                    "Scope": [ws("metric(diag(r^2, r^2 sin(th)^2), {th, ph})")]},
          related=["diagonalMatrix", "matrix", "geometry.diag"], guides=G),

    entry("diagonalMatrix", [("diagonalMatrix({a1, a2, ...})", "the diagonal matrix whose diagonal is the given list.")],
          module="wolfsymb.script", aliases=["DiagonalMatrix"],
          details=["Mathematica: `DiagonalMatrix[list]`; only the main diagonal (no offset argument)."],
          examples={"Basic examples": [ws("diagonalMatrix({a, b})", "inverse(diagonalMatrix({2, 4}))")],
                    "Scope": [ws("dot(diagonalMatrix({1, 2}), {{1, 1}, {1, 1}})")]},
          related=["diag", "matrix"], guides=G),

    entry("det", [("det(m)", "the determinant of a square matrix (a list of rows) or of a metric."),
                  ("det(g)", "for g = metric(...), det g of the components.")],
          module="wolfsymb.script", aliases=["Det"],
          details=["Mathematica: `Det[m]`. Cofactor expansion along the first row skipping zeros, so sparse and "
                   "symbolic matrices are fine; entries are exact expressions.",
                   "A scalar argument is an error."],
          examples={"Basic examples": [ws("det({{1, 2}, {3, 4}})", "det({{a, b}, {c, d}})")],
                    "Scope": [ws("det({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}})", SPH, "det(g)")]},
          related=["inverse", "trace", "sqrtDet"], guides=G),

    entry("inverse", [("inverse(m)", "the inverse of a square matrix of expressions (a list of rows).")],
          module="wolfsymb.script", aliases=["Inverse"],
          details=["Mathematica: `Inverse[m]`. Gauss-Jordan elimination with the entries brought to canonical "
                   "rational form; diagonal matrices are inverted entry by entry. A singular matrix is an error.",
                   "For a `metric` object it gives the inverse metric g^ab (the same as `inverse(components(g))`)."],
          examples={"Basic examples": [ws("inverse({{1, 2}, {3, 4}})", "inverse({{a, b}, {c, d}})")],
                    "Scope": [ws(SPH, "inverse(g)", "inverse(components(g))")]},
          related=["det", "dot", "components"], guides=G),

    entry("dot", [("dot(a, b, ...)", "the matrix, matrix-vector or vector (inner) product of lists, applied left to right."),
                  ("dot(c, m)", "a scalar among lists multiplies.")],
          module="wolfsymb.script", aliases=["Dot"],
          details=["Mathematica: `Dot[a, b, ...]`. Matrices are lists of rows; a flat list is a vector, used as a "
                   "row on the left and a column on the right, giving flat results (`dot(m, {1, 1})` is a list). "
                   "Entries of the result are simplified. The product with a scalar multiplies entrywise.",
                   "Dimensions are not checked: the shorter extent is silently used for vectors."],
          examples={"Basic examples": [ws("m := {{1, 2}, {3, 4}}", "dot(m, m)", "dot(m, {1, 1})", "dot({1, 2}, {3, 4})")],
                    "Scope": [ws("dot({{1, 2}, {3, 4}}, {{a}, {b}})", "dot(2, {{1, 2}, {3, 4}})", "dot(m := {{1, 1}, {0, 1}}, m, m)")]},
          related=["transpose", "det", "inverse", "trace"], guides=G),

    entry("trace", [("trace(m)", "the sum of the diagonal entries of a square matrix.")],
          module="wolfsymb.script", aliases=["Tr"],
          details=["Mathematica: `Tr[m]`. An empty list gives 0. A `metric` object is read as its component matrix."],
          examples={"Basic examples": [ws("trace({{1, 2}, {3, 4}})", "trace({{a, b}, {c, d}})")],
                    "Scope": [ws("trace(diag(1, 2, 3))", "trace(dot({{0, 1}, {1, 0}}, {{0, 1}, {1, 0}}))", SPH, "trace(g)")]},
          related=["det", "dot", "transpose"], guides=G),

    entry("transpose", [("transpose(m)", "the transposed matrix; rows of a rectangular matrix become columns.")],
          module="wolfsymb.script", aliases=["Transpose"],
          details=["Mathematica: `Transpose[m]`. Works for rectangular matrices. A `metric` object is read as its component matrix."],
          examples={"Basic examples": [ws("transpose({{1, 2}, {3, 4}})", "transpose({{1, 2, 3}, {4, 5, 6}})")],
                    "Scope": [ws("m := {{a, b}, {c, d}}", "dot(m, transpose(m))", SPH, "transpose(g)")]},
          related=["dot", "trace", "det"], guides=G),

    entry("matrixExp", [("matrixExp(m)", "the exact matrix exponential of a square matrix whose characteristic polynomial factors into linear and quadratic factors.")],
          module="wolfsymb.script", aliases=["MatrixExp"],
          details=["Mathematica: `MatrixExp[m]`. Works for any square matrix whose characteristic polynomial (entries may "
                   "contain parameters) factors over the rationals into linear and quadratic factors, by Putzer's "
                   "formula. Real eigenvalues give exponentials, complex-conjugate pairs cos and sin: the rotation "
                   "generator {{0, 1}, {-1, 0}} gives {{cos(1), sin(1)}, {-sin(1), cos(1)}}. Diagonal and nilpotent "
                   "matrices are special cases.",
                   "With symbolic parameters the result may contain unsimplified radicals such as `sqrt(t^2)` (`matrixExp({{0, t}, {-t, 0}})`).",
                   "An irreducible cubic or higher factor of the characteristic polynomial is an error that names the "
                   "factor."],
          examples={"Basic examples": [ws("matrixExp({{0, 1}, {0, 0}})", "matrixExp({{a, 0}, {0, b}})", "matrixExp({{0, 1}, {-1, 0}})")],
                    "Scope": [ws("matrixExp({{0, t, 0}, {0, 0, t}, {0, 0, 0}})", "matrixExp({{0, t}, {-t, 0}})", "matrixExp({{1, 1}, {0, 1}})")]},
          related=["dot", "exp", "det"], guides=G),

    entry("eigenvalues", [("eigenvalues(m)", "the eigenvalues of a square matrix, with multiplicity.")],
          module="wolfsymb.script", aliases=["Eigenvalues"],
          details=["Mathematica: `Eigenvalues[m]`. The roots of the characteristic polynomial factored over the "
                   "rationals (entries may contain parameters); linear and quadratic factors give exact values, "
                   "repeated factors repeat their roots. An irreducible cubic or higher factor raises E_UNSUPPORTED_DOMAIN and names the factor. Matrix arguments are not retried element by element after that failure.",
                   "Order: factor by factor as the factorisation lists them, not sorted by absolute value as in Mathematica."],
          examples={"Basic examples": [ws("eigenvalues({{2, 1}, {1, 2}})", "eigenvalues({{0, 1}, {-1, 0}})")],
                    "Scope": [ws("eigenvalues({{1, 1}, {0, 1}})", "eigenvalues({{a, b}, {b, a}})")]},
          errors={"E_UNSUPPORTED_DOMAIN": "non-square matrix, unsupported coefficient field, or characteristic factor above degree two"},
          related=["matrixExp", "det", "null_space"], guides=G),

    entry("eliminate", [("eliminate(eqs, vars)", "the equations implied by eqs that do not contain the variables vars.")],
          module="wolfsymb.script", aliases=["Eliminate"],
          details=["Mathematica: `Eliminate[eqns, vars]`. From a lexicographic Groebner basis with the eliminated "
                   "variables first: the basis elements free of them, as equations `g = 0` (one equation, or a list)."],
          examples={"Basic examples": [ws("eliminate({x = y + 1, y = z^2}, y)", "eliminate({x = t^2, y = t^3}, t)")]},
          related=["groebner_basis", "solve"], guides=G),

    entry("nsolve", [("nsolve(eqs, vars)", "the solutions of solve(eqs, vars) with numerical values (20 digits).")],
          module="wolfsymb.script", aliases=["NSolve"],
          details=["Mathematica: `NSolve[eqns, vars]`. The exact solutions of `solve`, each value evaluated with `N`; "
                   "values containing other symbols stay exact."],
          examples={"Basic examples": [ws("nsolve(x^2 = 2, x)", "nsolve({x + y = 1, x - y = 1/3}, {x, y})")]},
          related=["solve", "N"], guides=G),

    entry("residue", [("residue(f, {x, x0})", "the residue of f at x = x0: the coefficient of (x - x0)^-1 in its Laurent series.")],
          module="wolfsymb.script", aliases=["Residue"],
          details=["Mathematica: `Residue[f, {x, x0}]`. From the series of f at x0 (poles of any order)."],
          examples={"Basic examples": [ws("residue(1/(x (x - 1)), {x, 0})", "residue(exp(x)/(x - 1)^2, {x, 1})",
                                          "residue(cos(x)/x^3, {x, 0})")]},
          related=["series", "limit"], guides=G),

    entry("epsilon", [("epsilon(i, j, k, ...)", "the Levi-Civita symbol: +1, -1 or 0 for integer indices (counted from 0 or from 1, any distinct integers).")],
          module="wolfsymb.script", aliases=["LeviCivitaTensor"],
          details=["Mathematica: `Signature[{i, j, k}]`. The sign of the permutation sorting the arguments, 0 if two are "
                   "equal; the number of arguments is the rank. In scripts it also drives Einstein summation: "
                   "`S[i] := epsilon(i, j, k) u[j] v[k]` sums over j and k, and the index range is taken from the "
                   "arity of epsilon."],
          examples={"Basic examples": [ws("epsilon(0, 1, 2)", "epsilon(1, 0, 2)", "epsilon(0, 0, 1)")],
                    "Scope": [ws("epsilon(1, 2, 0, 3)",
                                 "u := {1, 2, 3}", "v := {4, 5, 6}", "S[i] := epsilon(i, j, k) u[j] v[k]", "S")]},
          related=["signature", "delta", "levi_civita"], guides=G),

    entry("delta", [("delta(i, j)", "the Kronecker delta of two integers: 1 if equal, else 0."),
                    ("delta(L)", "for an index space L, its Kronecker delta tensor head.")],
          module="wolfsymb.script", aliases=["KroneckerDelta"],
          details=["Mathematica: `KroneckerDelta[i, j]`. With integer arguments the value is immediate; with an "
                   "`indexSpace`, the head to use in abstract-index expressions."],
          examples={"Basic examples": [ws("delta(1, 1)", "delta(1, 2)")],
                    "Scope": [ws('L := indexSpace("L", 4)', "delta(L)")]},
          related=["epsilon", "index_space", "metricTensor"], guides=G),

    # ------------------------------------------------------------ metrics
    entry("metricTensor", [("metricTensor(L)", "the metric tensor head g of an index space L (for abstract-index computations)."),
                       ("metricTensor(g)", "the component matrix of a metric object g made by `metric(...)`.")],
          module="wolfsymb.script", aliases=["MetricTensor"],
          details=["The metric head attached to `indexSpace(name, dim)`, with two lower slots, for use in "
                   "abstract-index expressions (`tensorReduce`). Given a component metric made by `metric(...)` it "
                   "returns the component matrix, the same as `components(g)`."],
          examples={"Basic examples": [ws('L := indexSpace("L", 4)', "metricTensor(L)")],
                    "Scope": [ws('S := indexSpace("S", 2)', "metricTensor(S)", "delta(S)"), ws(SPH, "metricTensor(g)")]},
          related=["delta", "components", "index_space", "tensor_head"], guides=G),

    entry("components", [("components(g)", "the matrix of components g_ab of a metric (a list of rows).")],
          module="wolfsymb.script", aliases=[],
          details=["g is a value made by `metric(components, coordinates)`. The result is the list of rows supplied "
                   "(or computed by `changeCoordinates`)."],
          examples={"Basic examples": [ws(SPH, "components(g)")],
                    "Scope": [ws(PLANE, "c := changeCoordinates(w, {x -> r cos(t), y -> r sin(t)}, {r, t})", "components(c)")]},
          related=["Metric", "inverse", "changeCoordinates"], guides=G),

    entry("sqrtDet", [("sqrtDet(g)", "sqrt(|det g|), the volume element of the metric g, with the perfect squares taken out.")],
          module="wolfsymb.script", aliases=[],
          details=["Positive root, taken factor by factor: for the 2-sphere it is r^2 sin(th), assuming sin(th) > 0 "
                   "(the usual coordinate range). No absolute values appear in the result."],
          examples={"Basic examples": [ws(SPH, "sqrtDet(g)")],
                    "Scope": [ws("metric({{-1, 0, 0}, {0, 1, 0}, {0, 0, r^2}}, {t, x, ph}) // sqrtDet")]},
          related=["det", "laplacian", "Metric"], guides=G),

    entry("christoffel", [("christoffel(g)", "the Christoffel symbols as a nested list G[a][b][c] = Gamma^a_bc.")],
          module="wolfsymb.script", aliases=["Christoffel"],
          details=["Levi-Civita connection of g: Gamma^a_bc = 1/2 g^ad (d_b g_dc + d_c g_db - d_d g_bc). The first index is "
                   "the upper one, the other two the (symmetric) lower pair. Index values count from 0 in the "
                   "order of the coordinates given to `metric`. Mathematica has no built-in."],
          examples={"Basic examples": [ws(SPH, "christoffel(g)")],
                    "Scope": [ws(SPH, "G := christoffel(g)", "part(G, 1, 2, 2)", "check(part(G, 2, 1, 2) = cos(th)/sin(th))")]},
          related=["riemann", "geodesics", "Metric"], guides=G),

    entry("riemann", [("riemann(g)", "the Riemann tensor as a nested list R[a][b][c][d] = R^a_bcd (first index up).")],
          module="wolfsymb.script", aliases=["RiemannTensor"],
          details=["Convention (Misner-Thorne-Wheeler): R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - "
                   "Gamma^a_de Gamma^e_cb, so a sphere has positive curvature. It is antisymmetric in c, d. "
                   "Lower the first index with `lower(g, R, 0)`."],
          examples={"Basic examples": [ws(SPH, "riemann(g)")],
                    "Scope": [ws(SPH, "R := riemann(g)", "part(R, 1, 2, 1, 2)", "part(R, 1, 2, 2, 1)")]},
          related=["ricci", "kretschmann", "riemann_tensor", "lower"], guides=G),

    entry("ricci", [("ricci(g)", "the Ricci tensor R_bd = R^a_bad as a matrix.")],
          module="wolfsymb.script", aliases=["RicciTensor"],
          details=["Contraction of the first and third indices of `riemann(g)`: R_bd = R^a_bad (MTW sign). For a unit "
                   "2-sphere R_ab = g_ab; Ricci-flat solutions give the zero matrix."],
          examples={"Basic examples": [ws(SPH, "ricci(g)")],
                    "Scope": [ws("f := 1 - 2M/r",
                                 "ricci(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))")]},
          related=["ricciScalar", "einstein", "riemann"], guides=G),

    entry("ricciScalar", [("ricciScalar(g)", "the scalar curvature R = g^ab R_ab.")],
          module="wolfsymb.script", aliases=["RicciScalar"],
          details=["MTW convention: the 2-sphere of radius r has R = 2/r^2 and a flat metric has 0."],
          examples={"Basic examples": [ws(SPH, "ricciScalar(g)")],
                    "Scope": [ws("ricciScalar(metric(diag(1, r^2, r^2 sin(th)^2), {r, th, ph}))")]},
          related=["ricci", "einstein", "kretschmann"], guides=G),

    entry("einstein", [("einstein(g)", "the Einstein tensor G_ab = R_ab - R g_ab / 2 as a matrix.")],
          module="wolfsymb.script", aliases=["EinsteinTensor"],
          details=["Components with unknown functions of the coordinates, such as `A(r)`, are allowed, so the field "
                   "equations of an ansatz come out as differential equations for `dsolve`. In two dimensions G_ab "
                   "vanishes identically."],
          examples={"Basic examples": [ws(SPH, "einstein(g)")],
                    "Scope": [ws("f := 1 - 2M/r",
                                 "einstein(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))"),
                              ws("einstein(metric(diag(-A(r), 1/B(r), r^2, r^2 sin(th)^2), {t, r, th, ph}))[0][0]")]},
          related=["ricci", "ricciScalar", "dsolve"], guides=G),

    entry("kretschmann", [("kretschmann(g)", "the Kretschmann scalar R_abcd R^abcd.")],
          module="wolfsymb.script", aliases=[],
          details=["Quadratic curvature invariant. A 2-sphere of radius r gives 4/r^4; "
                   "Schwarzschild gives 48 M^2/r^6."],
          examples={"Basic examples": [ws(SPH, "kretschmann(g)")],
                    "Scope": [ws("f := 1 - 2M/r",
                                 "kretschmann(metric(diag(-f, 1/f, r^2, r^2 sin(th)^2), {t, r, th, ph}))")]},
          related=["riemann", "ricciScalar"], guides=G),

    entry("laplacian", [("laplacian(g, f)", "the Laplace-Beltrami operator of g applied to the scalar function f.")],
          module="wolfsymb.script", aliases=[],
          details=["Computed as g^ab (d_a d_b f - Gamma^c_ab d_c f), without square roots, so the result is a rational "
                   "or trigonometric expression."],
          examples={"Basic examples": [ws(SPH, "laplacian(g, cos(th))")],
                    "Scope": [ws("laplacian(metric(diag(1, r^2), {r, ph}), r^2)",
                                 "laplacian(metric(diag(1, 1), {x, y}), x^2 + y^2)")]},
          related=["sqrtDet", "christoffel"], guides=G),

    entry("geodesics", [("geodesics(g, {x1(s), x2(s), ...})", "the geodesic equations as a list of expressions, each equal to zero.")],
          module="wolfsymb.script", aliases=[],
          details=["For each coordinate, x''^a + Gamma^a_bc x'^b x'^c, with the curve given as functions of an affine "
                   "parameter, in the order of the coordinates of the metric. Entries are expressions that vanish on "
                   "a geodesic; use `zeroForm`-style equations or `dsolve` on them."],
          examples={"Basic examples": [ws(SPH, "geodesics(g, {th(s), ph(s)})")],
                    "Scope": [ws("geodesics(metric(diag(1, r^2), {r, ph}), {r(s), ph(s)})")]},
          related=["christoffel", "dsolve"], guides=G),

    entry("raise", [("raise(g, T)", "T with all its indices raised with g^ab."),
                    ("raise(g, T, k1, k2, ...)", "only the index slots k1, k2, ... (counted from 0) are raised.")],
          module="wolfsymb.script", aliases=[],
          details=["T is a vector (one slot) or a nested list of components; raising multiplies each chosen slot by "
                   "g^ab (the inverse of `components(g)`). With no slots given, every slot is raised."],
          examples={"Basic examples": [ws(SPH, "raise(g, {1, 1}, 0)", "raise(g, {{1, 0}, {0, 1}})")],
                    "Scope": [ws(SPH, "raise(g, {{1, 0}, {0, 1}}, 0)")]},
          related=["lower", "mixed", "inverse"], guides=G),

    entry("lower", [("lower(g, T)", "T with all its indices lowered with g_ab."),
                    ("lower(g, T, k1, k2, ...)", "only the index slots k1, k2, ... (counted from 0) are lowered.")],
          module="wolfsymb.script", aliases=[],
          details=["The inverse of `raise`: each chosen slot is contracted with g_ab. A vector is slot 0."],
          examples={"Basic examples": [ws(SPH, "lower(g, {1, 2})")],
                    "Scope": [ws(SPH, "lower(g, raise(g, {1, 2}))", "lower(g, {{1, 0}, {0, 1}}, 0)")]},
          related=["raise", "mixed"], guides=G),

    entry("mixed", [("mixed(g, T)", "T^a_b from T_ab: the first index raised.")],
          module="wolfsymb.script", aliases=[],
          details=["`raise(g, T, 0)`. The result is a matrix with first index up and second down; for T = g it is the "
                   "identity matrix."],
          examples={"Basic examples": [ws(SPH, "mixed(g, {{1, 0}, {0, 1}})")],
                    "Scope": [ws(SPH, "mixed(g, components(g))")]},
          related=["raise", "lower"], guides=G),

    entry("changeCoordinates", [("changeCoordinates(g, {x -> X(y...), ...}, {y1, y2, ...})", "the metric g in new coordinates y, given the old coordinates as functions of the new."),
                                ("changeCoordinates(e, {x -> X(y...), ...})", "an expression or list e with the substitution made and simplified.")],
          module="wolfsymb.script", aliases=["CoordinateTransformData"],
          details=["For a metric, g'_mn = (dx^a/dy^m)(dx^b/dy^n) g_ab(x(y)), simplified; every old coordinate needs a "
                   "rule and the new coordinates must be listed. For an expression, no new coordinates are given.",
                   "Needs explicit rules old -> new; inverse relations are not solved for."],
          examples={"Basic examples": [ws(PLANE, "c := changeCoordinates(w, {x -> r cos(t), y -> r sin(t)}, {r, t})", "components(c)")],
                    "Scope": [ws("changeCoordinates(x^2 + y^2, {x -> r cos(t), y -> r sin(t)})",
                                 "w := metric({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, {x, y, z})",
                                 "components(changeCoordinates(w, {x -> r sin(th) cos(ph), y -> r sin(th) sin(ph), z -> r cos(th)}, {r, th, ph}))")]},
          related=["components", "ricciScalar", "Metric"], guides=G),

    # ------------------------------------------------------------ strings
    entry("stringJoin", [("stringJoin(a, b, ...)", "the concatenation of its arguments written as text.")],
          module="wolfsymb.script", aliases=["StringJoin"],
          details=["Mathematica: `StringJoin[a, b, ...]`, but any argument (numbers, expressions) is converted to "
                   "text first, so `stringJoin(\"x=\", x^2)` works. A list argument is not flattened."],
          examples={"Basic examples": [ws('stringJoin("a", "b", 3)', 'stringJoin("x = ", x^2)')],
                    "Scope": [ws('stringJoin("n = ", factorial(5))')]},
          related=["stringRiffle", "toString", "stringReplace"], guides=G),

    entry("stringReplace", [("stringReplace(s, \"a\" -> \"b\")", "s with every occurrence of the text a replaced by b."),
                            ("stringReplace(s, {r1, r2, ...})", "the rules applied one after another.")],
          module="wolfsymb.script", aliases=["StringReplace"],
          details=["Mathematica: `StringReplace[s, rules]`. Plain substring replacement, not patterns, and the rules "
                   "are applied in sequence (a later rule sees the output of an earlier one), unlike Mathematica's "
                   "simultaneous replacement."],
          examples={"Basic examples": [ws('stringReplace("hello world", "o" -> "0")')],
                    "Scope": [ws('stringReplace("hello world", {"o" -> "0", "l" -> "L"})')]},
          related=["stringJoin", "stringRiffle", "toString"], guides=G),

    entry("stringRiffle", [("stringRiffle(list)", "the elements of list joined with a space."),
                           ("stringRiffle(list, sep)", "joined with the separator sep.")],
          module="wolfsymb.script", aliases=["StringRiffle"],
          details=["Mathematica: `StringRiffle[list, sep]` (no left/right delimiter form). Strings are used as they "
                   "are and other elements are written as text."],
          examples={"Basic examples": [ws('stringRiffle({1, 2, 3}, ", ")', 'stringRiffle({a, b})')],
                    "Scope": [ws('stringRiffle({"a", "b", "c"}, "-")')]},
          related=["stringJoin", "toString", "stringReplace"], guides=G),

    entry("toString", [("toString(e)", "the text of an expression or list, as printed in a script.")],
          module="wolfsymb.script", aliases=["ToString"],
          details=["Mathematica: `ToString[e]` (the plain `InputForm`-like text, no format argument). Rational numbers "
                   "print as `1/3`, lists with braces."],
          examples={"Basic examples": [ws("toString(x^2 + 1)", "toString({1, 2})")],
                    "Scope": [ws('stringJoin("result: ", toString(1/3))')]},
          related=["stringJoin", "stringRiffle", "to_text"], guides=G),
]
