"""Reference sources: the polynomial toolkit (core plan C2): division, gcd and lcm, subresultants, reduction by a list,
square-free factorisation, decomposition, interpolation and real-root isolation."""

from build_reference import entry

SETUP = "x, y, z, a, b, t = symbols('x y z a b t')\n"
G = ["polytools"]

GUIDE = dict(
    name="polytools",
    title="Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation",
    summary="""
The polynomial operations of a computer algebra system beyond expansion and factorisation: quotient and remainder,
gcd and lcm (also modulo a prime), resultants and subresultant chains, reduction by a list of polynomials in a
monomial order, square-free factorisation, functional decomposition, interpolation and exact isolation of the real
roots of a univariate polynomial by rational intervals.
""",
    sections=[
        ("Division and reduction", ["polynomial_quotient", "polynomial_remainder", "polynomial_quotient_remainder",
                                    "polynomial_reduce"]),
        ("gcd and lcm", ["polynomial_gcd", "polynomial_lcm", "gcd_poly"]),
        ("Resultants", ["resultant", "discriminant", "subresultants"]),
        ("Structure", ["factor_square_free", "decompose", "interpolating_polynomial"]),
        ("Real roots", ["root_intervals"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, y, a = symbols("x y a")
polynomial_quotient_remainder(x**3 + 2*x + 1, x**2 - 1, x)   # (x, 3*x + 1)
polynomial_gcd(x**2 - 1, x**2 + 2*x + 1)                     # x + 1
subresultants(x**3 + x + 1, x**2 - 2, x)                     # [-17, 3]
factor_square_free(x**5 + x**4 - x - 1)                      # (x^3 - x^2 + x - 1)*(x + 1)^2
decompose(x**4 + x**2 + 1, x)                                # [x^2 + x + 1, x^2]
root_intervals(x**2 - 2, x)                                  # [-2, -1] and [1, 2], exact
resultant(x**2 - 2*x + a, x**2 - a, x)                       # eliminate x: the condition for a common root, e.g. a degenerate threshold
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) for exact roots and
[Transcendental and radical equations](guide-transcendental-solve.md).
""",
)

FLINT_CREDIT = ("FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), "
                "[flintlib.org](https://flintlib.org/doc/)")
GCL = ("K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); "
       "J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013)")

MODOPT = {"modulus": {"type": "int | None", "default": None, "doc": "a prime p: compute over F_p (rational coefficients are reduced mod p)"}}

ENTRIES = [
    entry("polynomial_quotient_remainder",
          [("polynomial_quotient_remainder(p, q, x)", "the pair (quotient, remainder) of the division of p by q in x."),
           ("polynomial_quotient_remainder(p, q, x, modulus=p)", "the division over F_p.")],
          details=["Mathematica: `PolynomialQuotient`, `PolynomialRemainder`.",
                   "p = a·q + r with deg_x r < deg_x q. Other symbols are coefficients in the field of rational functions, so the "
                   "leading coefficient of q in x is inverted (the result may have denominators).",
                   "The coefficient arithmetic is exact: Fractions when all coefficients are numbers, canonical rational "
                   "functions otherwise, integers mod p with `modulus`."],
          setup=SETUP, summary="Quotient and remainder of the division of two polynomials in one variable.",
          args={"p": "Expr: the dividend", "q": "Expr: the divisor (not zero)", "x": "symbol: the variable"},
          options=MODOPT, returns="(quotient, remainder), two Expr",
          errors={"E_DOMAIN": "p or q is not a polynomial in x (negative or symbolic powers)"},
          aliases=["polynomialQuotientRemainder", "PolynomialQuotientRemainder"],
          examples={"Basic examples": ["polynomial_quotient_remainder(x**3 + 2*x + 1, x**2 - 1, x)"],
                    "Scope": ["# Symbolic coefficients:", "polynomial_quotient_remainder(a*x**3 + x, x**2 + b, x)"],
                    "Options": ["polynomial_quotient_remainder(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)"],
                    "Properties and relations": ["q, r = polynomial_quotient_remainder(x**4 + 1, x**2 + x + 1, x)\nexpand(q*(x**2 + x + 1) + r)"],
                    "Possible issues": ["# raises: division by the zero polynomial\npolynomial_quotient_remainder(x, 0, x)"]},
          algorithms="- Classical long division over the coefficient field. " + GCL + ".",
          related=["polynomial_quotient", "polynomial_remainder", "polynomial_reduce", "polynomial_gcd"], guides=G),

    entry("polynomial_quotient", [("polynomial_quotient(p, q, x)", "the quotient of the division of p by q in x."),
                                  ("polynomial_quotient(p, q, x, modulus=p)", "the quotient over F_p.")],
          details=["Mathematica: `PolynomialQuotient[p, q, x]`. See `polynomial_quotient_remainder`."],
          setup=SETUP, options=MODOPT, summary="The quotient of the division of two polynomials in one variable.",
          aliases=["polynomialQuotient", "PolynomialQuotient"],
          examples={"Basic examples": ["polynomial_quotient(x**3 + 2*x + 1, x**2 - 1, x)"],
                    "Options": ["polynomial_quotient(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)"]},
          related=["polynomial_quotient_remainder", "polynomial_remainder"], guides=G),

    entry("polynomial_remainder", [("polynomial_remainder(p, q, x)", "the remainder of the division of p by q in x."),
                                   ("polynomial_remainder(p, q, x, modulus=p)", "the remainder over F_p.")],
          details=["Mathematica: `PolynomialRemainder[p, q, x]`. See `polynomial_quotient_remainder`."],
          setup=SETUP, options=MODOPT, summary="The remainder of the division of two polynomials in one variable.",
          aliases=["polynomialRemainder", "PolynomialRemainder"],
          examples={"Basic examples": ["polynomial_remainder(x**3 + 2*x + 1, x**2 - 1, x)"],
                    "Options": ["polynomial_remainder(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)"]},
          related=["polynomial_quotient_remainder", "polynomial_quotient"], guides=G),

    entry("polynomial_reduce",
          [("polynomial_reduce(f, polys, gens)", "(quotients, remainder) of the division of f by the list polys, in lex order."),
           ("polynomial_reduce(f, polys, gens, order='degrevlex')", "in the monomial order \"lex\", \"deglex\" or \"degrevlex\"."),
           ("polynomial_reduce(f, polys, gens, groebner=True)", "divides by the reduced Gröbner basis of polys (a unique normal form); the basis is returned as a third item.")],
          details=["Mathematica: `PolynomialReduce[f, polys, gens]`.",
                   "f = Σ qᵢ·polysᵢ + r, and no term of r is divisible by the leading term of any polysᵢ (the multivariate division "
                   "algorithm; the quotients depend on the order of polys). The first generator is the largest in the monomial order.",
                   "Every symbol of the input must be among `gens` (rational coefficients); other symbols are an error.",
                   "With `groebner=True` the divisors are first replaced by their reduced Gröbner basis (`groebner_basis`, F4); "
                   "the remainder is then the normal form of f modulo the ideal, zero exactly for ideal members. The quotients refer "
                   "to the basis elements, not to the original polys."],
          setup=SETUP, summary="Reduction of a polynomial by a list of polynomials in a monomial order.",
          args={"f": "Expr: the polynomial", "polys": "list of Expr: the divisors", "gens": "list of symbols: the variables, largest first"},
          options={"order": {"type": "str", "default": "'lex'", "doc": "monomial order: 'lex', 'deglex' or 'degrevlex'"},
                   "groebner": {"type": "bool", "default": False, "doc": "reduce by the Gröbner basis of polys; returns (quotients, remainder, basis)"}},
          returns="(quotients, remainder), plus the basis with groebner=True",
          errors={"E_DOMAIN": "a symbol outside gens, a zero divisor, or non-rational coefficients"},
          aliases=["polynomialReduce", "PolynomialReduce"],
          examples={"Basic examples": ["polynomial_reduce(x**2*y + x*y**2 + y**2, [x*y - 1, y**2 - 1], [x, y])"],
                    "Options": ["polynomial_reduce(x**2*y + x*y**2 + y**2, [x*y - 1, y**2 - 1], [x, y], order='degrevlex')",
                                "polynomial_reduce(x**3 + y**3, [x*y - 1, x**2 - y], [x, y], groebner=True)"],
                    "Properties and relations": ["# The identity f = sum(q g) + r:",
                                                 "f, gs = x**3*y + y**2, [x*y - 1, y**2 + x]\nqs, r = polynomial_reduce(f, gs, [x, y])\nexpand(f - r - sum(q*g for q, g in zip(qs, gs)))",
                                                 "# Ideal members have normal form zero:",
                                                 "polynomial_reduce(expand((x + 1)*(x*y - 1) + y*(y**2 + x)), [x*y - 1, y**2 + x], [x, y], groebner=True)[1]"],
                    "Possible issues": ["# raises: every symbol must be a generator\npolynomial_reduce(a*x, [x], [x])"]},
          algorithms="- FLINT's `fmpq_mpoly_divrem_ideal` (division algorithm, " + FLINT_CREDIT + "). " + GCL + ". The normal form uses `groebner_basis`.",
          related=["groebner_basis", "polynomial_quotient_remainder", "ideal_dimension"], guides=G),

    entry("polynomial_gcd",
          [("polynomial_gcd(f, g)", "the monic gcd of two polynomials over Q (multivariate)."),
           ("polynomial_gcd(f, g, h, ...)", "the gcd of several polynomials."),
           ("polynomial_gcd(f, g, modulus=p)", "the gcd over F_p.")],
          details=["Mathematica: `PolynomialGCD`. Over a field the gcd is defined up to a unit; WolfSymb returns the monic one (leading "
                   "term in lex order of the generators), so the integer content is not kept (`polynomial_gcd(6*x, 4*x)` is `x`).",
                   "It is `gcd_poly` extended to several arguments."],
          setup=SETUP, options=MODOPT, summary="The monic greatest common divisor of polynomials.",
          aliases=["polynomialGCD", "PolynomialGCD"],
          examples={"Basic examples": ["polynomial_gcd(x**2 - 1, x**2 + 2*x + 1)", "polynomial_gcd(x**2*y - y, x*y + y)"],
                    "Scope": ["polynomial_gcd(x**2 - 1, x**2 - 3*x + 2, x**2 + 4*x - 5)"],
                    "Options": ["polynomial_gcd(x**2 - 1, x**2 - 3*x + 2, modulus=5)"],
                    "Properties and relations": ["f, g = expand((x + 1)**2*(x - 2)), expand((x + 1)*(x + 3))\nd = polynomial_gcd(f, g)\n(together(f/d), together(g/d))"]},
          algorithms="- FLINT's `fmpq_mpoly_gcd` and `nmod_mpoly_gcd` (" + FLINT_CREDIT + "); see `gcd_poly`.",
          related=["polynomial_lcm", "gcd_poly", "resultant"], guides=G),

    entry("polynomial_lcm",
          [("polynomial_lcm(f, g)", "the monic least common multiple of two polynomials over Q (multivariate)."),
           ("polynomial_lcm(f, g, h, ...)", "the lcm of several polynomials."),
           ("polynomial_lcm(f, g, modulus=p)", "the lcm over F_p.")],
          details=["Mathematica: `PolynomialLCM`. The monic lcm f·g/gcd(f, g); it is 0 when an argument is 0."],
          setup=SETUP, options=MODOPT, summary="The monic least common multiple of polynomials.",
          aliases=["polynomialLCM", "PolynomialLCM"],
          examples={"Basic examples": ["polynomial_lcm(x**2 - 1, x**2 + 2*x + 1)", "polynomial_lcm(x*y, y*z)"],
                    "Scope": ["polynomial_lcm(x, x**2, x**3)"],
                    "Options": ["polynomial_lcm(x**2 - 1, x**2 + 2*x + 1, modulus=3)"],
                    "Properties and relations": ["d, l = polynomial_gcd(x**2 - 1, x**2 + 2*x + 1), polynomial_lcm(x**2 - 1, x**2 + 2*x + 1)\nexpand(d*l)"]},
          algorithms="- f·g/gcd(f, g) with FLINT's multivariate gcd (" + FLINT_CREDIT + "), normalised to a monic polynomial.",
          related=["polynomial_gcd", "gcd_poly"], guides=G),

    entry("subresultants",
          [("subresultants(f, g, x)", "the principal subresultant coefficients [psc_0, ..., psc_(n-1)], n = min(deg f, deg g); psc_0 is the resultant."),
           ("subresultants(f, g, x, polynomials=True)", "the subresultant polynomials S_0, ..., S_(n-1)."),
           ("subresultants(f, g, x, modulus=p)", "over F_p.")],
          details=["Mathematica: `Subresultants[f, g, x]` (principal subresultant coefficients).",
                   "S_j is the determinant polynomial of the Sylvester submatrix with m+n−2j rows (rows of f first) and psc_j its coefficient "
                   "of x^j; deg S_j ≤ j. psc_0 equals `resultant(f, g, x)`, with the same sign.",
                   "Gcd criterion: if h = gcd(f, g) has degree d, then psc_j = 0 for j < d and psc_d ≠ 0; S_d is a multiple of h.",
                   "Other symbols are coefficients (the determinants are computed in the field of rational functions)."],
          setup=SETUP, summary="Principal subresultant coefficients (or the polynomials) of two polynomials.",
          options={**MODOPT, "polynomials": {"type": "bool", "default": False, "doc": "return the subresultant polynomials instead of their principal coefficients"}},
          aliases=["Subresultants"],
          examples={"Basic examples": ["subresultants(x**3 + x + 1, x**2 - 2, x)", "resultant(x**3 + x + 1, x**2 - 2, x)"],
                    "Scope": ["subresultants(x**3 + a*x + 1, x**2 - b, x)"],
                    "Options": ["subresultants(x**3 + x + 1, x**2 - 2, x, polynomials=True)",
                                "subresultants(x**3 + x + 1, x**2 - 2, x, modulus=7)"],
                    "Properties and relations": ["# A common factor of degree 1 zeroes the first coefficient:",
                                                 "subresultants(expand((x - 1)*(x + 2)), expand((x - 1)*(x - 5)), x)"]},
          algorithms="- Determinants of Sylvester-Habicht submatrices by Gaussian elimination over the coefficient field. " + GCL + ".",
          related=["resultant", "discriminant", "polynomial_gcd"], guides=G),

    entry("factor_square_free",
          [("factor_square_free(f)", "f as a constant times pairwise coprime square-free factors raised to their multiplicities."),
           ("factor_square_free(f, as_list=True)", "the pair (constant, [(factor, multiplicity), ...])."),
           ("factor_square_free(f, modulus=p)", "over F_p.")],
          details=["Mathematica: `FactorSquareFree[f]`.",
                   "Factors with the same multiplicity are multiplied together, so the result has one factor per multiplicity, "
                   "ascending: (x⁴ − 2x³ + x²) gives `(x^2 - x)^2`. The factors are primitive with positive leading coefficient. "
                   "Multivariate polynomials and rational functions (negative multiplicities for the denominator) are supported."],
          setup=SETUP, summary="The square-free factorisation of a polynomial.",
          options={**MODOPT, "as_list": {"type": "bool", "default": False, "doc": "return (constant, [(factor, multiplicity)]) instead of a product"}},
          aliases=["factorSquareFree", "FactorSquareFree"],
          examples={"Basic examples": ["factor_square_free(x**5 + x**4 - x - 1)", "factor_square_free(x**4 - 2*x**3 + x**2)"],
                    "Scope": ["factor_square_free(expand((x*y + 1)**2*(x - y)**3))", "factor_square_free((x**2 - 1)**2/(x - 1)**3)"],
                    "Options": ["factor_square_free(x**5 + x**4 - x - 1, as_list=True)", "factor_square_free(x**4 + 2*x**2 + 1, modulus=3)"],
                    "Properties and relations": ["f = expand((x - 1)**3*(x + 2)**2*(x**2 + 1))\nexpand(factor_square_free(f)) == f"]},
          algorithms="- FLINT's `fmpq_mpoly_factor_squarefree` (Yun-type, " + FLINT_CREDIT + "); modulo p, the grouping of the irreducible factors of `factor`. " + GCL + ".",
          related=["factor", "polynomial_gcd", "root_intervals", "discriminant"], guides=G),

    entry("decompose", [("decompose(f, x)", "the complete functional decomposition [g1, ..., gk] with f = g1(g2(...gk(x))).")],
          details=["Mathematica: `Decompose[f, x]`.",
                   "Over Q, outermost component first; no component decomposes further, and every component but the first is monic with zero "
                   "constant term (which makes each step unique for its degree). A polynomial that does not decompose (such as one of "
                   "prime degree) gives `[f]`.",
                   "Rational coefficients only."],
          setup=SETUP, summary="The complete functional decomposition of a polynomial over Q.",
          errors={"E_DOMAIN": "coefficients that are not rational numbers"}, aliases=["Decompose"],
          examples={"Basic examples": ["decompose(x**4 + x**2 + 1, x)", "decompose(x**6 + 3*x**4 + 3*x**2 + 1, x)"],
                    "Scope": ["# Three components:", "decompose(x**8 + 1, x)", "# Indecomposable:", "decompose(x**5 + x + 1, x)"],
                    "Properties and relations": ["g, h = decompose(x**4 + 4*x**3 + 6*x**2 + 4*x + 3, x)\nexpand(substitute(g, {x: h}))"],
                    "Possible issues": ["# raises: rational coefficients only\ndecompose(a*x**4 + 1, x)"]},
          algorithms="- For each divisor d of the degree n, the inner polynomial is the polynomial part of the (n/d)-th root of f/lc(f) in Laurent series at infinity, "
                     "and the outer one follows from the h-adic expansion of f; it fails when a remainder is not constant. D. Kozen, S. Landau, *Polynomial "
                     "decomposition algorithms*, J. Symbolic Comput. 7 (1989), [doi:10.1016/S0747-7171(89)80027-6](https://doi.org/10.1016/S0747-7171(89)80027-6).",
          related=["factor", "collect", "polynomial_quotient_remainder"], guides=G),

    entry("interpolating_polynomial",
          [("interpolating_polynomial(values, x)", "the polynomial of degree below n through the values at x = 1, ..., n."),
           ("interpolating_polynomial([(x1, y1), ...], x)", "the polynomial through the given points.")],
          details=["Mathematica: `InterpolatingPolynomial[data, x]` (which returns the Newton form; WolfSymb returns the expanded polynomial).",
                   "The abscissae must be distinct rational numbers; the values may be symbolic (rational functions of other symbols)."],
          setup=SETUP, summary="The polynomial of lowest degree through given points.",
          errors={"E_USAGE": "repeated abscissae or no data"}, aliases=["interpolatingPolynomial", "InterpolatingPolynomial"],
          examples={"Basic examples": ["interpolating_polynomial([1, 4, 9, 16], x)", "interpolating_polynomial([(0, 1), (1, 3), (3, 2)], x)"],
                    "Scope": ["interpolating_polynomial([(0, a), (1, b)], x)"],
                    "Properties and relations": ["p = interpolating_polynomial([(-1, 4), (0, 1), (2, 7)], x)\n[substitute(p, {x: v}) for v in (-1, 0, 2)]"],
                    "Possible issues": ["# raises: the abscissae must be distinct\ninterpolating_polynomial([(1, 2), (1, 3)], x)"]},
          algorithms="- Newton's divided differences, then conversion to the monomial basis; coefficient arithmetic in Q or in canonical rational functions. " + GCL + ".",
          related=["polynomial_remainder", "solve_linear"], guides=G),

    entry("root_intervals",
          [("root_intervals(p, x)", "the real roots of p as disjoint rational isolating intervals with multiplicities, increasing."),
           ("root_intervals(p, x, width=w)", "with every interval of width at most w.")],
          details=["Mathematica: `RootIntervals[p]`. Other agents' contract: this is the isolator for sign charts, `Reduce` and CAD.",
                   "p has rational coefficients and no symbol other than x. The result is a list of `RootInterval(lo, hi, multiplicity)` "
                   "named tuples (exact `Fraction` endpoints) for the distinct real roots, in increasing order. Multiple roots are found "
                   "through the square-free factorisation of p, and `multiplicity` is the multiplicity in p.",
                   "Guarantees: `hi_i < lo_(i+1)`; an exactly known rational root is a point (`lo == hi`); otherwise the interval contains "
                   "exactly one root of p, its endpoints are not roots, and the square-free factor of p vanishing there changes sign across it: a "
                   "sign chart is read off from the signs at the endpoints (and the parity of the multiplicities). A constant has no real "
                   "roots (`[]`); the zero polynomial is an error.",
                   "Without `width` the intervals are widened to the simplest rationals in the gaps between neighbouring roots "
                   "(x² − 2 gives [−2, −1] and [1, 2]); with `width` every non-point interval is bisected until hi − lo ≤ width.",
                   "In scripts `rootIntervals(p, x)` returns `{{lo, hi}, multiplicity}` pairs; `width -> w` is the option."],
          setup=SETUP, summary="Exact real-root isolation of a univariate polynomial by rational intervals.",
          args={"p": "Expr: polynomial in x with rational coefficients", "x": "symbol: the variable"},
          options={"width": {"type": "Fraction | int | Expr | None", "default": None, "doc": "maximal width of every non-degenerate interval"}},
          returns="list of RootInterval(lo, hi, multiplicity), lo and hi exact Fractions", trust="certified",
          errors={"E_DOMAIN": "another symbol than x, or non-rational coefficients", "E_VALUE": "the zero polynomial or a non-positive width"},
          aliases=["rootIntervals", "RootIntervals", "RootInterval"],
          examples={"Basic examples": ["root_intervals(x**2 - 2, x)", "root_intervals((x - 1)*(x + 2)**2, x)"],
                    "Scope": ["# Roots of different factors, a double root and a rational root:",
                              "root_intervals(expand((x**2 - 2)*(x**3 - x - 1)*(x - Fraction(1, 3))**2), x)",
                              "# No real roots:", "root_intervals(x**4 + 1, x)"],
                    "Options": ["root_intervals(x**2 - 2, x, width=Fraction(1, 1000))"],
                    "Applications": ["# The sign of p on each cell of the chart:",
                                     "p = expand((x + 1)*(x - 2)**2*(x**2 - 5))\nr = root_intervals(p, x)\n[(i.interval, i.multiplicity) for i in r]"],
                    "Properties and relations": ["# Exactly one sign change across a non-degenerate interval:",
                                                 "r = root_intervals(x**3 - 2, x)[0]\n(substitute(x**3 - 2, {x: number(r.lo)}), substitute(x**3 - 2, {x: number(r.hi)}))"],
                    "Possible issues": ["# raises: the zero polynomial\nroot_intervals(0*x, x)", "# raises: only x may occur\nroot_intervals(a*x - 1, x)"]},
          algorithms="- Square-free factorisation by FLINT (`fmpq_mpoly_factor_squarefree`); the real roots of each factor from FLINT/Arb's `arb_fmpz_poly_complex_roots` "
                     "(certified isolating balls; F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Computers 66 (2017), "
                     "[doi:10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633)), converted to exact rational endpoints; signs are re-verified in exact "
                     "integer arithmetic, rational roots detected through the denominator bound of the leading coefficient, and overlapping intervals of different factors "
                     "bisected. Cf. A. Akritas, *Elements of Computer Algebra with Applications* (Wiley, 1989) for the Vincent-Collins-Akritas alternative.",
          related=["factor_square_free", "solve", "discriminant", "polynomial_gcd"], guides=G),
]

# Script (.ws) examples for the camelCase names (every script built-in needs one).
WS = {
    "polynomial_quotient_remainder": "polynomialQuotientRemainder(x^3 + 2 x + 1, x^2 - 1, x)",
    "polynomial_quotient": "polynomialQuotient(x^3 + 2 x + 1, x^2 - 1, x)",
    "polynomial_remainder": "polynomialRemainder(x^3 + 2 x + 1, x^2 - 1, x)",
    "polynomial_reduce": "polynomialReduce(x^2 y + x y^2 + y^2, {x y - 1, y^2 - 1}, {x, y}, order -> \"degrevlex\")",
    "polynomial_gcd": "polynomialGCD(x^2 - 1, x^2 + 2 x + 1)\npolynomialGCD(x^2 - 1, x^2 - 3 x + 2, modulus -> 5)",
    "polynomial_lcm": "polynomialLCM(x^2 - 1, x^2 + 2 x + 1)",
    "subresultants": "subresultants(x^3 + x + 1, x^2 - 2, x)",
    "factor_square_free": "factorSquareFree(x^5 + x^4 - x - 1)",
    "decompose": "decompose(x^4 + x^2 + 1, x)",
    "interpolating_polynomial": "interpolatingPolynomial({{0, 1}, {1, 3}, {3, 2}}, x)",
    "root_intervals": "rootIntervals(x^2 - 2, x)\nrootIntervals(x^2 - 2, x, width -> 1/100)",
}
for _e in ENTRIES:
    if _e.name in WS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS[_e.name])

# resultant, discriminant and gcd_poly are documented in polynomials.py; they also exist as script names (resultant,
# discriminant) registered by this module.
