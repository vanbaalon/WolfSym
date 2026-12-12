"""Reference sources: derivatives, series, limits, elementary and special functions, ball arithmetic."""

from build_reference import entry

SETUP = "x, y, z, a, b, u, t = symbols('x y z a b u t')\n"

GUIDE = dict(
    name="calculus",
    title="Calculus, series, limits and numerics",
    summary="""
Exact differentiation on the shared expression graph (forward mode, all orders at once by Leibniz'
rule and ODE recurrences, reverse mode for gradients), a lazy power-series engine with Puiseux
exponents, logarithmic terms and non-analytic prefactors (asymptotic expansions at infinity,
Stirling's series, Stieltjes constants at ζ(1)), inverse and weighted multivariate series, limits
read off leading terms, the built-in elementary and special functions with their exact (L0) values,
and numerical evaluation in certified ball arithmetic (Arb).
""",
    sections=[
        ("Derivatives", ["diff", "gradient", "jacobian", "hessian", "derivatives_at"]),
        ("Series", ["series", "Series", "Series.coefficient", "Series.terms", "Series.truncate", "Series.diff",
                    "Series.inverse", "Series.map_coefficients", "Series.to_text", "SeriesSum", "inverse_series",
                    "asymptotic", "asymptotic_solve", "series_weighted", "GradedSeries"]),
        ("Limits", ["limit", "limit_multivariate", "directional_limit", "max_limit", "min_limit", "DirectedInfinity"]),
        ("Elementary and special functions", ["exp", "log", "sqrt", "sin", "cos", "tan", "sec", "sinh", "cosh", "tanh",
                                              "sech", "asin", "acos", "atan", "asinh", "acosh", "atanh", "acot", "asec",
                                              "acsc", "acoth", "asech", "acsch", "gamma", "polygamma"]),
        ("Error, Bessel, Airy, elliptic and exponential integrals", ["erf", "besselJ", "airyAi", "parabolicCylinderD",
                                                                      "ellipticK", "expIntegralEi"]),
        ("Special functions of integration (Si, Ci, li, erfi, Fresnel, Li₂)", ["sinIntegral", "logIntegral", "erfi",
                                                                             "fresnelS", "polyLog"]),
        ("Complex parts and phase", ["re", "im", "conjugate", "modulus", "arg", "atan2"]),
        ("Predicates and piecewise", ["lt", "eq", "and_", "not_", "piecewise", "truth"]),
        ("Real scalar helpers", ["floor", "sign", "minimum", "discontinuities"]),
        ("Numerical evaluation", ["evaluate", "Ball", "evaluate_batch", "evaluate_box", "function_catalogue", "domain_info"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, u, a = symbols("x u a")
diff(sin(x) * exp(x**2), x)                  # forward mode on the DAG
diff(exp(x) * sin(x), x, 6)                  # all orders at once: -8*cos(x)*exp(x)
gradient(x * u * sin(x * u), [x, u])         # reverse mode: one pass for all variables
series(sin(x) / x, x, 0, 6)                  # Mathematica's Series[f, {x, 0, 6}]
series(gamma(u + a) / gamma(u), u, oo, 2)    # Stirling: u^a (1 + ...)
series(zeta(1 + x), x, 0, 1)                 # Laurent series with Stieltjes constants
inverse_series(series(x * exp(x), x, 0, 5))  # Lambert W: x - x^2 + 3 x^3/2 - ...
limit((1 + 1/x)**x, x, oo)                   # exp(1)
max_limit(sin(x), x, oo), min_limit(sin(x), x, oo)   # 1 and -1: limsup and liminf of an oscillation
evaluate(gamma(rational(1, 3)), backend="arb", digits=30)   # certified ball
```
""",
)

# ---------------------------------------------------------------- shared credits

GRUNTZ_CREDITS = """
- Gruntz's algorithm (MRV set, rewriting in w = exp(−A), recursion on the leading coefficient): D. Gruntz, *On computing limits in a symbolic
  manipulation system*, PhD thesis, ETH Zurich (1996); multiseries view: B. Salvy and J. Shackell, *Symbolic asymptotics: multiseries of
  inverse functions*, J. Symbolic Comput. 27 (1999); termination: J. van der Hoeven, *Transseries and real differential algebra*, LNM 1888 (2006).
"""

GRUNTZ_COMPLEX_CREDITS = """
- Complex values: real and imaginary parts with the principal branches of log, powers and atan (NIST DLMF §4.2, §4.23), each part by
  Gruntz's algorithm; oscillations as bounded parameters (Gruntz 1996, §3.5) with interval bounds (R. E. Moore, *Interval Analysis*, 1966).
"""

GRUNTZ_CREDITS_NEWTON = """
- Newton polygon and Puiseux expansions: R. J. Walker, *Algebraic Curves* (Princeton, 1950); A. D. Bruno, *Asymptotic behaviour and expansions
  of solutions of an ordinary differential equation*, Russian Math. Surveys 59 (2004).
"""

MULTILIMIT_CREDITS = """
- J. Cadavid, S. Molina, J. Vélez, *Limits of quotients of bivariate real analytic functions*, J. Symbolic Comput. 50 (2013): Newton polygon /
  weighted blow-up viewpoint, used for the weighted lower bounds.
- P. Alvandi, M. Kazemi, M. Moreno Maza, *Computing limits of real multivariate rational functions*, ISSAC 2016: the problem posed as
  critical-point analysis on spheres; here path families plus exact definiteness tests replace the regular-chain computations (sound, not complete).
"""

AD_CREDITS = """
- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).
"""

SERIES_CREDITS = """
- Lazy (online) power series: every subexpression is a node that computes its coefficients on
  demand, so cancellations pull more terms instead of restarting the expansion. J. van der Hoeven,
  *Lazy multiplication of formal power series*, ISSAC 1997, [doi:10.1145/258726.258743](https://doi.org/10.1145/258726.258743);
  *Relax, but don't be too lazy*, J. Symbolic Comput. 34 (2002), [doi:10.1006/jsco.2002.0562](https://doi.org/10.1006/jsco.2002.0562).
  The online products use the plain (quadratic) convolution, not relaxed fast multiplication.
- Recurrences for exp, log and powers (g_n = (1/n) Σ ((α+1)k − n) h_k g_{n−k} for (1 + h)^α, J. C. P. Miller's
  formula) and for sin/cos through S' = C h', C' = −S h': D. E. Knuth, *The Art of Computer Programming*,
  vol. 2, §4.7 (Manipulation of power series).
- Numeric expressions at a rational point (every order): FLINT's truncated power-series
  arithmetic over ℚ (`fmpq_poly_mullow`, `fmpq_poly_inv_series`, `fmpq_poly_exp_series`,
  `fmpq_poly_log_series`, `fmpq_poly_sin_series`, `fmpq_poly_atan_series`, `fmpq_poly_pow_trunc`, …),
  quasi-linear in the order. The absolute precision of every node is tracked exactly (exact polynomials such
  as x³ keep full precision under products and inverses), so a run starts without guard terms and is
  repeated with the measured deficit only after a cancellation; anything outside this vocabulary uses the
  lazy engine. The FLINT team, *FLINT: Fast Library for Number Theory*, [flintlib.org](https://flintlib.org).
"""

SPECIAL_SERIES_CREDITS = """
- Stirling's series log Γ(a) = (a − ½) log a − a + ½ log 2π + Σ B₂ₖ/(2k(2k−1) a^(2k−1)), the asymptotic
  series of ψ⁽ᵐ⁾ and the values ψ(n) = −γ + H_{n−1}, ψ⁽ᵐ⁾(n) = (−1)^(m+1) m! (ζ(m+1) − H_{n−1}^(m+1)):
  NIST DLMF [§5.11](https://dlmf.nist.gov/5.11), [§5.15](https://dlmf.nist.gov/5.15), [§5.4](https://dlmf.nist.gov/5.4).
  Bernoulli numbers: FLINT `arith_bernoulli_number`.
- Laurent series of ζ at s = 1 with the Stieltjes constants γₙ: DLMF [25.2.4](https://dlmf.nist.gov/25.2.E4).
  Their numerical values come from Arb's `acb_dirichlet_stieltjes`: F. Johansson, I. V. Blagouchine,
  *Computing Stieltjes constants using complex integration*, Math. Comp. 88 (2019),
  [arXiv:1804.01679](https://arxiv.org/abs/1804.01679).
"""

ARB_CREDITS = """
- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.
"""

FUN_CREDITS = """
- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).
"""

FUN_REL = ["series", "diff", "evaluate", "limit"]
G = ["calculus"]

# ---------------------------------------------------------------- derivatives

ENTRIES = [
    entry("diff", [("diff(f, x)", "the exact derivative ∂f/∂x."),
                   ("diff(f, x, n)", "the n-th derivative ∂ⁿf/∂xⁿ (all orders computed at once).")],
          details=[
              "`x` must be a symbol (`UnsupportedDomainError` otherwise); `n = 0` returns f. Mathematica: `D[f, x]`, `D[f, {x, n}]`.",
              "First derivatives are computed bottom-up over the shared expression graph (forward mode): each distinct "
              "subexpression is differentiated once, so the cost is linear in the size of the DAG, not of the printed tree.",
              "For n ≥ 2 all orders 0…n are propagated together: Leibniz' rule for products, and for bᵉ, exp, log, sin and cos "
              "the recurrences from their first-order ODEs (b h' = e b' h, h' = u' h, u h' = u', s' = u' c, c' = −u' s). "
              "Other nodes fall back to repeated first derivatives. The results are compact, like Mathematica's `D[f, {x, n}]`.",
              "Built-in rules: the elementary functions, Γ' = Γ ψ, ∂ₓ polygamma(m, x) = polygamma(m+1, x); η-functions "
              "(∂η_w = −Σⱼ sⱼ η_{w+eⱼ}, twist kept), harmonic and multiple polylogarithms. A user function (`function`) gives a "
              "derivative head: printed `diff[x](f(x))` at a symbol argument and `f'(x^2)` at another argument "
              "(FacetIR Strict `fderiv(f, seq(1), x^2)`, Mathematica `Derivative[1][f][x^2]`); so does `zeta` (no closed "
              "form for ζ').",
              "Noncommutative products (`ncmul`) use the ordered product rule.",
              "The result is in L0 form, not simplified: apply `together`, `expand` or `simplify` as needed.",
          ],
          definition=r"$\dfrac{d^n}{dx^n}(fg) = \sum_{j=0}^{n}\binom{n}{j} f^{(j)} g^{(n-j)}$; for $h = e^{u}$: $h^{(k+1)} = \sum_{j=0}^{k}\binom{k}{j} u^{(j+1)} h^{(k-j)}$.",
          setup=SETUP,
          examples={
              "Basic examples": ["diff(sin(x) * exp(x**2), x)", "diff(x**a * log(x), x)", "diff(exp(x) * sin(x), x, 6)"],
              "Scope": ["# User functions give derivative heads (the chain rule is applied):",
                        "f = function('f', 1)\ndiff(f(x**2), x, 2)",
                        "diff(gamma(x), x)", "diff(polygamma(1, x), x)", "diff(acosh(x), x)",
                        "# Special functions of the η / polylogarithm families:",
                        "diff(eta(u, 2, -1), u)", "diff(hpl(x, 1, 0), x)"],
              "Properties and relations": ["# diff(f, x, n) agrees with n repeated first derivatives:",
                                           "together(diff(log(1 + x**2), x, 3) - diff(diff(diff(log(1 + x**2), x), x), x))",
                                           "# Taylor coefficients: derivatives_at uses one series expansion instead",
                                           "derivatives_at(exp(sin(x)), x, 0, 4)"],
              "Possible issues": ["# raises: the variable must be a symbol\ndiff(sin(x), x + 1)",
                                  "# raises: zeta indices are constants\ndiff(zeta(3, x), x)"],
          },
          algorithms=AD_CREDITS + "- The n-th order recurrences are the univariate Taylor propagation rules (Griewank–Walther, ch. 13) written for derivatives.\n",
          related=["gradient", "jacobian", "hessian", "derivatives_at", "series", "function"], guides=G),

    entry("gradient", [("gradient(f, [x1, ..., xn])", "the list [∂f/∂x₁, …, ∂f/∂xₙ], by reverse-mode differentiation.")],
          details=[
              "One reverse sweep over the DAG: adjoints are propagated from the root once, so the cost does not grow with the "
              "number of variables, and the components share subexpressions.",
              "Variables must be symbols. Noncommutative products are rejected (use `diff`).",
              "Mathematica: `Grad[f, {x1, ..., xn}]` or `D[f, {{x1, ..., xn}}]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["gradient(x * y * sin(x * y), [x, y])", "gradient(x**2 + y**3 + x*z, [x, y, z])"],
              "Scope": ["vs = symbols('x1 x2 x3 x4')\ngradient(exp(sum(v**2 for v in vs)), vs)[:2]"],
              "Properties and relations": ["f = x**3 * sin(y)\ngradient(f, [x, y]) == [diff(f, x), diff(f, y)]"],
              "Possible issues": ["# raises: variables must be symbols\ngradient(x * y, [x + 1])"],
          },
          algorithms=AD_CREDITS,
          related=["diff", "jacobian", "hessian"], guides=G),

    entry("jacobian", [("jacobian([f1, ..., fm], [x1, ..., xn])", "the m × n matrix ∂fᵢ/∂xⱼ (rows for functions, columns for variables).")],
          details=[
              "Forward mode per row, sharing one traversal of the row's expression between its variables; entries for variables "
              "that do not occur are 0 without differentiation.",
              "Matrices with at least 10⁵ entries are split over the worker threads (`set_threads`); the result does not depend on the thread count.",
              "Mathematica: `D[{f1, ..., fm}, {{x1, ..., xn}}]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["jacobian([x * y, x + y**2], [x, y])",
                                 "jacobian([x * cos(y), x * sin(y)], [x, y])"],
              "Applications": ["# Determinant of the polar-coordinate Jacobian:",
                               "J = jacobian([x * cos(y), x * sin(y)], [x, y])\nexpand(J[0][0] * J[1][1] - J[0][1] * J[1][0])"],
          },
          algorithms=AD_CREDITS,
          related=["gradient", "hessian", "diff"], guides=G),

    entry("hessian", [("hessian(f, [x1, ..., xn])", "the symmetric matrix of second derivatives ∂²f/∂xᵢ∂xⱼ.")],
          details=["Reverse mode over the gradient: row i is the gradient of ∂f/∂xᵢ with respect to xᵢ, …, xₙ; the lower triangle is filled by symmetry.",
                   "Mathematica: `D[f, {{x1, ..., xn}, 2}]`."],
          setup=SETUP,
          examples={"Basic examples": ["hessian(x**3 * y**2, [x, y])", "hessian(exp(x * y), [x, y])"],
                    "Properties and relations": ["H = hessian(sin(x * y * z), [x, y, z])\nH[0][2] == H[2][0] == diff(diff(sin(x * y * z), x), z)"]},
          algorithms=AD_CREDITS,
          related=["gradient", "jacobian", "diff"], guides=G),

    entry("derivatives_at", [("derivatives_at(f, x, a, n)", "[f(a), f'(a), …, f⁽ⁿ⁾(a)] from one Taylor expansion at a.")],
          details=["Computes `series(f, x, a, n)` and multiplies the k-th coefficient by k! (Taylor mode): no symbolic derivative is built.",
                   "Raises `UnsupportedDomainError` when the expansion has a prefactor or negative powers (the function is not analytic at a)."],
          setup=SETUP,
          examples={"Basic examples": ["derivatives_at(exp(sin(x)), x, 0, 5)", "derivatives_at(atan(x), x, 1, 3)"],
                    "Scope": ["derivatives_at(gamma(x), x, 1, 2)"],
                    "Properties and relations": ["[diff(atan(x), x, k) for k in range(1, 4)]"],
                    "Possible issues": ["# raises: a pole is not analytic\nderivatives_at(1/x, x, 0, 2)",
                                        "# raises: a branch point (Puiseux or logarithmic terms) is not analytic either\nderivatives_at(sqrt(x), x, 0, 2)"]},
          algorithms=AD_CREDITS + SERIES_CREDITS,
          related=["series", "diff", "Series.coefficient"], guides=G),
]

# ---------------------------------------------------------------- series

SERIES_DEF = r"""
A series of $f$ at $x = a$ (or $x \to +\infty$) is

$$f = P(x)\Big(\sum_{k=k_0}^{N-1} c_k\, t^{k/d}\Big) + O\big(t^{N/d}\big),\qquad t = x - a \ \ (t = 1/x \text{ at } \infty),$$

with exact coefficients $c_k$ (which may contain parameters, constants such as $\log 2$, $\zeta(3)$,
$\gamma_E$, and $\log x$), an exponent denominator $d$ (Puiseux series) and a non-analytic prefactor
$P$ ($x^\alpha$ for symbolic $\alpha$, $\exp$ of a principal part, or 1).
"""

ENTRIES += [
    entry("series", [("series(f, x, a, n)", "the series of f at x = a with the terms of exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`)."),
                     ("series(f, x, a, n, side=-1)", "expands for x < a (logarithms as log(a − x))."),
                     ("series(f, x, oo, n)", "the expansion at x → +∞, in powers of 1/x, through 1/xⁿ."),
                     ("series(f, x, a, terms=k)", "the first k nonzero terms, however far they are."),
                     ("series(f, x)", "the series at 0 through x⁶.")],
          details=[
              "Returns a `Series`, or a `SeriesSum` when the terms of a sum have different non-analytic prefactors.",
              "In WolfSymb scripts and notebook cells, `series(f, x)`, `series(f, x, a)` and `series(f, x, a, n)` "
              "use the same core engine as Python. The binder form `series[x -> a](f) @ need(order(n))` is also supported. "
              "Python keyword options such as `terms=k` and `side=-1` belong to Python examples; select the Python kernel for those forms.",
              "`n` may be a rational (`Fraction(5, 2)`); with a prefactor the order applies to the series part.",
              "Coefficients are exact and canonical; logarithmic terms appear as log(x) in the coefficients; fractional exponents "
              "give Puiseux series. Expansions assume t → 0⁺ along the real axis with principal branches.",
              "Laziness: coefficients are computed on demand; when leading terms cancel (sin(x) − x, x/(eˣ − 1)), more terms are "
              "computed — no order guessing and no restart.",
              "Coefficients are computed in exact numbers of ℚ(i) when possible, in FLINT rational functions of the parameters next, "
              "and in general expressions only when needed. Numeric expressions at orders ≥ 24 at a rational point use FLINT's "
              "quasi-linear series arithmetic.",
              "Special functions: Γ at poles and positive integers (γ_E and ζ values), Stirling's series at an infinite argument "
              "(the divergent part becomes the prefactor `exp(u (log(u) − 1))`); ψ⁽ᵐ⁾ by its Bernoulli asymptotic series at ∞; "
              "ζ at s = 1 with the Stieltjes constants `stieltjesGamma(n)`; η-functions (asymptotic at ∞, shift relation at the poles); "
              "user functions by Taylor coefficients (derivative heads).",
              "Expansions at −∞ raise: substitute x → −x and expand at `oo`. Essential singularities of sin/cos (sin(x) at ∞) raise "
              "`UnsupportedDomainError`.",
          ],
          definition=SERIES_DEF,
          setup=SETUP,
          examples={
              "Basic examples": ["series(sin(x) / x, x, 0, 6)", "series(1/(1 - x), x, oo, 4)", "series(log(x), x, 1, 3)"],
              "Scope": ["# Puiseux series and logarithmic terms:",
                        "series(sqrt(x + x**2), x, 0, 3)", "series(x**x, x, 0, 2)",
                        "# Symbolic parameters and non-analytic prefactors:",
                        "series((1 + x)**a, x, 0, 2)", "series(x**a * (1 + x), x, 0, 3)", "series(exp(1/x) * (1 + x), x, 0, 2)",
                        "# Laurent series of Gamma and zeta, Stirling's series at infinity:",
                        "series(gamma(x), x, 0, 1)", "series(zeta(1 + x), x, 0, 1)", "series(gamma(u), u, oo, 2)",
                        "series(gamma(u + a) / gamma(u + b), u, oo, 1)", "series(polygamma(0, u), u, oo, 4)",
                        "# User functions expand by derivatives at the point:",
                        "f = function('f', 1)\nseries(f(sin(x)), x, 0, 2)"],
              "Options": ["# side=-1 expands for x < a: logarithms become log(a - x), real there (Mathematica keeps Log[1 - x]);",
                          "# the default side=+1 is the principal-branch expansion for x > a.",
                          "series(log(1 - x), x, 1, 2), series(log(1 - x), x, 1, 2, side=-1)",
                          "series(hpl(x, 0, 1), x, 1, 2, side=-1)",
                          "# terms=k: the first k nonzero terms, whatever their exponents",
                          "series(sin(x) - x, x, 0, terms=2)", "series(x / (exp(x) - 1), x, 0, terms=4)",
                          "# A rational order for Puiseux series:",
                          "series(sqrt(x) * (1 + x), x, 0, Fraction(3, 2))"],
              "Applications": ["# Large-u expansion of a ratio of Gamma functions (Stirling):",
                               "series(gamma(u + Fraction(1, 2)) / gamma(u), u, oo, 2)",
                               "# Bernoulli numbers from the generating function:",
                               "from math import factorial\ns = series(x / (exp(x) - 1), x, 0, 8)\n[s.coefficient(k) * factorial(k) for k in range(0, 9, 2)]"],
              "Properties and relations": ["# Series arithmetic tracks the orders:",
                                           "series(exp(x), x, 0, 5) * series(cos(x), x, 0, 5)",
                                           "# Sums with different prefactors give a SeriesSum:",
                                           "series(exp(1/x) + x**a + sin(x), x, 0, 3)",
                                           "# High numeric orders use FLINT (fast and exact); the coefficients of exp(sin(x))/(1 - x) tend to exp(sin(1)):",
                                           "c = series(exp(sin(x)) / (1 - x), x, 0, 200).coefficient(200)\nstr(evaluate(c, backend='arb', digits=15)), str(evaluate(exp(sin(1)), backend='arb', digits=15))"],
              "Possible issues": ["# raises: expansions at -oo are not supported\nseries(1/x, x, -oo, 3)",
                                  "# raises: essential singularity of sin at infinity\nseries(sin(x), x, oo, 3)",
                                  "# raises: exp(log(x)^2) is not a generalized power series\nseries(exp(log(x)**2), x, 0, 2)"],
          },
          algorithms=SERIES_CREDITS + SPECIAL_SERIES_CREDITS,
          related=["Series", "SeriesSum", "asymptotic", "inverse_series", "series_weighted", "limit", "EtaAlgebra.large_u"],
          guides=G),

    entry("Series", [("Series", "a truncated series: prefactor · Σ c_k t^(k/den) + O(t^(end/den)), returned by `series`.")],
          details=[
              "The class is `wolfsymb.Series` (`isinstance(s, Series)`).",
              "Properties: `var`, `point` (None at infinity), `at_infinity`, `prefactor` (1 when there is none), `den` "
              "(exponents are k/den), `valuation` (first exponent with a nonzero coefficient, as a Fraction) and "
              "`remainder_exponent` (the exponent of the O-term).",
              "Methods: `coefficient`, `terms`, `truncate` / `normal`, `diff`, `inverse`, `map_coefficients`, `to_text`.",
              "Arithmetic `+ − * / **` (integer powers) with another series at the same point, or with an expression (expanded "
              "like the series); the result's order is the one the operands determine, as in Mathematica's `SeriesData` arithmetic.",
              "Printed with an O-term; `to_text('mathematica')` gives `SeriesData[...]`, `_repr_latex_` renders in notebooks.",
          ],
          definition=SERIES_DEF,
          setup=SETUP,
          examples={
              "Basic examples": ["s = series(atan(x), x, 0, 7)\nisinstance(s, Series), s", "s.valuation, s.remainder_exponent, s.den, s.prefactor",
                                 "series(sqrt(x), x, 0, 2).den"],
              "Scope": ["# Arithmetic between series at the same point:",
                        "e, c = series(exp(x), x, 0, 5), series(cos(x), x, 0, 5)\ne / c",
                        "1 / c", "e**2 - 1", "s = series(log(1 + u), u, oo, 3)\ns.point, s.at_infinity, s"],
              "Properties and relations": ["# The order of a product follows the valuations, as in Mathematica:",
                                           "series(sin(x), x, 0, 5) * series(1/x, x, 0, 5)"],
          },
          algorithms=SERIES_CREDITS,
          related=["series", "Series.coefficient", "Series.terms", "Series.truncate", "Series.inverse", "SeriesSum"], guides=G),

    entry("Series.coefficient", [("s.coefficient(k)", "the coefficient of t^k (k an integer or a Fraction), like Mathematica's `SeriesCoefficient`.")],
          details=["At infinity, k is the exponent of 1/x: `coefficient(2)` is the coefficient of 1/x².",
                   "An exponent that is not a multiple of 1/den gives 0; an exponent at or beyond the remainder raises `UnsupportedDomainError`.",
                   "With a prefactor, the coefficient is that of the series part."],
          setup=SETUP,
          examples={"Basic examples": ["series(atan(x), x, 0, 7).coefficient(5)",
                                       "series(sqrt(1 + x), x, 0, 4).coefficient(3)"],
                    "Scope": ["series(sqrt(x + x**2), x, 0, 3).coefficient(Fraction(3, 2))",
                              "series(gamma(u), u, oo, 3).coefficient(Fraction(3, 2))",
                              "series(zeta(1 + x), x, 0, 3).coefficient(2)"],
                    "Possible issues": ["# raises: beyond the computed order\nseries(sin(x), x, 0, 3).coefficient(5)"]},
          related=["Series", "Series.terms", "derivatives_at"], guides=G),

    entry("Series.terms", [("s.terms()", "the nonzero terms as a list of (exponent, coefficient), exponents as Fractions.")],
          details=["Exponents are powers of (x − a), or of 1/x for an expansion at ∞; a prefactor x^α or exp(P) is not "
                   "included (it multiplies every term). Only the terms below the O-term are listed; "
                   "`Series.coefficient` reads one exponent."],
          setup=SETUP,
          examples={"Basic examples": ["series(atan(x), x, 0, 7).terms()", "series(sqrt(x + x**2), x, 0, 3).terms()"]},
          related=["Series", "Series.coefficient"], guides=G),

    entry("Series.truncate", [("s.truncate()", "the series without its O-term, as an expression (prefactor included)."),
                              ("s.normal()", "the same (Mathematica's `Normal`).")],
          details=["The prefactor (x^α, exp(P)) is multiplied back in; only the O-term is dropped. Script `normal(s)` "
                   "does the same."],
          setup=SETUP,
          examples={"Basic examples": ["series(exp(x), x, 0, 4).truncate()", "series(gamma(u), u, oo, 1).normal()"],
                    "Scope": ["series(sin(x), x, pi/4, 2).truncate()"]},
          related=["Series", "asymptotic", "SeriesSum"], guides=G),

    entry("Series.diff", [("s.diff()", "the derivative d/dx of the series, term by term (the remainder order drops by one).")],
          details=["Laurent and Puiseux exponents are lowered by one (1/x → −1/x²); the series stays lazy, so further "
                   "terms are computed on demand."],
          setup=SETUP,
          examples={"Basic examples": ["series(exp(x), x, 0, 5).diff()", "series(atan(x), x, 0, 7).diff()"],
                    "Properties and relations": ["series(log(1 + x), x, 0, 5).diff() - series(1/(1 + x), x, 0, 4)"]},
          related=["Series", "diff"], guides=G),

    entry("Series.inverse", [("s.inverse(y)", "the series of the inverse function x(y) at y = b₀, for s = b₀ + b₁(x − a) + … with b₁ ≠ 0.")],
          details=["Same as `inverse_series(s, y)`; see there."],
          setup=SETUP,
          examples={"Basic examples": ["series(sin(x), x, 0, 5).inverse(y)", "series(exp(x), x, 0, 4).inverse(y)"]},
          related=["inverse_series", "Series"], guides=G),

    entry("Series.map_coefficients", [("s.map_coefficients(f)", "a series with the same exponents and remainder and the coefficients replaced by f(c).")],
          details=["Used for example by `zeta_reduce` on series. f must return an expression (or a number)."],
          setup=SETUP,
          examples={"Basic examples": ["series(exp(a * x), x, 0, 3).map_coefficients(lambda c: substitute(c, {a: 2}))",
                                       "zeta_reduce(series(gamma(1 + x), x, 0, 3))"]},
          related=["Series", "zeta_reduce"], guides=G),

    entry("Series.to_text", [("s.to_text(projection=\"surface\")", "the series as text: \"surface\" (default), \"mathematica\" (`SeriesData[...]`) or \"latex\".")],
          details=["`repr(s)` and `str(s)` follow the current syntax (`set_syntax`, `syntax(...)`); to_text chooses the "
                   "projection explicitly."],
          setup=SETUP,
          examples={"Basic examples": ["series(sin(x), x, 0, 5).to_text('mathematica')",
                                       "series(exp(x), x, 0, 3).to_text('latex')"],
                    "Scope": ["with syntax('mathematica'):\n    out = repr(series(cos(x), x, 0, 4))\nout"]},
          related=["Series", "to_mathematica", "latex"], guides=G),

    entry("SeriesSum", [("SeriesSum", "a sum of series with different non-analytic prefactors, returned by `series` when the terms of a sum cannot share one prefactor.")],
          details=["`parts` lists the `Series`; iteration and `len` go over them. `truncate()` / `normal()` add the truncated parts.",
                   "Each part has its own prefactor (for example `exp(1/x)` and `x^a`); parts with the same prefactor are merged.",
                   "`zeta_reduce` maps over the parts."],
          setup=SETUP,
          examples={"Basic examples": ["s = series(exp(1/x) + x**a + sin(x), x, 0, 3)\ns", "len(s), [p.prefactor for p in s]",
                                       "series(exp(1/x) + x**a, x, 0, 2).truncate()"]},
          related=["series", "Series"], guides=G),

    entry("inverse_series", [("inverse_series(s)", "the series of the inverse function, in the same variable (Mathematica's `InverseSeries[s]`)."),
                             ("inverse_series(s, y)", "the inverse as a series in y at y = b₀.")],
          details=["For s = b₀ + b₁(x − a) + b₂(x − a)² + … + O((x − a)ᴺ) with b₁ ≠ 0, returns x = a + (y − b₀)/b₁ + … + O((y − b₀)ᴺ).",
                   "Needs a Taylor series at a finite point: no prefactor, no negative or fractional exponents, at least the linear term.",
                   "Rational coefficients: FLINT's `fmpq_poly_revert_series`. Symbolic coefficients: the fixed point "
                   "g = (y − Σ_{k≥2} b_k g^k)/b₁, one more order per round."],
          definition=r"If $y = s(x) = b_0 + b_1 (x-a) + \dots$ with $b_1 \ne 0$, the inverse series $x = s^{-1}(y)$ satisfies $s(s^{-1}(y)) = y + O((y-b_0)^N)$.",
          setup=SETUP,
          examples={"Basic examples": ["inverse_series(series(sin(x), x, 0, 7))",
                                       "inverse_series(series(x * exp(x), x, 0, 5), y)"],
                    "Scope": ["# Symbolic coefficients:", "inverse_series(series(x + a * x**2, x, 0, 4))",
                              "# Expansion at another point:", "inverse_series(series(exp(x), x, 0, 3), y)"],
                    "Applications": ["# Lambert W: the inverse of x e^x; coefficients (-n)^(n-1)/n!",
                                     "inverse_series(series(x * exp(x), x, 0, 6), y).terms()"],
                    "Properties and relations": ["s = series(tan(x), x, 0, 7)\ninverse_series(s) - series(atan(x), x, 0, 7)"],
                    "Possible issues": ["# raises: the linear coefficient vanishes\ninverse_series(series(x**2, x, 0, 4))"]},
          algorithms="""
- Power series reversion: FLINT `fmpq_poly_revert_series` (in FLINT 3 through `gr_poly_revert_series`,
  which chooses fast Lagrange inversion or Newton iteration). R. P. Brent, H. T. Kung, *Fast algorithms
  for manipulating formal power series*, J. ACM 25 (1978), [doi:10.1145/322092.322099](https://doi.org/10.1145/322092.322099).
- Symbolic coefficients: fixed-point iteration through the lazy series engine (one order per round).
""",
          related=["Series.inverse", "series"], guides=G),

    entry("asymptotic", [("asymptotic(f, x)", "the leading term of f as x → +∞ (an expression)."),
                         ("asymptotic(f, x, a, n)", "the first n nonzero terms at x = a (`oo`, `-oo` or a finite point approached from above).")],
          details=["Power-log expansions come from `series(f, x, a, terms=n).truncate()`: prefactors are kept (Stirling's formula for Γ). "
                   "When the series engine cannot expand f (nested exponentials and logarithms such as `exp(x + exp(-x))`, `log(log(x))/x`), "
                   "the terms are computed one at a time by Gruntz's algorithm in the exp-log scale and subtracted; "
                   "an oscillating factor that does not decay raises UnsupportedDomainError.",
                   "Mathematica: `Asymptotic[f, x -> a]` (leading term), `SeriesTermGoal -> n`."],
          setup=SETUP,
          examples={"Basic examples": ["asymptotic(gamma(u), u)", "asymptotic(x * sin(1/x), x, oo, 3)"],
                    "Scope": ["asymptotic(polygamma(0, u), u, oo, 3)", "asymptotic(sin(x) - x, x, 0)",
                              "asymptotic(gamma(u + a) / gamma(u + b), u)"],
                    "Nested exponentials": ["asymptotic(exp(x + exp(-x)), x, oo, 3)", "asymptotic(log(1 + exp(x)), x, oo, 3)",
                                            "asymptotic(exp(exp(x)) / exp(exp(x - exp(-x))), x, oo, 2)"]},
          algorithms=SERIES_CREDITS + SPECIAL_SERIES_CREDITS + GRUNTZ_CREDITS,
          related=["series", "limit", "Series.truncate", "asymptotic_solve"], guides=G),

    entry("asymptotic_solve", [("asymptotic_solve(F, y, x, n)", "the branches y(x) of the polynomial equation F(x, y) = 0 as x → +∞, up to n terms c·x^a each.")],
          details=["The dominant balances are the edges of the upper convex hull of the exponent set {(j, i)} of the terms x^i y^j; the edge polynomial "
                   "gives the coefficients c (exact roots, radicals up to degree 4 and `root` objects), and the branch is continued by substituting "
                   "y = c x^a + u (Newton polygon / Puiseux method, ramified branches included). Coefficients must be rational numbers.",
                   "Mathematica: `AsymptoticSolve[F == 0, y, {x, Infinity, n}]`."],
          setup=SETUP,
          examples={"Basic examples": ["asymptotic_solve(y**2 - x*y - 1, y, x, 2)", "asymptotic_solve(y**3 - x*y + 1, y, x, 2)"],
                    "Scope": ["asymptotic_solve((y - x)**2 - x, y, x, 3)", "asymptotic_solve(y**3 + x*y + x**3 + 1, y, x, 2)"]},
          algorithms=GRUNTZ_CREDITS_NEWTON,
          related=["asymptotic", "limit", "series"], guides=G),

    entry("limit_multivariate", [("limit_multivariate(f, [(x, a), (y, b), ...])", "the limit of f as the variables tend to the point (finite values, `oo`, `-oo`)."),
                                 ("limit_multivariate(f, point, report=True)", "also returns the method and the witness paths.")],
          details=["Returns the value, `oo`/`-oo`, `Indeterminate` when two paths with different limits exist (the report lists them), or `Unknown`. "
                   "Paths: lines, parabolas, cubics and the curves of the Newton polygon of the denominator (with perturbations), and the two iterated limits. "
                   "Proofs: weighted homogeneous lower bounds from the Newton polygon of the denominator when its edge form is definite "
                   "(exact real root isolation), polar coordinates with bounded trigonometric coefficients, and continuity.",
                   "The procedure is sound but not complete; quotients with `abs` or non-analytic denominators may stay `Unknown`. "
                   "Mathematica: `Limit[f, {x, y} -> {a, b}]`."],
          setup=SETUP,
          examples={"Basic examples": ["limit_multivariate(x*y/(x**2 + y**2), [(x, 0), (y, 0)])",
                                       "limit_multivariate(x**2*y/(x**2 + y**2), [(x, 0), (y, 0)])"],
                    "Scope": ["limit_multivariate(x**3*y/(x**4 + y**2), [(x, 0), (y, 0)])",
                              "limit_multivariate(x**2*y/(x**4 + y**2), [(x, 0), (y, 0)], report=True)",
                              "limit_multivariate(1/(x**2 + y**2), [(x, 0), (y, 0)])",
                              "limit_multivariate((x**2 + y**2)/(x + y)**2, [(x, oo), (y, oo)])"]},
          algorithms=MULTILIMIT_CREDITS,
          related=["limit", "directional_limit", "asymptotic"], guides=G),

    entry("series_weighted", [("series_weighted(f, {x: w1, y: w2, ...}, n)", "the multivariate expansion of f keeping the terms of total weight ≤ n."),
                              ("series_weighted(f, weights, n, points={x: a, u: oo})", "expands each variable at its point (0 by default; at `oo`, 1/u carries the weight).")],
          details=["Weights are positive rationals. The result is a `GradedSeries`: homogeneous parts listed by weight.",
                   "Computed through a grading variable: x → a + t^w (x − a), or x → x t^(−w) at ∞, then a single-variable "
                   "expansion in t (in s = t^(1/D) for D the lcm of the weight denominators).",
                   "A part of weight k collects all terms of that weight; a combination of weight 0 (such as g²u with g of "
                   "weight ½ and u at ∞) is kept resummed inside the parts.",
                   "Mathematica: `Series[f /. {x -> t^w1 x, ...}, {t, 0, n}] /. t -> 1`."],
          definition=r"With weights $w_i$, $f(x) = \sum_{k \le n} f_k(x) + O(\text{weight} > n)$ where $f_k(\lambda^{w_1}x_1, \ldots) = \lambda^k f_k(x_1, \ldots)$.",
          setup=SETUP,
          examples={"Basic examples": ["series_weighted(exp(x + y), {x: 1, y: 2}, 3)",
                                       "series_weighted(1/(1 - x - y**2), {x: 1, y: Fraction(1, 2)}, 1)"],
                    "Options": ["# u expanded at infinity: t^2 counts like 1/u",
                                "series_weighted(exp(t**2 + 1/u), {t: Fraction(1, 2), u: 1}, 2, points={u: oo})"],
                    "Properties and relations": ["# Equal weights reproduce the total-degree truncation:",
                                                 "series_weighted(1/(1 - x - y), {x: 1, y: 1}, 2).truncate()"]},
          algorithms=SERIES_CREDITS,
          related=["GradedSeries", "series", "QuotientRing.series"], guides=G),

    entry("GradedSeries", [("GradedSeries", "a multivariate expansion truncated by weight, returned by `series_weighted`.")],
          details=["`parts`: list of (weight, homogeneous part) in increasing weight, weights as Fractions; `order`: the truncation weight.",
                   "`part(k)`: the part of weight k (0 if absent); `truncate()` / `normal()`: the sum of all parts."],
          setup=SETUP,
          examples={"Basic examples": ["g = series_weighted(exp(x + y), {x: 1, y: 2}, 3)\ng.parts",
                                       "g.part(2), g.order", "g.truncate()"]},
          related=["series_weighted"], guides=G),
]

# ---------------------------------------------------------------- limits

ENTRIES += [
    entry("limit", [("limit(f, x, a)", "the two-sided limit of f as x → a."),
                    ("limit(f, x, a, \"+\")", "the limit from above (\"+\" or \"above\"); \"-\" or \"below\" from below."),
                    ("limit(f, x, oo)", "the limit as x → +∞; `-oo` for x → −∞.")],
          details=[
              "Returns an expression, `oo`, `-oo`, `DirectedInfinity(z)` (|f| → ∞ in the complex direction z), `zoo` (complex infinity "
              "with no known direction), `Indeterminate` (one-sided limits differ, or an oscillation persists) or `Unknown` (not decided). "
              "`Unknown` is never a guess and has no truth value.",
              "Works from the leading term of the lazy series of f at the point (at ∞ in 1/x; x → −∞ by x → −y); logarithmic "
              "leading terms are handled (x log x → 0). A two-sided limit compares both one-sided limits.",
              "In a sum whose terms tend to opposite infinities, a term with exponential growth beats any power.",
              "When the expansion fails (essential singularities such as sin(x) at ∞), a small sound analysis applies: bounded + "
              "(→ ±∞) gives ±∞, bounded × (→ 0) gives 0, an oscillation plus terms with finite limits has no limit (Indeterminate). "
              "Anything else is `Unknown`.",
              "When the series engine answers `Unknown`, Gruntz's algorithm is tried (nested `exp`/`log` such as `exp(exp(x))/exp(exp(x - exp(-x)))` "
              "→ e, `log(log(x))/log(x)`, `exp(x + exp(-x)) - exp(x)`; `sin`/`cos` of a divergent argument count as bounded parameters, so "
              "`sin(x) exp(-x) x^100` → 0, and interval bounds over the parameters give `(2 + sin x) x` → ∞). Sums of exponentials with "
              "incommensurable rates (`(3^x + 5^x)^(1/x)`) are not covered. For several variables see `limit_multivariate`.",
              "Complex-valued functions (logarithms and powers of negative quantities, `I`, `(-1)^x`; also every limit at −∞ or from "
              "below that crosses a branch cut) are split into real and imaginary parts with the principal branches tracked: "
              "log a = log|a| + i arg a with arg a read from the eventual signs of Re a and Im a (a bounded parameter when a turns "
              "around 0). Both parts finite give the value; an infinite part gives `DirectedInfinity(z)` (or ±∞) when the direction "
              "converges, `zoo` when |f| → ∞ but the phase keeps turning (`x exp(i x)`; Mathematica says `Indeterminate`). "
              "A finite oscillation on one argument (`exp(i x)`, `sin(x + 1) - sin(x - 1)`) and an unbounded one of both signs "
              "(`x sin x`) are proved to have no limit: `Indeterminate`.",
              "Mathematica: `Limit[f, x -> a]`, `Direction -> \"FromAbove\"` is \"+\", `\"FromBelow\"` is \"-\"; the integers `-1` (from above) and `1` "
              "(from below), `\"Reals\"`, `\"Complexes\"` and complex rays are accepted too (see `directional_limit`). "
              "A pole of odd order gives `Indeterminate` (the one-sided limits ±∞ differ), as Mathematica's default real two-sided `Limit`.",
              "Sums over roots (`rootSum(p, c(t) log S(t, x), t)`, from antiderivatives of rational functions) are taken "
              "termwise over the roots (wolfsymb.calculus): at ±∞ the finite part Σ c(r) log(lc(r)) plus the log|x| part "
              "combined with the rest of f (log(x − t) at −∞ takes the branch iπ (1 − 2[Im t > 0]), written with "
              "sign(im(t)) or unitStep); at a finite point each rootSum continuous there is replaced by its value. "
              "Differentiation is not needed and no root is computed.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["limit(sin(x) / x, x, 0)", "limit((1 + 1/x)**x, x, oo)", "limit((x**2 - 1)/(x - 1), x, 1)"],
              "Scope": ["limit(x * log(x), x, 0, '+')", "limit(x**x, x, 0, '+')", "limit(log(x)/x, x, oo)", "limit(x * exp(x), x, -oo)",
                        "limit(sin(a * x) / x, x, 0)",
                        "# Bounded and oscillating terms:",
                        "limit(x * sin(1/x), x, 0)", "limit(exp(-x) * sin(x), x, oo)", "limit(sin(x) + x, x, oo)"],
              "Options": ["limit(1/x, x, 0, '+'), limit(1/x, x, 0, '-'), limit(1/x, x, 0)",
                          "limit(exp(1/x), x, 0, '+'), limit(exp(1/x), x, 0, '-')"],
              "Nested exponentials (Gruntz)": ["limit(exp(exp(x)) / exp(exp(x - exp(-x))), x, oo)", "limit(log(log(x)) / log(x), x, oo)",
                                               "limit(exp(x + exp(-x)) - exp(x), x, oo)", "limit(x**3 * exp(-x) * sin(x), x, oo)"],
              "Sums over roots": ["F = integrate(1/(x**4 + x + 1), x)\nlimit(F, x, oo), limit(F, x, -oo), limit(F, x, 1)"],
              "Properties and relations": ["# Exponential growth beats any power:", "limit(exp(x) - x**10, x, oo)",
                                           "# Complex directions:", "limit(I / x**2, x, 0)", "limit(I * x, x, oo)"],
              "Complex values (branches)": ["limit(exp(x*log(x + 1) - x)**(1/x) / x, x, -oo)", "limit((2*x + I)**rational(1, 3), x, -oo)",
                                            "limit(x * exp(I*x), x, oo), limit(exp(I*x), x, oo)", "limit(x**log(x), x, 0, '-')"],
              "Possible issues": ["# Oscillation without a limit:", "limit(sin(x), x, oo)",
                                  "# Undecided cases are Unknown, never a guess:", "limit(x**a, x, 0)",
                                  "limit(sin(x) + sin(2*x), x, oo)"],
          },
          algorithms=SERIES_CREDITS + GRUNTZ_CREDITS + GRUNTZ_COMPLEX_CREDITS,
          related=["series", "asymptotic", "limit_multivariate", "DirectedInfinity", "oo", "zoo", "Indeterminate", "Unknown"], guides=G),

    entry("directional_limit", [("directional_limit(f, x, a, direction)", "the limit of f as x → a with Mathematica's `Direction` vocabulary.")],
          details=[
              "`direction`: `\"FromAbove\"` or `-1` (x → a through larger values, Mathematica's convention), `\"FromBelow\"` or `1`, "
              "`\"Reals\"` (both real sides, which must agree), `\"Complexes\"`, or a complex number d: the ray x = a − d s, s → 0+. "
              "`limit(f, x, a, direction)` accepts the same values.",
              "On a ray the engine takes principal branches, so `log(x)` at x → −1 with d = −i (approach from the upper half plane) is iπ and with d = i it is −iπ.",
              "`\"Complexes\"` samples eight rays: it returns the common value, `zoo` when every ray diverges, `Indeterminate` otherwise. "
              "It is not a proof for functions that are not meromorphic at the point.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["directional_limit(1/x, x, 0, 'FromAbove'), directional_limit(1/x, x, 0, 'FromBelow')",
                                 "directional_limit(1/x, x, 0, -1), directional_limit(1/x, x, 0, 1)"],
              "Scope": ["directional_limit(log(x), x, -1, -I), directional_limit(log(x), x, -1, I)",
                        "directional_limit(1/x, x, 0, 'Complexes')"],
          },
          algorithms=SERIES_CREDITS,
          related=["limit", "max_limit", "min_limit"], guides=G),

    entry("max_limit", [("max_limit(f, x, a)", "the upper limit (lim sup) of f as x → a (a finite point, `oo` or `-oo`).")],
          details=[
              "The ordinary limit when it exists. Otherwise the largest cluster value of a bounded oscillation built from sin, cos, "
              "monotone functions, sums with a convergent part and products with a convergent or divergent factor: "
              "`max_limit(sin(1/x), x, 0)` is 1, `max_limit(x sin(x), x, oo)` is `oo`.",
              "A finite point is two-sided: the result is the larger of the one-sided values. A sum of several oscillating terms or any other "
              "expression outside this class raises UnsupportedDomainError, never a guess.",
              "Mathematica: `MaxLimit[f, x -> a]`.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["max_limit(sin(1/x), x, 0)", "max_limit(x * sin(1/x), x, 0)", "max_limit(2 + 3*cos(x), x, oo)"],
              "Scope": ["max_limit(x * sin(x), x, oo)", "max_limit(sin(sin(x)), x, oo)", "max_limit(sin(x)**2, x, oo)"],
          },
          algorithms=SERIES_CREDITS,
          related=["min_limit", "limit", "directional_limit"], guides=G),

    entry("min_limit", [("min_limit(f, x, a)", "the lower limit (lim inf) of f as x → a; see `max_limit`.")],
          details=["Mathematica: `MinLimit[f, x -> a]`."],
          setup=SETUP,
          examples={"Basic examples": ["min_limit(sin(1/x), x, 0)", "min_limit(sin(x)**2, x, oo)", "min_limit(x * sin(x), x, oo)"]},
          algorithms=SERIES_CREDITS,
          related=["max_limit", "limit", "directional_limit"], guides=G),

    entry("DirectedInfinity", [("DirectedInfinity(z)", "an infinite limit in the complex direction z (a unit number): |f| → ∞ with arg f → arg z, like Mathematica's `DirectedInfinity[z]`.")],
          details=["Returned by `limit`; the real directions are `oo` and `-oo` instead. `.direction` is z.",
                   "Equality compares directions with `equivalent`; printed `DirectedInfinity[z]` in Mathematica syntax."],
          setup=SETUP,
          examples={"Basic examples": ["limit(I / x**2, x, 0)", "limit(I * x, x, oo).direction"],
                    "Scope": ["with syntax('mathematica'):\n    out = repr(limit(I / x**2, x, 0))\nout"]},
          related=["limit", "oo", "zoo"], guides=G),
]

# ---------------------------------------------------------------- functions


def fun(name, usage, details, basic, scope=(), props=(), issues=(), definition="", mma=""):
    d = list(details)
    if mma:
        d.append(f"Mathematica: `{mma}`.")
    ex = {"Basic examples": list(basic)}
    if scope:
        ex["Scope"] = list(scope)
    if props:
        ex["Properties and relations"] = list(props)
    if issues:
        ex["Possible issues"] = list(issues)
    return entry(name, usage, details=d, definition=definition, setup=SETUP, examples=ex,
                 algorithms=FUN_CREDITS, related=[r for r in FUN_REL] + [], guides=G)


TRIG_RULE = ("Odd functions take the sign out of the argument (sin(−x) → −sin(x)) by a deterministic sign convention: "
             "a sum is negative by the coefficient of its leading term, so atan(1 − x) → −atan(x − 1).")

ENTRIES += [
    fun("exp", [("exp(z)", "the exponential function eᶻ.")],
        ["L0: exp(0) = 1, exp(log(z)) = z, exp(q log z + rest) = z^q exp(rest) for rational q (the principal power), "
         "exp(iqπ) = ±1, ±i for integer and half-integer q. Products combine: exp(a) exp(b) → exp(a + b).",
         "The constant `E` is `exp(1)`.",
         "In `series`, exp of a principal part becomes a prefactor exp(P); exp of a non-analytic argument stays a whole prefactor."],
        ["exp(x) * exp(2*x)", "exp(2*log(x) + 1)", "exp(I*pi/2), exp(I*pi)", "series(exp(x), x, 0, 4)"],
        scope=["series(exp(1/x) * (1 + x), x, 0, 2)", "series(exp(sin(x)), x, 0, 4)", "evaluate(exp(pi*sqrt(163)), backend='arb', digits=30)"],
        issues=["# exp(i q pi) is evaluated only for integer and half-integer q:", "exp(I*pi/3)"],
        mma="Exp[z]"),
    fun("log", [("log(z)", "the natural logarithm (principal branch, cut along (−∞, 0]).")],
        ["L0: log(1) = 0, log(i) = iπ/2, log(−i) = −iπ/2, log(−1) = iπ (as Mathematica), log(r) → −log(1/r) for rational 0 < r < 1. "
         "Nothing else is split: log(6) stays.",
         "In `series`, log of the leading power gives log(x) in the constant coefficient: log(x(1 + h)) = log x + log(1 + h)."],
        ["log(1), log(-1), log(I)", "log(Fraction(1, 2))", "diff(log(x), x)", "series(log(1 + x), x, 0, 4)"],
        scope=["series(log(sin(x)), x, 0, 4)", "series(log(1 + u), u, oo, 3)", "evaluate(log(-2), backend='arb', digits=20)"],
        issues=["# log(exp(r)) = r only for real rational r (no branch question); log(exp(I)) stays:", "log(E), log(exp(I))"],
        mma="Log[z]"),
    fun("sqrt", [("sqrt(z)", "the principal square root z^(1/2) (a power, not a function head).")],
        ["`sqrt(z)` is `z**rational(1, 2)`: the L0 radical rules apply (sqrt(12) → 2 sqrt(3), sqrt(−1) → I), and "
         "(x²)^(1/2) is never simplified to x.",
         "Series of fractional powers are Puiseux series."],
        ["sqrt(12), sqrt(-1), sqrt(x)**2, sqrt(x**2)", "diff(sqrt(x), x)", "series(sqrt(1 + x), x, 0, 3)"],
        scope=["series(sqrt(u**2 + 1), u, oo, 3)", "series(sqrt(x + x**2), x, 0, 3)"],
        mma="Sqrt[z]"),
    fun("sin", [("sin(z)", "the sine function.")],
        ["L0: exact values at rational multiples of π with denominator 1, 2, 3, 4, 6; sin(0) = 0. " + TRIG_RULE,
         "simplify (trig.exact_values) gives the nested radicals at the denominators 5, 8, 10, 12: sin(π/12) = "
         "(√6 − √2)/4, sin(π/5) = √(10 − 2√5)/4."],
        ["sin(pi/6), sin(2*pi/3), sin(-x)", "diff(sin(x), x)", "series(sin(x), x, 0, 7)"],
        scope=["series(sin(x), x, pi/6, 2)", "evaluate(sin(1), backend='arb', digits=25)",
               "simplify(sin(pi/12)), simplify(sin(pi/5))"],
        issues=["# Other multiples of pi stay symbolic when built (simplify writes the denominators 5, 8, 10, 12):",
                "sin(pi/5), sin(pi/7)",
                "# raises: essential singularity at infinity\nseries(sin(x), x, oo, 2)"],
        mma="Sin[z]"),
    fun("cos", [("cos(z)", "the cosine function.")],
        ["L0: exact values at rational multiples of π with denominator 1, 2, 3, 4, 6; cos(0) = 1; cos(−u) → cos(u) (even)."],
        ["cos(pi/4), cos(5*pi/6), cos(-x)", "diff(cos(x), x)", "series(cos(x), x, 0, 6)"],
        scope=["series(1/cos(x), x, 0, 6)", "evaluate(cos(1), backend='arb', digits=25)"],
        mma="Cos[z]"),
    fun("tan", [("tan(z)", "the tangent function.")],
        ["L0: exact values at multiples of π/6 and π/4 (except the poles); tan(0) = 0; odd. Derivative 1/cos²."],
        ["tan(pi/3), tan(pi/4)", "diff(tan(x), x)", "series(tan(x), x, 0, 7)"],
        scope=["series(tan(x), x, pi/4, 2)"],
        issues=["# The poles stay symbolic:", "tan(pi/2)"],
        mma="Tan[z]"),
    fun("sinh", [("sinh(z)", "the hyperbolic sine.")],
        ["L0: sinh(0) = 0, odd. In `series`, sinh(log x) goes through exp (it grows like a power)."],
        ["sinh(-x), diff(sinh(x), x)", "series(sinh(x) / x, x, 0, 4)"],
        scope=["series(sinh(log(x)), x, 0, 2)"],
        mma="Sinh[z]"),
    fun("cosh", [("cosh(z)", "the hyperbolic cosine.")],
        ["L0: cosh(0) = 1, even."],
        ["cosh(-2), diff(cosh(x), x)", "series(cosh(x), x, 0, 4)"],
        mma="Cosh[z]"),
    fun("tanh", [("tanh(z)", "the hyperbolic tangent.")],
        ["L0: tanh(0) = 0, odd. Derivative 1/cosh²."],
        ["diff(tanh(x), x)", "series(tanh(x), x, 0, 5)"],
        mma="Tanh[z]"),
    fun("asin", [("asin(z)", "the inverse sine (principal branch).")],
        ["L0: asin(0) = 0, odd; asin(1/2) = π/6, asin(√2/2) = π/4, asin(√3/2) = π/3, asin(1) = π/2. simplify: the "
         "nested radicals of sin(π/5), sin(π/8), ... (asin((√5 − 1)/4) = π/10). Series as the integral of "
         "a'/(1 − a²)^(1/2)."],
        ["diff(asin(x), x)", "series(asin(x), x, 0, 5)"],
        props=["inverse_series(series(sin(x), x, 0, 7)) - series(asin(x), x, 0, 7)"],
        mma="ArcSin[z]"),
    fun("acos", [("acos(z)", "the inverse cosine (principal branch).")],
        ["L0: acos(1) = 0, and acos(v) = π/2 − asin(v) at the values of asin folded at construction (acos(0) = π/2, "
         "acos(−1/2) = 2π/3). Series as π/2 − asin."],
        ["diff(acos(x), x)", "series(acos(x), x, 0, 3)"],
        props=["acos(0), acos(Fraction(-1, 2)), acos(sqrt(3)/2)"],
        mma="ArcCos[z]"),
    fun("atan", [("atan(z)", "the inverse tangent (principal branch).")],
        ["L0: atan(0) = 0, odd (atan(1 − x) → −atan(x − 1)); atan(1) = π/4, atan(√3) = π/3, atan(√3/3) = π/6 (a "
         "structural match on canonical radicals: cheap and terminating, so an L0 rule). simplify gives the values at "
         "the tangents of multiples of π/8, π/10, π/12 (atan(2 − √3) = π/12). At a singular argument, series use "
         "atan(a) = ±π/2 − atan(1/a)."],
        ["atan(1 - x)", "atan(1), atan(sqrt(3)), simplify(atan(2 - sqrt(3)))", "diff(atan(x), x)",
         "series(atan(x), x, 0, 7)"],
        scope=["series(atan(x), x, oo, 3)", "evaluate(4*atan(1), backend='arb', digits=25)"],
        mma="ArcTan[z]"),
    fun("sec", [("sec(z)", "the secant 1/cos(z)."), ("csc(z)", "the cosecant 1/sin(z)."),
                ("cot(z)", "the cotangent cos(z)/sin(z).")],
        ["Heads of their own (Mathematica Sec, Csc, Cot, which the converter maps to them; LaTeX \\sec, \\csc, \\cot): "
         "sec(x) is not rewritten to 1/cos(x) when built.",
         "L0: values at rational multiples of π with denominator 1, 2, 3, 4, 6 where finite (sec(π/3) = 2); sec is even, "
         "csc and cot are odd. Derivatives sec' = sec tan, csc' = −csc cot, cot' = −csc². Certified values by Arb; "
         "series through sin and cos; real for real arguments.",
         "integrate goes through sin and cos and writes the answer with sec, csc, cot again where that is not longer: "
         "∫sec = atanh(sin x) (real and continuous wherever sec is finite), ∫sec³ = sec x tan x/2 + atanh(sin x)/2, "
         "∫csc² = −cot x. trig_to_exp, the zero test (equivalent) and simplify know them (sec² − tan² → 1)."],
        ["sec(pi/3), csc(pi/6), cot(pi/4)", "diff(sec(x), x), diff(cot(x), x)", "series(sec(x), x, 0, 6)"],
        scope=["integrate(sec(x), x)", "integrate(sec(x)**3, x)", "simplify(sec(x)**2 - tan(x)**2)",
               "evaluate(csc(Fraction(1, 3)), backend='arb', digits=20)", "to_mathematica(cot(x)), latex(sec(x))"],
        props=["equivalent(cot(x)*tan(x), 1)", "trig_to_exp(sec(x))"],
        mma="Sec[z], Csc[z], Cot[z]"),
    fun("sech", [("sech(z)", "the hyperbolic secant 1/cosh(z)."), ("csch(z)", "the hyperbolic cosecant 1/sinh(z)."),
                 ("coth(z)", "the hyperbolic cotangent cosh(z)/sinh(z).")],
        ["Heads of their own (Mathematica Sech, Csch, Coth). sech is even, csch and coth are odd; sech(0) = 1. Derivatives "
         "sech' = −sech tanh, csch' = −csch coth, coth' = −csch². Certified values by Arb, series through sinh and cosh."],
        ["sech(-x), coth(-x)", "diff(sech(x), x), diff(coth(x), x)", "series(sech(x), x, 0, 4)"],
        scope=["integrate(sech(x), x)", "equivalent(coth(x)**2 - csch(x)**2, 1)"],
        mma="Sech[z], Csch[z], Coth[z]"),
    fun("asinh", [("asinh(z)", "the inverse hyperbolic sine.")],
        ["L0: asinh(0) = 0, odd."],
        ["diff(asinh(x), x)", "series(asinh(x), x, 0, 5)"],
        mma="ArcSinh[z]"),
    fun("acosh", [("acosh(z)", "the inverse hyperbolic cosine.")],
        ["L0: acosh(1) = 0. Derivative (x − 1)^(−1/2) (x + 1)^(−1/2), valid on all of ℂ with principal powers."],
        ["diff(acosh(x), x)", "series(acosh(x), x, 2, 1)"],
        scope=["# A branch point gives a Puiseux series:", "series(acosh(x), x, 1, 2)"],
        mma="ArcCosh[z]"),
    fun("atanh", [("atanh(z)", "the inverse hyperbolic tangent.")],
        ["L0: atanh(0) = 0, odd."],
        ["diff(atanh(x), x)", "series(atanh(x), x, 0, 5)"],
        mma="ArcTanh[z]"),
]

PROJ_RULE = ("Not holomorphic: derivatives use the rules for a real variable (`symbol('x', real=True)`); with respect "
             "to a variable not known to be real the derivative stays unevaluated (a derivative head, as Mathematica's `Re'[z]`), "
             "and evaluating it is unsupported.")
PROJ_CODE = ("Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` "
             "real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). "
             "C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.")

ENTRIES += [
    fun("re", [("re(z)", "the real part of z.")],
        ["L0: exact on Gaussian numbers (re(3 + 4I) = 3); re(x) = x for x known real (real-assumed symbols, real constants, "
         "projections, real functions of them); re(conjugate(z)) = re(z); re(r u) = r re(u) for real r; re of a sum of known-real "
         "terms with Gaussian coefficients takes the real parts of the coefficients.", PROJ_RULE, PROJ_CODE],
        ["re(3 + 4*I), re(conjugate(u)), re(2*u)", "x = symbol('x', real=True)\nre(3*I*x**2 + 2*x)",
         "diff(re(x**2 + I*x**3), x)"],
        scope=["evaluate(re(exp(I)), backend='arb', digits=20)"],
        mma="Re[z]"),
    fun("im", [("im(z)", "the imaginary part of z.")],
        ["L0: exact on Gaussian numbers; im(x) = 0 for x known real; im(conjugate(z)) = −im(z); im(r u) = r im(u) for real r.",
         PROJ_RULE, PROJ_CODE],
        ["im(3 + 4*I), im(conjugate(u))", "x = symbol('x', real=True)\nim(x), im(3*I*x**2 + 2*x)"],
        mma="Im[z]"),
    fun("conjugate", [("conjugate(z)", "the complex conjugate of z.")],
        ["L0: exact on Gaussian numbers; conjugate(conjugate(z)) = z; conjugate(x) = x for x known real; "
         "conjugate(c u) = conjugate(c) conjugate(u) for a number c.", PROJ_RULE, PROJ_CODE],
        ["conjugate(3 + 4*I), conjugate(conjugate(u)), conjugate((2 + I)*u)"],
        mma="Conjugate[z]"),
    fun("modulus", [("modulus(z)", "the modulus |z|; `wolfsymb.abs(z)` is the same for expressions (and Python's `abs` on "
                                   "Python numbers, so `from wolfsymb import *` leaves `abs(-3)` alone).")],
        ["L0: |a + bI| = sqrt(a² + b²) exactly (abs(3 + 4I) = 5, abs(1 + I) = sqrt(2)); |x| = x for positive and −x for "
         "negative symbols; abs(abs(z)) = abs(z); abs(conjugate(z)) = abs(z); abs(r u) = |r| abs(u) for real r.",
         "d|f| = re(conjugate(f) f′)/|f| with respect to a real variable (undefined where f = 0).", PROJ_RULE, PROJ_CODE],
        ["abs(3 + 4*I), abs(1 + I), abs(-2*u)", "p = symbol('p', positive=True)\nabs(p), abs(-p)",
         "x = symbol('x', real=True)\ndiff(abs(x**2 + I*x), x)"],
        mma="Abs[z]"),
    fun("arg", [("arg(z)", "the principal argument of z, in (−π, π].")],
        ["L0: exact on the axes and at multiples of π/4, otherwise atan(b/a) with the quadrant correction (arg(1 + 2I) = atan(2)); "
         "arg(p) = 0, arg(−p) = π for a positive symbol p.",
         "The negative real axis belongs to the upper side: arg(−1) = π. Approached from below the value tends to −π.",
         "arg(0) is undefined: it stays `arg(0)` and evaluation raises `UndefinedValueError` (never 0). A ball that cannot be "
         "separated from 0, or from the cut (−∞, 0], raises `NumericalPrecisionError`. Generated C code gives NAN at 0.",
         "d arg(f) = im(f′/f) with respect to a real variable.", PROJ_RULE, PROJ_CODE],
        ["arg(I), arg(-1), arg(-2 - 2*I), arg(1 + 2*I)",
         "evaluate(arg(-1 + Fraction(1, 10**20)*I), backend='arb', digits=20)"],
        issues=["# arg(0) is undefined:", "arg(0)"],
        mma="Arg[z]"),
    fun("atan2", [("atan2(y, x)", "the angle of the point (x, y) in (−π, π], for real x, y; y first, as C's atan2.")],
        ["Mathematica's `ArcTan[x, y]` takes x first: `to_mathematica` and `from_mathematica` swap the arguments.",
         "L0: exact for real numbers on the axes and diagonals, otherwise atan(y/x) plus or minus π by quadrant. "
         "atan2(0, x) = π for x < 0 (the cut is reached from above).",
         "atan2(0, 0) is undefined: it stays symbolic, evaluation raises `UndefinedValueError`, generated code gives NAN "
         "(C's own atan2(0, 0) = 0 is not used). Complex arguments are unsupported numerically.",
         "Partial derivatives: ∂_y = x/(x² + y²), ∂_x = −y/(x² + y²).", PROJ_CODE],
        ["atan2(1, -1), atan2(-1, -1), atan2(0, -2), atan2(2, 1)", "to_mathematica(atan2(u, t))",
         "x = symbol('x', real=True)\ndiff(atan2(x**2, x), x)"],
        issues=["# atan2(0, 0) is undefined:", "atan2(0, 0)"],
        mma="ArcTan[x, y]"),
]

PRED_CODE = ("Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one "
             "raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN "
             "or (complex code) an ordered value is not real.")

ENTRIES += [
    fun("lt", [("lt(a, b)", "a < b for real values."), ("le(a, b)", "a ≤ b."),
               ("gt(a, b)", "a > b, stored as lt(b, a)."), ("ge(a, b)", "a ≥ b, stored as le(b, a).")],
        ["Typed predicates (not Python operators: `==` on expressions stays structural equality). L0: folded for numbers; "
         "lt(a, a) = false, le(a, a) = true. Ordering a non-real number raises `UnsupportedDomainError`.",
         "FacetIR text `a < b`, `a <= b`, `a > b`, `a >= b`; Mathematica `Less`, `LessEqual`, `Greater`, `GreaterEqual` "
         "(a < b < c is read as (a < b) && (b < c)).", PRED_CODE],
        ["lt(1, 2), gt(x, 0), ge(x, y)", "truth(lt(x**2 + y**2, 1), {x: Fraction(1, 2), y: Fraction(1, 2)})"],
        issues=["# raises: no ordering of non-real values\nlt(1 + I, 2)"],
        mma="Less[a, b]"),
    fun("eq", [("eq(a, b)", "the predicate a = b."), ("ne(a, b)", "a ≠ b.")],
        ["Symmetric: the arguments are stored in canonical order. L0: folded for numbers and identical arguments.",
         "`truth` decides equality of closed values by certified balls when they separate, otherwise by the exact zero test "
         "(radicals reduced modulo their relations); still undecided gives `Unknown`, never false.",
         "Mathematica `Equal`, `Unequal`; FacetIR `eq(a, b)`, `a != b`.", PRED_CODE],
        ["eq(y, x), ne(3, 3)", "truth(eq((sqrt(2) + 1)**2, 3 + 2*sqrt(2)))"],
        mma="Equal[a, b]"),
    fun("and_", [("and_(c1, c2, ...)", "the conjunction c1 ∧ c2 ∧ … of conditions (three-valued)."), ("or_(c1, c2, ...)", "the disjunction c1 ∨ c2 ∨ … of conditions (three-valued).")],
        ["Flattened, sorted, duplicates and identity elements removed, decided by an absorbing element; and_() = true, "
         "or_() = false. Evaluation is Kleene's three-valued logic: one false part decides and_, otherwise an undecided part "
         "leaves it undecided.", "FacetIR `a && b`, `a || b`; Mathematica `And`, `Or`.", PRED_CODE],
        ["and_(lt(x, 1), true, gt(x, 0), lt(x, 1))", "or_(lt(x, 1), true), and_()"],
        mma="And[a, b]"),
    fun("not_", [("not_(c)", "negation of a predicate.")],
        ["not_(not_(c)) = c; not_(true) = false. Mathematica `Not` (`!c`).", PRED_CODE],
        ["not_(not_(lt(x, 1))), not_(true)"],
        mma="Not[c]"),
    fun("piecewise", [("piecewise([(v1, c1), ..., (vk, ck)], default=0)", "the first value whose condition holds, else the default.")],
        ["L0: branches with a false condition are dropped; a true condition ends the list; no branch left gives the default.",
         "Lazy: evaluation (Arb and generated C code) decides the conditions in order and evaluates only the chosen branch; "
         "an undecided condition raises `NumericalPrecisionError` (Arb) or gives NAN (C).",
         "Derivative: the piecewise of the derivatives (undefined on the boundaries). Mathematica `Piecewise[{{v, c}, ...}, d]` "
         "(default 0 when omitted); LaTeX `cases`. Scripts: `if(c, a, b)` with an undecided c gives piecewise(a, c, b).",
         PRED_CODE],
        ["pw = piecewise([(0, le(x, 0))], default=log(x))\npw", "[substitute(pw, {x: v}) for v in (-1, 0, 2)]",
         "diff(piecewise([(x**2, lt(x, 0))], default=sin(x)), x)", "to_mathematica(pw)"],
        mma="Piecewise[{{v1, c1}, ...}, d]"),
    fun("truth", [("truth(c, substitutions=None, digits=30)", "True, False or Unknown.")],
        ["Exact first (the constructors fold numbers), then certified ball arithmetic, then (for equality) the exact zero "
         "test. Free symbols left over, values on a boundary that balls cannot separate, or undecidable equality give "
         "`Unknown`, whose `bool()` raises."],
        ["truth(lt(pi, Fraction(22, 7)))", "truth(lt(x, 1)), truth(lt(x, 1), {x: 0})"]),
]

SPECIAL_CODE = ("Values: certified by Arb (`acb_hypgeom_*`, `acb_elliptic_*`), also through `evaluate_batch`. Singular "
                "points (Y₀(0), K(1), Ei(0)) give `nonfinite` in batches. The catalogue (`function_catalogue()`) lists the "
                "backends: real C code only where libm has the function.")

ENTRIES += [
    fun("erf", [("erf(z)", "the error function 2/√π ∫₀ᶻ e^(−t²) dt (entire)."), ("erfc(z)", "1 − erf(z).")],
        ["L0: erf(0) = 0, erfc(0) = 1. Derivative 2/√π e^(−z²); series through closed-form derivatives. Mathematica `Erf`, "
         "`Erfc`; LaTeX erf, erfc. Real C code: C99 `erf`, `erfc`.", SPECIAL_CODE],
        ["evaluate(erf(Fraction(1, 2)), backend='arb', digits=20)", "diff(erf(x), x)", "series(erf(x), x, 0, 6)"],
        mma="Erf[z]"),
    fun("besselJ", [("besselJ(nu, z), besselY(nu, z)", "Bessel functions of the first and second kind."),
                    ("besselI(nu, z), besselK(nu, z)", "modified Bessel functions.")],
        ["Order first, as Mathematica's `BesselJ[nu, z]`. Principal values: cut z ∈ (−∞, 0] (for J and I only at "
         "non-integer order); values on the cut agree with Mathematica.",
         "L0: J_n(0) = I_n(0) = [n = 0] for integer n. d/dz: J′ = (J_{ν−1} − J_{ν+1})/2 (also Y), I′ = (I_{ν−1} + I_{ν+1})/2, "
         "K′ = −(K_{ν−1} + K_{ν+1})/2; d/dν is an unevaluated derivative head.",
         "Real C code for J and Y with an integer order only (POSIX `jn`, `yn`); I, K and complex code are unsupported.",
         SPECIAL_CODE],
        ["evaluate(besselJ(0, 1), backend='arb', digits=20)", "nu = symbol('nu')\ndiff(besselK(nu, x), x)",
         "series(besselJ(0, x), x, 0, 6)", "evaluate(besselJ(Fraction(1, 3), -2), backend='arb', digits=15)"],
        mma="BesselJ[nu, z]"),
    fun("airyAi", [("airyAi(z), airyBi(z)", "the Airy functions (entire)."),
                   ("airyAiPrime(z), airyBiPrime(z)", "their derivatives.")],
        ["Derivatives close Airy's equation: Ai′ = airyAiPrime, airyAiPrime′ = z Ai. Mathematica `AiryAi`, `AiryAiPrime`; "
         "LaTeX Ai, Ai′. No C code.", SPECIAL_CODE],
        ["evaluate(airyAi(1), backend='arb', digits=20)", "diff(airyAi(x), x, 2)", "series(airyBi(x), x, 0, 4)"],
        mma="AiryAi[z]"),
    fun("parabolicCylinderD", [("parabolicCylinderD(nu, z)", "Weber's parabolic cylinder function D_ν(z) (entire in z).")],
        ["Solves w″ + (ν + 1/2 − z²/4) w = 0 and decays for z → +∞; D_ν = U(−ν − 1/2, ·) in DLMF 12. Derivative "
         "d/dz D_ν(z) = z/2 D_ν(z) − D_(ν+1)(z) (DLMF 12.8.3); in ν a derivative head. `dsolve` writes Weber equations "
         "u″ = (α X² + δ) u with the pair D_ν(s X), D_(−ν−1)(i s X), s⁴ = 4α, as Mathematica's `DSolve`.",
         "Numerically (Arb): 2^(ν/2) e^(−z²/4) U(−ν/2, 1/2, z²/2) (Tricomi U) for Re z > 0, where D decays; elsewhere "
         "√π 2^(ν/2) e^(−z²/4) (M(−ν/2, 1/2, z²/2)/Γ((1−ν)/2) − √2 z M((1−ν)/2, 3/2, z²/2)/Γ(−ν/2)) with Kummer's M "
         "(DLMF 12.7.14, 12.4.1, 12.2.6–7). Checked against mpmath `pcfd` and Mathematica.", SPECIAL_CODE],
        ["evaluate(parabolicCylinderD(Fraction(1, 3), 2), backend='arb', digits=20)",
         "nu = symbol('nu')\ndiff(parabolicCylinderD(nu, x), x)",
         "y = function('y', 1)\ndsolve(diff(y(x), x, 2) - (x**2 + 2)*y(x), y(x))",
         "%ws\nN(parabolicCylinderD(1/2, 3), 20)"],
        mma="ParabolicCylinderD[nu, z]"),
    fun("ellipticK", [("ellipticK(m)", "the complete elliptic integral of the first kind, parameter m."),
                      ("ellipticE(m)", "the complete elliptic integral of the second kind.")],
        ["Parameter m, as Mathematica's `EllipticK[m]` (not the modulus k = √m). Cut m ∈ (1, ∞); on it the values agree "
         "with Mathematica (K(2) = 1.3110… − 1.3110… i). K(1) is infinite. ellipticE has two forms by arity, as in "
         "Mathematica: ellipticE(m) is the complete integral, ellipticE(phi, m) the incomplete one (see `ellipticF`); "
         "Π is `ellipticPi`.",
         "L0: K(0) = E(0) = π/2, E(1) = 1. K′(m) = (E − (1 − m)K)/(2m(1 − m)), E′(m) = (E − K)/(2m). No C code.", SPECIAL_CODE],
        ["evaluate(ellipticK(Fraction(1, 2)), backend='arb', digits=20)", "diff(ellipticE(x), x)",
         "evaluate(ellipticK(2), backend='arb', digits=15)"],
        mma="EllipticK[m]"),
    fun("expIntegralEi", [("expIntegralEi(z)", "the exponential integral Ei(z) = −PV∫_{−z}^∞ e^(−t)/t dt."),
                          ("expIntegralE(n, z)", "E_n(z) = ∫₁^∞ e^(−zt) t^(−n) dt.")],
        ["Cut z ∈ (−∞, 0) (Ei) and z ∈ (−∞, 0] (E_n at non-integer n), as Mathematica. Ei′ = eᶻ/z, d/dz E_n = −E_{n−1}; "
         "d/dn is a derivative head. Mathematica `ExpIntegralEi`, `ExpIntegralE[n, z]`. No C code.", SPECIAL_CODE],
        ["evaluate(expIntegralEi(1), backend='arb', digits=20)", "diff(expIntegralE(3, x), x)",
         "evaluate(expIntegralEi(-1), backend='arb', digits=15)"],
        mma="ExpIntegralEi[z]"),
    fun("sinIntegral", [("sinIntegral(z)", "the sine integral Si(z) = ∫₀ᶻ sin(t)/t dt (entire)."),
                        ("cosIntegral(z)", "the cosine integral Ci(z) = γ + log z + ∫₀ᶻ (cos t − 1)/t dt."),
                        ("sinhIntegral(z), coshIntegral(z)", "the hyperbolic sine and cosine integrals Shi, Chi.")],
        ["Answers of `integrate` (plan P7): ∫sin(x)/x = Si(x), ∫cos(x)/x = Ci(x), ∫sinh(x)/x = Shi(x). Cut z ∈ (−∞, 0] "
         "for Ci and Chi (Ci(−x) = Ci(x) + iπ), as Mathematica; Si and Shi are entire, odd and real on the real line. "
         "L0: Si(0) = Shi(0) = 0. Derivatives sin(z)/z, cos(z)/z, sinh(z)/z, cosh(z)/z. Mathematica `SinIntegral`, "
         "`CosIntegral`, `SinhIntegral`, `CoshIntegral`; LaTeX Si, Ci, Shi, Chi. No C code.", SPECIAL_CODE],
        ["evaluate(sinIntegral(1), backend='arb', digits=20)", "integrate(sin(x)/x, x)", "diff(cosIntegral(x**2), x)",
         "evaluate(cosIntegral(-1), backend='arb', digits=15)"],
        scope=["integrate(cosh(x)/x, x)", "series(sinIntegral(x), x, 1, 3)"],
        mma="SinIntegral[z]"),
    fun("logIntegral", [("logIntegral(z)", "the logarithmic integral li(z) = Ei(log z) = PV∫₀ᶻ dt/log t.")],
        ["∫1/log(x) = li(x). Cut z ∈ (−∞, 0]; li(1) is infinite; real on (0, 1) and (1, ∞) (the principal value "
         "across 1), as Mathematica `LogIntegral`. L0: li(0) = 0. Derivative 1/log z. LaTeX li. No C code.", SPECIAL_CODE],
        ["evaluate(logIntegral(2), backend='arb', digits=20)", "integrate(1/log(x), x)", "diff(logIntegral(x), x)"],
        mma="LogIntegral[z]"),
    fun("erfi", [("erfi(z)", "the imaginary error function erfi(z) = −i erf(iz) = 2/√π ∫₀ᶻ e^(t²) dt (entire).")],
        ["∫e^(x²) = √π erfi(x)/2. L0: erfi(0) = 0. Derivative 2/√π e^(z²). Mathematica `Erfi`; LaTeX erfi. No C code.",
         SPECIAL_CODE],
        ["evaluate(erfi(1), backend='arb', digits=20)", "integrate(exp(x**2), x)", "diff(erfi(x), x)"],
        mma="Erfi[z]"),
    fun("fresnelS", [("fresnelS(z)", "the Fresnel integral S(z) = ∫₀ᶻ sin(πt²/2) dt (entire)."),
                     ("fresnelC(z)", "C(z) = ∫₀ᶻ cos(πt²/2) dt.")],
        ["Mathematica's normalisation (`FresnelS`, `FresnelC`, as Arb with normalized = 1). ∫sin(x²) = √(π/2) S(√(2/π) x). "
         "L0: S(0) = C(0) = 0. LaTeX S, C. No C code.", SPECIAL_CODE],
        ["evaluate(fresnelS(1), backend='arb', digits=20)", "integrate(sin(x**2), x)", "diff(fresnelC(x), x)"],
        mma="FresnelS[z]"),
    fun("polyLog", [("polyLog(s, z)", "the polylogarithm Li_s(z) = Σ_{k≥1} zᵏ/kˢ, order first; polyLog(2, z) is the dilogarithm.")],
        ["Order first, as Mathematica's `PolyLog[s, z]` (the 3-argument Nielsen form is not a head). Cut z ∈ (1, ∞). "
         "L0: Li_s(0) = 0, Li₁(z) = −log(1 − z), Li₀(z) = z/(1 − z), Li_s(1) = ζ(s) for integer s ≥ 2. d/dz Li_s = "
         "Li_{s−1}(z)/z (so d/dz Li₂(z) = −log(1 − z)/z); d/ds is a derivative head. Values: Arb `acb_polylog`. "
         "Answers of `integrate`: ∫log(x)/(1 − x) = Li₂(1 − x), ∫log(1 + x)/x = −Li₂(−x). LaTeX Li_s. Harmonic "
         "polylogarithms: `hpl` (Li₂(x) = H(0, 1; x)).", SPECIAL_CODE],
        ["polyLog(2, 1)", "evaluate(polyLog(2, Fraction(1, 2)), backend='arb', digits=20)", "diff(polyLog(3, x), x)",
         "integrate(log(x)/(1 - x), x)"],
        scope=["polyLog(1, x)", "integrate(x*exp(x)/(1 + exp(x)), x)", "evaluate(polyLog(2, 3), backend='arb', digits=15)"],
        mma="PolyLog[s, z]"),
]

STEP_CODE = ("Real arguments only: a non-real number raises `UnsupportedDomainError`. Arb: a value next to a jump is decided "
             "at higher precision; a ball that stays on the jump raises `NumericalPrecisionError` (no value is guessed). "
             "`codegen.compile`: C floor/ceil/trunc/rint, NAN in, NAN out; complex code takes real input and gives NAN "
             "otherwise. Derivatives stay unevaluated derivative heads (never a zero derivative across a jump); no series.")

ENTRIES += [
    fun("floor", [("floor(x)", "the greatest integer ≤ x."), ("ceil(x)", "the least integer ≥ x."),
                  ("truncate(x)", "x rounded towards 0 (Mathematica `IntegerPart`)."),
                  ("round(x)", "the nearest integer, ties to even: round(5/2) = 2 (as Mathematica's `Round`)."),
                  ("fractionalPart(x)", "x − truncate(x), with the sign of x.")],
        ["L0: exact on rational numbers; the identity on integer-valued arguments (integers, `integer=True` symbols, "
         "rounding calls and integer combinations of them), and fractionalPart of those is 0.",
         "`wolfsymb.round` falls back to Python's round for Python numbers and for round(x, ndigits). Mathematica "
         "`Floor`, `Ceiling`, `IntegerPart`, `Round`, `FractionalPart`; LaTeX ⌊x⌋, ⌈x⌉. Scripts: `floor`, `ceil` "
         "(`ceiling`), `truncate`, `round`, `fractionalPart`; a closed argument gives the integer (floor(pi) = 3).",
         STEP_CODE],
        ["[f(Fraction(-7, 2)) for f in (floor, ceil, truncate, round, fractionalPart)]",
         "[round(Fraction(k, 2)) for k in (-3, -1, 1, 3, 5)]",
         "n = symbol('n', integer=True)\nfloor(n + 1), fractionalPart(2 * n)",
         "evaluate(floor(1 - pi / 10**40), backend='arb', digits=10)"],
        issues=["# raises: a ball that stays on the jump, no value is claimed\n"
                "evaluate(floor(sin(pi / 7)**2 + cos(pi / 7)**2), backend='arb')"],
        mma="Floor[x]"),
    fun("sign", [("sign(x)", "−1, 0 or 1 for real x (not the phase of a complex number)."),
                 ("unitStep(x)", "0 for x < 0 and 1 for x ≥ 0 (unitStep(0) = 1, as Mathematica's `UnitStep`).")],
        ["L0: exact on numbers and on `positive=True` / `negative=True` symbols; sign(sign(x)) = sign(x).",
         "Mathematica `Sign` (real arguments; Mathematica's complex Sign z/|z| is not supported), `UnitStep`; LaTeX "
         "sgn, θ.", STEP_CODE],
        ["sign(-3), sign(0), unitStep(0)", "p = symbol('p', positive=True)\nsign(p), unitStep(-p)"],
        issues=["# raises: sign is not the complex phase\nsign(I)"],
        mma="Sign[x]"),
    fun("minimum", [("minimum(a1, ..., an), wolfsymb.min(...)", "the least of real values."),
                    ("maximum(a1, ..., an), wolfsymb.max(...)", "the greatest."),
                    ("clamp(x, lo, hi)", "min(max(x, lo), hi), as Mathematica's `Clip[x, {lo, hi}]`.")],
        ["L0: nested calls flattened, numbers reduced to the extreme one, duplicates dropped, canonical order. "
         "`wolfsymb.min` / `wolfsymb.max` fall back to Python's min/max when no argument is an expression "
         "(iterables, key=, default=).",
         "Derivative: piecewise, min(a, b)′ = piecewise(a′, a ≤ b, b′) (undefined where the arguments meet with "
         "different slopes). Arb: arb_min/arb_max. Generated C propagates NAN (C's fmin/fmax alone would drop it). "
         "Mathematica `Min`, `Max`, `Clip[x, {lo, hi}]`; scripts `min`, `max`, `clamp`, `clip`."],
        ["x, y = symbol('x', real=True), symbol('y', real=True)\nmin(3, x, Fraction(1, 2), min(y, x))",
         "clamp(x, 0, 1)", "diff(max(x**2, x), x)", "to_mathematica(clamp(x, 0, 1))"],
        mma="Min[a, b, ...]"),
    fun("discontinuities", [("discontinuities(e, x)", "predicates that hold where e may jump or have a kink in the real "
                                                      "variable x.")],
        ["floor/ceil/truncate/fractionalPart(f) give eq(fractionalPart(f), 0); round(f) gives "
         "eq(fractionalPart(f + 1/2), 0); sign and unitStep give eq(f, 0); min/max give eq(a, b) for each pair; "
         "predicates (piecewise conditions) give the boundary eq(a, b). Only parts depending on x are listed.",
         "A superset: a listed place need not be a jump. Meant for graphics to split curves, not as a proof."],
        ["x, y = symbol('x', real=True), symbol('y', real=True)\n"
         "discontinuities(floor(2 * x) + max(x, y) + piecewise([(1, lt(x, 0))], default=0), x)"]),
]

ENTRIES += [
    entry("function_catalogue", [("function_catalogue()", "for every typed function head: identity, arity, domain, "
                                                          "branch convention and the evaluators that implement it.")],
          details=["A JSON-compatible dict keyed by the native head name (`exp`, `Gamma`, `re`, `lt`, `piecewise`, `hpl`, ...) "
                   "with `mathematica`, `arity` (−1: variadic), `kind`, `domain`, `branch`, `trust` and `evaluators`: "
                   "`exact`, `arb_real`, `arb_complex`, `codegen_real`, `codegen_complex`, `series`, `diff` (True, "
                   "\"real-variable\", \"derivative head\" or False). `\"declared\"` describes `function(...)` heads: "
                   "symbolic objects without a numerical implementation.",
                   "Every claim is checked against the dispatch by the test suite (each claimed backend is called, each "
                   "denied one must raise). Browser support is not described: the graphics layer publishes its own table "
                   "against these identities. `capabilities()['function_catalogue']` points here."],
          setup=SETUP,
          examples={"Basic examples": ["cat = function_catalogue()\ncat['Gamma']['evaluators']",
                                       "cat['arg']['branch']", "sorted(k for k, v in cat.items() if v['evaluators']['codegen_complex'] is True)[:8]"]},
          related=["evaluate", "arg", "piecewise"], guides=G),
    entry("gamma", [("gamma(z)", "Euler's Gamma function Γ(z) (FacetIR head `Gamma`)."),
                    ("gamma(a, z)", "the upper incomplete Gamma function Γ(a, z) = ∫_z^∞ t^(a−1) e^(−t) dt (Mathematica `Gamma[a, z]`)."),
                    ("gamma(a, z0, z1)", "the generalized form Γ(a, z0) − Γ(a, z1) = ∫_(z0)^(z1) …; the regularized Q(a, z) is `gammaRegularized`.")],
        details=[
              "L0: Γ(n) = (n − 1)! for integers 1 ≤ n ≤ 1000; nothing else (Γ(1/2) stays).",
              "Incomplete Γ(a, z), principal branch with the cut z ∈ (−∞, 0] (on it the value is the limit from above, as "
              "Mathematica); entire in a. As Mathematica, L0 keeps Γ(n, z), Γ(m + 1/2, z), Γ(0, z) and symbolic orders unevaluated "
              "and evaluates only Γ(1, z) = e^(−z) and Γ(a, 0) = Γ(a) for a number with Re a > 0 (the values at z = 0 for Re a ≤ 0 are "
              "infinite or indeterminate in Mathematica and stay unevaluated here). `functionExpand` gives the closed forms "
              "Γ(n, z) = (n − 1)! e^(−z) Σ_(k<n) z^k/k! (1 ≤ n ≤ 30), Γ(m + 1/2, z) from Γ(1/2, z) = √π erfc(√z) by "
              "Γ(a + 1, z) = a Γ(a, z) + z^a e^(−z) (DLMF 8.4, 8.8.1; m ≤ 20) and Γ(0, z) = E₁(z); `simplify` and `fullSimplify` use "
              "them when the result is strictly smaller (Γ(3, z) − e^(−z)(z² + 2z + 2) → 0). `simplify` also applies Γ(a, 0) = Γ(a) "
              "under 0 < a and Γ(a + 1, z) − a Γ(a, z) = z^a e^(−z). ∂_z Γ(a, z) = −z^(a−1) e^(−z); ∂_a is a derivative head. "
              "`series` at z → ∞ gives z^(a−1) e^(−z) Σ_k (a − 1)⋯(a − k) z^(−k) (DLMF 8.11.2); at z = 0 (a not a positive integer) it "
              "is refused (z^a is not a Taylor term); the limit z → +∞ is 0 for any fixed a (also symbolic: |z^a| = z^(Re a) and "
              "e^(−z) beats every power, so `limit(z^a exp(-z), z, oo)` is 0). Numerically: Arb's "
              "`acb_hypgeom_gamma_upper`; checked against mpmath `gammainc` at 240 random points (negative and complex a, z near the cut).",
              "Γ' = Γ ψ with ψ = polygamma(0, ·).",
              "Series: at a regular point through log Γ(a₀ + h) = log Γ(a₀) + Σ ψ⁽ᵏ⁻¹⁾(a₀) hᵏ/k!, with ψ⁽ᵐ⁾ at positive integers "
              "in closed form (γ_E, ζ values); at the poles a₀ = −m by Γ(a) = Γ(a + m + 1)/∏(a + j); at an infinite argument "
              "by Stirling's series, the divergent part exp(u (log u − 1)) becoming the prefactor, so that ratios give u^(a−b)(1 + …).",
              "Numerically: Arb's `acb_gamma`.",
              "The Python name is `gamma`; in text (`parse`, scripts) `gamma(x)` is the built-in `Gamma(x)`, while a bare `gamma` stays a symbol (a user function needs another name). Mathematica: `Gamma[z]`.",
          ],
          definition=r"$\Gamma(z) = \int_0^\infty t^{z-1} e^{-t}\,dt$ ($\operatorname{Re} z > 0$); $\log\Gamma(a) \sim (a - \tfrac12)\log a - a + \tfrac12\log 2\pi + \sum_{k\ge1}\frac{B_{2k}}{2k(2k-1)a^{2k-1}}$.",
          setup=SETUP,
          examples={"Basic examples": ["gamma(5), gamma(Fraction(1, 2))", "diff(gamma(x), x)", "series(gamma(x), x, 0, 1)",
                                        "gamma(2, x), gamma(Fraction(1, 2), x)", "function_expand(gamma(2, x)), function_expand(gamma(Fraction(1, 2), x))", "diff(gamma(a, x), x)",
                                        "%ws\ngamma(a, z) - gamma(a, z + 1)\ngamma(a, 0)"],
                    "Scope": ["evaluate(gamma(Fraction(1, 3), 2), backend='arb', digits=30)",
                              "evaluate(gamma(Fraction(1, 3), -2), backend='arb', digits=30)",
                              "series(gamma(a, u), u, oo, 3)", "limit(gamma(Fraction(1, 3), u), u, oo)", "limit(u**a*exp(-u), u, oo)",
                              "simplify(gamma(a + 1, x) - a*gamma(a, x))", "simplify(gamma(a, 0) - gamma(a), assumptions='a > 0')",
                              "series(gamma(1 + x), x, 0, 2)", "series(gamma(x), x, -1, 1)", "series(gamma(u), u, oo, 2)",
                              "series(gamma(u + a) / gamma(u + b), u, oo, 1)",
                              "evaluate(gamma(Fraction(1, 3)), backend='arb', digits=30)"],
                    "Properties and relations": ["zeta_reduce(series(log(gamma(1 + x)), x, 0, 4))"],
                    "Possible issues": ["# With Gamma(u) alone in the denominator the prefactor is not merged (see the issue list):",
                                        "series(gamma(u + a) / gamma(u), u, oo, 1)"]},
          algorithms=SPECIAL_SERIES_CREDITS + ARB_CREDITS,
          related=["polygamma", "series", "asymptotic", "evaluate", "zeta"], guides=G),

    entry("gammaRegularized", [("gammaRegularized(a, z)", "the regularized upper incomplete gamma function Q(a, z) = Γ(a, z)/Γ(a) (Mathematica `GammaRegularized[a, z]`).")],
          details=["Entire in a (finite at a = 0, −1, −2, …, where it is 0), principal branch with the cut z ∈ (−∞, 0]. As Mathematica, L0 "
                   "evaluates Q(1, z) = e^(−z), Q(a, z) = 0 for a = 0, −1, −2, … (z ≠ 0; Q(0, 0) = 0), Q(a, 0) = 1 for a a number with "
                   "Re a > 0, and keeps Q(n, z), Q(m + 1/2, z) unevaluated; `functionExpand` gives e^(−z) Σ_(k<n) z^k/k! (1 ≤ n ≤ 30) and "
                   "Q(1/2, z) = erfc(√z), Q(m + 1/2, z) from the recurrence (m ≤ 20); `simplify` uses them when strictly smaller. "
                   "∂_z Q = −z^(a−1) e^(−z)/Γ(a); ∂_a is a derivative head. `series` at z → ∞ is z^(a−1) e^(−z)/Γ(a) (1 + (a − 1)/z + …). "
                   "Numerically: Arb's `acb_hypgeom_gamma_upper` with the regularization flag; checked against mpmath `gammainc(..., regularized=True)`.",
                   "Q(a, z) + P(a, z) = 1 with the lower regularized function P; `gamma(a, z)` is the unregularized Γ(a, z)."],
          definition=r"$Q(a, z) = \frac{1}{\Gamma(a)} \int_z^\infty t^{a-1} e^{-t}\,dt$.",
          setup=SETUP,
          examples={"Basic examples": ["gammaRegularized(3, x), function_expand(gammaRegularized(Fraction(1, 2), x))", "diff(gammaRegularized(a, x), x)",
                                        "%ws\ngammaRegularized(a, 0)\nN(gammaRegularized(1/3, 2), 20)"],
                    "Scope": ["evaluate(gammaRegularized(Fraction(-1, 2), 1), backend='arb', digits=25)",
                              "evaluate(gammaRegularized(0, 1), backend='arb', digits=25)",
                              "simplify(gammaRegularized(a, 0), assumptions='a > 0')"]},
          algorithms=ARB_CREDITS,
          related=["gamma", "erf", "expIntegralEi", "evaluate"], guides=G),

    entry("polygamma", [("polygamma(m, z)", "the polygamma function ψ⁽ᵐ⁾(z) = dᵐ⁺¹ log Γ(z)/dzᵐ⁺¹; polygamma(0, z) is the digamma ψ(z).")],
          details=["No L0 values (polygamma(0, 1) stays); `series` gives ψ⁽ᵐ⁾(n) = (−1)^(m+1) m! (ζ(m+1) − H_{n−1}^(m+1)) and ψ(n) = −γ + H_{n−1}.",
                   "∂_z polygamma(m, z) = polygamma(m + 1, z); the derivative in m is a derivative head.",
                   "Series: at ∞ by the Bernoulli asymptotic series (ψ(u) ~ log u − 1/(2u) − Σ B₂ₖ/(2k u²ᵏ)); at a regular point by "
                   "Taylor coefficients; the order must be a non-negative integer constant; poles are not supported yet.",
                   "Numerically: Arb's `acb_polygamma`. Mathematica: `PolyGamma[m, z]`."],
          setup=SETUP,
          examples={"Basic examples": ["polygamma(0, 1)", "diff(polygamma(1, x), x)", "series(polygamma(0, 1 + x), x, 0, 2)"],
                    "Scope": ["series(polygamma(0, u), u, oo, 4)", "series(polygamma(1, u), u, oo, 3)",
                              "evaluate(polygamma(1, Fraction(1, 2)), backend='arb', digits=20)"],
                    "Possible issues": ["# raises: expansion at a pole\nseries(polygamma(0, x), x, 0, 1)"]},
          algorithms=SPECIAL_SERIES_CREDITS + ARB_CREDITS,
          related=["gamma", "series", "zeta", "evaluate"], guides=G),
]

# ---------------------------------------------------------------- numerics

ENTRIES += [
    entry("evaluate", [("evaluate(e, {x: v, ...})", "substitutes exact values (backend \"exact\", the default) and returns an expression."),
                       ("evaluate(e, backend=\"arb\", digits=30)", "the numerical value in ball arithmetic, as a `Ball` with `digits` correct significant digits (Mathematica: `N[e, digits]`).")],
          details=[
              "`backend=\"arb\"` needs a closed expression (free symbols raise `UnsupportedDomainError`; substitute first). "
              "It supports numbers, π, e, γ_E, the elementary functions, Γ, ζ, ψ⁽ᵐ⁾, Stieltjes constants, multiple zeta values "
              "and Euler sums (batched), η-functions, HPLs and Goncharov polylogarithms.",
              "The working precision is doubled until the requested accuracy is reached (`NumericalPrecisionError` after 8 attempts: "
              "exact zeros that L0 does not see, singular or ill-conditioned values). A ball around 0 that is small enough is returned as 0.",
              "The result is certified (`Ball.certified`) unless an η-word of depth ≥ 2 was summed with an estimated tail.",
              "It is never used to decide exact equality (see `equivalent`).",
              "Python floats are never accepted (`ExactnessError`): give rationals as `Fraction` or `rational(p, q)`.",
              "`digits` is between 1 and 100000.",
          ],
          setup=SETUP,
          examples={
              "Basic examples": ["evaluate(sin(x) + y, {x: 1, y: 2})", "evaluate(x**2 + 1, {x: Fraction(1, 2)})",
                                 "evaluate(exp(pi * sqrt(163)), backend='arb', digits=40)"],
              "Scope": ["evaluate(gamma(Fraction(1, 3)), backend='arb', digits=30)", "evaluate(log(-2), backend='arb', digits=20)",
                        "evaluate(zeta(3), backend='arb', digits=50)", "evaluate(zeta(5, 3), backend='arb', digits=30)",
                        "# The Stieltjes constant gamma_1 from the Laurent series of zeta at 1:",
                        "evaluate(-series(zeta(1 + x), x, 0, 1).coefficient(1), backend='arb', digits=20)",
                        "evaluate(hpl(Fraction(1, 2), 0, 1), backend='arb', digits=20)"],
              "Properties and relations": ["# Cancellations to zero are recognised within the requested accuracy:",
                                           "evaluate(sin(1)**2 + cos(1)**2 - 1, backend='arb', digits=20).radius < 1e-20",
                                           "# eta words of depth >= 2 are summed with an estimated tail (not certified):",
                                           "evaluate(eta(Fraction(1, 2) + I, 2, 1), backend='arb', digits=10).certified"],
              "Possible issues": ["# raises: substitute values first\nevaluate(x + 1, backend='arb')",
                                  "# raises: Python floats are not exact\nevaluate(sin(x), {x: 0.5})"],
          },
          algorithms=ARB_CREDITS,
          related=["Ball", "substitute", "equivalent", "polylog.mzv", "codegen.compile"], guides=G),

    entry("Ball", [("Ball", "a numerical value in ball arithmetic returned by `evaluate(..., backend=\"arb\")`: decimal midpoints and a radius.")],
          details=["Fields: `real`, `imag` (midpoints as decimal strings with the requested significant digits), `radius` (a float: "
                   "the larger of the real and imaginary radii, an upper bound that saturates at 2^-1000 for tiny radii and is inf "
                   "beyond the double range), `certified` (True when every truncation error is bounded), `rad` (the same radius "
                   "exactly, \"m e\" = m·2^e).",
                   "`radius_exact` (a Fraction), `radius_log10` and `radius_text` (\"1.01e-1004\", rounded up) give the radius at any "
                   "magnitude; the repr shows `radius_text`.",
                   "`str(b)` gives the midpoint (`re + im*I` when complex); `complex(b)` and `float(b)` (real values only; "
                   "`TypeError` otherwise) give double-precision approximations."],
          setup=SETUP,
          examples={"Basic examples": ["b = evaluate(gamma(Fraction(1, 3)), backend='arb', digits=25)\nstr(b)",
                                       "b.radius < 1e-25, b.certified", "float(b)"],
                    "Scope": ["c = evaluate(log(-2), backend='arb', digits=15)\nc.real, c.imag, complex(c)",
                              "# radii far outside the double range\n"
                              "h = evaluate(exp(1000), backend='arb', digits=20)\nh.radius, h.radius_text, h.radius_log10",
                              "evaluate(gamma(Fraction(1, 3)), backend='arb', digits=400).radius_text"],
                    "Possible issues": ["# raises: the value is not real\nfloat(evaluate(log(-2), backend='arb'))"]},
          algorithms=ARB_CREDITS,
          related=["evaluate"], guides=G),

    entry("evaluate_box", [("evaluate_box(outputs, inputs, boxes, prec=64, time_limit=None)",
                            "outward enclosures of the outputs over whole boxes of inputs: a `BoxResult`.")],
          details=["Set-valued evaluation, kept apart from point evaluation (`evaluate_batch`): each box gives every input an "
                   "interval, as a number, `(lo, hi)`, or complex corners `(lo, hi)` of a rectangle (floats are exact binary "
                   "values). The natural interval extension in ball arithmetic at `prec` bits: piecewise gives the hull of the "
                   "branches that may be chosen, floor/round/sign/unitStep the hull of their values, and a principal value "
                   "across a cut is enclosed from both sides.",
                   "Statuses (`BOX_STATUS`): `certified` (every value over the box lies in the bounds); `unknown` (no finite "
                   "enclosure: a pole, singular or undefined point, or a real-only function off the real axis, may lie in the box; "
                   "not a proof that one does); `unresolved` (time limit or `interrupt_all()`); `unsupported`; `domainInvalid`.",
                   "`BoxResult`: arrays `lower`, `upper` (real parts) and `imag_lower`, `imag_upper` of outward-rounded doubles, "
                   "`status`; `bounds(i, j)`, `message(i, j)`, `counts()`; `dependency` per output: an input occurs more than "
                   "once, so the bounds may be wider than the true range. Midpoint-radius arithmetic overestimates further for "
                   "wide boxes; the bounds tighten as boxes are subdivided.",
                   "A certified bound away from 0 proves that a contour cell has no zero; equal corner signs prove nothing about "
                   "its inside. No topology is claimed."],
          setup=SETUP,
          examples={"Basic examples": ["res = evaluate_box([x**2 - 2*x, 1/(x - 1)], [x], [[(0, Fraction(1, 2))], [(0, 2)]])\nres",
                                       "res.bounds(0, 0), res.status_name(1, 1)", "res.dependency"],
                    "Scope": ["evaluate_box([log(x)], [x], [[(-2 - 1j, -1 + 1j)]]).bounds(0, 0)",
                              "evaluate_box([piecewise([(-1, lt(x, 0))], default=x), floor(x)], [x], [[(-1, 1)]]).bounds(0, 1)"]},
          related=["evaluate_batch", "evaluate", "domain_info"], guides=G),

    entry("domain_info", [("domain_info(e, real=False)", "where e is defined and where its principal branches jump: a "
                                                       "`DomainInfo` of entries with typed predicates and provenance.")],
          details=["Each entry is a dict: `kind` (`denominator`, `realLog`, `realPower`, `realInverse`, `pole`, `undefined`, "
                   "`realArgument`, `cut`, `branchPoint`, `boundary`, `assumption`, `unknown`); a `condition` (a predicate that "
                   "holds wherever e is defined) or a `set` (a predicate for a cut, pole, branch point or boundary); "
                   "`provenance`; `source` (the subexpression); `note` (the convention in words).",
                   "Provenance: `known` for a restriction of the retained expression; `candidate` where it applies only where a "
                   "piecewise branch is chosen, or the set is a superset (multiple polylogarithm cuts); `unknown` for declared "
                   "functions and derivative heads.",
                   "`real=True` is the real view (log needs f > 0, f^(1/2) needs f ≥ 0, asin needs −1 ≤ f ≤ 1); the default "
                   "complex view reports the principal cuts and the side the value takes on them (log(−1) = iπ: from above; "
                   "HPL on x > 1 and MPL letters on the path: read at + i0).",
                   "`DomainInfo`: `conditions(provenance)`, `sets(kind)`, `mask()` (the conjunction of the known conditions, a "
                   "predicate for `truth`, `evaluate_batch` or `codegen.compile`), `to_json()`, `notes`.",
                   "Not recoverable: exclusions removed before the expression was built (x/x is 1, `together` cancels common "
                   "factors). Values are always principal: crossing a cut never continues to another sheet."],
          setup=SETUP,
          examples={"Basic examples": ["d = domain_info(sqrt(x) / log(x), real=True)\nd", "d.mask()",
                                       "[(e['kind'], to_text(e.get('condition', e.get('set')))) for e in domain_info(log(x))]"],
                    "Scope": ["[(e['kind'], e['provenance']) for e in domain_info(piecewise([(0, le(x, 0))], default=log(x)), real=True)]",
                              "domain_info(hpl(x, 0, 1)).to_json()['entries'][1]['note']"],
                    "Possible issues": ["# a cancelled restriction is not recoverable:\nlen(domain_info(together((x**2 - 1)/(x - 1))))"]},
          related=["evaluate_batch", "function_catalogue", "piecewise"], guides=G),

    entry("evaluate_batch", [("evaluate_batch(outputs, inputs, points, digits=30, time_limit=None)",
                              "ball values of the outputs at each point (a row of values for the input symbols), with a status "
                              "per point and output: a `BatchResult`."),
                             ("evaluate_batch(outputs, inputs, points, digits=12, backend='fast')",
                              "hypergeometric heads with numeric parameters by the FP64 fast path (digits <= 15): estimated, "
                              "not certified, with Arb for the points whose estimate is too large.")],
          details=["The semantics of `evaluate(..., backend=\"arb\")`. At each point the outputs share one evaluation of their common "
                   "subexpressions, and the precision is raised only for the outputs not yet accurate.",
                   "Statuses (`BATCH_STATUS`): `finite`; `domainInvalid` (undefined or outside the domain: arg(0), a real-only function "
                   "at a non-real value; `message(i, j)` says which); `nonfinite` (a pole or singular point: the ball stays infinite "
                   "as the precision rises); `unsupported` (declared functions, derivative heads, symbols that are not inputs); "
                   "`precisionExhausted`; `cancelled`. One pole does not discard the batch.",
                   "`BatchResult`: numpy arrays `values` (complex midpoints, NaN unless finite or precisionExhausted), `radius`, "
                   "`status`, `certified` (False where an η tail was only estimated), of shape (points, outputs); `ball(i, j)`, "
                   "`status_name(i, j)`, `message(i, j)`, `counts()`.",
                   "Point values: exact numbers or closed expressions (π/3); Python and numpy floats are taken as their exact binary "
                   "values (0.1 is 3602879701896397/2^55).",
                   "Cancellation is cooperative: `time_limit` (seconds) or `interrupt_all()` stop the batch between points and inside "
                   "the evaluation of a point, and the entries not reached are `cancelled` (no exception). A single Arb call (one "
                   "polylogarithm or η sum) is not interrupted.",
                   "`backend='fast'` (opt-in, digits ≤ 15; wolfsymb.hypergeom.fast.fast_evaluate_batch): when every output is a "
                   "hypergeometric head with numeric parameters, the FP64 polyalgorithm evaluates the points; fast points are "
                   "`finite` with `certified=False` and the error estimate as radius, points whose estimate exceeds 10^-digits are "
                   "recomputed by Arb (`certified=True`). Other outputs (or digits > 15) use the certified evaluator."],
          setup=SETUP,
          examples={"Basic examples": ["res = evaluate_batch([1 / (x - y), arg(x + I*y)], [x, y], [[1, 1], [0, 0], [-1, 0], [Fraction(1, 2), 2]])\nres",
                                       "res.status.tolist()", "res.message(1, 1)", "str(res.ball(2, 1))"],
                    "Scope": ["evaluate_batch([exp(x), floor(x)], [x], [[1 + 2j], [pi / 3]], digits=15).values",
                              "evaluate_batch([hpl(x, 0, 1) * exp(x)], [x], [[Fraction(k, 7)] for k in range(1, 5000)], time_limit=0.05).counts()['cancelled'] > 0"],
                    "Options": ["r = evaluate_batch([hypergeometric2F1(Fraction(1, 3), Fraction(1, 2), Fraction(5, 4), x)], [x],\n"
                                "                   [[0.5], [2.5], [-3]], digits=12, backend='fast')\n"
                                "r.values.ravel(), r.certified.ravel()"]},
          algorithms=ARB_CREDITS,
          related=["evaluate", "Ball", "codegen.compile"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'polygamma': 'polygamma(0, 1)\nN(polygamma(1, 1/4), 20)\ndiff[x](polygamma(0, x))',
    'modulus': 'abs(3 + 4 I)\nabs(-2 u)',
    'acos': 'acos(1)\ndiff[x](acos(x))',
    'acosh': 'acosh(1)\ndiff[x](acosh(x))',
    'asin': 'asin(0)\ndiff[x](asin(x))',
    'asinh': 'asinh(0)\ndiff[x](asinh(x))',
    'atan': 'atan(1 - x)\natan(0)\ndiff[x](atan(x))',
    'atanh': 'atanh(0)\ndiff[x](atanh(x))',
    'atan2': 'atan2(1, 1)\natan2(0, -1)',
    'sin': 'sin(pi/6)\nsin(-x)\ndiff[x](sin(x))',
    'cos': 'cos(pi/3)\ncos(-x)\ndiff[x](cos(x))',
    'tan': 'tan(pi/4)\ndiff[x](tan(x))',
    'sinh': 'sinh(0)\ndiff[x](sinh(x))',
    'cosh': 'cosh(0)\ndiff[x](cosh(x))',
    'tanh': 'tanh(0)\ndiff[x](tanh(x))',
    'sec': 'sec(pi/3)\ndiff[x](sec(x))\nintegrate(sec(x), x)\ncot(pi/4)\ncsc(pi/6)',
    'sech': 'sech(0)\ndiff[x](coth(x))\ncsch(-x)',
    'exp': 'exp(0)\nexp(x) exp(2 x)\ndiff[x](exp(x^2))',
    'log': 'log(1)\nlog(I)\ndiff[x](log(x))',
    'sqrt': 'sqrt(12)\nsqrt(-1)\ndiff[x](sqrt(x))',
    're': 're(3 + 4 I)\nre(conjugate(u))',
    'im': 'im(3 + 4 I)\nim(conjugate(u))',
    'conjugate': 'conjugate(3 + 4 I)\nconjugate(conjugate(u))',
    'arg': 'arg(I)\narg(-1)\narg(1 + I)',
    'sign': 'sign(-3)\nunitStep(2)\nunitStep(-2)',
    'floor': 'floor(7/2)\nceil(7/2)\nceiling(7/2)\nround(7/2)\ntruncate(-7/2)\nfractionalPart(7/2)',
    'minimum': 'min(3, 1, 2)\nmax(3, 1, 2)',
    'not_': 'not(1 < 0)\nnot(2 < 1 && 1 < 2)',
    'piecewise': 'piecewise({{x, x < 0}}, 1)\nif(1 < 2, a, b)',
    'gamma': 'gamma(5)\nN(gamma(1/3), 12)',
    'erf': 'erf(0)\nerfc(0)\nN(erf(1), 12)\nN(erfc(1), 12)',
    'airyAi': 'N(airyAi(0), 10)\nN(airyAiPrime(0), 10)\nN(airyBi(0), 10)\nN(airyBiPrime(0), 10)',
    'besselJ': 'N(besselJ(0, 1), 10)\nN(besselY(0, 1), 10)\nN(besselI(0, 1), 10)\nN(besselK(0, 1), 10)',
    'ellipticK': 'ellipticK(0)\nN(ellipticK(1/2), 10)\nN(ellipticE(1/2), 10)',
    'expIntegralEi': 'N(expIntegralEi(1), 10)\nN(expIntegralE(2, 1), 10)',
    'sinIntegral': 'N(sinIntegral(1), 10)\nN(cosIntegral(1), 10)\nN(sinhIntegral(1), 10)\nN(coshIntegral(1), 10)',
    'logIntegral': 'N(logIntegral(2), 10)',
    'erfi': 'erfi(0)\nN(erfi(1), 10)',
    'fresnelS': 'N(fresnelS(1), 10)\nN(fresnelC(1), 10)',
    'polyLog': 'polyLog(2, 1)\nN(polyLog(2, 1/2), 10)',
    'diff': 'diff[x](sin(x) exp(x^2))\ndiff[x : 2](x^4)\ndiff(x^3, x)',
    'limit': 'limit(sin(3 x)/x, x, 0)\nlimit(x exp(-x), x, oo)\nlimit(1/x, x, 0, "+")',
    'series': 'series(sin(x) / x, x, 0, 6)\nseries[x -> 0](exp(x)) @ need(order(4))\nseries[x -> 0](sin(x))\nnormal(series[x -> 0](1/(1 - x)))',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'asymptotic': ['asymptotic(gamma(u), u, point=oo, terms=2)'],
    'evaluate': ["evaluate(x + 1, substitutions={x: 2}, backend='exact')"],
    'evaluate_box': ['res = evaluate_box([x**2], [x], [[(1, 2)], [(3, 4)]], prec=96, time_limit=10)\nres.bounds(1, 0)'],
    'inverse_series': ['inverse_series(series(sin(x), x, 0, 5), var=y)'],
    'limit': ["limit(1/x, x, 0, direction='+')", "limit(1/x, x, 0, direction='-')"],
    'series': ['series(exp(x), x, point=0, order=4)', 'series(exp(x), x, terms=3)', 'series(log(1 - x), x, point=1, order=2, side=-1)'],
    'series_weighted': ['series_weighted(exp(x + y), {x: 1, y: 1}, order=2)'],
    'truth': ['truth(lt(x, 1), substitutions={x: 0}, digits=20)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])


# the reciprocal inverse functions (open-items plan, maintenance queue): script functions that rewrite to the
# inverse functions of 1/z on Mathematica's principal branches
_RECIP = [("acot", "atan", "ArcCot", "1/z"), ("asec", "acos", "ArcSec", "1/z"), ("acsc", "asin", "ArcCsc", "1/z"),
          ("acoth", "atanh", "ArcCoth", "1/z"), ("asech", "acosh", "ArcSech", "1/z"), ("acsch", "asinh", "ArcCsch", "1/z")]
ENTRIES += [
    entry(name, [(f"{name}(z)", f"{base}(1/z): Mathematica's {mma}[z] on its principal branch.")], module="wolfsymb.script",
          details=[f"Written as `{base}(1/z)`, so derivatives, integrals and simplification use the rules of `{base}`.",
                   f"Mathematica: `{mma}[z]` (the bridge and `from_mathematica` read it as `{base}(1/z)`).",
                   "Antiderivatives by parts, `P g(1/x) - int P g'(1/x) (-1/x^2) dx` with `P` the antiderivative of a "
                   "constant or rational multiplier (so `x^2 asech(x)` integrates too); the remainder is verified by "
                   "differentiation, and `asech` uses Mathematica's whole-plane form of its derivative, "
                   "`-1/(z (1 + z) sqrt((1 - z)/(1 + z)))`."],
          examples={"Basic examples": [f"%ws\n{name}(2)", f"%ws\ndiff({name}(x), x)", f"%ws\nintegrate({name}(x), x)",
                                       f"%ws\nintegrate(x^2 * {name}(x), x)"]},
          related=[base], guides=G)
    for name, base, mma, _ in _RECIP
]
