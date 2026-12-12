"""Reference sources: integration, differential equations and variational calculus (wolfsymb.calculus)."""

from build_reference import entry

G = ["derivations"]

SETUP = """from wolfsymb import *
x, r, t, k, a, M = symbols("x r t k a M")
y = function("y", 1)
A = function("A", 1)
"""

GUIDE = dict(
    name="derivations",
    title="Integration, differential equations and variational calculus",
    summary="""
The calculus used in derivations: antiderivatives and definite integrals, ordinary differential equations
(first order: linear, separable; second order: constant coefficients, Euler-Cauchy, variation of
parameters, reduction of order), Euler-Lagrange equations of Lagrangians in unknown functions, functions
substituted into expressions with their derivatives, and power-series recurrences for linear ODEs (the
Frobenius method). Every result is checked before it is returned: integrate differentiates its
antiderivative, dsolve substitutes its solution into the equation; when the check needs (x y)^p = x^p y^p it
is made for positive variables (power_expand). Unsupported cases raise instead of guessing.
""",
    sections=[
        ("Integration", ["integrate", "root_sum", "root_sum_explicit"]),
        ("Differential equations", ["dsolve", "power_recurrence"]),
        ("Variational calculus and functions", ["euler_lagrange", "substitute_function", "power_expand"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, k = symbols("x k"); y = function("y", 1)
integrate(x**2 * exp(-x), x, 0, oo)                  # 2
dsolve(diff(y(x), x, 2) + k**2 * y(x), y(x))          # C1 cos(k x) + C2 sin(k x)
euler_lagrange(diff(y(x), x)**2/2 - k*y(x)**2/2, y(x))   # -k y - y''
```
""",
)

ENTRIES = [
    entry("integrate", [("integrate(f, x)", "an antiderivative of f in x (no constant)."),
                        ("integrate(f, x, assumptions=conditions, report=True)", "scoped refinement plus retained input-domain and residual-assumption metadata."),
                        ("integrate(f, x, a, b)", "the definite integral from a to b (a, b may be -oo, oo)."),
                        ("integrate(f, x, a, b, assume=\"a > b > u > c\")", "a definite integral with parameters, valid in the stated region."),
                        ("integrate(f, x, a, b, backend=\"arb\", digits=30)", "the numerical value as a certified `Ball`."),
                        ("integrate(f, x, special=False)", "an elementary antiderivative only; NonElementaryError with "
                                                           "a proof when none exists."),
                        ("integrate(f, x, rational_forms=\"radicals\")", "logarithmic parts of rational integrals as "
                                                                        "explicit real forms whatever their size."),
                        ("integrate(f, x, real=True)", "logarithms of real functions that change sign written as "
                                                       "log(u²)/2 (= log|u|): integrate(1/x, x, real=True) = log(x²)/2.")],
          module="wolfsymb",
          summary="Antiderivative or definite integral of f in x; every result is checked before it is returned.",
          aliases=["Integrate"],
          options={
              "assumptions": "Stage 2 scoped predicates or Assumptions; distinct from the legacy assume region-selection option. Unsupported facts remain residual constraints. For definite integration these may constrain parameters, but assumptions on the integration variable are rejected until interval-wide validity can be proved; use the bounds for its domain.",
              "report": "False: the existing expression/Ball return. True: value, assumptions, residual_assumptions and required_conditions from the retained input domain.",
              "backend": "\"exact\" (default): a closed form, checked; \"arb\": the numerical value of a definite "
                         "integral as a `Ball` (`integration.integrate_numeric`: certified by Arb's integrator where it "
                         "applies, else a double-exponential estimate whose `.certified` is False). \"arb\" needs both "
                         "limits; any other value raises UnsupportedDomainError.",
              "digits": "correct significant digits of the Ball returned with backend=\"arb\" (default 30); ignored by "
                        "the exact backend.",
              "assume": "region of the parameters, as a string of inequality chains (\"a > b > u > c\", "
                        "\"0 < k < 1 && p > 0\") or comparison expressions. Sample values inside it orient the "
                        "factors of elliptic integrals, decide convergence conditions and the half plane of "
                        "parameter-dependent poles; the result holds on that region. None (default): the result is "
                        "piecewise(value, region, integral(...)) on the region of default sample values.",
              "rational_forms": "how logarithmic parts of rational integrals are written. \"auto\" (default): real "
                                "logarithms and arctangents of polynomials (Rioboo; radicals, real radical towers "
                                "Q(sqrt a, sqrt b, ...) or cos/sin of rational multiples of pi) when that form is verified "
                                "and has at most max(600, 3 x the rootSum's) leaves, and forms needing a non-pure cubic "
                                "(Cardano, cosine form) only when not longer than the rootSum; otherwise rootSum. "
                                "\"radicals\": the shortest verified explicit form, up to 20000 leaves. \"rootsum\": "
                                "rootSum for every part whose residue polynomial has degree >= 3.",
              "real": "False (default): the antiderivative keeps Mathematica's convention, integrate(1/x, x) = log(x) "
                      "(complex by the constant iπ for x < 0); logarithms of transcendental or algebraic functions that "
                      "change sign are always made real by `realform`. True: every log(u) of a real u that is negative "
                      "somewhere on the real domain of f becomes log(u²)/2 (same derivative u'/u, real on both sides); "
                      "checked numerically, and left alone when the check fails.",
              "special": "True (default): special-function answers (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel, "
                         "Li₂, hypergeometric) are allowed when no elementary antiderivative exists; False: elementary "
                         "answers only, and an integral that the Risch algorithm proves non-elementary raises "
                         "NonElementaryError (E_NOT_ELEMENTARY) with the proof in `err.data[\"proof\"]`."},
          returns="An expression. Without `assume`, a definite integral whose value depends on the region of its "
                  "parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence "
                  "condition is `piecewise(value, condition, divergent())`. With backend=\"arb\" a `Ball`. "
                  "With report=True, a dictionary containing the value and scoped/domain metadata.",
          conventions=["elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m)); Gradshteyn-Ryzhik's "
                       "modulus k is converted by `elliptic.GR`",
                       "principal branches; an antiderivative holds on the interval around the sample point it was "
                       "built at (between singularities and branch points of the integrand); real integrands get real "
                       "antiderivatives, continuous wherever the integrand is finite, except log x for 1/x and logarithms "
                       "of polynomials",
                       "no integration constant; the antiderivative of a rational function is the one Hermite and "
                       "Lazard-Rioboo-Trager give (Mathematica's form up to a constant)",
                       "a divergent integral with simple real poles is returned as its Cauchy principal value with the "
                       "message W_PRINCIPAL; a numerically identified value carries W_IDENTIFIED"],
          errors={"E_UNSUPPORTED_DOMAIN": "no method applies (the message names the most specific refusal: a divergence, a "
                                          "pole inside the interval, a failed condition; all refusals in "
                                          "`err.data[\"refusals\"]`), or a candidate disagrees with the numerical integral",
                  "E_NOT_ELEMENTARY": "the transcendental Risch algorithm proves that the indefinite integral is not "
                                      "elementary (and no special-function answer was found, or special=False)",
                  "E_BUDGET_TIME": "a time budget ran out"},
          trust="exact antiderivatives are differentiated and compared with f (exactly, or numerically for identities "
                "that hold by construction); every definite result is compared with the numerical integral (certified "
                "Arb quadrature where it applies, mpmath for oscillatory tails) at sample values of the parameters. "
                "Values found by integer-relation search (W_IDENTIFIED) are numerical identifications, not proofs.",
          details=["Rational functions with rational coefficients: Hermite reduction and the Lazard-Rioboo-Trager "
                   "algorithm (C++ on FLINT). The logarithmic part is written with real logarithms and arctangents of "
                   "polynomials (Rioboo's algorithm: no spurious jumps on the real line, ∫(x² + 1)/(x⁴ − x² + 1) = "
                   "atan(x) + atan(x³)) when its roots have compact radicals: degree ≤ 2, pure cubics, quartics that "
                   "split over a real quadratic or biquadratic field (∫1/(x⁴ + 1), ∫1/(x⁵ + 1)); poles on circles "
                   "(binomials a xⁿ + b and cyclotomic denominators: ∫1/(x⁸ + 1), ∫1/(x⁷ + 1)) give real logarithms and "
                   "arctangents with the constants cos(qπ), sin(qπ), as Mathematica writes them; otherwise it stays a "
                   "`rootSum` over the poles (∫1/(x³ + x + 1), as Mathematica's RootSum), real and continuous between "
                   "real poles. Rational functions with parameters use partial fractions (logarithms and arctangents).",
                   "Real and continuous answers (`wolfsymb.realform`): for real integrands, logarithms of sign-changing "
                   "transcendental or algebraic functions are written log(B²)/2 (log|B| without abs), reduced to multiple "
                   "angles, and (1/2) log((1 + sin x)/(1 − sin x)) becomes atanh(sin x): ∫sec x = atanh(sin x), "
                   "∫cot x = log(sin(x)²)/2. Arctangents that jump where t = tan(x/2) passes through infinity although "
                   "the integrand is finite are rewritten by Rioboo's LogToAtan and Jeffrey and Rich's atan(k tan u) = "
                   "u + atan(a sin 2u/(1 − a cos 2u)): ∫1/(2 + cos x) = (x + 2 atan((√3 − 2) sin x/(1 − (√3 − 2) cos x)))/√3, "
                   "continuous on the whole line. Logarithms of polynomials keep the usual form (log x for 1/x). sec, "
                   "csc, cot (and sech, csch, coth) are integrated through sin and cos and written back with the "
                   "reciprocal heads where shorter.",
                   "Rules: powers and polynomials; rational functions (above); "
                   "polynomials times exponentials, sines and cosines of linear arguments and their products (through "
                   "exponentials, results written back with cos and sin); polynomials times logarithms (by parts); "
                   "derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse "
                   "(x = x(u) for a linear-fractional u).",
                   "Inverse functions, Lambert W and exponentials of inverse functions (open-items plan, maintenance "
                   "queue): an inverse trigonometric or hyperbolic function g(u) times a constant or a rational c with "
                   "a rational antiderivative P integrates by parts, P g(u) - ∫P g'(u) u' (∫x² asech(x), ∫x acoth(x)); "
                   "integrands in productLog(a + b x) or productLog(a xⁿ) through w = W(u), u = w eʷ, with e^(c W(u)) "
                   "written (u/W(u))^c (∫W(x) = x (W + 1/W - 1)); exp(c atanh u), exp(c acosh u), exp(c asinh u) and "
                   "exp(i c atan u) are first written algebraically by exact principal-branch identities "
                   "(exp(c atanh u) = (1 + u)^(c/2) (1 - u)^(-c/2)), and such a result must also match f at complex "
                   "points.",
                   "Elementary integration beyond the rules (plan P7, module `wolfsymb.risch`): Risch-Norman (parallel "
                   "integration over a tower of x, exp, log, tan(x/2) or tan(x), atan: ∫log(x)², ∫x atan(x), ∫sec x, "
                   "∫1/(1 + eˣ)); the transcendental Risch algorithm of Bronstein for towers of exp and log over Q(i)(x), "
                   "trigonometric functions through exp(ix) and back to real form (Hermite reduction, the residue "
                   "criterion with Lazard-Rioboo-Trager logarithms and Rioboo arctangents, limited integration, the Risch "
                   "differential equation). It is a decision procedure in the transcendental case: an indefinite integral "
                   "proved not elementary raises NonElementaryError whose message (and `err.data[\"proof\"]`) states "
                   "the proof, e.g. ∫x^x: y' + (log x + 1) y = 1 has no solution in Q(x, log x). With parameters the proof "
                   "holds for generic values. Then special-function answers (an extended Liouville ansatz): Ei, li, erf, "
                   "erfi, Si, Ci, Shi, Chi, Fresnel S and C, Li₂: ∫eˣ/x = Ei(x), ∫1/log x = li(x), ∫sin(x)/x = Si(x), "
                   "∫log(x)/(1 − x) = Li₂(1 − x), ∫exp(eˣ) = Ei(eˣ). `special=False` allows only elementary answers. "
                   "Algebraic integrands are outside this stage (asin and acosh by parts aside); R(x, √P) with deg P ≤ 4 is "
                   "decided by the torsion test of `algint.pseudoelliptic` (\"not elementary\" there means an elliptic "
                   "integral remains, returned in Legendre form).",
                   "Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit "
                   "is not decided; rootSum terms at ±∞ by their finite parts, log(x − t) taking the branch "
                   "iπ (1 − 2[Im t > 0]) at −∞, so ∫_{−∞}^{∞} 1/(x⁴ + x + 1) = −rootSum(t⁴ + t + 1, −iπ sign(Im t)/(4t³ + 1), t)); "
                   "Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly. A pole of the "
                   "integrand inside the interval is refused (the integral diverges), never integrated over.",
                   "The antiderivative is differentiated and compared with f before it is used; otherwise "
                   "UnsupportedDomainError is raised. The closed forms of the fast classes (polynomial times exp/sin/cos, "
                   "logarithm powers, trigonometric powers, quadratic radicals, inverse functions by parts) are proved "
                   "exactly (W9-3): d/dx F − f is computed in Q(x)(√g₁, …, √p₁, …, i) with exp, sin, cos of rational "
                   "arguments through exp(m(x)), exp(i m(x)) and other heads taken as independent indeterminates; for "
                   "A + B√q both A = B = 0 is checked by polynomial arithmetic, and square-root branches are fixed at a "
                   "sample point where every radicand is positive (the identity then holds on that component of the real "
                   "domain).",
                   "Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through "
                   "`algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of "
                   "R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide.",
                   "Definite integrals beyond antiderivatives (module `wolfsymb.definite`, tried before the antiderivative "
                   "route): contour integration — rational functions over the real line, rational functions times "
                   "cos(kx), sin(kx), exp(ikx) (Jordan's lemma; ∫sin(x)/x, ∫sin²x/x² through indented contours), "
                   "rational functions of sin and cos over a period (z = e^{iθ}), the keyhole contour for x^(a−1) R(x) "
                   "and R(x) logⁿx over (0, ∞); moments of the complete elliptic integrals (∫₀¹ K(k²) dk = 2G); "
                   "hyperlogarithms for rational functions times logarithms and polylogarithms over [0, 1], [a, b] or "
                   "[0, ∞) (`hyperint`: results in multiple zeta values reduced to the Data Mine basis, alternating sums, "
                   "Catalan's G and dilogarithm values). After the antiderivative route: parametric integrals by "
                   "creative telescoping (an ODE in the parameter, solved with initial values: ∫₀^∞ e^(−x²) cos(tx) dx), "
                   "for holonomic integrands — products of a hyperexponential factor and Bessel, Airy, complete elliptic "
                   "or 1F1/2F1/0F1 functions of rational arguments — by Chyzak's algorithm in Koutschan's ansatz form "
                   "(`telescoping.holonomicTelescoping`: a Pfaffian system in (x, t), a telescoper and a certificate by "
                   "exact linear algebra over Q(t)): ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), ∫₀^∞ e^(−ax²) J₀(bx) dx = "
                   "√π e^(−b²/8a) I₀(b²/8a)/(2√a); constants of the ODE from values or limits at a point (Laurent "
                   "coefficients); differentiation under the integral sign, Γ-function and shifted Gaussian integrals; "
                   "∫₀^∞ x^(p−1)/(xⁿ + b) dx = b^(p/n − 1) π/(n sin(pπ/n)) directly. Closed forms tried first (W9-3): "
                   "∫ log(A + Bx)/(C + Dx) over a finite interval as dilogarithms (Lewin 1.2: ∫₀¹ log(1 + x)/x = π²/12, "
                   "∫₀¹ log(x)/(1 − x) = −π²/6), x^m/(xⁿ + c) over (0, ∞) and the real line by the formula above "
                   "(∫₀^∞ 1/(x⁸ + 1) = π/(8 sin(π/8))), other rational functions without parameters by the "
                   "antiderivative at the endpoints (poles inside the interval found by exact real-root isolation), and "
                   "the complete elliptic integrals ∫₀^(π/2) (p + q sin²x)^(∓1/2) and ∫₀¹ (p + q x²)^(∓1/2)/√(1 − x²) "
                   "in Legendre's form K(m), E(m).",
                   "When every method fails, the most specific refusal is reported instead of \"no antiderivative "
                   "found\": a divergence shown by a route (∫₀^∞ e^(−x)/x: \"the integral diverges at 0 … (Euler "
                   "integrals)\"; a pole of order ≥ 2 on the axis), then failed conditions; all refusals are in "
                   "`err.data[\"refusals\"]`.",
                   "Hypergeometric answers (HG-11, `wolfsymb.hypergeom.recognize`): when the elementary and special-function "
                   "stages find nothing, x^α(A + B x^β)^γ is integrated as the incomplete Beta function "
                   "x^(α+1)/(α+1) 2F1(−γ, s; s + 1; −B x^β/A), s = (α + 1)/β, and (a + bx)^p (c + dx)^q through u = a + bx "
                   "(checked by differentiation; R(x, √P) with deg P ≤ 4 stays with the algebraic route). Definite integrals "
                   "after the antiderivative route: Euler integrals ∫ₗᵘ (x − l)^p (u − x)^q (e + fx)^r = Beta·2F1 and, with "
                   "exp(λx) for the linear factor, Beta·1F1; over (0, ∞) x^(ν−1)(β + x)^(−μ)(γ + x)^(−ρ) (G&R 3.197.1, "
                   "Beta·2F1), x^(s−1) e^(−px)(e + cx)^r = Γ(s) U (Laplace type), and the incomplete Beta at the end points. "
                   "Convergence conditions (Re p > −1, Re q > −1, Re ν > 0, …) and the positivity of the linear factors are "
                   "decided at the sample point and returned as the region of a piecewise result; outside the strip the "
                   "formula is refused (the integral diverges there), never used silently.",
                   "An integral that exists only as a Cauchy principal value (simple poles on the real line) is returned "
                   "as that value with the message W_PRINCIPAL. A parameter-free integral that no method closes is "
                   "computed to about 100 digits and matched by an integer relation (PSLQ at 50 digits over small bases "
                   "of π, log 2, ζ(3), ζ(5), G, γ, log π, √2, √3, log(1 + √2), Γ(1/4)²/√π; `definite.identifyIntegral`), "
                   "accepted only when it agrees to 80 digits; it carries the message W_IDENTIFIED (trust \"identified "
                   "(numerical)\", not a proof). `definite.lastMethod()` names the method and trust of the last result of "
                   "these routes. Catalan's constant is the constant `Catalan`.",
                   "Order of the definite routes: Gaussian moments and the elliptic route (Carlson), then residues, moments "
                   "of K and E and hyperlogarithms (parameter-free), then the antiderivative and its limits, then "
                   "hyperlogarithms with parameters, creative telescoping, differentiation under the integral sign, Euler "
                   "(Γ, Beta, hypergeometric) integrals, and last the numerical identification. The guide "
                   "[Integration and summation](../definite-integration.md) shows each with examples."],
          setup=SETUP,
          examples={"Basic examples": ["integrate(sqrt(k*k), x, assumptions='k>=0', report=True)['value']",
                                       "integrate(x * sin(3*x), x)", "integrate((2*x + 3)/(x**2 + 2*x + 5), x)",
                                       "integrate(x**2 * exp(-x), x, 0, oo)"],
                    "Scope": ["integrate(1/(x**4 + 1), x)", "integrate((x**2 + 1)/(x**4 - x**2 + 1), x)",
                              "integrate(1/(x**3 + x + 1), x)",
                              "integrate(sin(x)**2 * cos(x)**3, x)", "integrate(exp(-x) * cos(x), x)",
                              "integrate(diff(A(r), r) / A(r), r)", "integrate(x**2 * exp(-a*x**2), x, -oo, oo)"],
                    "Options": ["integrate(1/sqrt((3 - x)*(2 - x)*(x - 1)), x, 1, Fraction(3, 2))",
                                "integrate(besselK(0, x), x, 0, oo, backend='arb', digits=20)"],
                    "Applications": ["k = symbol('k')\nintegrate(1/sqrt(1 - k**2*sin(x)**2), x)",
                                     "integrate(sqrt(x**2 + x + 1), x)",
                                     "# definite integrals by residues, hyperlogarithms, creative telescoping\n"
                                     "integrate(1/(x**4 + 1), x, -oo, oo)",
                                     "integrate(sin(x)**2/x**2, x, -oo, oo)",
                                     "integrate(1/(2 + cos(x)), x, 0, 2*pi)",
                                     "integrate(log(x)*log(1 - x)/x, x, 0, 1)",
                                     "integrate(hpl(x, 0, 1)**2/x, x, 0, 1)",
                                     "integrate(log(1 + x)/(1 + x**2), x, 0, 1)",
                                     "integrate(exp(-x**2)*cos(t*x), x, 0, oo)",
                                     "integrate(ellipticK(x**2), x, 0, 1)"],
                    "Real and continuous forms": [
                        "integrate(sec(x), x)", "integrate(cot(x), x)", "integrate(1/(2 + cos(x)), x)",
                        "integrate(1/(x**8 + 1), x)", "integrate(1/(x**4 + x + 1), x, -oo, oo)",
                        "integrate(1/(x**8 + 1), x, 0, oo)"],
                    "Holonomic integrands": [
                        "a, b = symbols('a b')\nintegrate(exp(-a*x)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')",
                        "a, b = symbols('a b')\nintegrate(exp(-a*x**2)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')"],
                    "Elementary and special-function answers": [
                        "integrate(log(x)**2, x)", "integrate(1/cos(x)**3, x)", "integrate(exp(x)/(1 + exp(2*x)), x)",
                        "integrate(log(log(x))/x, x)", "integrate(exp(x)/x, x)", "integrate(sin(x)/x, x)",
                        "integrate(log(x)/(1 - x), x)", "integrate(exp(exp(x)), x)",
                        "integrate(log(1 + x)/x, x, 0, 1)", "integrate(1/(x**8 + 1), x, 0, oo)",
                        "integrate(1/sqrt(1 - sin(x)**2/7), x, 0, pi/2)",
                        "# Ei of complex arguments, in the conjugate pair that is real for real x\n"
                        "integrate(exp(x)*sin(x)/x, x)",
                        "# polylogarithms of higher weight\n"
                        "integrate(log(x)**2/(1 - x), x)", "integrate(log(1 + x)**2/x, x)",
                        "integrate(polyLog(2, x)/x, x)",
                        "# trigonometric functions of inverse functions are rewritten algebraically\n"
                        "integrate(sin(atan(x)), x)", "integrate(log(exp(x**2)), x)",
                        "# real=True: log|u| forms\n"
                        "integrate(1/x, x, real=True)"],
                    "Hypergeometric answers": [
                        "integrate(x**Fraction(1, 3) * (1 + x**2)**Fraction(1, 2), x)",
                        "a, b = symbols('a b')\nintegrate(x**a * (1 + x**2)**b, x)",
                        "b, c, z = symbols('b c z')\n"
                        "integrate(x**(b - 1) * (1 - x)**(c - b - 1) * (1 - z*x)**(-a), x, 0, 1, assume='0 < b < c && z < 1')",
                        "# without assumptions the strip of convergence is the region of a piecewise result\n"
                        "integrate(x**(b - 1) * (1 - x)**(c - b - 1) / sqrt(1 - x/3), x, 0, 1)",
                        "integrate(sqrt(x) * exp(-2*x) * (1 + x)**Fraction(1, 3), x, 0, oo)"],
                    "Possible issues": ["# an integral proved not elementary raises NonElementaryError with the proof\n"
                                        "from wolfsymb.errors import NonElementaryError\n"
                                        "try:\n    integrate(x**x, x)\nexcept NonElementaryError as err:\n"
                                        "    print(err.data['proof'])",
                                        "# a principal value is returned with the message W_PRINCIPAL\n"
                                        "integrate(cos(x)/(x - 1), x, -oo, oo)",
                                        "# a numerically identified value carries the message W_IDENTIFIED\n"
                                        "integrate(log(sin(x)), x, 0, pi/2)",
                                        "# a divergent integral: the reason of the method that showed it\n"
                                        "try:\n    integrate(exp(-x)/x, x, 0, oo)\nexcept Exception as err:\n    print(err)"]},
          related=["dsolve", "diff", "limit", "integration.integrate_numeric", "elliptic.definite", "root_sum",
                   "algint.pseudoelliptic", "risch.decide", "residues.residueIntegral", "hyperint.hyperlogIntegrate",
                   "telescoping.holonomicODE", "definite.identifyIntegral", "definite.lastMethod",
                   "summation.closed_sum"],
          guides=G + ["integration"]),
    entry("root_sum", [("root_sum(p, form, t)", "the sum of form over the roots t of the polynomial p, with multiplicity "
                                                 "(t is bound).")],
          module="wolfsymb",
          summary="Sum over the roots of a polynomial (Mathematica's RootSum).",
          returns="An expression: the value when it is decided exactly, else rootSum(p, form, t).",
          conventions=["Mathematica RootSum[Function[t, p], Function[t, form]] (to_mathematica and the reader use "
                       "named variables)", "the roots are counted with multiplicity"],
          details=["A form that is a rational function of t (and at most one other symbol) with rational coefficients "
                   "is summed exactly at once: reduction modulo p and Newton's power sums. Forms free of t give "
                   "deg(p) form; linear p substitutes its root.",
                   "Otherwise rootSum(p, form, t) stays. Its numerical value sums form over all complex roots of p "
                   "(FLINT's certified roots for rational coefficients); its derivative in x is rootSum(p, d form/dx, t) "
                   "(with the motion of the roots when p depends on x), which is again summed exactly when rational, so "
                   "antiderivatives containing rootSum are verified by differentiation.",
                   "t is bound: free_symbols does not list it and substitute does not replace it.",
                   "integrate returns rootSum for logarithmic parts whose roots have no compact radicals, over the "
                   "poles as Mathematica (rootSum(t^3 + t + 1, log(x - t)/(3 t^2 + 1), t)): conjugate poles pair up, "
                   "so the value is real (up to i pi from real poles) and continuous between real poles. A "
                   "Lazard-Rioboo-Trager part rootSum(R, t log S(t, x), t) with deg_x S >= 2 and non-real roots of R "
                   "(complex logarithms with branch jumps) is rewritten over its poles as well. root_sum_explicit writes "
                   "the real form where it exists.",
                   "limit decides rootSum terms at ±∞ (their finite parts and the log|x| parts, which cancel for "
                   "convergent integrals) and at finite points where they are continuous: limit(integrate(1/(x^4 + x + 1), x), "
                   "x, -oo) is rootSum(t^4 + t + 1, -I pi sign(im(t))/(4 t^3 + 1), t)."],
          setup=SETUP,
          examples={"Basic examples": ["root_sum(t**2 + 1, 1/(x - t), t)", "root_sum(t**3 - 2*t + 5, t**2, t)"],
                    "Scope": ["R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)\nR",
                              "R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)\ndiff(R, x)",
                              "R = root_sum(t**3 + t + 1, log(x - t)/(3*t**2 + 1), t)\nevaluate(substitute(R, {x: 2}), backend='arb', digits=20)",
                              "to_mathematica(integrate(1/(x**3 + x + 1), x))",
                              "F = integrate(1/(x**4 + x + 1), x)\nlimit(F, x, oo), limit(F, x, -oo)"]},
          related=["root_sum_explicit", "integrate"], guides=G + ["integration"]),
    entry("root_sum_explicit", [("root_sum_explicit(expr)", "expr with its rootSum terms written explicitly where possible."),
                                ("root_sum_explicit(expr, max_leaves=600)", "explicit forms only up to that leaf count.")],
          module="wolfsymb",
          summary="rootSum terms as explicit logarithms and arctangents (real form) or root values.",
          returns="An expression; rootSum terms without a compact explicit form are kept.",
          options={"max_leaves": "largest leaf count of an explicit form that replaces a rootSum term (default 600); a "
                                 "longer explicit form is not used and the rootSum stays."},
          details=["Factors of p over Q of degree 1 are replaced by their root (exactly equal).",
                   "A form c(t) log(S(t, x)) is converted with Rioboo's algorithm to real logarithms and arctangents of "
                   "polynomials, continuous on the real line, when the roots have radicals (degree ≤ 2, pure cubics, "
                   "quartics splitting over a real quadratic or biquadratic field). This real form has the same "
                   "derivative and differs from the rootSum by a locally constant function."],
          setup=SETUP,
          examples={"Basic examples": ["root_sum_explicit(root_sum(t**3 + 2, log(x - t)/(3*t**2), t))",
                                       "root_sum_explicit(root_sum(t**2 - 2, t*log(x - 2*t), t))"],
                    "Options": ["root_sum_explicit(root_sum(t**4 + 1, t*log(x - t), t), max_leaves=40)"]},
          related=["root_sum", "integrate"], guides=G + ["integration"]),
    entry("dsolve", [("dsolve(eq, y(x))", "the general solution of an ordinary differential equation (eq is an expression = 0 or a pair (lhs, rhs)).")],
          module="wolfsymb",
          summary="Solves an ordinary differential equation (ODE) for y(x): the general solution, with constants C1, C2, ….",
          details=["First order: y' = G(x) (integration), linear (integrating factor), separable; the implicit relation is "
                   "solved for y when it is polynomial in y (factors of degree ≤ 2), a power of a function of y, or a "
                   "combination of logarithms (the constant becomes multiplicative).",
                   "Second order: y missing (a first-order equation for y'), linear with constant coefficients or of "
                   "Euler-Cauchy type (complex roots give real cos/sin forms, double roots x or log x factors), with a "
                   "right-hand side by variation of parameters.",
                   "Hypergeometric equations (HG-11, `wolfsymb.hypergeom.recognize`): Gauss's x(1 − x)y'' + [c − (a + b + 1)x]y' − "
                   "ab y = 0, Kummer's x y'' + (b − x)y' − a y = 0, the 0F1 equation and the generalized θ-form of pFq of any "
                   "order (θ = x d/dx), also after affine and Möbius changes of x (three regular singular points: Riemann's "
                   "P-equation), x → κ x^m, and gauges x^ρ(1 − x)^σ, exp(λx). The answer is a basis in the heads "
                   "hypergeometric2F1, hypergeometric1F1, hypergeometricU, hypergeometric0F1, hypergeometricPFQ (simplified "
                   "where `hyperSimplify` has a closed form). In degenerate cases the second solution is Frobenius-correct: "
                   "the local basis at 1 or ∞, or the solution holomorphic at 1 (it carries the logarithm at 0: "
                   "K(x), K(1 − x) for a = b = 1/2, c = 1), U(a, b, x) for Kummer's equation with integer b, Bessel K or Y "
                   "for 0F1 with integer b. Solutions with heads are checked numerically at points inside |x| < 1; "
                   "conditions at a regular point fix the constants exactly (values of the heads there).",
                   "Systems (core plan C7b): `dsolve([eq1, eq2, ...], [x(t), y(t), ...], conditions...)` solves linear systems with "
                   "constant coefficients, of any order (reduced to the first-order form z' = A z + b(t)), by the exact matrix "
                   "exponential (see `matrix_exp`, `jordan_form`) and variation of constants; forcing terms may be any "
                   "integrable functions of t. Conditions fix the constants; the answer is a list of equations x(t) = .... "
                   "Coefficients depending on t, nonlinear terms and singular leading coefficients raise E_UNSUPPORTED_DOMAIN. "
                   "Solutions with `root` objects are checked numerically (50 digits), the others exactly.",
                   "New classes (core plan C7, `wolfsymb.kovacic` and `wolfsymb.odeclasses`): second-order linear equations with "
                   "rational coefficients by Kovacic's algorithm (Liouvillian solutions: exponentials of rational functions, "
                   "algebraic solutions of the dihedral case, the tetrahedral, octahedral and icosahedral case 3 as 2F1 of Klein's "
                   "rational pullback; the second "
                   "solution by reduction of order, an `integral(f, x)` when it is not closed; Bessel functions of half-integer "
                   "order come out elementary), and first-order Riccati (by linearisation or a known solution), exact equations "
                   "with integrating factors, Bernoulli of any exponent, homogeneous and Clairaut equations. Implicit solutions "
                   "F(x, y) = C1 are returned as equations. See `kovacic`, `riccati`.",
                   "Special functions through the normal form u'' = r u (W7-3): r linear (Airy, after the gauge exp(−∫a/2)), "
                   "r = αX² + δ (Weber's equation: the parabolic cylinder functions D_ν(sX), D_(−ν−1)(i sX) with s⁴ = 4α, "
                   "ν = −δ/s² − 1/2, Mathematica's DSolve pair; see `parabolicCylinderD`), r = A X^m + C/X² (Lommel's generalized "
                   "Bessel equation: √X Z_ν(β X^((m+2)/2))); coefficients rational in exp(λx) by z = exp(λx) (Bessel of exp(x)). "
                   "These solutions get a certified numerical residual check at rational points.",
                   "Polynomial solutions (Hermite, Laguerre, Legendre, Chebyshev, Gegenbauer at integer parameters): the "
                   "second solution y₁ ∫ W/y₁², W = h(x) exp(p(x)), comes from one exact linear system (Risch's algorithm "
                   "for an exponential extension, Bronstein 2005, 6.2: (Q exp(p)/E)' plus an erf/erfi, Ei or logarithmic "
                   "remainder), and Bessel bases of half-integer order are written with the explicit sums of DLMF 10.49 "
                   "(sin, cos or exp); these residuals are checked exactly in Q(x)(√…)[exp, sin, cos, erf, …] "
                   "(`integrate_fast.exact_zero`), numerically only when that test does not apply.",
                   "Integration constants are C1, C2, … (names already in the equation are skipped). Several branches "
                   "are returned as a list. Each solution is substituted into the equation and checked."],
          setup=SETUP,
          examples={"Basic examples": ["dsolve(diff(y(x), x) - y(x), y(x))", "dsolve(diff(y(x), x, 2) + k**2*y(x), y(x))"],
                    "Scope": ["# Schwarzschild's G_tt = 0 is separable:\ndsolve(diff(y(r), r) - y(r)*(1 - y(r))/r, y(r))",
                              "dsolve(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + y(x), y(x))",
                              "# Hermite's equation: a polynomial solution and an erfi second solution\n"
                              "dsolve(diff(y(x), x, 2) - 2*x*diff(y(x), x) + 6*y(x), y(x))",
                              "# half-integer Bessel order: elementary\n"
                              "dsolve(x**2*diff(y(x), x, 2) + 2*x*diff(y(x), x) + (x**2 - 6)*y(x), y(x))",
                              "# resonance: the particular solution grows like x sin(x)\ndsolve(diff(y(x), x, 2) + y(x) - cos(x), y(x))",
                              "dsolve(diff(y(t), t) - sqrt(k/y(t)), y(t))"],
                    "Hypergeometric equations": [
                        "a, b, c = symbols('a b c')\ndsolve(x*(1 - x)*diff(y(x), x, 2) + (c - (a + b + 1)*x)*diff(y(x), x) - a*b*y(x), y(x))",
                        "# Kummer's equation with integer b: the second solution is Tricomi's U\n"
                        "dsolve(x*diff(y(x), x, 2) + (2 - x)*diff(y(x), x) - y(x)/3, y(x))",
                        "# logarithmic case a = b = 1/2, c = 1\ndsolve(x*(1 - x)*diff(y(x), x, 2) + (1 - 2*x)*diff(y(x), x) - y(x)/4, y(x))",
                        "# Legendre's equation of non-integer degree: 2F1 in x^2\n"
                        "dsolve((1 - x**2)*diff(y(x), x, 2) - 2*x*diff(y(x), x) + Fraction(4, 9)*y(x), y(x))",
                        "# third order: 0F2 in x^4/64\ndsolve(diff(y(x), x, 3) - x*y(x), y(x))"],
                    "Special functions": [
                        "# Weber's equation: parabolic cylinder functions, as Mathematica's DSolve\n"
                        "dsolve(diff(y(x), x, 2) + (x**2 + 1)*y(x), y(x))",
                        "dsolve(diff(y(x), x, 2) + diff(y(x), x) + x*y(x), y(x))",
                        "dsolve(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + (4*x**4 - Fraction(4, 9))*y(x), y(x))",
                        "dsolve(diff(y(x), x, 2) + (exp(2*x) - Fraction(1, 9))*y(x), y(x))"]},
          related=["integrate", "power_recurrence", "substitute_function", "hyper_simplify", "kovacic", "riccati"], guides=G),
    entry("power_recurrence", [("power_recurrence(eq, y(x))", "{j: c_j(m)} with L[x^m] = Σ_j c_j(m) x^(m+j) for the linear operator L of the equation.")],
          module="wolfsymb",
          details=["For a linear ODE with Laurent-polynomial coefficients. For y = Σ a_k x^(k+s), the lowest shift gives the "
                   "indicial equation c_jmin(s) = 0, and two shifts give a two-term recurrence for the coefficients "
                   "(the Frobenius method); a recurrence that must terminate gives quantisation conditions."],
          setup=SETUP,
          examples={"Basic examples": ["# Hermite's equation: c_(k+2)/c_k = 2(k - n)/((k+1)(k+2))\n"
                                       "power_recurrence(diff(y(x), x, 2) - 2*x*diff(y(x), x) + 2*k*y(x), y(x))"],
                    "Applications": ["# Bessel's equation of order k: indicial equation m^2 = k^2\n"
                                     "power_recurrence(x**2*diff(y(x), x, 2) + x*diff(y(x), x) + (x**2 - k**2)*y(x), y(x))"]},
          related=["dsolve", "series"], guides=G),
    entry("euler_lagrange", [("euler_lagrange(L, u(x))", "the Euler-Lagrange expression E_u = Σ (−D)^α ∂L/∂u_α (the field equation is E_u = 0)."),
                             ("euler_lagrange(L, [u(x, y), v(x, y)])", "a list, one per field (several independent variables are allowed).")],
          module="wolfsymb",
          details=["Every derivative of the field occurring in L is a jet variable; total derivatives are taken with the chain "
                   "rule. Used for reduced actions (Weyl's method), geodesics and field theories."],
          setup=SETUP,
          examples={"Basic examples": ["euler_lagrange(diff(y(t), t)**2/2 - k*y(t)**2/2, y(t))"],
                    "Applications": ["# geodesics of the flat plane in polar coordinates\n"
                                     "R, P = function('R', 1), function('P', 1)\n"
                                     "euler_lagrange(diff(R(t), t)**2 + R(t)**2*diff(P(t), t)**2, [R(t), P(t)])"]},
          related=["substitute_function", "dsolve"], guides=G),
    entry("substitute_function", [("substitute_function(e, y(x), g)", "e with the function y replaced by g (an expression in x, or a Python callable), derivatives included.")],
          module="wolfsymb",
          details=["`replace` only replaces the subtree y(x); substitute_function also replaces `diff[x](y(x))` and higher "
                   "derivatives by the derivatives of g."],
          setup=SETUP,
          examples={"Basic examples": ["substitute_function(A(r)**2 * diff(A(r), r, 2), A(r), 1 - 2*M/r)",
                                       "substitute_function(diff(y(x), x) + y(x), y(x), lambda s: exp(-s))"]},
          related=["replace", "dsolve"], guides=G),
    entry("power_expand", [("power_expand(e)", "(x y)^p → x^p y^p, (x^a)^p → x^(a p), log(x y) → log x + log y: identities valid for positive quantities.")],
          module="wolfsymb",
          details=["Like Mathematica's PowerExpand. It is not applied automatically (the identities fail for negative "
                   "or complex values); integrate and dsolve use it only as a last resort when checking their results, "
                   "which then holds for positive variables."],
          setup=SETUP,
          examples={"Basic examples": ["power_expand(sqrt(x**2 * k))", "power_expand(log(x * k**2))"]},
          related=["simplify", "dsolve"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'integrate': 'integrate[x : 0 .. 1](x^2)\nintegrate(x exp(x), x)\nintegrate(1/(1 + x^2), x, 0, 1)',
    'dsolve': 'dsolve(diff[x](y(x)) - y(x), y(x))\ndsolve(diff[x, x](y(x)) + y(x), y(x))',
    'power_expand': 'powerExpand(sqrt(x^2))',
    'euler_lagrange': 'eulerLagrange(diff[t](y(t))^2/2 - k y(t)^2/2, y(t))',
    'power_recurrence': 'powerRecurrence(diff[x, x](y(x)) - 2 x diff[x](y(x)) + 2 k y(x), y(x))',
    'root_sum': 'rootSum(t^2 - 3 t + 2, t^3, t)\nintegrate(1/(x^3 + x + 1), x)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'euler_lagrange': ["X, Y = symbols('X Y')\nuf = function('uf', 2)\neuler_lagrange(diff(uf(X, Y), X)**2 + diff(uf(X, Y), Y)**2, uf(X, Y), variables=[X, Y])"],
    'integrate': ["integrate(1/(x**3 + x + 1), x, rational_forms='rootsum')", "integrate(1/(x**4 + 1), x, rational_forms='radicals')",
                  "a, b, c, u = symbols('a b c u')\nintegrate(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, assume='a > b > u > c')",
                  "from wolfsymb.errors import NonElementaryError\ntry:\n    integrate(exp(x**2), x, special=False)\n"
                  "except NonElementaryError as err:\n    print(err.code)"],
    'power_recurrence': ['power_recurrence(diff(y(x), x, 2) + y(x), y(x), m=k)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
