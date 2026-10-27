"""Reference sources: integration, elliptic integrals and their functions (integration plan P0-P6)."""

from build_reference import entry

G = ["integration"]
SETUP = "x, y, t, u, a, b, c, k, m, n, phi = symbols('x y t u a b c k m n phi')\n"

GUIDE = dict(
    name="integration",
    title="Integration, summation and elliptic integrals",
    summary="""
Antiderivatives, definite integrals and sums in closed form, exact where possible and always checked: an
antiderivative is differentiated (or compared with certified quadrature), a definite result is compared with the
numerical integral at sample values of the parameters. Rational functions go through Hermite reduction and
Lazard-Rioboo-Trager (real logarithms and arctangents, or `rootSum`); elementary transcendental integrands through
Risch-Norman and the transcendental Risch algorithm, which proves "not elementary" (NonElementaryError) where no
special-function answer (Ei, li, erf, Si, Ci, Fresnel, Li₂, 2F1) exists. Integrands R(x, sqrt(P)) with P of degree 3
or 4 are reduced by Carlson's method to R_F, R_D, R_J and written in Legendre's F, E, Pi; trigonometric forms such
as 1/sqrt(1 - k^2 sin^2 x) give G&R's F(x, k), E(x, k), Pi(x, n, k); the antiderivative of a quartic without real
roots is real and continuous on the whole line, third kind included, and a radicand with several real intervals gives
a piecewise function. Pseudo-elliptic integrals are decided by the torsion test (`algint.pseudoelliptic`: parameters,
residue fields to degree 12, Q-relations detected). R(x, sqrt(P)) with deg P >= 5 (genus >= 2) is reduced in the
hyperelliptic function field (`hyperelliptic.reduce`): the algebraic part and logarithms of Pell-Abel units come out
explicitly, the remaining basis integrals stay unevaluated `integral` nodes with certified numerics.
Definite integrals also use residues, hyperlogarithms (MZVs), creative
telescoping (hyperexponential and holonomic integrands) and, last, numerical identification by PSLQ (message
W_IDENTIFIED: not a proof). On Gradshteyn-Ryzhik 3.13-3.18 (583 definite entries) and 2.58-2.62 (298 indefinite
entries) all are solved and correct. Sums with symbolic or infinite bounds: polynomial, geometric, rational
(polygamma), hypergeometric terms (summation theorems, Gosper, Zeilberger with Hyper) and multisection.
Conventions: Mathematica's parameter m = k^2 (ellipticF(phi, m)); wolfsymb.elliptic.GR converts from G&R's
modulus k. The guide docs_external/definite-integration.md walks through all routes.
""",
    sections=[
        ("Integration", ["integrate", "integration.integrate_numeric", "root_sum", "root_sum_explicit"]),
        ("Elementary and special-function antiderivatives", ["risch.decide", "risch.risch_integrate", "risch.risch_norman",
                                                              "realform.real_continuous"]),
        ("Elliptic integrals", ["ellipticK", "ellipticF", "ellipticPi", "carlsonRF"]),
        ("Elliptic functions", ["jacobiSN", "weierstrassP"]),
        ("Reduction and conversion", ["elliptic.definite", "elliptic.to_carlson", "elliptic.GR",
                                      "algint.integrate_algebraic", "algint.integrate_trig",
                                      "algint.pseudoelliptic", "hyperelliptic.reduce", "hyperelliptic.numeric_value"]),
        ("Definite integrals: residues and hyperlogarithms", ["residues.residueIntegral", "residues.fourierParts",
                                                              "hyperint.hyperlogIntegrate", "hyperint.iteratedIntegral",
                                                              "hyperint.toHyperlogs", "hyperint.hyperlogValue"]),
        ("Definite integrals: parametric methods", ["telescoping.creativeTelescoping", "telescoping.parametricODE",
                                                    "telescoping.holonomicSystem", "telescoping.holonomicTelescoping",
                                                    "telescoping.holonomicODE", "telescoping.ellipticMoment",
                                                    "besselint.holonomicAntiderivative", "besselint.mellinIntegral"]),
        ("Identification and diagnostics", ["definite.identifyIntegral", "definite.lastMethod",
                                            "definite.dirichletBeta"]),
        ("Sums and products", ["sum", "product", "summation.closed_sum", "summation.closed_product"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, k, a, b, c, u = symbols("x k a b c u")
integrate(1/sqrt(1 - k**2*sin(x)**2), x)                                 # ellipticF(x, k^2)
integrate(sqrt((a - x)/((b - x)*(x - c))), x, c, u, assume="a > b > u > c")  # 2 sqrt(a-c) E(gamma, q)
integrate(1/sqrt(1 - x**3), x, 0, 1)                                     # 4 R_F(...), manifestly real
integrate(sqrt(x**2 + x + 1), x)                                         # elementary
integrate(x/sqrt(x**4 + 10*x**2 - 96*x - 71), x)                        # Chebyshev: log(p + q sqrt(...))/8
integrate(x**2/sqrt(x**4 + x**2 + 1), x)                                 # continuous on the real line
integrate(besselK(0, x), x, 0, oo, backend="arb")                        # certified quadrature: pi/2
integrate(log(x)*log(1 - x)/x, x, 0, 1)                                  # zeta(3), hyperlogarithms
integrate(exp(-x**2)*cos(k*x), x, 0, oo)                                 # creative telescoping
from wolfsymb.summation import closed_sum
n = symbol("n")
closed_sum(1/u**2, u, 1, oo), closed_sum(u*2**u, u, 1, n)               # pi^2/6, (n - 1) 2^(n+1) + 2
```
""",
)

CARLSON = """
- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10 (1995)
  13-26, [arXiv:math/9409227](https://arxiv.org/abs/math/9409227); reduction formulas: NIST DLMF §19.29
  (the third-kind formula 19.29.8 with S_α5 checked numerically), §19.7 (changes of the characteristic of Π).
- Values: Arb (F. Johansson), `acb_elliptic_*`.
"""

ENTRIES = [
    entry("ellipticF", [("ellipticF(phi, m)", "the incomplete elliptic integral of the first kind ∫₀^φ dθ/√(1 − m sin²θ)."),
                        ("ellipticE(phi, m)", "the incomplete integral of the second kind ∫₀^φ √(1 − m sin²θ) dθ (ellipticE(m) is the complete one).")],
          summary="The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².",
          details=["Mathematica's conventions: `EllipticF[φ, m]`, `EllipticE[φ, m]`; G&R's F(φ, k) is "
                   "ellipticF(φ, k²) (`elliptic.GR`).",
                   "Quasi-periodic: F(φ + π|m) = F(φ|m) + 2K(m). Branch points where 1 − m sin²φ = 0.",
                   "Derivatives in φ and m in closed form; values certified by Arb."],
          conventions=["parameter m = k^2, not the modulus k"],
          aliases=["EllipticF"], setup=SETUP,
          examples={"Basic examples": ["evaluate(ellipticF(Fraction(1, 2), Fraction(1, 3)), backend='arb', digits=20)",
                                       "diff(ellipticF(phi, m), phi)", "ellipticF(0, m), ellipticE(phi, 0)"],
                    "Properties and relations": ["integrate(1/sqrt(1 - k**2*sin(x)**2), x)",
                                                 "diff(ellipticE(phi, m), m)"]},
          algorithms=CARLSON, related=["ellipticK", "ellipticPi", "carlsonRF", "elliptic.GR"], guides=G),
    entry("ellipticPi", [("ellipticPi(n, m)", "the complete elliptic integral of the third kind Π(n|m)."),
                         ("ellipticPi(n, phi, m)", "the incomplete integral ∫₀^φ dθ/((1 − n sin²θ)√(1 − m sin²θ)).")],
          summary="The elliptic integral of the third kind Π(n; φ|m).",
          details=["Mathematica: `EllipticPi[n, m]`, `EllipticPi[n, φ, m]`; for real n > 1 the complete integral is the "
                   "Cauchy principal value, as in Mathematica.",
                   "G&R's Π(φ, n, k) is ellipticPi(n, φ, k²) with the same sign of n."],
          conventions=["parameter m = k^2; characteristic n with 1 - n sin^2 in the denominator"],
          aliases=["EllipticPi"], setup=SETUP,
          examples={"Basic examples": ["evaluate(ellipticPi(Fraction(1, 5), Fraction(1, 3)), backend='arb', digits=20)",
                                       "ellipticPi(0, m)", "diff(ellipticPi(n, phi, m), phi)"],
                    "Possible issues": ["# n > 1: the principal value (real), as Mathematica\n"
                                        "evaluate(ellipticPi(2, Fraction(1, 3)), backend='arb', digits=15)"]},
          algorithms=CARLSON, related=["ellipticF", "ellipticK", "carlsonRF"], guides=G),
    entry("carlsonRF", [("carlsonRF(x, y, z)", "Carlson's R_F = ½∫₀^∞ dt/√((t+x)(t+y)(t+z))."),
                        ("carlsonRD(x, y, z)", "R_D(x, y, z) = R_J(x, y, z, z)."),
                        ("carlsonRJ(x, y, z, p)", "R_J = (3/2)∫₀^∞ dt/((t+p)√((t+x)(t+y)(t+z)))."),
                        ("carlsonRC(x, y)", "R_C(x, y) = R_F(x, y, y), elementary."),
                        ("carlsonRG(x, y, z)", "the symmetric integral of the second kind.")],
          summary="Carlson's symmetric elliptic integrals R_F, R_D, R_J, R_C, R_G.",
          details=["Homogeneous (R_F of degree −1/2, R_D and R_J −3/2) and symmetric; the forms definite elliptic "
                   "integrals are reduced to (`elliptic.definite`).",
                   "R_C with y < 0 ≤ x and R_J with p < 0 ≤ x, y, z are Cauchy principal values, as in Mathematica.",
                   "Partial derivatives in every argument (DLMF 19.18)."],
          aliases=["CarlsonRF", "CarlsonRD", "CarlsonRJ", "CarlsonRC", "CarlsonRG"], setup=SETUP,
          examples={"Basic examples": ["evaluate(carlsonRF(1, 2, 3), backend='arb', digits=20)",
                                       "evaluate(carlsonRC(1, 2), backend='arb', digits=20)  # pi/4",
                                       "diff(carlsonRF(x, y, t), x)"],
                    "Properties and relations": ["from wolfsymb.elliptic import to_carlson\nto_carlson(ellipticK(m))"]},
          algorithms=CARLSON, related=["ellipticF", "elliptic.to_carlson", "elliptic.definite"], guides=G),
    entry("jacobiSN", [("jacobiSN(u, m)", "the Jacobi elliptic function sn(u|m)."),
                       ("jacobiCN(u, m)", "cn(u|m)."), ("jacobiDN(u, m)", "dn(u|m)."),
                       ("jacobiAmplitude(u, m)", "am(u|m), the inverse of ellipticF in φ.")],
          summary="Jacobi's elliptic functions sn, cn, dn and the amplitude am, parameter m.",
          details=["Mathematica: `JacobiSN[u, m]` etc. Values from Arb's theta functions with τ = iK(1 − m)/K(m); real "
                   "for real arguments.",
                   "am(u|m) is continuous along real u for real m < 1, else the principal arg of cn + i sn.",
                   "Derivatives in u and m (the m-derivatives through E(am(u|m)|m))."],
          aliases=["JacobiSN", "JacobiCN", "JacobiDN", "JacobiAmplitude"], setup=SETUP,
          examples={"Basic examples": ["evaluate(jacobiSN(Fraction(2, 3), Fraction(1, 3)), backend='arb', digits=20)",
                                       "diff(jacobiSN(u, m), u)"],
                    "Properties and relations": ["diff(jacobiAmplitude(u, m), u)",
                                                 "evaluate(jacobiSN(Fraction(1, 3), Fraction(1, 2))**2 + jacobiCN(Fraction(1, 3), Fraction(1, 2))**2, backend='arb', digits=15)"]},
          related=["ellipticF", "weierstrassP"], guides=G),
    entry("weierstrassP", [("weierstrassP(u, g2, g3)", "Weierstrass's ℘(u; g2, g3)."),
                           ("weierstrassPPrime(u, g2, g3)", "℘'(u), with ℘'² = 4℘³ − g2 ℘ − g3."),
                           ("weierstrassZeta(u, g2, g3)", "ζ(u), ζ' = −℘."), ("weierstrassSigma(u, g2, g3)", "σ(u), σ'/σ = ζ.")],
          summary="Weierstrass's elliptic functions ℘, ℘', ζ, σ for invariants g2, g3.",
          details=["Mathematica: `WeierstrassP[u, {g2, g3}]` (read and written in that form).",
                   "The period lattice comes from Carlson half-periods and is accepted only when Arb's invariants of the "
                   "lattice give back g2, g3; degenerate invariants (g2³ = 27 g3²) raise.",
                   "Derivatives in u in closed form; in g2, g3 derivative heads."],
          aliases=["WeierstrassP", "WeierstrassPPrime", "WeierstrassZeta", "WeierstrassSigma"], setup=SETUP,
          examples={"Basic examples": ["evaluate(weierstrassP(Fraction(1, 2), 2, 3), backend='arb', digits=20)",
                                       "diff(weierstrassZeta(u, a, b), u)", "to_mathematica(weierstrassP(u, a, b))"]},
          related=["jacobiSN", "carlsonRF"], guides=G),
    entry("integration.integrate_numeric", [("integration.integrate_numeric(f, x, a, b, digits=30)",
                                             "the definite integral as a `Ball`, certified by Arb where possible.")],
          module="wolfsymb.integration",
          summary="Numerical definite integral: certified ball arithmetic, else a double-exponential estimate.",
          details=["Arb's `acb_calc_integrate` in analytic mode (branch cuts checked), after substitutions that remove "
                   "endpoint singularities ((x − a)^(−p/q) by s^q) and splitting at kinks and jumps (abs, floor, "
                   "piecewise, min, max); infinite intervals by x = a + (1 − s²)/s², exponential decay by exp-sinh.",
                   "`.certified` is False for a double-exponential estimate (error from successive levels).",
                   "Also `integrate(f, x, a, b, backend=\"arb\")`."],
          setup=SETUP + "from wolfsymb.integration import integrate_numeric\n",
          examples={"Basic examples": ["integrate_numeric(1/sqrt(1 - x**4), x, 0, 1, 25)",
                                       "integrate_numeric(besselK(0, x), x, 0, oo, 20)"],
                    "Scope": ["integrate_numeric(abs(x - Fraction(1, 3)), x, 0, 1, 20)",
                              "integrate_numeric(((x - 2)*(x - 1))**Fraction(-3, 4), x, 2, 3, 20)"]},
          related=["integrate", "evaluate"], guides=G),
    entry("elliptic.definite", [("elliptic.definite(f, x, lo, hi, sample=None, form=\"auto\")",
                                 "∫_lo^hi f dx for f = R(x)/√(cubic or quartic), in Carlson or Legendre form, or None.")],
          module="wolfsymb.elliptic",
          summary="Definite elliptic integrals by Carlson's reduction (the engine behind integrate's elliptic route).",
          details=["The integrand is reduced over Q(parameters), without radicals, to d(G√s) plus basic integrals "
                   "(1, x, x², A_j/q_j over denominator factors prime to s); these are Carlson's formulas (DLMF "
                   "19.29.4-19.29.9, 19.29.15; 19.29.24 for complex roots).",
                   "`sample`: parameter values in the region of validity; they orient the factors. The result holds "
                   "where the factors keep their signs; `conditions=[]` receives that region.",
                   "`form`: \"auto\" (the shorter of Carlson and Legendre), \"legendre\" (F, E, Π, Π moved to the "
                   "characteristic that needs no elementary term), \"carlson\".",
                   "Even integrands by t = x²; fourth roots of quadratics (G&R 3.18); infinite limits by x = r ± 1/u."],
          options={"form": {"type": "str", "default": "auto", "doc": "\"auto\" (the shorter verified form), \"legendre\" "
                                                                     "(F, E, Π) or \"carlson\" (R_F, R_D, R_J, R_C)"},
                   "sample": {"type": "dict", "default": None, "doc": "parameter values inside the region of validity; "
                                                                      "they orient the factors of the radicand"},
                   "conditions": {"type": "list | None", "default": None,
                                  "doc": "a list that receives the region of validity (each oriented factor nonnegative at "
                                         "the finite limits, the poles off the interval, lo < hi); None: not reported"},
                   "signed": {"type": "bool", "default": False,
                              "doc": "True: Carlson's homogeneous forms with explicit odd powers of (hi − lo), valid for hi "
                                     "on either side of lo (used for antiderivatives with a root as base point); False: "
                                     "the ordinary U-forms, valid for lo < hi"}},
          setup=SETUP + "from wolfsymb.elliptic import definite\n",
          examples={"Basic examples": ["definite(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, {a: 3, b: 2, c: 1, u: Fraction(3, 2)}, form='legendre')",
                                       "definite(1/sqrt(1 - x**3), x, 0, 1)"],
                    "Scope": ["definite(1/((5 - x)*sqrt((a - x)*(b - x)*(x - c))), x, c, u, {a: 3, b: 2, c: 1, u: Fraction(3, 2)}, form='legendre')"]},
          algorithms=CARLSON, related=["integrate", "carlsonRF", "elliptic.to_carlson"], guides=G),
    entry("elliptic.to_carlson", [("elliptic.to_carlson(e)", "e with K, E, Π and F, E, Π written in R_F, R_D, R_J.")],
          module="wolfsymb.elliptic",
          summary="Legendre's elliptic integrals rewritten in Carlson's symmetric forms.",
          details=["F(φ|m) = sin φ R_F(cos²φ, 1 − m sin²φ, 1) and the like (DLMF 19.25). A numerical amplitude is first "
                   "reduced to |Re φ| ≤ π/2 by quasi-periodicity; for a symbolic amplitude a piecewise keeps the "
                   "original outside that range."],
          setup=SETUP + "from wolfsymb.elliptic import to_carlson\n",
          examples={"Basic examples": ["to_carlson(ellipticK(m))", "to_carlson(ellipticE(5, Fraction(1, 3)))"]},
          related=["carlsonRF", "ellipticF"], guides=G),
    entry("elliptic.GR", [("elliptic.GR.F(phi, k), GR.E(phi, k), GR.Pi(phi, n, k), GR.K(k), GR.Ec(k), GR.D(phi, k)",
                           "Gradshteyn-Ryzhik's elliptic integrals (modulus k) as WolfSymb expressions (parameter k²).")],
          module="wolfsymb.elliptic",
          summary="Gradshteyn-Ryzhik's modulus conventions: F(φ, k) = ellipticF(φ, k²), Π(φ, n, k) = ellipticPi(n, φ, k²).",
          details=["G&R 8.111: Π(φ, n, k) has 1 − n sin²α in the denominator (the same sign as Mathematica); "
                   "D(φ, k) = (F − E)/k²; `Ec` is the complete E(k)."],
          setup=SETUP + "from wolfsymb.elliptic import GR\n",
          examples={"Basic examples": ["GR.F(phi, k)", "GR.Pi(phi, n, k)", "GR.D(phi, k)"]},
          related=["ellipticF", "ellipticPi"], guides=G),
    entry("algint.integrate_algebraic", [("algint.integrate_algebraic(f, x, sample)",
                                          "an antiderivative of a sum of R(x)·√P terms (deg P ≤ 4), valid around the sample.")],
          module="wolfsymb.algint",
          summary="Indefinite integrals of algebraic functions R(x, √P): elementary, or with elliptic integrals.",
          details=["By the degree of the radicand: rational; √(a + bx) made rational; quadratic: elementary (log, "
                   "asin); cubic and quartic: the algebraic part G√s plus the basis part integrated from the nearest "
                   "root (a boundary of the region, so the antiderivative holds on all of it).",
                   "Third-kind parts with rational coefficients go through the torsion test (`algint.pseudoelliptic`): "
                   "a torsion residue divisor gives logarithms (or arctangents) of algebraic functions instead of Π.",
                   "Quartics without real roots: forms continuous on the whole real line (Legendre's substitution "
                   "through the common harmonic pair of the two root pairs; F(2 atan(x/b)|m), E(2 atan(x/b)|m) for "
                   "even quartics, G&R 3.165). With a third-kind part (real poles or a residue at infinity: "
                   "1/((x − 2)√(x⁴ + 1)), x/√(x⁴ + x³ + x² + x + 1)) the Weierstrass model of the curve is used: "
                   "Z = √s/λ + q(x), V = (4x + b) Z + r₁, dx/√s = (2/λ) dZ/V, a Hermite reduction on V² = 8(Z−e₁)(Z−e₂)(Z−e₃), "
                   "and ∫dZ/((Z − Z₀)V) = (Π(n, φ|m) − F(φ|m))/((Z₀ − e₃)k) with the amplitude "
                   "φ = acos(−V/((Z − e₃)√(8(Z − e₂)))) ∈ (0, π), continuous in x. A pole on the real loop (n > 1) "
                   "uses Cauchy's principal value by DLMF 19.7.9 (Π(m/n) and a logarithm, no complex Π); the "
                   "elementary part is written with log|u|. The result is real and continuous on every interval "
                   "between the poles.",
                   "Several real intervals (the radicand's real roots and the poles split the line): the formula of "
                   "the sample holds on its own interval; the other intervals are tried with it (certified "
                   "quadrature on a grid) and integrated at their own sample points when it fails, giving a "
                   "`piecewise` function (an interval without a closed form gets the unevaluated `integral` from "
                   "its sample point). Boundaries: rational roots and surds (factors of degree ≥ 3 with real roots "
                   "keep the single interval of the sample).",
                   "Degree ≥ 5 (genus ≥ 2): the Hermite reduction of `hyperelliptic.reduce`; the elementary part G√P "
                   "and logarithms of Pell-Abel units are explicit, the remaining classes (x^i dx/√P, simple poles) are "
                   "`integral(f(t), t, x0, x)` nodes from the sample point, evaluated with `hyperelliptic.numeric_value`.",
                   "Odd integrands with even radicands by u = x² (pseudo-elliptic cases become elementary); even ones "
                   "from 0 as odd functions (F(asin x|m), E(asin x|m), x·R_F(...)), valid on both sides of 0.",
                   "`sample`: a value of x (and of the parameters) inside the interval wanted. Used by `integrate(f, x)` "
                   "when its rules give nothing."],
          setup=SETUP + "from wolfsymb.algint import integrate_algebraic\n",
          examples={"Basic examples": ["integrate_algebraic(sqrt(x**2 + x + 1), x, {x: Fraction(1, 3)})",
                                       "integrate_algebraic(1/sqrt((1 - x**2)*(1 - k**2*x**2)), x, {x: Fraction(1, 3), k: Fraction(1, 2)})",
                                       "integrate_algebraic(x/sqrt(1 - x**4), x, {x: Fraction(1, 3)})"]},
          related=["integrate", "algint.integrate_trig", "elliptic.definite"], guides=G),
    entry("algint.integrate_trig", [("algint.integrate_trig(f, x, sample, interval=None)",
                                     "an antiderivative of an algebraic function of sin, cos (tan, …) of c·x.")],
          module="wolfsymb.algint",
          summary="Trigonometric-algebraic integrands by t = sin, cos, tan or tan(x/2), back in G&R's F(x, k), E(x, k).",
          details=["The substitution with the shortest result; branches chosen at the sample; back-substitution with "
                   "asin(sin x) → x on the interval. a + b sin x + c cos x under a root: the phase shift to a + R sin y.",
                   "`interval`: only substitutions monotone on all of it. The antiderivative holds on the interval of "
                   "monotonicity around the sample."],
          options={"interval": {"type": "(lo, hi) | None", "default": None,
                                "doc": "require a substitution valid on this whole interval of x"}},
          setup=SETUP + "from wolfsymb.algint import integrate_trig\n",
          examples={"Basic examples": ["integrate_trig(1/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)})",
                                       "integrate_trig(sin(x)**2/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)})"],
                    "Scope": ["integrate_trig(1/sqrt(a + b*sin(x) + c*cos(x)), x, {a: 2, b: 1, c: 1, x: Fraction(-3, 4)})"]},
          related=["algint.integrate_algebraic", "integrate"], guides=G),
    entry("algint.pseudoelliptic", [("algint.pseudoelliptic(f, x, sample=None)",
                                     "the pseudo-elliptic decision for ∫ R(x, √P) dx, deg P = 3 or 4: elementary or not, "
                                     "the torsion orders, an antiderivative.")],
          module="wolfsymb.algint",
          summary="Decides whether an integral of R(x, √P) (deg P = 3, 4, rational coefficients) is elementary.",
          details=["After the algebraic Hermite reduction the third-kind part's residues are grouped into classes of "
                   "Q-proportional values; each class gives a divisor D = Σ eᵢ([uᵢ, vᵢ] − [uᵢ, −vᵢ]) in Mumford's "
                   "form over Q(θ). The integral is elementary iff every D is torsion on the elliptic curve "
                   "y² = P and the remainder after the logarithms is exact (Abel, Chebyshev, Risch, Trager).",
                   "Torsion: the order of D modulo several good primes (points of a Weierstrass model over F_p, the "
                   "group law); different orders prove infinite order. With an order n, f = (a + b√P)/∏uᵢ^(n|eᵢ|) "
                   "with div f = nD is found by linear algebra over Q(θ) (none: not torsion), and the answer is "
                   "(θ/n) log f, written as a real log or arctangent.",
                   "Returns {\"elementary\": True | False | None, \"orders\": [...], \"antiderivative\": F, "
                   "\"conditions\": [...], \"special\": [...]}; None means not decided (more than one parameter, "
                   "several residue classes with a parameter, residue fields beyond degree 12, a Q-linear relation "
                   "between the residues of different classes or among the conjugates of one, detected by PSLQ).",
                   "One parameter t (Euler's (x² − 1)/((x² + 1)√(x⁴ + a x² + 1)), Kubert's torsion families "
                   "in Tate's normal form): the test runs at 16 rational values of t, θ, the order n and the function "
                   "a + b y (b monic) are fitted as rational functions of t from the values, and the antiderivative "
                   "is certified exactly over Q(t) (the remainder after the logarithms must reduce to d(G y)). A "
                   "divisor of infinite order at two specialisations proves \"not elementary for generic t\" "
                   "(specialisation preserves torsion). `conditions`: polynomials in t that must not vanish; "
                   "`special`: when a first-kind remainder is left for generic t, its numerators: the roots in t "
                   "are the pseudo-elliptic members (Kubert N = 5: dx/(x y) is elementary exactly at t = 3).",
                   "Residue fields of degree > 2 (up to 12) give a `rootSum` over the roots of the residue polynomial, "
                   "valid on the interval around the sample where no logarithm crosses its cut.",
                   "`sample`: a value of x (and of the parameters) for the region of the antiderivative; by default "
                   "the one `integrate` picks."],
          options={"sample": {"type": "dict | None", "default": None,
                              "doc": "values of x and of the parameters inside the interval wanted"}},
          setup=SETUP + "from wolfsymb.algint import pseudoelliptic\n",
          examples={"Basic examples": ["pseudoelliptic(x/sqrt(x**4 + 10*x**2 - 96*x - 71), x)",
                                       "pseudoelliptic((x**2 - 1)/((x**2 + 1)*sqrt(x**4 + 1)), x)"],
                    "Scope": ["pseudoelliptic(1/((x - 2)*sqrt(x**3 + 1)), x)['orders']",
                              "pseudoelliptic(x**2/sqrt(x**4 + x + 1), x)['elementary']"]},
          algorithms="""
- P. L. Chebyshev, "Sur l'intégration des différentielles qui contiennent une racine carrée d'un polynome du
  troisième ou du quatrième degré", J. Math. Pures Appl. 2 (1857) 1-42.
- J. H. Davenport, On the Integration of Algebraic Functions, LNCS 102, Springer 1981; B. M. Trager, PhD thesis,
  MIT 1984; M. Bronstein, Symbolic Integration I, Springer 2005 (the algebraic case).
- Torsion of reductions: J. H. Silverman, The Arithmetic of Elliptic Curves, VII.3.
""",
          related=["algint.integrate_algebraic", "integrate"], guides=G),
    entry("hyperelliptic.reduce", [("hyperelliptic.reduce(R, s, x)",
                                    "(G, B, extras): R/√s = d(G√s) + Σ B[i] x^i/√s + Σ A_j/q_j/√s, deg s ≥ 5.")],
          module="wolfsymb.hyperelliptic",
          summary="Hermite reduction in the hyperelliptic function field y² = s(x) (genus ≥ 2) over Q(parameters).",
          details=["The unknowns are the coefficients of G (denominators the poles of R, one order lower), of the basis "
                   "x^i, i < deg s − 1 (i < g holomorphic, g ≤ i < 2g second kind, i = 2g the third kind at the two "
                   "points at infinity for even degree) and of the numerators of the simple poles prime to s; "
                   "exact linear algebra, the identity is checked. G√s is therefore always a correct closed-form part; "
                   "`integrate` returns it with the remaining classes as unevaluated "
                   "`integral(f, t, x0, x)` nodes (x0 the sample point), except when the class is a multiple of the "
                   "logarithmic differential d log(A + B√s) of a Pell-Abel unit (A² − B²s constant, found by the "
                   "continued fraction of √s in Q((1/x))), which is returned as a logarithm.",
                   "Odd parts of an even radicand are integrated through u = x² (genus 1 for deg 6)."],
          setup=SETUP + "from wolfsymb import hyperelliptic\n",
          examples={"Basic examples": ["hyperelliptic.reduce(x**9, x**6 + x + 1, x)",
                                       "integrate(diff(sqrt(x**5 + x + 1)/(x**2 + 1), x), x)",
                                       "integrate((8*x**2 + 4)/sqrt((x**2 + 1)*(x**4 + x**2 + 2)), x)  # 2 log(A + x √s)"],
                    "Scope": ["integrate(1/sqrt(x**5 + x + 1), x)"]},
          related=["integrate", "algint.integrate_algebraic", "hyperelliptic.numeric_value"], guides=G),
    entry("hyperelliptic.numeric_value", [("hyperelliptic.numeric_value(F, x, point, digits=20, params=None)",
                                           "(value, radius): F with `integral` nodes at a real point.")],
          module="wolfsymb.hyperelliptic",
          summary="The value of an antiderivative with unevaluated `integral` nodes, by certified quadrature.",
          details=["Each node is a certified quadrature (`integration.integrate_numeric`), replaced by an exact decimal "
                   "midpoint; the rest is evaluated with Arb and the quadrature radii are carried through the "
                   "coefficients, so `radius` bounds the error of `value`."],
          setup=SETUP + "from wolfsymb import hyperelliptic\nF = integrate(1/sqrt(x**5 + x + 1), x)\n",
          examples={"Basic examples": ["hyperelliptic.numeric_value(F, x, Fraction(3, 2))"],
                    "Options": ["hyperelliptic.numeric_value(F, x, Fraction(3, 2), digits=30, params={})"]},
          related=["hyperelliptic.reduce", "integrate"], guides=G),
]


# ---------------------------------------------------------------- definite methods, Risch, real forms (plan P7, P8)

TRUST_DEF = ("unverified by itself: `integrate(f, x, a, b)` calls it and compares the value with the numerical integral "
             "before returning it")

ENTRIES += [
    entry("residues.residueIntegral", [("residues.residueIntegral(f, x, a, b, assume=None)",
                                        "the value of ∫_a^b f dx by contour integration, or None when the method does "
                                        "not apply.")],
          module="wolfsymb.residues",
          summary="Definite integrals by residues: real line, Fourier type, keyhole and periodic integrands.",
          details=["Rational R(x) over (−∞, ∞): residues in the upper half plane. R(x) cos(kx), R(x) sin(kx), R(x) e^{ikx}: "
                   "Jordan's lemma, each exponential closed in its own half plane (`residues.fourierParts` splits f). "
                   "Even integrands over (0, ∞): half of the real line (∫₀^∞ sin x/x = π/2).",
                   "Poles on the real axis: the average of the contours just above and just below the axis; simple poles give "
                   "the Cauchy principal value (integrate adds the message W_PRINCIPAL), a pole of order ≥ 2 is refused (the "
                   "integral diverges and has no principal value).",
                   "Keyhole contour on (0, ∞): x^(a−1) R(x) for non-integer a (π/sin(πa) Σ Res (−z)^(a−1) R) and R(x) logⁿx "
                   "(residues of R(z) log(−z)ⁿ⁺¹); c x^p/(xⁿ + b) directly (G&R 3.241.2). Rational functions of sin t, cos t "
                   "over a period: z = e^{it}, residues inside the unit circle.",
                   "Roots must be expressible in radicals (factors over Q(i) of degree ≤ 2, binomials, biquadratics). A root "
                   "that depends on parameters is placed in its half plane at the sample point from `assume`.",
                   "Finite intervals: rational × cos/sin/exp(ikx) is split into partial fractions; each pole gives Ei(ik(x − c)) or "
                   "−E₁(−ik(x − c)) of complex arguments, the branch chosen by the half plane of the pole so that the "
                   "antiderivative is continuous on [a, b] (a pole inside is refused).",
                   "Usually called through `integrate(f, x, a, b)`; the value returned here is not yet verified."],
          options={"assume": "region of the parameters (as for `integrate`): its sample point decides on which side of "
                             "the contour a parameter-dependent pole lies"},
          trust=TRUST_DEF,
          setup=SETUP + "from wolfsymb.residues import residueIntegral\n",
          examples={"Basic examples": ["residueIntegral(1/(x**4 + 1), x, -oo, oo)",
                                       "residueIntegral(x**Fraction(-1, 2)/(1 + x), x, 0, oo)",
                                       "residueIntegral(1/(2 + cos(t)), t, 0, 2*pi)"],
                    "Scope": ["residueIntegral(cos(x)/(1 + x**2), x, 0, 1)  # finite interval: Ei of complex arguments",
                              "residueIntegral(x*sin(x)/(x**2 + x + 1), x, -1, 2)"],
                    "Options": ["residueIntegral(cos(a*x)/(1 + x**2), x, -oo, oo, assume='a > 0')"],
                    "Properties and relations": ["# integrate uses it and verifies the value; lastMethod names the route\n"
                                                 "from wolfsymb.definite import lastMethod\n"
                                                 "integrate(cos(x)/(1 + x**2), x, -oo, oo), lastMethod()['method']"]},
          related=["integrate", "residues.fourierParts", "residue", "definite.lastMethod"], guides=G),
    entry("residues.fourierParts", [("residues.fourierParts(f, x)", "{k: R_k} with f = Σ R_k(x) e^{ikx} (R_k rational in "
                                                                     "x, k free of x), or None.")],
          module="wolfsymb.residues",
          summary="Splits an integrand into rational functions times exponentials e^{ikx} (the Fourier parts).",
          details=["cos(kx) and sin(kx) are written through e^{±ikx}; each part is closed in the half plane where its "
                   "exponential decays (Jordan's lemma) by `residues.residueIntegral`."],
          setup=SETUP + "from wolfsymb.residues import fourierParts\n",
          examples={"Basic examples": ["fourierParts(cos(x)/(1 + x**2), x)", "fourierParts(x*sin(2*x)/(x**2 + 4), x)"]},
          related=["residues.residueIntegral", "trig_to_exp"], guides=G),

    entry("hyperint.hyperlogIntegrate", [("hyperint.hyperlogIntegrate(f, x)", "∫₀¹ f dx by hyperlogarithms."),
                                         ("hyperint.hyperlogIntegrate(f, x, a, b, sample=None)",
                                          "∫_a^b f dx (b may be oo), exact and not simplified; raises "
                                          "`hyperint.NotReducible` when f is not linearly reducible here.")],
          module="wolfsymb.hyperint",
          summary="Definite integrals of rational functions times logarithms and polylogarithms, in MZVs and related constants.",
          details=["The integrand is written as Σ R(x) G(w; x) with hyperlogarithms G (`hyperint.toHyperlogs`); log, "
                   "`hpl`, `mpl`, `polyLog`, atan and asin are accepted. The primitive is computed in the shuffle algebra; "
                   "the value is the shuffle-regularised value at b minus the value at a. Intervals [0, 1], [a, b] and "
                   "[0, ∞).",
                   "Constants: multiple zeta values and alternating sums reduced to the Data Mine basis (`zeta_reduce`), "
                   "Dirichlet β values (Catalan's G), dilogarithms at points of Q(i) such as (1 ± i)/2, else mpl(1, …). "
                   "`integrate` simplifies the result and, when it still contains mpl(1, …), may replace it by a numerically "
                   "identified simpler form (W_IDENTIFIED, the exact form kept in the message data).",
                   "Square roots are removed when they are perfect squares or by one of the substitutions for √(1 − t²), √t, "
                   "√(1 − t), √(t(1 − t)). Letters outside the radicals (an irreducible cubic denominator) raise NotReducible."],
          options={"sample": "values of the parameters (for parametric integrands): they decide the branches and the "
                             "signs of letters; None: parameter-free"},
          trust=TRUST_DEF,
          setup=SETUP + "from wolfsymb.hyperint import hyperlogIntegrate\n",
          examples={"Basic examples": ["hyperlogIntegrate(log(x)*log(1 - x)/x, x)",
                                       "hyperlogIntegrate(log(x)**2/(1 + x**2), x, 0, oo)",
                                       "simplify(hyperlogIntegrate(log(1 + x)/(1 + x**2), x, 0, 1))"],
                    "Options": ["hyperlogIntegrate(log(x)*log(1 - x)/x, x, 0, 1, sample=None)"],
                    "Properties and relations": ["# through integrate (simplified and verified)\n"
                                                 "integrate(hpl(x, 0, 1)**2/x, x, 0, 1)", "integrate(atan(x)/x, x, 0, 1)"]},
          algorithms="""
- E. Panzer, "Algorithms for the symbolic integration of hyperlogarithms with applications to Feynman integrals",
  Comput. Phys. Commun. 188 (2015) 148-166, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385) (linear reducibility,
  regularised values).
- F. Brown, "The massless higher-loop two-point function", Commun. Math. Phys. 287 (2009) 925-958.
- MZV reduction: the Data Mine basis (J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren, 2010).
""",
          related=["hyperint.iteratedIntegral", "hyperint.toHyperlogs", "hyperint.hyperlogValue", "mpl", "hpl",
                   "zeta_reduce", "integrate"], guides=G),
    entry("hyperint.iteratedIntegral", [("hyperint.iteratedIntegral(f, [(x1, lo1, hi1), (x2, lo2, hi2), ...])",
                                         "the multiple integral, innermost variable first (each range a pair of numbers "
                                         "or oo).")],
          module="wolfsymb.hyperint",
          summary="Multiple (iterated) integrals, one variable at a time, with hyperlogarithms for the parametric steps.",
          details=["Inner integrals are taken with the outer variables as parameters inside their ranges, by `integrate` "
                   "(hyperlogarithms for the parametric steps); Feynman-parameter-type integrals give MZVs: "
                   "∫∫∫ dx dy dz/(1 − xyz) = ζ(3)."],
          options={"simplify_steps": "True (default): each intermediate integral is simplified before the next "
                                     "integration (smaller expressions); False: the raw hyperlogarithm results are passed on"},
          setup=SETUP + "z = symbol('z')\nfrom wolfsymb.hyperint import iteratedIntegral\n",
          examples={"Basic examples": ["iteratedIntegral(1/(1 - x*y*z), [(z, 0, 1), (y, 0, 1), (x, 0, 1)])"],
                    "Options": ["iteratedIntegral(1/(1 - x*y), [(y, 0, 1), (x, 0, 1)], simplify_steps=False)"]},
          related=["hyperint.hyperlogIntegrate", "integrate", "zeta"], guides=G),
    entry("hyperint.toHyperlogs", [("hyperint.toHyperlogs(f, x, sample=None)",
                                    "f on (0, 1) as {word: rational coefficient} meaning Σ R(x) G(word; x).")],
          module="wolfsymb.hyperint",
          summary="An integrand written in hyperlogarithms G(w; x) with rational coefficients.",
          details=["Words are tuples of letters (singularities of the integrand): log(1 − x) = G(1; x), log x = G(0; x), "
                   "products by the shuffle product. Raises `hyperint.NotReducible` when a letter cannot be found."],
          options={"sample": "parameter values that decide branches and signs (None: parameter-free)"},
          setup=SETUP + "from wolfsymb.hyperint import toHyperlogs\n",
          examples={"Basic examples": ["toHyperlogs(log(1 - x)/x, x)", "toHyperlogs(log(x)*log(1 - x)/x, x)"],
                    "Options": ["toHyperlogs(log(1 + x)/(1 + x), x, sample=None)"]},
          related=["hyperint.hyperlogIntegrate", "hyperint.hyperlogValue", "mpl"], guides=G),
    entry("hyperint.hyperlogValue", [("hyperint.hyperlogValue(word)",
                                      "the shuffle-regularised value G(word; 1) as an exact expression.")],
          module="wolfsymb.hyperint",
          summary="The regularised value of a hyperlogarithm at 1 (G(0; 1) = G(1; 1) = 0) in MZVs and related constants.",
          details=["Words over the letters 0 and 1 give multiple zeta values (G(0, 0, 1; 1) = −ζ(3)); letters −1 give "
                   "alternating sums; other letters dilogarithm values or mpl(1, …)."],
          setup=SETUP + "from wolfsymb.hyperint import hyperlogValue\n",
          examples={"Basic examples": ["hyperlogValue((0, 0, 1))", "hyperlogValue((0, 1))", "hyperlogValue((0, -1))"]},
          related=["hyperint.toHyperlogs", "mpl", "mzv"], guides=G),

    entry("telescoping.creativeTelescoping", [("telescoping.creativeTelescoping(f, x, t, maxorder=3, maxdegree=8)",
                                               "(coefficients [c_0, ..., c_r], certificate G) with Σ c_j(t) D_tʲ f = D_x G "
                                               "for a hyperexponential f(x, t), or None.")],
          module="wolfsymb.telescoping",
          summary="Almkvist-Zeilberger creative telescoping for hyperexponential integrands.",
          details=["f is hyperexponential in x and t (f_x/f and f_t/f rational: exponentials of rational functions times "
                   "rational powers). The telescoper of smallest order is found by an ansatz and an exact linear solve "
                   "over Q(t). Integrating Σ c_j D_tʲ f = D_x G over (a, b) gives an ODE for F(t) = ∫_a^b f dx "
                   "(`telescoping.parametricODE`), which integrate solves with `dsolve`.",
                   "cos(tx) is not hyperexponential: write it through exp(± I t x) (integrate does this itself)."],
          options={"maxorder": "largest order r of the telescoper tried (default 3)",
                   "maxdegree": "largest degree in x of the certificate ansatz (default 8)"},
          setup=SETUP + "from wolfsymb.telescoping import creativeTelescoping\n",
          examples={"Basic examples": ["creativeTelescoping(exp(-t*x**2), x, t)",
                                       "creativeTelescoping(exp(-x**2 + I*t*x), x, t)"],
                    "Options": ["creativeTelescoping(exp(-x - t**2/x)/sqrt(x), x, t, maxorder=2, maxdegree=4)"]},
          algorithms="""
- G. Almkvist, D. Zeilberger, "The method of differentiating under the integral sign", J. Symbolic Comput. 10
  (1990) 571-591.
""",
          related=["telescoping.parametricODE", "telescoping.holonomicTelescoping", "integrate", "dsolve"], guides=G),
    entry("telescoping.parametricODE", [("telescoping.parametricODE(f, x, a, b, t, assume=None, sample=None)",
                                         "the linear ODE Σ c_j F⁽ʲ⁾(t) = h(t) satisfied by F(t) = ∫_a^b f dx, or None.")],
          module="wolfsymb.telescoping",
          summary="The differential equation in a parameter satisfied by a definite integral (creative telescoping).",
          details=["Returns {\"operator\": [c_0, ..., c_r], \"inhomogeneity\": h(t), \"certificate\": G, \"equation\": "
                   "an expression in y(t)}; h is the boundary term [G]_a^b. Useful when integrate cannot fix the "
                   "constants of the ODE itself (the Legendre ODE of K(m) is returned this way)."],
          options={"assume": "region of the parameters (as for `integrate`), used for the boundary terms",
                   "sample": "explicit sample values of the parameters inside the region (instead of those from assume)"},
          setup=SETUP + "from wolfsymb.telescoping import parametricODE\n",
          examples={"Basic examples": ["parametricODE(exp(-t*x**2), x, 0, oo, t)['equation']",
                                       "parametricODE(exp(-x**2 + I*t*x), x, 0, oo, t)['equation']"],
                    "Options": ["parametricODE(exp(-x - t**2/x)/sqrt(x), x, 0, oo, t, assume='t > 0', sample={t: 1})['equation']"],
                    "Properties and relations": ["integrate(exp(-x**2)*cos(t*x), x, 0, oo)"]},
          related=["telescoping.creativeTelescoping", "telescoping.holonomicODE", "dsolve", "integrate"], guides=G),
    entry("telescoping.holonomicSystem", [("telescoping.holonomicSystem(f, x, t)",
                                           "(F, A, B): a vector F with F[0] = f, ∂ₓF = A F, ∂ₜF = B F, or None.")],
          module="wolfsymb.telescoping",
          summary="The Pfaffian system of a holonomic integrand (hyperexponential factor times special functions).",
          details=["Accepted: a hyperexponential factor times Bessel J, Y, I, K, Airy, complete elliptic K, E, legendreP, "
                   "legendreQ, sin, cos, sinh, cosh or 0F1, 1F1, 2F1 functions of rational arguments (integer powers up to 3). Each special factor contributes the "
                   "vector (g(u), g′(u)) of its second-order ODE; products are Kronecker sums. The matrices A, B have "
                   "entries rational in x, t and the parameters."],
          setup=SETUP + "from wolfsymb.telescoping import holonomicSystem\n",
          examples={"Basic examples": ["holonomicSystem(exp(-t*x)*besselJ(0, x), x, t)"]},
          related=["telescoping.holonomicTelescoping", "telescoping.holonomicODE"], guides=G),
    entry("telescoping.holonomicTelescoping", [("telescoping.holonomicTelescoping(f, x, t, maxorder=3, maxdegree=6)",
                                                "(coefficients [c_0, ..., c_r], certificate Q) with Σ c_j D_tʲ f = D_x Q "
                                                "for a holonomic f(x, t), or None.")],
          module="wolfsymb.telescoping",
          summary="Creative telescoping for holonomic integrands (Chyzak's algorithm in Koutschan's ansatz form).",
          details=["The integrand is the first component of a vector with a Pfaffian system (`telescoping.holonomicSystem`). "
                   "A telescoper Σ c_j(t) D_tʲ and a certificate Q = q·F with Σ c_j v_j = ∂ₓq + q A (v_j the coordinates of "
                   "D_tʲ f) are found by exact linear algebra over Q(t, parameters), of the smallest order found.",
                   "Used by `integrate` for G&R 6.61x-type integrals: ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), "
                   "∫₀^∞ e^(−ax²) J₀(bx) dx = √π e^(−b²/8a) I₀(b²/8a)/(2√a), ∫₀^∞ e^(−ax) J₀(bx)² dx = 2K(−4b²/a²)/(πa)."],
          options={"maxorder": "largest order r of the telescoper tried (default 3)",
                   "maxdegree": "largest degree of the certificate ansatz in x (default 6)"},
          setup=SETUP + "from wolfsymb.telescoping import holonomicTelescoping\n",
          examples={"Basic examples": ["holonomicTelescoping(exp(-t*x)*besselJ(0, x), x, t)[0]"],
                    "Options": ["holonomicTelescoping(exp(-t*x)*besselJ(0, x), x, t, maxorder=2, maxdegree=4)[0]"]},
          algorithms="""
- F. Chyzak, "An extension of Zeilberger's fast algorithm to general holonomic functions", Discrete Math. 217
  (2000) 115-134.
- C. Koutschan, "A fast approach to creative telescoping", Math. Comput. Sci. 4 (2010) 259-266.
""",
          related=["telescoping.holonomicSystem", "telescoping.holonomicODE", "telescoping.creativeTelescoping",
                   "integrate"], guides=G),
    entry("telescoping.holonomicODE", [("telescoping.holonomicODE(f, x, a, b, t, assume=None)",
                                        "the ODE of F(t) = ∫_a^b f dx for a holonomic integrand, or None.")],
          module="wolfsymb.telescoping",
          summary="The parameter ODE of a definite integral of a holonomic integrand (Bessel, Airy, K, E, pFq kernels).",
          details=["Returns {\"operator\", \"inhomogeneity\", \"certificate\", \"equation\"} as `telescoping.parametricODE`. "
                   "integrate solves the ODE with `dsolve` and fixes its constants from values of the integral at a point "
                   "or from limits there (Laurent coefficients of the basis must reproduce the value)."],
          options={"assume": "region of the parameters, used for the boundary terms [Q]_a^b"},
          setup=SETUP + "from wolfsymb.telescoping import holonomicODE\n",
          examples={"Basic examples": ["holonomicODE(exp(-t*x)*besselJ(0, x), x, 0, oo, t)['equation']"],
                    "Options": ["holonomicODE(exp(-t*x)*besselJ(0, x), x, 0, oo, t, assume='t > 0')['equation']"],
                    "Properties and relations": ["integrate(exp(-a*x)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')"]},
          related=["telescoping.holonomicTelescoping", "telescoping.parametricODE", "integrate"], guides=G),
    entry("telescoping.ellipticMoment", [("telescoping.ellipticMoment(g, x, kind=\"K\")",
                                          "∫₀¹ g(x) K(x²) dx (or E with kind=\"E\") for a polynomial g, exactly.")],
          module="wolfsymb.telescoping",
          summary="Moments of the complete elliptic integrals over the modulus (G&R 6.14x), exactly.",
          details=["K(m) = ∫₀¹ dt/√((1 − t²)(1 − m t²)) is inserted and the order of integration swapped; the inner integral "
                   "is elementary, the outer one is done by hyperlogarithms: ∫₀¹ K(k²) dk = 2G, ∫₀¹ k K(k²) dk = 1, "
                   "∫₀¹ E(k²) dk = 1/2 + G (G = `Catalan`)."],
          options={"kind": "\"K\" (default) for the first kind, \"E\" for the second kind"},
          setup=SETUP + "from wolfsymb.telescoping import ellipticMoment\n",
          examples={"Basic examples": ["ellipticMoment(1, x)", "ellipticMoment(x, x)"],
                    "Options": ["ellipticMoment(1, x, kind='E')", "ellipticMoment(x, x, kind='E')"],
                    "Properties and relations": ["integrate(ellipticK(x**2), x, 0, 1)"]},
          related=["ellipticK", "Catalan", "integrate"], guides=G),

    entry("besselint.mellinIntegral", [("besselint.mellinIntegral(f, x, assume=None)",
                                         "∫₀^∞ f dx for c x^s B(a x), B = K, J, Y, or a product of two equal-argument K or J, by the Mellin table.")],
          module="wolfsymb.besselint",
          summary="Mellin transforms of Bessel functions over (0, ∞) with their convergence conditions.",
          details=["∫₀^∞ x^(μ−1) K_ν(ax) dx = 2^(μ−2) a^(−μ) Γ((μ−ν)/2) Γ((μ+ν)/2) (Re μ > |Re ν|); J_ν: 2^(μ−1) a^(−μ) "
                   "Γ((ν+μ)/2)/Γ((ν−μ)/2 + 1) (−Re ν < Re μ < 3/2); Y_ν; products K_μ K_ν (G&R 6.576.4) and J_μ J_ν "
                   "(G&R 6.574.2) with equal arguments. The conditions are recorded (the result of `integrate` is piecewise "
                   "in them unless an assumption was given) and the value is checked against numerical quadrature.",
                   "`integrate` calls this route before the antiderivative route; the value returned here is not yet verified."],
          options={"assume": "region of the parameters, as for `integrate`"},
          trust=TRUST_DEF,
          setup=SETUP + "from wolfsymb.besselint import mellinIntegral\n",
          examples={"Basic examples": ["mellinIntegral(besselK(0, x), x)", "mellinIntegral(x**3*besselK(0, x), x)"],
                    "Options": ["mellinIntegral(x**a*besselK(0, b*x), x, assume='a > 0 && b > 0')"],
                    "Properties and relations": ["integrate(x**Fraction(1, 2)*besselK(0, x), x, 0, oo)",
                                                 "integrate(besselK(0, x)**2, x, 0, oo)  # pi^2/4"]},
          related=["integrate", "telescoping.holonomicODE", "besselJ"], guides=G),
    entry("besselint.holonomicAntiderivative", [("besselint.holonomicAntiderivative(f, x, maxdegree=8)",
                                                 "an antiderivative of P(x) g(x) in the module of the special factor g and its derivative, or None.")],
          module="wolfsymb.besselint",
          summary="Antiderivatives of Bessel, Airy, elliptic K/E, Legendre and pFq kernels that stay in their own module.",
          details=["For f = Σ P(x) g(x) (g a product of hyperexponential and second-order special factors, the Pfaffian "
                   "system of `telescoping.holonomicSystem`) an ansatz q′ + q A = P e₀ with q rational (denominator from A, "
                   "numerator degree increasing) is solved by exact linear algebra; the result is checked numerically against f "
                   "at three points. ∫K(m) dm = 2(E(m) − (1 − m)K(m)), ∫x J₀(x) dx = x J₁(x), ∫x K₀(x) dx = −x K₁(x), "
                   "∫P_ν = (x P_ν − P_(ν−1))/(ν + 1); None when there is none (∫J₀, ∫K₀ need Struve functions).",
                   "`integrate` uses it as the last antiderivative route; endpoint limits of K_n, Y_n at 0 use their "
                   "Frobenius series (`besselint.bessel_limit`), never a Taylor expansion."],
          options={"maxdegree": "largest degree of the numerator ansatz added to the degree of P (default 8)"},
          setup=SETUP + "from wolfsymb.besselint import holonomicAntiderivative\n",
          examples={"Basic examples": ["holonomicAntiderivative(ellipticK(x), x)", "holonomicAntiderivative(x*besselJ(0, x), x)"],
                    "Options": ["holonomicAntiderivative(x**3*besselK(0, x), x, maxdegree=4)"],
                    "Properties and relations": ["integrate(ellipticK(t*x), x, 0, 1, assume='0 < t < 1')",
                                                 "holonomicAntiderivative(besselJ(0, x), x)  # None: needs Struve"]},
          related=["integrate", "telescoping.holonomicSystem", "besselint.mellinIntegral"], guides=G),

    entry("definite.identifyIntegral", [("definite.identifyIntegral(f, x, a, b, digits=50, check_digits=80)",
                                         "a closed form of a parameter-free definite integral found by an integer relation, "
                                         "or None.")],
          module="wolfsymb.definite",
          summary="Numerical identification of a definite integral by PSLQ over small bases of constants (not a proof).",
          details=["The integral is computed by `integration.integrate_numeric` to check_digits + 20 digits; PSLQ looks at "
                   "`digits` digits for an integer relation with one of eight bases built from 1, π, π², …, log 2, ζ(3), ζ(5), "
                   "Catalan's G, γ, log π, √2, √3, log(1 + √2), log 3, Γ(1/4)²/√π; a candidate is returned only when it "
                   "agrees with the integral to check_digits digits.",
                   "`integrate` uses it as the last resort for parameter-free integrals and then emits the message "
                   "W_IDENTIFIED (trust \"identified (numerical)\"): the value is a candidate, not a theorem.",
                   "Logarithmic endpoint singularities (K(x²) at x = 1), where Arb does not converge, use mpmath's tanh-sinh "
                   "at the working precision, repeated at 15 digits more: ∫₀¹ K(k²)/(1 + k) dk = π²/8 and "
                   "∫₀¹ K(k²)/(1 + k)² dk = (π² + 4)/16 come out this way. Constants of hyperlogarithms with letters that are "
                   "roots of unity of order 3, 4, 6 are searched over graded bases of their level and certified to 160 digits, "
                   "within 2.5 s (else the hyperlogarithm form is kept)."],
          options={"digits": "digits at which the integer relation is searched (default 50)",
                   "check_digits": "digits to which the candidate must agree with the integral (default 80)"},
          trust="identified (numerical): an integer relation found at `digits` digits and re-checked to `check_digits`; "
                "not a proof",
          setup=SETUP + "from wolfsymb.definite import identifyIntegral\n",
          examples={"Basic examples": ["identifyIntegral(log(sin(x)), x, 0, pi/2)",
                                       "identifyIntegral(exp(-x)*log(x), x, 0, oo)",
                                       "identifyIntegral(ellipticK(x**2)/(1 + x), x, 0, 1)"],
                    "Options": ["identifyIntegral(log(sin(x)), x, 0, pi/2, digits=50, check_digits=80)"],
                    "Possible issues": ["# through integrate the result carries the message W_IDENTIFIED\n"
                                        "from wolfsymb import messages\n"
                                        "with messages.collect() as got:\n    v = integrate(log(sin(x)), x, 0, pi/2)\n"
                                        "v, [m.code for m in got]"]},
          related=["integrate", "relations.identify", "relations.find_integer_relation", "definite.lastMethod"], guides=G),
    entry("definite.lastMethod", [("definite.lastMethod()", "how the last definite integral of the definite routes was "
                                                            "obtained: method, trust, principal value, conditions.")],
          module="wolfsymb.definite",
          summary="The method and trust level of the last definite integral computed by the definite routes.",
          details=["A dict {\"method\": \"residues\" | \"hyperlogarithms\" | \"creative telescoping\" | ... | "
                   "\"identification (PSLQ)\", \"trust\": \"verified (numerical check)\" | \"identified (numerical)\" | ..., "
                   "\"principal value\": bool, \"conditions\": [...]}; empty when the result came from another route (the "
                   "antiderivative, Gaussian or elliptic one)."],
          setup=SETUP + "from wolfsymb.definite import lastMethod\n",
          examples={"Basic examples": ["integrate(1/(x**4 + 1), x, -oo, oo)\nlastMethod()",
                                       "integrate(cos(x)/(x - 1), x, -oo, oo)\nlastMethod()['principal value']"]},
          related=["integrate", "definite.identifyIntegral"], guides=G),
    entry("definite.dirichletBeta", [("definite.dirichletBeta(n)", "Dirichlet's β(n) = Σ_{k≥0} (−1)^k/(2k + 1)ⁿ for an "
                                                                   "integer n ≥ 1, exactly.")],
          module="wolfsymb.definite",
          summary="Dirichlet's beta function at positive integers: π powers for odd n, Catalan and polygamma for even n.",
          details=["β(2m + 1) = (−1)^m E_{2m} π^(2m+1)/(4^(m+1) (2m)!) (Euler numbers); β(2) = `Catalan`; other even n through "
                   "polygamma(n − 1, 1/4). Constants of this kind appear in hyperlogarithm integrals with the letter −1 "
                   "and i."],
          setup=SETUP + "from wolfsymb.definite import dirichletBeta\n",
          examples={"Basic examples": ["[dirichletBeta(j) for j in (1, 2, 3)]", "dirichletBeta(4)"]},
          related=["Catalan", "polygamma", "zeta"], guides=G),

    entry("realform.real_continuous", [("realform.real_continuous(F, f, x)",
                                        "the antiderivative F of a real integrand f, made real and continuous where f is.")],
          module="wolfsymb.realform",
          summary="Rewrites an antiderivative into a real form without spurious jumps (applied by integrate).",
          details=["Logarithms of sign-changing functions are merged over integer combinations and written log(B²)/2 "
                   "(B² reduced to multiple angles); (1/2) log((1 + sin x)/(1 − sin x)) becomes atanh(sin x).",
                   "Arctangents that jump where t = tan(u) passes through infinity are rewritten by Rioboo's LogToAtan and "
                   "atan(k tan u) = u + atan(a sin 2u/(1 − a cos 2u)) (Jeffrey and Rich): ∫1/(2 + cos x) is continuous on the "
                   "whole line.",
                   "The new form is checked (its derivative numerically, exactly when arctangents changed; realness; no "
                   "jumps on a grid); F itself is returned when nothing changes or the check fails. Logarithms of "
                   "polynomials keep the usual form (log x for 1/x)."],
          setup=SETUP + "from wolfsymb.realform import real_continuous\n",
          examples={"Basic examples": ["real_continuous(2/sqrt(3)*atan(tan(x/2)/sqrt(3)), 1/(2 + cos(x)), x)",
                                       "real_continuous(log(1 + sin(x))/2 - log(1 - sin(x))/2, 1/cos(x), x)"],
                    "Properties and relations": ["integrate(1/(2 + cos(x)), x)", "integrate(sec(x), x)"]},
          algorithms="""
- R. Rioboo, "Towards faster real algebraic numbers", J. Symbolic Comput. 36 (2003) 513-533 (LogToAtan).
- D. J. Jeffrey, A. D. Rich, "The evaluation of trigonometric integrals avoiding spurious discontinuities", ACM
  Trans. Math. Software 20 (1994) 124-135.
""",
          related=["integrate", "sec", "root_sum_explicit"], guides=G),

    entry("risch.decide", [("risch.decide(f, x, special=None)", "an antiderivative of f, None when nothing is found and "
                                                                "nothing decided; raises NonElementaryError with a proof.")],
          module="wolfsymb.risch",
          summary="Elementary integration as a decision procedure (Risch-Norman, transcendental Risch, special functions).",
          details=["Three stages: Risch-Norman's parallel ansatz over x, exp, log, tan(x/2) or tan(x) and atan; the "
                   "transcendental Risch algorithm of Bronstein on towers of exp and log over Q(i)(x), trigonometric "
                   "functions through exp(ix) and back to real form (Hermite reduction, residue criterion with "
                   "Lazard-Rioboo-Trager logarithms and Rioboo arctangents, limited integration, the Risch differential "
                   "equation); then a special-function ansatz (Ei, li, erf, erfi, Si, Ci, Shi, Chi, Fresnel S, C, Li₂).",
                   "When the Risch algorithm proves that no elementary antiderivative exists (and, if special-function "
                   "answers are allowed, none is found), NonElementaryError (E_NOT_ELEMENTARY) is raised; "
                   "`err.data[\"proof\"]` states the proof (for generic values of parameters). A Risch-Norman cross-check "
                   "runs before a proof is reported.",
                   "Algebraic integrands outside the elementary tower are not decided here (see `algint.pseudoelliptic`). "
                   "Undecided cases return None."],
          options={"special": "None (default): follow integrate's setting (special answers allowed unless "
                              "integrate(..., special=False)); True: allow special-function answers; False: elementary only"},
          errors={"E_NOT_ELEMENTARY": "the integral is proved non-elementary (and no special answer is allowed or found)"},
          trust="every antiderivative is checked by differentiation; a non-elementary proof is cross-checked by Risch-Norman",
          setup=SETUP + "from wolfsymb.risch import decide\n",
          examples={"Basic examples": ["decide(log(x)**2, x)", "decide(x*exp(x)*cos(x), x)", "decide(exp(x**2), x)"],
                    "Options": ["from wolfsymb.errors import NonElementaryError\n"
                                "try:\n    decide(exp(x)/x, x, special=False)\nexcept NonElementaryError as err:\n"
                                "    print(err.data['proof'])"]},
          algorithms="""
- M. Bronstein, *Symbolic Integration I: Transcendental Functions*, 2nd ed., Springer (2005), ch. 5-6.
- A. C. Norman, P. M. A. Moore, "Implementing the new Risch integration algorithm" (1977); M. Bronstein, "pmint"
  (the poor man's integrator), 2005.
- R. Rioboo (LogToAtan); D. Lazard, R. Rioboo, B. M. Trager (the logarithmic part).
""",
          related=["integrate", "risch.risch_integrate", "risch.risch_norman", "algint.pseudoelliptic"], guides=G),
    entry("risch.risch_integrate", [("risch.risch_integrate(f, x, deadline=None)",
                                     "(\"elementary\", F), (\"nonelementary\", proof) or (\"undecided\", reason).")],
          module="wolfsymb.risch",
          summary="The transcendental Risch algorithm alone, with its verdict and proof.",
          details=["Works on towers of exp and log kernels over Q(i)(x) (trigonometric functions through exp(i w)). F may be "
                   "complex and is not simplified; `risch.decide` and `integrate` make it real and check it.",
                   "\"undecided\" reasons include: outside the transcendental case, algebraic residues, algebraic constants, "
                   "time limit."],
          options={"deadline": "an absolute `time.monotonic()` value after which the verdict is (\"undecided\", \"time "
                               "limit\"); None: 30 seconds from the call"},
          setup=SETUP + "import time\nfrom wolfsymb.risch import risch_integrate\n",
          examples={"Basic examples": ["risch_integrate(1/(x*log(x)), x)", "risch_integrate(x**x, x)",
                                       "risch_integrate(log(x)/(x**2 + 1), x)"],
                    "Options": ["risch_integrate(exp(x**2), x, deadline=time.monotonic() + 10)"]},
          related=["risch.decide", "risch.risch_norman", "integrate"], guides=G),
    entry("risch.risch_norman", [("risch.risch_norman(f, x, special=False, deadline=None, max_unknowns=360)",
                                  "an antiderivative from the Risch-Norman ansatz, or None (unverified).")],
          module="wolfsymb.risch",
          summary="The Risch-Norman (parallel integration) ansatz, optionally with special-function kernels.",
          details=["An ansatz over the tower x, exp, log, tan(x/2) or tan(x) when π-periodic, atan, with scaled atan and log "
                   "terms for irreducible quadratics; the coefficients come from a column-wise linear system. Fast and "
                   "often compact, but heuristic: None does not mean non-elementary. The result is not verified here."],
          options={"special": "True: add special-function kernels (Ei, erf, Si, Ci, li, Li₂, ...) to the ansatz; False "
                              "(default): elementary kernels only",
                   "deadline": "an absolute `time.monotonic()` value (None: 30 seconds from the call)",
                   "max_unknowns": "cap on the number of unknown coefficients of the ansatz (default 360)"},
          setup=SETUP + "import time\nfrom wolfsymb.risch import risch_norman\n",
          examples={"Basic examples": ["risch_norman(x*atan(x), x)", "risch_norman(1/(1 + exp(x)), x)"],
                    "Options": ["risch_norman(exp(x)/x, x, special=True, deadline=time.monotonic() + 10, max_unknowns=200)"]},
          related=["risch.decide", "risch.risch_integrate", "integrate"], guides=G),

    entry("summation.closed_sum", [("summation.closed_sum(f, k, a, b)", "Σ_{k=a}^{b} f in closed form, with symbolic a, b or "
                                                                         "b = oo."),
                                   ("summation.closed_sum(f, k, a, b, assume=\"n > 1\")",
                                    "with conditions on the parameters for the convergence of summation theorems.")],
          module="wolfsymb.summation",
          summary="Closed forms of sums with symbolic or infinite bounds (the engine of script `sum` and Mathematica's Sum).",
          aliases=["closedSum"],
          details=["Summands: polynomials (Faulhaber, by exact interpolation); geometric terms c rᵏ and polynomials times them; "
                   "alternating sums; rational functions by partial fractions and polygamma, with polygamma at integers and "
                   "half-integers in closed form (ζ(2j) by Bernoulli numbers, harmonic sums) and polygamma(1, 1/4) as "
                   "π² + 8 Catalan.",
                   "Hypergeometric terms (t(k + 1)/t(k) rational in k: factorials, binomials, pochhammer, Γ, cᵏ): c pFq(a; b; X) "
                   "after normalising the start, closed by Chu-Vandermonde, Gauss, Kummer, Pfaff-Saalschütz, Dixon or Dougall "
                   "when their preconditions are decided, else the pFq head. Finite sums with a symbolic bound: Gosper's "
                   "algorithm; definite sums Σ_k F(n, k) with natural boundaries: Zeilberger's algorithm with Petkovšek's Hyper.",
                   "Multisection with roots of unity for summands in m k (binomial(n, 3k)), written in real polar form; sums that "
                   "terminate by parity are summed to infinity or split by parity (piecewise below a threshold).",
                   "Infinite sums must converge: a rational summand needs deg(den) ≥ deg(num) + 2 (or residues summing to 0), "
                   "a numeric geometric ratio |r| < 1 (a symbolic ratio gives the value, as Mathematica). Otherwise "
                   "UnsupportedDomainError says why (the sum diverges, a pole at k = ..., no closed form).",
                   "Every hypergeometric closed form is checked, exactly at several values of the bound or numerically.",
                   "In scripts: `sum[k : a .. b](f)` with a symbolic or infinite bound calls it; Python has no `sum` "
                   "export (Python's builtin sum adds lists), so call `wolfsymb.summation.closed_sum` or "
                   "`run(\"sum[k : 1 .. n](k^2)\")`. binomial, factorial and pochhammer are script functions; in Python "
                   "build them with `parse(\"binomial(n, k)\")` or use gamma."],
          options={"assume": "conditions on the parameters (a string such as \"c > a + b\" or comparison expressions); they "
                             "decide the convergence conditions of the summation theorems (Gauss: Re(c − a − b) > 0). "
                             "Without it, symbols declared positive are used."},
          errors={"E_UNSUPPORTED_DOMAIN": "the sum diverges, has a pole in the range, or has no closed form here"},
          setup=SETUP + "from wolfsymb.summation import closed_sum\nn, k = symbols('n k')\n",
          examples={"Basic examples": ["closed_sum(k**2, k, 1, n)", "closed_sum(k*2**k, k, 1, n)", "closed_sum(1/k**2, k, 1, oo)"],
                    "Scope": ["closed_sum((-1)**k/(2*k + 1)**2, k, 0, oo)",
                              "closed_sum(parse('binomial(n, k)')**2, k, 0, n)",
                              "closed_sum(parse('(-1)^k binomial(2 n, k)^3'), k, 0, 2*n)",
                              "closed_sum(parse('binomial(n, 3 k)'), k, 0, oo)",
                              "closed_sum(k*gamma(k + 1), k, 0, n)",
                              "closed_sum(1/(k**2 + a**2), k, 1, oo)"],
                    "Options": ["F = parse('pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k))')\n"
                                "closed_sum(F, k, 0, oo)", 
                                "F = parse('pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k))')\n"
                                "closed_sum(F, k, 0, oo, assume='c > a + b')"],
                    "Possible issues": ["try:\n    closed_sum(1/k, k, 1, oo)\nexcept Exception as err:\n    print(err)"],
                    "Scripts": ["%ws\nsum[k : 1 .. n](k^2)\nsum[k : 0 .. inf](binomial(n, 3 k))\nsum[k : 0 .. n](binomial(n, k)^2)"]},
          algorithms="""
- R. W. Gosper, "Decision procedure for indefinite hypergeometric summation", PNAS 75 (1978) 40-42.
- D. Zeilberger, "The method of creative telescoping", J. Symbolic Comput. 11 (1991) 195-204; M. Petkovšek,
  "Hypergeometric solutions of linear recurrences with polynomial coefficients", J. Symbolic Comput. 14 (1992) 243-264;
  M. Petkovšek, H. S. Wilf, D. Zeilberger, *A = B*, A K Peters (1996).
- Summation theorems: W. N. Bailey, *Generalized Hypergeometric Series* (1935); NIST DLMF §15.4, §16.4.
""",
          related=["sum", "summation.closed_product", "hyper_simplify", "polygamma", "Catalan"], guides=G),
    entry("summation.closed_product", [("summation.closed_product(f, k, a, b)",
                                        "Π_{k=a}^{b} f with a symbolic upper bound, as factorials and Pochhammer symbols.")],
          module="wolfsymb.summation",
          summary="Closed forms of products whose factor splits into linear factors over Q (script `product`).",
          aliases=["closedProduct"],
          details=["f = lc Π (k + rᵢ)^(eᵢ) over Q gives lc^(b − a + 1) Π Γ(b + rᵢ + 1)^(eᵢ)/Γ(a + rᵢ)^(eᵢ), written with "
                   "factorial and pochhammer; a zero factor in the range is detected. An infinite product (b = oo, integer a) "
                   "converges when the degrees agree, the leading coefficient is 1 and the shifts rᵢ balance, and equals "
                   "Π Γ(a + rᵢ)^(−eᵢ) (Gauss), with Gaussian-rational shifts folded into sinh: Π(1 + 1/k²) = sinh(π)/π. "
                   "Factors that do not split over Q(i) (k² + 2) and divergent products raise UnsupportedDomainError."],
          errors={"E_UNSUPPORTED_DOMAIN": "a divergent infinite product, or a factor that is not linear over Q(i)"},
          setup=SETUP + "from wolfsymb.summation import closed_product\nn, k = symbols('n k')\n",
          examples={"Basic examples": ["closed_product(k + Fraction(1, 2), k, 1, n)", "closed_product((k + 1)/k, k, 1, n)",
                                       "closed_product(2*k, k, 1, n)"],
                    "Scope": ["closed_product(1 - 1/k**2, k, 2, oo)", "closed_product(1 + 1/k**2, k, 1, oo)",
                              "closed_product(k**2/(k**2 - Fraction(1, 4)), k, 1, oo)"],
                    "Possible issues": ["try:\n    closed_product(k**2 + 2, k, 1, n)\nexcept Exception as err:\n    print(err)"],
                    "Scripts": ["%ws\nproduct[k : 1 .. n](k)\nproduct[k : 1 .. n](k + 1/2)"]},
          related=["product", "summation.closed_sum", "pochhammer"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'ellipticF': 'N(ellipticF(1, 1/2), 10)',
    'ellipticPi': 'N(ellipticPi(1/3, 1/2), 10)',
    'jacobiSN': 'N(jacobiSN(1/2, 1/2), 10)\nN(jacobiCN(1/2, 1/2), 10)\nN(jacobiDN(1/2, 1/2), 10)\nN(jacobiAmplitude(1/2, 1/2), 10)',
    'weierstrassP': 'N(weierstrassP(1/2, 2, 3), 10)\nN(weierstrassPPrime(1/2, 2, 3), 10)\nN(weierstrassZeta(1/2, 2, 3), 10)\nN(weierstrassSigma(1/2, 2, 3), 10)',
    'carlsonRF': 'N(carlsonRF(1, 2, 3), 10)\nN(carlsonRC(1, 2), 10)\nN(carlsonRD(1, 2, 3), 10)\nN(carlsonRG(1, 2, 3), 10)\nN(carlsonRJ(1, 2, 3, 4), 10)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])


# One explicit call for every documented option (tests/unit/test_reference_examples_coverage.py).
OPTION_EXAMPLES = {
    'algint.integrate_trig': ['integrate_trig(1/sqrt(1 - k**2*sin(x)**2), x, {x: Fraction(7, 10), k: Fraction(1, 2)}, interval=(0, 1))'],
    'algint.pseudoelliptic': ['pseudoelliptic(1/(x*sqrt(x**3 + 1)), x, sample={x: Fraction(1, 2)})'],
    'elliptic.definite': ["definite(1/sqrt(1 - x**3), x, 0, 1, sample=None, form='auto', conditions=None, signed=False)"],
    'integration.integrate_numeric': ['integrate_numeric(x**2, x, 0, 1, digits=15)'],
}
for _e in ENTRIES:
    if _e.name in OPTION_EXAMPLES:
        _e.examples.setdefault("Options", []).extend(OPTION_EXAMPLES[_e.name])
