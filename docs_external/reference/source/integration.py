"""Reference sources: integration, elliptic integrals and their functions (integration plan P0-P6)."""

from build_reference import entry

G = ["integration"]
SETUP = "x, y, t, u, a, b, c, k, m, n, phi = symbols('x y t u a b c k m n phi')\n"

GUIDE = dict(
    name="integration",
    title="Integration and elliptic integrals",
    summary="""
Antiderivatives and definite integrals, exact where possible and always checked: an antiderivative is
differentiated (or compared with certified quadrature), a definite result is compared with the numerical
integral at sample values of the parameters. Integrands R(x, sqrt(P)) with P of degree 3 or 4 are reduced by
Carlson's method to R_F, R_D, R_J and written in Legendre's F, E, Pi; trigonometric forms such as
1/sqrt(1 - k^2 sin^2 x) give G&R's F(x, k), E(x, k), Pi(x, n, k). Pseudo-elliptic integrals are decided by the
torsion test: an elementary answer (logarithms of algebraic functions) when the residue divisor is torsion on the
elliptic curve, else "not elementary" (`algint.pseudoelliptic`). On Gradshteyn-Ryzhik 3.13-3.18 (583 definite
entries) all are solved, all correct, in a median 6 ms; on 2.58-2.62 (298 indefinite entries) all.
Conventions: Mathematica's parameter m = k^2 (ellipticF(phi, m)); wolfsymb.elliptic.GR converts from G&R's
modulus k.
""",
    sections=[
        ("Integration", ["integrate", "integration.integrate_numeric"]),
        ("Elliptic integrals", ["ellipticK", "ellipticF", "ellipticPi", "carlsonRF"]),
        ("Elliptic functions", ["jacobiSN", "weierstrassP"]),
        ("Reduction and conversion", ["elliptic.definite", "elliptic.to_carlson", "elliptic.GR",
                                      "algint.integrate_algebraic", "algint.integrate_trig",
                                      "algint.pseudoelliptic"]),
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
          options={"form": {"type": "str", "default": "auto", "doc": "\"auto\", \"legendre\" or \"carlson\""},
                   "sample": {"type": "dict", "default": None, "doc": "parameter values inside the region of validity"}},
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
                   "Quartics without real roots: forms continuous on the whole real line when there is no third-kind "
                   "part (Legendre's substitution through the common harmonic pair of the two root pairs; "
                   "F(2 atan(x/b)|m), E(2 atan(x/b)|m) for even quartics, G&R 3.165); with a third-kind part the "
                   "antiderivative holds above a base point below the sample.",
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
                   "Returns {\"elementary\": True | False | None, \"orders\": [...], \"antiderivative\": F}; None "
                   "means not decided (parameters, residue fields of degree > 4).",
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
