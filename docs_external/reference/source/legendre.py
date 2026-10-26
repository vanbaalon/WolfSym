"""Reference sources: the Legendre functions legendreP and legendreQ."""

from build_reference import entry

SETUP = "x, n, m, p, nu = symbols('x n m p nu')\n"

GUIDE = dict(
    name="legendre",
    title="Legendre functions",
    summary="""
The Legendre functions of the first and second kind P and Q, plain and associated, as heads with
Mathematica's argument order (LegendreP[n, x], LegendreP[n, m, x], LegendreP[n, m, type, x]): exact expansion for
integer degree, values in certified ball arithmetic (Arb), derivatives by the three-term recurrence, links to the
hypergeometric functions, and use as kernels of holonomic creative telescoping.
""",
    sections=[
        ("Functions", ["legendreP", "legendreQ"]),
        ("Links to hypergeometric functions", ["hypergeom.legendre_to_hyper"]),
    ],
    tutorial="""
```python
from wolfsymb import *
x, n, m, p, nu = symbols("x n m p nu")
legendreP(3, x)                                  # 5 x^3/2 - 3 x/2
legendreP(2, 1, x)                               # -3 x sqrt(1 - x^2)   (Ferrers, Condon-Shortley phase)
legendreP(1, 1, 3, x)                            # sqrt(x^2 - 1)        (type 3: Hobson)
evaluate(legendreP(Fraction(1, 2), Fraction(3, 10)), backend="arb", digits=20)
diff(legendreP(n, x), x)                         # n (x P_n - P_(n-1))/(x^2 - 1)
from wolfsymb.hypergeom import legendre_to_hyper, hyper_simplify
hyper_simplify(legendre_to_hyper(legendreP(nu, x)))        # back to legendreP(nu, x)
integrate(exp(-p*x)*legendreP(nu, x), x, 1, oo, assume="p > 0")    # sqrt(2/(pi p)) K_(nu + 1/2)(p)
```
""",
)

TYPES = """
Conventions (Mathematica's `LegendreP[n, m, type, z]`, `LegendreQ[n, m, type, z]`; the type is 1, 2 or 3):

| type | P_n^m(z) | Q_n^m(z) |
|---|---|---|
| 1 (default) | Ferrers form (1 + z)^(m/2) (1 − z)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − z)/2); cuts (−∞, −1) and (1, ∞) | Ferrers on −1 < z < 1, Hobson form elsewhere (cut (−∞, 1)) |
| 2 | the same Ferrers form on the whole plane | Ferrers form (cuts (−∞, −1), (1, ∞)) |
| 3 | Hobson form (z + 1)^(m/2) (z − 1)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − z)/2); cut (−∞, 1) | Hobson form, real for z > 1 |

The two powers are taken separately (principal branches), as in Arb and mpmath (`legenp(n, m, z, type=2 or 3)`).
Real values on (−1, 1) are those of the Ferrers functions: P_1^1(x) = −√(1 − x²). The conventions of the type
argument were fixed from the definitions above, not by comparison with a Mathematica kernel.
"""

ARB = """
- Values: Arb (F. Johansson), `acb_hypgeom_legendre_p`, `acb_hypgeom_legendre_q`; types 1 and 2 use Arb's type 0
  (Ferrers form), type 3 its type 1 (Hobson form). Known limitation: Arb gives no enclosure for the Ferrers Q of
  non-integer order outside (−1, 1) (a NumericalPrecisionError is raised there).
- NIST DLMF §14.3 (definitions), §14.10 (recurrences), §14.5(iii) (special values).
"""

ENTRIES = [
    entry("legendreP", [("legendreP(n, x)", "the Legendre function of the first kind P_n(x)."),
                        ("legendreP(n, m, x)", "the associated Legendre function P_n^m(x) (Ferrers form)."),
                        ("legendreP(n, m, type, x)", "P_n^m(x) of type 1, 2 or 3.")],
          summary="The Legendre functions of the first kind P_n(x), P_n^m(x), Mathematica's LegendreP.",
          details=["Integer degree n (or n < 0, P_(−n−1) = P_n) expands at construction: legendreP(3, x) is the polynomial; "
                   "for integer order |m| ≤ n the associated function is (−1)^m (1 − x²)^(m/2) dᵐP_n/dxᵐ (types 1, 2) or "
                   "(x² − 1)^(m/2) dᵐP_n/dxᵐ (type 3); P_n^m = 0 for |m| > n; P_n^(−m) = (−1)^m (n − m)!/(n + m)! P_n^m. "
                   "legendreP(n, 1) = 1 for every n; legendreP(n, 0, x) is legendreP(n, x), type 1 is the 3-argument form.",
                   "Derivative in x by the recurrence (x² − 1) dP_n^m/dx = n x P_n^m − (n + m) P_(n−1)^m, for every type; "
                   "d/dn and d/dm are derivative heads. Values certified by Arb for complex n, m, x.",
                   "Holonomic: legendreP is a kernel of `telescoping.holonomicTelescoping` and of `integrate` (G&R 7.141.5: "
                   "∫₁^∞ e^(−px) P_ν(x) dx = √(2/(πp)) K_(ν+½)(p)). `hyper_simplify` writes 2F1(a, 1 − a; 1; z) as "
                   "legendreP(−a, 1 − 2z); `hypergeom.legendre_to_hyper` goes the other way.",
                   "Closed sums give Legendre functions: Σ_k C(n, k) C(n + k, k) xᵏ = P_n(1 + 2x)."],
          conventions=["Mathematica's argument order (degree, order, type, argument)", "type 1 default; see the table below"],
          definition=TYPES,
          aliases=["LegendreP"], setup=SETUP,
          examples={"Basic examples": ["legendreP(3, x)", "legendreP(2, 1, x)", "legendreP(1, 1, 3, x)",
                                       "evaluate(legendreP(Fraction(1, 2), Fraction(3, 10)), backend='arb', digits=20)"],
                    "Scope": ["evaluate(legendreP(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2)), backend='arb', digits=20)",
                              "diff(legendreP(n, x), x)", "legendreP(n, 1), legendreP(4, -1)"],
                    "Options": ["legendreP(n, m, x, type=3)  # the keyword form of legendreP(n, m, 3, x)",
                                "legendreP(n, x, type=2)"],
                    "Properties and relations": ["from wolfsymb.hypergeom import legendre_to_hyper, hyper_simplify\n"
                                                 "hyper_simplify(hypergeometricPFQ([-nu, nu + 1], [1], (1 - x)/2))",
                                                 "legendre_to_hyper(legendreP(n, m, x))",
                                                 "from wolfsymb.summation import closed_sum\nk = symbol('k')\n"
                                                 "binomial = function('binomial', 2)\n"
                                                 "closed_sum(binomial(n, k)*binomial(n + k, k)*3**k, k, 0, n)",
                                                 "integrate(legendreP(nu, x), x)"],
                    "Applications": ["integrate(exp(-p*x)*legendreP(nu, x), x, 1, oo, assume='p > 0')"],
                    "Scripts": ["%ws\nlegendreP(3, 1/2)\nlegendreP(2, 1, 3, 2)\nN(legendreP(1/2, 3/10), 12)"],
                    "Possible issues": ["# Arb has no enclosure for the Ferrers Q of non-integer order outside (-1, 1)\n"
                                        "evaluate(legendreP(Fraction(1, 2), 2), backend='arb', digits=15)"]},
          algorithms=ARB, related=["legendreQ", "hypergeom.legendre_to_hyper", "hyper_simplify", "besselJ", "ellipticK",
                                   "telescoping.holonomicTelescoping"], guides=["legendre"]),
    entry("legendreQ", [("legendreQ(n, x)", "the Legendre function of the second kind Q_n(x)."),
                        ("legendreQ(n, m, x)", "the associated function Q_n^m(x)."),
                        ("legendreQ(n, m, type, x)", "Q_n^m(x) of type 1, 2 or 3.")],
          summary="The Legendre functions of the second kind Q_n(x), Q_n^m(x), Mathematica's LegendreQ.",
          details=["Not expanded for integer degree (the logarithmic form depends on the type); values certified by Arb. "
                   "Default (type 1): the Ferrers function on −1 < x < 1, the Hobson function (real for x > 1, cut (−∞, 1)) "
                   "elsewhere. Derivative in x by the same recurrence as `legendreP`.",
                   "`hypergeom.legendre_to_hyper` writes the Hobson form (type 3, |x| > 1) with a 2F1 in 1/x²."],
          definition=TYPES, conventions=["see `legendreP` for the types"],
          aliases=["LegendreQ"], setup=SETUP,
          examples={"Basic examples": ["evaluate(legendreQ(1, Fraction(1, 2)), backend='arb', digits=20)  # -0.7253",
                                       "evaluate(legendreQ(1, 2), backend='arb', digits=20)",
                                       "diff(legendreQ(n, x), x)"],
                    "Scope": ["evaluate(legendreQ(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2)), backend='arb', digits=20)",
                              "legendreQ(n, m, 1, x)"],
                    "Options": ["legendreQ(n, x, type=3)  # legendreQ(n, 0, 3, x)"],
                    "Scripts": ["%ws\nN(legendreQ(1, 1/2), 12)\nN(legendreQ(1, 2), 12)"],
                    "Properties and relations": ["from wolfsymb.hypergeom import legendre_to_hyper\n"
                                                 "evaluate(legendre_to_hyper(legendreQ(Fraction(3, 2), Fraction(1, 3), 3, Fraction(5, 2))), "
                                                 "backend='arb', digits=20)"]},
          algorithms=ARB, related=["legendreP", "hypergeom.legendre_to_hyper"], guides=["legendre"]),
    entry("hypergeom.legendre_to_hyper", [("hypergeom.legendre_to_hyper(expr, regularized=True)",
                                           "every legendreP / legendreQ head of expr written with hypergeometric heads.")],
          module="wolfsymb.hypergeom",
          summary="Rewrites Legendre functions through 2F1 (the inverse of the legendre rule of hyper_simplify).",
          details=["P_n^m of types 1 and 2: (1 + x)^(m/2) (1 − x)^(−m/2) 2F1~(−n, n + 1; 1 − m; (1 − x)/2); type 3: "
                   "(x + 1)^(m/2) (x − 1)^(−m/2) 2F1~(...). Q_n^m of type 3 (|x| > 1, Re x > 0): "
                   "e^(iπm) √π Γ(n + m + 1) (x² − 1)^(m/2) / (2^(n+1) x^(n+m+1)) 2F1~((n + m + 2)/2, (n + m + 1)/2; n + 3/2; 1/x²). "
                   "Q of types 1 and 2 are left unchanged.",
                   "Checked against Arb's own Legendre values in the tests (all types, complex arguments)."],
          setup=SETUP + "from wolfsymb.hypergeom import legendre_to_hyper\n",
          examples={"Basic examples": ["legendre_to_hyper(legendreP(n, x))", "legendre_to_hyper(legendreP(n, m, 3, x))"],
                    "Options": ["legendre_to_hyper(legendreP(n, m, x), regularized=False)"],
                    "Properties and relations": ["from wolfsymb.hypergeom import hyper_simplify\n"
                                                 "hyper_simplify(legendre_to_hyper(legendreP(nu, x)))"]},
          related=["legendreP", "legendreQ", "hyper_simplify"], guides=["legendre"]),
]
