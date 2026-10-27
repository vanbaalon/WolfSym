"""Reference sources: integral transforms (core plan C7, Laplace, Fourier, Mellin)."""
from build_reference import entry

G = ["transforms"]
SETUP = "t, s, x, k, a, b = symbols('t s x k a b')\nf = function('f', 1)\n"

CREDITS = """
- Tables and operational rules (shift, scaling, multiplication by t^n, division by t, derivatives with initial values,
  convolution, delta and theta): A. Erdelyi et al., *Tables of Integral Transforms* I-II (Bateman Manuscript Project, 1954);
  F. Oberhettinger, *Tables of Mellin Transforms* (1974).
- Non-rational inverse Laplace pairs (sqrt(s), logs, exp(c/s), Bessel and erf kernels): the tables of Erdelyi 1954 ch. 5 and Abramowitz-Stegun 29.3, verified by a numeric forward transform in the tests; Mellin table matching by numeric ratio.
- Inverse Laplace transforms of rational functions: the residue theorem / Heaviside expansion. Per irreducible factor
  q^k of the denominator (partial fractions with FLINT) the residue at a root z is the coefficient of u^(k-1) in
  A(z+u) exp(u t) / Q(u)^k with Q(u) = q(z+u)/u; the roots are summed explicitly (degree <= 2, real form through trigonometric
  functions) or as one `rootSum` (degree >= 3, as in `matrixExp`).
- Fourier transforms of rational functions close the contour in the half plane of the sign of the frequency.
- Fallback by the definite integral: the Mellin-Barnes / Meijer G method of A. Adamchik and O. Marichev, *The algorithm
  for calculating integrals of hypergeometric type functions and its realization in REDUCE system*, ISSAC 1990, and
  K. Roach, *Meijer G function representations*, ISSAC 1997, as used by `integrate`.
- Mathematica's `FourierParameters -> {a, b}` convention is reproduced exactly.
- Single-series Meijer-G class (W7-3), after Adamchik-Marichev 1990: a kernel c t^g pFq(A; B; lam t^M) (Bessel J and I,
  sin, cos, sinh, cosh, erf, erfi of w t^m) is transformed term by term to c Gamma(g + 1) s^(-g-1)
  (p+M)Fq(A, (g+1)/M, ..., (g+M)/M; B; lam M^M/s^M) when that series converges (p + M <= q + 1), and the inverse
  s^(-rho) pFq(A; B; lam/s^M) term by term to an entire function of t; closed forms by the hypergeometric special
  cases and Gauss's contiguity relations (to 1F1(1/2; 3/2; z), erf). t^g exp(-b/t) through 2 (b/s)^(nu/2)
  K_nu(2 sqrt(b s)) (DLMF 10.32.10, elementary for half-integer nu), erfc(c/sqrt(t)) and erfc(a sqrt(t) + k/(2 sqrt(t)))
  (Abramowitz-Stegun 29.3.83, 29.3.89).
- Inverse transforms rational in sqrt(s + a) (times exp(-k sqrt(s + a))): partial fractions in u = sqrt(s + a) and
  the pairs 1/(sqrt(s) - r) (derivatives in r for repeated factors), (alpha u + beta)/(u^2 + c) (erf/erfi), A-S 29.3.37,
  29.3.88. A sum whose terms have no inverse one by one is expanded at s = oo; when the coefficient ratio is a rational
  function of the index (fitted on 16 terms, checked numerically against F at three points) it is a pFq in 1/s^h and
  inverted term by term.
"""

GUIDE = dict(name="transforms", title="Integral transforms",
             summary="Laplace, Fourier (Mathematica's FourierParameters) and Mellin transforms and their inverses: tables, operational rules, delta and theta distributions, residues for rational functions, and the definite-integration engine as the fallback; regions of convergence on request.",
             sections=[("Laplace", ["laplace_transform", "inverse_laplace_transform"]),
                       ("Fourier", ["fourier_transform", "inverse_fourier_transform"]),
                       ("Mellin", ["mellin_transform", "inverse_mellin_transform"]),
                       ("Distributions", ["dirac_delta", "heaviside_theta"])])

GUIDE["tutorial"] = """
Transforms turn differential equations into algebra and propagators into poles. `laplace_transform` and
`inverse_laplace_transform` handle the textbook table, shifts, `heaviside_theta` and `dirac_delta`, and inverse
transforms of rational functions with repeated and complex roots.

```python
from wolfsymb import *
t, s = symbols("t s")
laplace_transform(t**2 * exp(-3*t), t, s)          # 2/(s + 3)^3
inverse_laplace_transform(exp(-s)/(s**2 + 1), s, t) # heavisideTheta(t - 1) sin(t - 1)
```

Results agree with Mathematica on a 177-pair corpus (`tests/differential/transforms`); every pair closes its round trip. See also
[Recurrences and generating functions](guide-recurrences.md) and the integration guide.
"""

ERR = {"E_UNSUPPORTED_DOMAIN": "no table pair, rule or closed-form integral applies, or a pole lies on the real axis (Fourier)"}
KW = dict(setup=SETUP, guides=G, errors=ERR, algorithms=CREDITS)

ENTRIES = [
    entry("laplace_transform", [("laplace_transform(f, t, s, conditions=False)", "the Laplace transform of f(t) (Mathematica's LaplaceTransform).")],
          **KW, aliases=["laplaceTransform", "LaplaceTransform"], returns="expression in s; with conditions=True a pair (F, region of convergence)",
          details=["Linearity, then rules in this order: `heaviside_theta`/`unitStep` and `dirac_delta` factors (and derivatives of delta), exponential factors (shift in s), t^n times a transform (derivatives in s), division by t (an integral over s), derivatives of an undefined function f with the initial values f(0), f'(0), ... as symbols (the transform of f stays `laplaceTransform(f(t), t, s)`), `convolution(f, g, t)`; table: powers with Gamma, sin, cos, sinh, cosh with phase, Bessel J, I and Y_0, erf, erfc, log, log^2, theta(t - a)/sqrt(t^2 - a^2). Kernels with a power argument w t^m (Bessel, trigonometric, erf of sqrt(t), ...) go term by term through their pFq series, t^g exp(-b/t) through K_nu, erfc(c/sqrt(t)) and erfc(a sqrt(t) + k/(2 sqrt(t))) by A-S 29.3. Products of trigonometric functions go through exponentials. Anything else is the integral of f exp(-s t) over (0, oo) by `integrate`.",
                   "`conditions=True` returns the region of convergence as `re(s) > sigma` (and conditions on parameters), as Mathematica's GenerateConditions -> True."],
          examples={"Basic examples": ["laplace_transform(t**2*exp(-3*t), t, s)", "laplace_transform(sin(3*t), t, s)", "laplace_transform(heaviside_theta(t - 2), t, s)",
                                       "%ws\nlaplaceTransform(exp(-a t) sin(w t), t, s)"],
                    "Scope": ["laplace_transform(sin(t)*cos(t), t, s)", "laplace_transform(t**2*sin(2*t), t, s)", "laplace_transform(dirac_delta(t - 1), t, s)",
                              "laplace_transform(besselJ(0, t), t, s)", "laplace_transform(sin(t)/t, t, s)", "laplace_transform(erf(t), t, s)",
                              "laplace_transform(diff(f(t), t, 2), t, s)", "laplace_transform(t**a, t, s, conditions=True)"],
                    "Power-law arguments": ["laplace_transform(besselJ(0, 2*sqrt(a*t)), t, s)", "laplace_transform(erf(sqrt(t)), t, s)",
                                            "laplace_transform(cos(sqrt(t)), t, s)", "laplace_transform(erfc(a/(2*sqrt(t))), t, s)",
                                            "laplace_transform(a*exp(-a**2/(4*t))/(2*sqrt(pi)*t**rational(3, 2)), t, s)",
                                            "laplace_transform(besselJ(2, 3*sqrt(t)), t, s)", "laplace_transform(besselY(0, t), t, s)"]},
          related=["inverse_laplace_transform", "fourier_transform", "mellin_transform"]),
    entry("inverse_laplace_transform", [("inverse_laplace_transform(F, s, t)", "the inverse Laplace transform (Mathematica's InverseLaplaceTransform).")],
          **KW, aliases=["inverseLaplaceTransform", "InverseLaplaceTransform"], returns="expression in t",
          details=["Rational functions of s by residues: a polynomial part gives derivatives of `dirac_delta`, every irreducible factor of the denominator over Q contributes exponentials times polynomials (repeated roots), trigonometric forms for complex pairs, and one `rootSum` for factors of degree >= 3. Factors exp(-a s) give `heaviside_theta(t - a)` times the shifted result. Table (Erdelyi 1954; Abramowitz-Stegun 29.3): s^-a, (s + a)^-b, K_0(a s), asinh(s/w)/sqrt(s^2 + w^2), log(s)^2/s, arctan, s^p exp(-a sqrt(s)) for 2p an integer (erfc and Gaussian kernels), log(s)/s^n and logs of ratios of linear and quadratic factors, s^p exp(+-a/s) (Bessel J_n, I_n, sine, cosine), s^j (s^2 +- w^2)^-(m + 1/2) and (sqrt(s^2 + w^2) - s)^n / (w^n sqrt(s^2 + w^2)) (Bessel J_m, I_m), (s + a)^-1/2, 1/(s sqrt(s + a)) (erf), exp(s^2/(4 w^2)) erfc(s/(2 w))/s^j. Then: functions rational in sqrt(s + a) (partial fractions in sqrt(s + a); erf, erfc, erfi and exp(-k^2/(4t)) kernels), s^-rho exp(c/s^M) and s^-rho (s^M + c)^e term by term (Bessel, 1F1), a shift s -> s + b that makes a factor pure, and for a sum without termwise inverses its series at s = oo."],
          examples={"Basic examples": ["inverse_laplace_transform(1/(s**2 + 1), s, t)", "inverse_laplace_transform(1/(s*(s + 1)), s, t)", "inverse_laplace_transform(exp(-s)/(s**2 + 1), s, t)"],
                    "Scope": ["inverse_laplace_transform(1/(s + 1)**3, s, t)", "inverse_laplace_transform((s + 1)/((s + 1)**2 + 4), s, t)",
                              "inverse_laplace_transform(s**2/(s**2 + 1), s, t)", "inverse_laplace_transform(1/(s**3 + s + 1), s, t)",
                              "inverse_laplace_transform(1/sqrt(s), s, t)", "%ws\ninverseLaplaceTransform(1/(s^3 - 1), s, t)",
                              "inverse_laplace_transform(exp(-a*sqrt(s)), s, t)", "inverse_laplace_transform(exp(-a*sqrt(s))/s, s, t)",
                              "inverse_laplace_transform(log(s)/s, s, t)", "inverse_laplace_transform(log((s + 1)/(s + 2)), s, t)",
                              "inverse_laplace_transform(exp(-a/s)/s, s, t)", "inverse_laplace_transform(1/(s**2 + a**2)**rational(3, 2), s, t)",
                              "inverse_laplace_transform(1/(s*sqrt(s + 1)), s, t)"],
                    "Algebraic in sqrt(s)": ["inverse_laplace_transform(1/(sqrt(s) + 1), s, t)", "inverse_laplace_transform(1/(s**2*sqrt(s + 1)), s, t)",
                                             "inverse_laplace_transform(sqrt(s)/(s + 1), s, t)", "inverse_laplace_transform(exp(-sqrt(s))/(sqrt(s)*(sqrt(s) + 1)), s, t)",
                                             "inverse_laplace_transform(1/sqrt((s + 1)*(s + 2)), s, t)", "inverse_laplace_transform((s**2 + 1)**rational(-1, 3), s, t)",
                                             "# the terms have no inverse one by one; the sum is one series at s = oo\nF = laplace_transform(besselJ(2, 3*sqrt(t)), t, s)\ninverse_laplace_transform(F, s, t)"]},
          related=["laplace_transform"]),
    entry("fourier_transform", [("fourier_transform(f, x, k, parameters=(0, 1), conditions=False)", "sqrt(|b|/(2 pi)^(1-a)) integral of f(x) exp(i b k x) dx for parameters (a, b) (Mathematica's FourierTransform).")],
          **KW, aliases=["fourierTransform", "FourierTransform"], returns="expression in k",
          details=["Gaussians exp(-a x^2 + b x + c), exp(-a |x|), theta, sign, delta and its derivatives, x^n times a transform (derivatives in k), modulation exp(i c x), shifts, trigonometric factors, and rational functions by residues in the upper or lower half plane according to the sign of the frequency (the result is symmetric through `abs`, odd through `sign`, or a `piecewise`). 1/x^n is the principal value (Hadamard part): i pi (i k)^(n-1) sign(k)/(n-1)!; other poles on the real axis raise E_UNSUPPORTED_DOMAIN. A pair c exp(p k), c exp(m k) on the two half lines is written c exp(alpha k - beta |k|), as Mathematica. Other integrands use the definite integral."],
          examples={"Basic examples": ["fourier_transform(exp(-x**2), x, k)", "fourier_transform(1/(1 + x**2), x, k)", "fourier_transform(exp(-x**2), x, k, (1, -1))", "fourier_transform(exp(-x**2), x, k, parameters=(1, -1), conditions=True)",
                                       "%ws\nfourierTransform(exp(-abs(x)), x, k)"],
                    "Scope": ["fourier_transform(x**2*exp(-x**2), x, k)", "fourier_transform(cos(3*x)*exp(-x**2), x, k)", "fourier_transform(heaviside_theta(x)*exp(-x), x, k)",
                              "fourier_transform(dirac_delta(x - 2), x, k)", "fourier_transform(1/(x**2 + 2*x + 2), x, k)", "fourier_transform(exp(-x**2), x, k, (0, 2*pi))"]},
          related=["inverse_fourier_transform", "laplace_transform"]),
    entry("inverse_fourier_transform", [("inverse_fourier_transform(F, k, x, parameters=(0, 1), conditions=False)", "sqrt(|b|/(2 pi)^(1+a)) integral of F(k) exp(-i b k x) dk (Mathematica's InverseFourierTransform).")],
          **KW, aliases=["inverseFourierTransform", "InverseFourierTransform"], returns="expression in x",
          details=["The same rules as `fourier_transform` with the sign of the exponent reversed; a one-sided pole structure gives `heaviside_theta`."],
          examples={"Basic examples": ["inverse_fourier_transform(exp(-k**2/4), k, x)", "inverse_fourier_transform(1/(1 + k**2), k, x)", "inverse_fourier_transform(exp(-k**2/4), k, x, (1, -1))", "inverse_fourier_transform(exp(-k**2/4), k, x, parameters=(0, 1), conditions=True)", "%ws\ninverseFourierTransform(exp(-k^2/4), k, x)"]},
          related=["fourier_transform"]),
    entry("mellin_transform", [("mellin_transform(f, x, s, conditions=False)", "the integral of x^(s-1) f(x) over (0, oo) (Mathematica's MellinTransform).")],
          **KW, aliases=["mellinTransform", "MellinTransform"], returns="expression in s; with conditions=True a pair (M, strip of convergence)",
          details=["x^a factors shift s, exp(-c x^p), (c1 + c2 x^p)^-b, log(1 + c x), sin, cos, arctan, erfc, Bessel J and theta(1 - x) are table entries; anything else is the Mellin integral by `integrate`."],
          examples={"Basic examples": ["mellin_transform(exp(-x), x, s)", "mellin_transform(1/(1 + x), x, s, conditions=True)", "mellin_transform(x**a/(1 + x)**b, x, s)",
                                       "%ws\nmellinTransform(exp(-x^2), x, s)"],
                    "Scope": ["mellin_transform(log(1 + x), x, s)", "mellin_transform(sin(x), x, s)", "mellin_transform(besselJ(0, x), x, s)"]},
          related=["inverse_mellin_transform"]),
    entry("inverse_mellin_transform", [("inverse_mellin_transform(M, s, x)", "the inverse Mellin transform of a product of Gamma functions or a tabulated function (Mathematica's InverseMellinTransform).")],
          **KW, aliases=["inverseMellinTransform", "InverseMellinTransform"], returns="expression in x",
          details=["Gamma(s + a) gives x^a exp(-x), Gamma(s + a) Gamma(b - a - s)/Gamma(b) gives x^a (1 + x)^-b, scalings c^-s, and the table of `mellin_transform` compared at sample points with a constant ratio recovered exactly."],
          examples={"Basic examples": ["inverse_mellin_transform(gamma(s), s, x)", "inverse_mellin_transform(pi/sin(pi*s), s, x)", "inverse_mellin_transform(2**(-s)*gamma(s), s, x)", "%ws\ninverseMellinTransform(gamma(s), s, x)"]},
          related=["mellin_transform"]),
    entry("dirac_delta", [("dirac_delta(x)", "the Dirac delta distribution as an undefined head (Mathematica's DiracDelta); derivatives are diff(dirac_delta(x), x, n).")],
          **KW, aliases=["diracDelta", "DiracDelta"], returns="expression",
          details=["Handled by `laplace_transform`, `fourier_transform` and their inverses (shifts, derivatives of delta, products with smooth functions); not evaluated by `integrate`."],
          examples={"Basic examples": ["laplace_transform(dirac_delta(t - 1), t, s)", "fourier_transform(dirac_delta(x), x, k)", "inverse_laplace_transform(s**2, s, t)"]},
          related=["heaviside_theta", "laplace_transform"]),
    entry("heaviside_theta", [("heaviside_theta(x)", "the unit step as an undefined head (Mathematica's HeavisideTheta); `unit_step` is accepted as well.")],
          **KW, aliases=["heavisideTheta", "HeavisideTheta"], returns="expression",
          details=["Handled by the transforms: theta(t - a) shifts the Laplace transform by exp(-a s); inverse transforms of exp(-a s) R(s) return it."],
          examples={"Basic examples": ["laplace_transform(heaviside_theta(t - 2), t, s)", "inverse_laplace_transform(exp(-s)/s**2, s, t)"]},
          related=["dirac_delta", "laplace_transform"]),
]
