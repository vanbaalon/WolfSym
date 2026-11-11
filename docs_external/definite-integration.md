# Integration and summation

`integrate` computes antiderivatives and definite integrals; `sum` and `product` (scripts) and
`wolfsymb.summation.closed_sum` (Python) compute sums in closed form. This guide shows what each route does,
which conventions the answers follow and how far each result can be trusted. Every function named here has a
reference page (see [the list at the end](#reference-pages)).

| | Python | Script (`.ws`) | Mathematica name |
|---|---|---|---|
| antiderivative | `integrate(f, x)` | `integrate(f, x)` | `Integrate[f, x]` |
| definite integral | `integrate(f, x, a, b)` | `integrate(f, x, a, b)`, `integrate[x : a .. b](f)` | `Integrate[f, {x, a, b}]` |
| numerical value (certified) | `integrate(f, x, a, b, backend="arb")` | `N(integrate(f, x, a, b), 20)` | `NIntegrate` (not translated) |
| sum | `summation.closed_sum(f, k, a, b)` | `sum[k : a .. b](f)` | `Sum[f, {k, a, b}]` |
| product | `summation.closed_product(f, k, a, b)` | `product[k : a .. b](f)` | `Product[f, {k, a, b}]` |

In the Mathematica package the same engines are `WIntegrate` and `WSum` (see [WolfSymb in Mathematica](mathematica.md)).

## How results are checked

- **Antiderivatives** are differentiated and compared with the integrand before they are returned (exactly,
  or numerically for rewritings that hold by construction).
- **Definite integrals** are compared with the numerical integral at sample values of the parameters:
  certified Arb quadrature where it applies, mpmath for oscillatory tails and logarithmic endpoint
  singularities. A candidate that disagrees is discarded.
- **Two kinds of results carry a message** (a `WolfSymbWarning`, see `wolfsymb.messages`):
  - `W_PRINCIPAL`: the integral diverges at simple poles on the path and the value is its Cauchy principal
    value;
  - `W_IDENTIFIED`: the value was found by an integer-relation search (PSLQ at 50 digits, re-checked to
    80 digits). It is a numerical identification, not a proof.
- **Refusals.** When no method applies, `UnsupportedDomainError` names the most specific reason (a
  divergence, a pole inside the interval, a failed condition). An indefinite integral that the Risch algorithm
  proves non-elementary raises `NonElementaryError` (code `E_NOT_ELEMENTARY`) with the proof.

```python
from wolfsymb import *
from fractions import Fraction
x, t, a, b, k, n, s = symbols("x t a b k n s")
integrate(x * sin(3*x), x)
```

## Antiderivatives

### Rational functions

Hermite reduction and the Lazard–Rioboo–Trager algorithm (C++ on FLINT) give the rational part and the
logarithmic part. The logarithmic part is written with real logarithms and arctangents of polynomials
(Rioboo's algorithm, no spurious jumps on the real line) when the roots have compact radicals: degree ≤ 2,
pure cubics, quartics that split over a real quadratic or biquadratic field, binomials and cyclotomic
denominators (with cos(qπ), sin(qπ) as Mathematica writes them). Otherwise the part stays a `rootSum` over the
poles, as Mathematica's `RootSum`; it is real and continuous between real poles, its derivative and limits are
computed, and `root_sum_explicit` writes the explicit form where one exists.

```python
integrate((x**2 + 1)/(x**4 - x**2 + 1), x)      # atan(x) + atan(x^3)
integrate(1/(x**4 + 1), x)
integrate(1/(x**3 + x + 1), x)                   # rootSum over the poles
```

### Elementary transcendental integrands: Risch

After the rules (polynomials times exp, sin, cos, log; substitution), `risch.decide` runs Risch–Norman's
ansatz, then the transcendental Risch algorithm (towers of exp and log over Q(i)(x), trigonometric functions
through exp(ix)), then a special-function ansatz. The Risch algorithm is a decision procedure: when it proves
that no elementary antiderivative exists, and no special-function answer is found (or `special=False`),
`NonElementaryError` is raised and `err.data["proof"]` states the proof.

```python
integrate(log(x)**2, x)
integrate(x*exp(x)*cos(x), x)
integrate(exp(x)/x, x)                            # a special-function answer: Ei(x)
from wolfsymb.errors import NonElementaryError
try:
    integrate(exp(x**2), x, special=False)
except NonElementaryError as err:
    print(err.data["proof"])
```

Special-function answers use the heads `expIntegralEi`, `logIntegral`, `erf`, `erfi`, `sinIntegral`,
`cosIntegral`, `sinhIntegral`, `coshIntegral`, `fresnelS`, `fresnelC`, `polyLog` and, for
x^α(A + B x^β)^γ, `hypergeometric2F1` (the incomplete Beta function).

```python
integrate(sin(x)/x, x), integrate(1/log(x), x), integrate(log(x)/(1 - x), x)
```

### Real and continuous forms; sec, csc, cot

For real integrands the answer is made real and continuous wherever the integrand is finite
(`realform.real_continuous`): logarithms of sign-changing functions become log(B²)/2, (1/2) log((1 + sin x)/(1 − sin x))
becomes atanh(sin x), and arctangents that jump where tan(x/2) passes through infinity are rewritten (Jeffrey
and Rich). Logarithms of polynomials keep the usual form (log x for 1/x). `sec`, `csc`, `cot` and `sech`,
`csch`, `coth` are heads of their own; integrate works through sin and cos and writes the answer with the
reciprocal heads again where that is not longer.

```python
integrate(sec(x), x), integrate(sec(x)**3, x), integrate(csc(x)**2, x)
integrate(1/(2 + cos(x)), x)                      # continuous on the whole real line
```

### Algebraic integrands and elliptic integrals

Integrands R(x, √P) with deg P ≤ 4, and algebraic functions of sin and cos, go through `algint`. Quadratic
radicands give elementary answers; cubic and quartic ones give elliptic integrals in Legendre form. A quartic
without real roots gives an antiderivative that is real and continuous on the whole real line, third kind (Π)
included: `integrate(1/((x - 2)*sqrt(x**4 + 1)), x)` is a combination of F, Π(n, φ|1/2) and logarithms with the
continuous amplitude φ = acos(…) ∈ (0, π); a pole on the real loop uses Cauchy's principal value written without
complex Π. When the radicand and the poles split the line into several intervals, the answer is a `piecewise`
function with one formula per interval (an interval without a closed form gets an unevaluated `integral` from its
sample point). Pseudo-elliptic integrals are decided by the torsion test (`algint.pseudoelliptic`): when the
residue divisor is torsion on the elliptic curve y² = P the answer is a logarithm of an algebraic function,
otherwise an elliptic integral remains. The test also decides for one parameter (Euler's family
(x² − 1)/((x² + 1)√(x⁴ + a x² + 1)) is elementary for every a; Kubert's torsion families give the parameter values
at which dx/(x y) plus a holomorphic part becomes elementary) and for residue fields of degree up to 12.

Radicands of degree ≥ 5 (genus ≥ 2): Hermite reduction in the hyperelliptic function field
(`hyperelliptic.reduce`). The elementary part is explicit — ∫ d(y·r(x)) is returned in closed form — and so are
logarithms of Pell-Abel units; the remaining holomorphic and second-kind classes x^i/√P stay as unevaluated
`integral(f(t), t, x0, x)` nodes, evaluated with certified quadrature by `hyperelliptic.numeric_value`.

Conventions: WolfSymb, like Mathematica, uses the parameter m = k²: `ellipticF(phi, m)`, `ellipticE(phi, m)`,
`ellipticPi(n, phi, m)`, `ellipticK(m)`. Gradshteyn–Ryzhik write the modulus k; `wolfsymb.elliptic.GR`
converts (F(φ, k) = `ellipticF(phi, k**2)`). Carlson's symmetric forms are `carlsonRF`, `carlsonRD`,
`carlsonRJ`, `carlsonRC`, `carlsonRG`; `elliptic.to_carlson` rewrites Legendre forms in them.

```python
integrate(1/sqrt(1 - k**2*sin(x)**2), x)          # F(x | k^2)
integrate(sqrt(x**2 + x + 1), x)                  # elementary
integrate(x/sqrt(x**4 + 10*x**2 - 96*x - 71), x)  # Chebyshev's pseudo-elliptic integral: one logarithm
from wolfsymb.algint import pseudoelliptic
pseudoelliptic(x**2/sqrt(x**4 + x + 1), x)["elementary"]
integrate(1/((x - 2)*sqrt(x**4 + 1)), x)           # real and continuous on the line (Π in Legendre's form)
integrate(diff(sqrt(x**5 + x + 1)/(x**2 + 1), x), x)   # genus 2: sqrt(x^5 + x + 1)/(x^2 + 1)
```

## Definite integrals

### How a definite integral is computed

`integrate(f, x, a, b)` tries, in this order:

1. Gaussian moments and the elliptic route (Carlson's reduction of R(x)/√(cubic or quartic));
2. contour integration, moments of K and E, and hyperlogarithms for parameter-free integrands;
3. the antiderivative and its limits at the endpoints (a pole inside the interval is refused, never
   integrated over);
4. hyperlogarithms with parameters, creative telescoping, differentiation under the integral sign, and Euler
   integrals (Γ, Beta and hypergeometric values);
5. for parameter-free integrals only, numerical identification.

Parameters get sample values first: from `assume` when it is given (a string of inequality chains such as
`"a > b > u > c"` or `"0 < k < 1 && p > 0"`). Without `assume`, a result whose form depends on the region is
`piecewise(value, region, integral(...))`, and a result valid under a convergence condition is
`piecewise(value, condition, divergent())`. `wolfsymb.definite.lastMethod()` reports which of the routes in
steps 2, 4 and 5 produced the last result and how far to trust it.

```python
integrate(x**2*exp(-x), x, 0, oo)
c, u = symbols("c u")
integrate(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, assume="a > b > u > c")
from wolfsymb.definite import lastMethod
integrate(1/(x**4 + 1), x, -oo, oo), lastMethod()["method"]
```

### Certified numerical values

`backend="arb"` returns a `Ball` (`integration.integrate_numeric`): Arb's rigorous integrator in analytic mode
(branch cuts checked), after substitutions that remove endpoint singularities and splitting at kinks and
jumps. When Arb cannot certify, a double-exponential estimate is returned with `.certified` False.

```python
integrate(besselK(0, x), x, 0, oo, backend="arb", digits=20)
```

### Contour integration (`wolfsymb.residues`)

| Integrand and interval | Method | Example |
|---|---|---|
| rational R(x) on (−∞, ∞) | residues in the upper half plane | ∫ dx/(x⁴ + 1) = π/√2 |
| R(x) cos(kx), R(x) sin(kx), R(x) e^{ikx} on (−∞, ∞) | Jordan's lemma; each exponential closes in its own half plane | ∫ cos x/(1 + x²) = π/e |
| poles on the real axis | the average of the contours just above and just below the axis | ∫ sin²x/x² = π |
| even integrands on (0, ∞) | half of the real line | ∫₀^∞ sin x/x = π/2 |
| x^(a−1) R(x) on (0, ∞), a not an integer | keyhole: π/sin(πa) Σ Res (−z)^(a−1) R | ∫₀^∞ x^(−1/2)/(1 + x) = π |
| c x^p/(xⁿ + b) on (0, ∞), b > 0 | b^((p+1)/n − 1) π/(n sin((p+1)π/n)) directly (G&R 3.241.2) | ∫₀^∞ dx/(x⁸ + 1) = π/(8 sin(π/8)) |
| R(x) logⁿx on (0, ∞) | residues of R(z) log(−z)ⁿ⁺¹ | ∫₀^∞ log²x/(1 + x²) = π³/8 |
| rational in sin t, cos t over a period | z = e^{it}, residues inside the unit circle | ∫₀^{2π} dt/(a + b cos t) = 2π/√(a² − b²) |
| R(x) cos(kx), sin(kx), e^{ikx} on a finite [a, b] | partial fractions; Ei(ik(x − c)) or −E₁(−ik(x − c)) of complex arguments, chosen by the half plane of the pole c so that the antiderivative is continuous on [a, b]; a pole inside [a, b] is refused | ∫₀¹ cos x/(1 + x²) dx = (i/4)(e⁻¹(Ei(1 − i) − Ei(1 + i)) + …) |

Roots must be expressible in radicals: factors over Q(i) of degree ≤ 2, binomials and biquadratics. When a
root depends on parameters, its half plane (or its side of the unit circle) is decided at the sample point.

```python
integrate(cos(x)/(1 + x**2), x, -oo, oo)
integrate(sin(x)**2/x**2, x, -oo, oo)
integrate(x**Fraction(-1, 2)/(1 + x), x, 0, oo)
integrate(1/(2 + cos(t)), t, 0, 2*pi)
integrate(cos(x)/(1 + x**2), x, 0, 1)             # finite interval: Ei of complex arguments
```

### Principal values

If the integrand has simple poles on the real axis, the integral diverges; the result is its Cauchy
principal value, with the message `W_PRINCIPAL`. A pole of order two or more on the axis is refused (there is
no principal value).

```python
integrate(cos(x)/(x - 1), x, -oo, oo)            # -pi sin(1), with W_PRINCIPAL
```

### Hyperlogarithms (`wolfsymb.hyperint`)

Rational functions times logarithms, polylogarithms (`hpl`, `mpl`, `polyLog`), `atan` and `asin`, on [0, 1],
on [a, b] and on [0, ∞). The integrand is written as a sum of terms R(x) G(w; x) with hyperlogarithms G
(`hyperint.toHyperlogs`), the primitive is computed in the shuffle algebra, and the result is the regularised
value at the upper limit minus the value at the lower one. The constants that come out are:

- multiple zeta values and alternating sums, reduced to the Data Mine basis with `zeta_reduce`;
- Dirichlet β values, so Catalan's constant G (the constant `Catalan`);
- dilogarithms at points of Q(i) such as (1 ± i)/2;
- otherwise `mpl(1, …)`. If an integer relation over a basis of constants then holds to 80 digits, the
  simpler form is returned with `W_IDENTIFIED` and the exact form is kept in the message data.

Square roots are removed when they are perfect squares, or by a substitution in four cases: √(1 − t²), √t,
√(1 − t) and √(t(1 − t)). An integrand that needs a letter outside the radicals (an irreducible cubic
denominator) is not linearly reducible here (`hyperint.NotReducible`).

```python
integrate(log(x)*log(1 - x)/x, x, 0, 1)          # zeta(3)
integrate(hpl(x, 0, 1)**2/x, x, 0, 1)             # pi^2 zeta(3)/3 - 3 zeta(5)
integrate(log(1 + x)/(1 + x**2), x, 0, 1)         # pi log(2)/8
integrate(atan(x)/x, x, 0, 1)                     # Catalan
from wolfsymb.hyperint import iteratedIntegral
y, z = symbols("y z")
iteratedIntegral(1/(1 - x*y*z), [(z, 0, 1), (y, 0, 1), (x, 0, 1)])   # zeta(3)
```

### Parametric integrals (`wolfsymb.telescoping`)

- **Creative telescoping** (Almkvist–Zeilberger, `telescoping.creativeTelescoping`) for hyperexponential
  integrands: an operator L in d/dt and a certificate G with L f = ∂ₓG. The ODE L F = [G] is solved with
  `dsolve`; its constants come from values of F (and its derivatives) at a point inside the region, or at a
  boundary point (bounded solutions at ∞). `telescoping.parametricODE(f, x, a, b, t)` returns the equation
  when it cannot be solved.
- **Holonomic integrands** (Chyzak's algorithm in the form of Koutschan's ansatz,
  `telescoping.holonomicTelescoping`): products of a hyperexponential factor and Bessel J, Y, I, K, Airy,
  complete elliptic K, E or 0F1/1F1/2F1 functions of rational arguments (integer powers up to 3). The integrand
  is the first component of a vector with a Pfaffian system (`telescoping.holonomicSystem`); a telescoper and
  a certificate are found by exact linear algebra over Q(t, parameters), and the constants of the ODE come from
  values of the integral at a point or from limits there. `telescoping.holonomicODE` returns the equation.
  sin, cos, sinh, cosh (as second-order factors with g″ = ∓g), legendreP and legendreQ (Legendre's equation, any
  type) are accepted as factors too. For K_n and Y_n at 0 the endpoint limits use the Frobenius series with
  log(x/2) (`besselint.bessel_limit`), never a Taylor expansion; constants of the ODE solution come from values of
  the integral, the Frobenius series at a singular basis function, the leading Laplace asymptotics
  F ~ e^(−pa) g(a)/p of ∫ₐ^∞ e^(−px) g(x) dx (with K_ν(z) ~ √(π/2z) e^(−z)) or, last, the numerical integral at
  three parameter values (the constant must be a simple multiple of 1, π, √π, log 2 or 1/π and reproduce all three).
  G&R 7.141.5: ∫₁^∞ e^(−px) P_ν(x) dx = √(2/(πp)) K_(ν+½)(p); ∫₀^∞ K₀(ax) cos(tx) dx = π/(2√(a² + t²));
  ∫₀^∞ K₀(x) sin(tx) dx = asinh(t)/√(1 + t²); ∫₀^∞ x K₀(x) J₀(tx) dx = 1/(1 + t²).
- **Mellin transforms of Bessel functions** (`besselint.mellinIntegral`, before the antiderivative route):
  ∫₀^∞ x^s K_ν(ax) dx = 2^(s−1) a^(−s−1) Γ((s+1+ν)/2) Γ((s+1−ν)/2) for s + 1 > |ν| (the condition is recorded),
  the J and Y analogues and the products K_μ K_ν, J_μ J_ν of equal arguments; ∫₀^∞ x^s K₀(x) dx = 2^(s−1) Γ((s+1)/2)².
- **Holonomic antiderivatives** (`besselint.holonomicAntiderivative`): P(x) g(x) with an antiderivative in the module
  of g and g′ (∫K(m) dm = 2(E − (1 − m)K), ∫x J₀(x) dx = x J₁(x), ∫P_ν dx = (x P_ν − P_(ν−1))/(ν + 1)), so that
  ∫₀¹ K(tx) dx = 2(E(t) − (1 − t)K(t))/t; ∫J₀ and ∫K₀ need Struve functions and are not found.
- **Differentiation under the integral sign**: F′(t) = ∫ ∂ₜf dx, then F = ∫F′ dt + F(t₀).
- **Moments of K and E** (G&R 6.14x, `telescoping.ellipticMoment`): ∫₀¹ K(k²) dk = 2G, ∫₀¹ k K(k²) dk = 1,
  ∫₀¹ E(k²) dk = 1/2 + G.
- **Euler integrals** come last: x^s e^(−cx) and x^s e^(−cx²) on (0, ∞) give Γ values; polynomials times
  e^(quadratic) on the real line are done by shifting the contour; ∫ₗᵘ (x − l)^p (u − x)^q (e + fx)^r and
  related Laplace-type integrals give Beta·2F1, Beta·1F1 and Γ·U, with their convergence strips as the region
  of a piecewise result.

```python
integrate(exp(-x**2)*cos(t*x), x, 0, oo)          # sqrt(pi) exp(-t^2/4)/2
integrate(exp(-a*x)*besselJ(0, b*x), x, 0, oo, assume="a > 0 && b > 0")   # 1/sqrt(a^2 + b^2)
integrate(ellipticK(x**2), x, 0, 1)               # 2 Catalan
integrate(besselK(0, x)*x**s, x, 0, oo, assume="s > 0")        # 2^(s-1) Gamma((s+1)/2)^2
integrate(ellipticK(t*x), x, 0, 1, assume="0 < t < 1")        # 2 (E(t) - (1 - t) K(t))/t
integrate(besselK(0, x)*cos(t*x), x, 0, oo, assume="t > 0")    # pi/(2 sqrt(1 + t^2))
from wolfsymb.telescoping import parametricODE
parametricODE(exp(-t*x**2), x, 0, oo, t)["equation"]
```

### Numerical identification (last resort)

This step runs only for a parameter-free integral that no other method closes. The integral is computed to
about 100 digits. PSLQ then looks, at 50 digits, for an integer relation over small bases built from π,
log 2, ζ(3), ζ(5), G, γ, log π, √2, √3, log 3, log(1 + √2) and Γ(1/4)²/√π (`definite.identifyIntegral`). The
candidate is kept only if it agrees with the integral to 80 digits. The result carries `W_IDENTIFIED`, and its
trust is "identified (numerical)": it is not a proof. Integrands with logarithmic endpoint singularities (K(x²)
at x = 1) are integrated by mpmath's tanh-sinh when Arb's integrator does not converge: ∫₀¹ K(k²)/(1 + k) dk = π²/8,
∫₀¹ K(k²)/(1 + k)² dk = (π² + 4)/16 and ∫₀¹ E(k²)/(1 + k)² dk = (π² − 4)/8 are found this way (weights with other
poles, such as 1/(1 + k²), have no relation over these bases). Constants of weight ≥ 3 of hyperlogarithms with
letters that are roots of unity of order 4 (and 3, 6) are searched over graded bases of the level (π, log 2 | G |
ζ(3), Im Li₃((1 + i)/2) | Li₄(1/2), β(4), Re/Im Li₄((1 + i)/2); for levels 3 and 6 π, log 2, log 3 | ψ′(1/3) | ζ(3),
Li₃(1/3), each also times √3) and certified to 160 digits (trust "identified (numerical, checked to 160 digits)");
the search stops after 2.5 s and the exact hyperlogarithm form stays.

```python
from wolfsymb import messages
with messages.collect() as got:
    value = integrate(log(sin(x)), x, 0, pi/2)
value, [m.code for m in got], lastMethod()["trust"]
```

### When no method applies

The error names the most specific refusal of a method instead of "no antiderivative found": first a
divergence shown by a route (∫₀^∞ e^(−x)/x diverges at 0), a pole of order ≥ 2 on the real axis (no
principal value), a pole inside a finite interval, then failed conditions. Every refusal is listed in
`err.data["refusals"]`.

```python
try:
    integrate(exp(-x)/x, x, 0, oo)
except Exception as err:
    print(err.code, "-", err)
```

## Sums and products

`sum[k : a .. b](f)` in scripts, `Sum` through the converter and `wolfsymb.summation.closed_sum(f, k, a, b)`
in Python share one engine. With numeric bounds a script sum adds the terms exactly; with a symbolic or
infinite bound it returns a closed form, or an error that says why there is none. Python has no `sum` export
(the builtin `sum` adds lists); `binomial`, `factorial` and `pochhammer` are script functions, built in Python
with `parse("binomial(n, k)")` or written with `gamma`.

| Summand | Method | Example |
|---|---|---|
| polynomial | Faulhaber, by exact interpolation | Σ k² = n³/3 + n²/2 + n/6 |
| geometric c rᵏ, polynomial × rᵏ | closed formula | Σ k 2ᵏ = (n − 1) 2ⁿ⁺¹ + 2 |
| rational | partial fractions and polygamma; ζ(2j) by Bernoulli numbers | Σ 1/k² = π²/6, Σ (−1)ᵏ/(2k + 1)² = G |
| hypergeometric term | pFq, closed by Chu–Vandermonde, Gauss, Kummer, Pfaff–Saalschütz, Dixon, Dougall when their conditions are decided | Σ binomial(n, k)² = (2n)!/(n!)² |
| finite, symbolic bound | Gosper's algorithm; Zeilberger (orders up to 3, budgeted) with Petkovšek's Hyper: homogeneous recurrences of order ≤ 3, inhomogeneous ones through a particular solution Σ R_j(n) h_j(n) (Abramov's universal denominator, one rational solution per group of similar terms), 2-fold hypergeometric solutions (Σ (−1)ᵏ binomial(n, k)² with cos(πn/2)) | Σ k·k! = (n + 1)! − 1; Σ binomial(n − k, k) (Binet's form); Σ binomial(n, k) binomial(n + k, k) xᵏ = P_n(1 + 2x) |
| binomial(n, m k) | multisection with roots of unity, real polar form | Σ binomial(n, 3k) = (2ⁿ + 2 cos(nπ/3))/3 |

Infinite sums must converge: a rational summand needs deg(den) ≥ deg(num) + 2 (or residues summing to 0), a
numeric geometric ratio |r| < 1. `assume` (Python) and symbols declared positive (`assume(n > 0)` in scripts)
decide the conditions of the summation theorems (Gauss: Re(c − a − b) > 0); without them the answer may stay a
hypergeometric head. Every hypergeometric closed form is checked exactly at several values of the bound or
numerically.

```python
from wolfsymb.summation import closed_sum, closed_product
closed_sum(k**2, k, 1, n), closed_sum(1/k**2, k, 1, oo)
closed_sum(parse("binomial(n, 3 k)"), k, 0, oo)
closed_sum(parse("(-1)^k binomial(2 n, k)^3"), k, 0, 2*n)          # Dixon
c = symbol("c")
F = parse("pochhammer(a, k) pochhammer(b, k)/(pochhammer(c, k) factorial(k))")
closed_sum(F, k, 0, oo), closed_sum(F, k, 0, oo, assume="c > a + b")   # Gauss's theorem needs the condition
closed_product(k + Fraction(1, 2), k, 1, n)                          # pochhammer(3/2, n)
```

The same in a script:

```ws
sum[k : 1 .. n](1/(k (k + 1)))
sum[k : 0 .. inf]((-1)^k/(2 k + 1))
sum[k : 0 .. n](binomial(n, k)^2)
product[k : 1 .. n](k)
integrate[x : 0 .. 1](log(x) log(1 - x)/x)
integrate(sec(x)^3, x)
```

## Messages and errors

| Code | Kind | When |
|---|---|---|
| `W_PRINCIPAL` | message | the value is a Cauchy principal value |
| `W_IDENTIFIED` | message | the value was identified numerically (not proved) |
| [`E_NOT_ELEMENTARY`](errors/E_NOT_ELEMENTARY.md) | error (`NonElementaryError`) | the Risch algorithm proves that no elementary antiderivative exists |
| [`E_UNSUPPORTED_DOMAIN`](errors/E_UNSUPPORTED_DOMAIN.md) | error | no method applies; the reason is in the message and `err.data["refusals"]` |

Messages can be silenced with `messages.off("W_IDENTIFIED")` or collected with `messages.collect()`; see
[the error and message codes](errors/index.md).

## Reference pages

- Entry points: [`integrate`](reference/integrate.md), [`integration.integrate_numeric`](reference/integration.integrate_numeric.md),
  [`root_sum`](reference/root_sum.md), [`root_sum_explicit`](reference/root_sum_explicit.md),
  [`sum`](reference/sum.md), [`product`](reference/product.md),
  [`summation.closed_sum`](reference/summation.closed_sum.md), [`summation.closed_product`](reference/summation.closed_product.md).
- Antiderivatives: [`risch.decide`](reference/risch.decide.md), [`risch.risch_integrate`](reference/risch.risch_integrate.md),
  [`risch.risch_norman`](reference/risch.risch_norman.md), [`realform.real_continuous`](reference/realform.real_continuous.md),
  [`algint.integrate_algebraic`](reference/algint.integrate_algebraic.md), [`algint.integrate_trig`](reference/algint.integrate_trig.md),
  [`algint.pseudoelliptic`](reference/algint.pseudoelliptic.md).
- Elliptic integrals: [`ellipticK`](reference/ellipticK.md), [`ellipticF`](reference/ellipticF.md),
  [`ellipticPi`](reference/ellipticPi.md), [`carlsonRF`](reference/carlsonRF.md),
  [`elliptic.definite`](reference/elliptic.definite.md), [`elliptic.to_carlson`](reference/elliptic.to_carlson.md),
  [`elliptic.GR`](reference/elliptic.GR.md).
- Definite methods: [`residues.residueIntegral`](reference/residues.residueIntegral.md),
  [`hyperint.hyperlogIntegrate`](reference/hyperint.hyperlogIntegrate.md), [`hyperint.iteratedIntegral`](reference/hyperint.iteratedIntegral.md),
  [`telescoping.creativeTelescoping`](reference/telescoping.creativeTelescoping.md),
  [`telescoping.holonomicTelescoping`](reference/telescoping.holonomicTelescoping.md),
  [`telescoping.ellipticMoment`](reference/telescoping.ellipticMoment.md),
  [`definite.identifyIntegral`](reference/definite.identifyIntegral.md), [`definite.lastMethod`](reference/definite.lastMethod.md).
- Functions in answers: [`sec`](reference/sec.md), [`sech`](reference/sech.md), [`sinIntegral`](reference/sinIntegral.md),
  [`logIntegral`](reference/logIntegral.md), [`erfi`](reference/erfi.md), [`fresnelS`](reference/fresnelS.md),
  [`polyLog`](reference/polyLog.md), [`Catalan`](reference/Catalan.md), [`trig.exact_values`](reference/trig.exact_values.md).
- Guide pages of the reference: [Integration, summation and elliptic integrals](reference/guide-integration.md),
  [Integration, differential equations and variational calculus](reference/guide-derivations.md).
