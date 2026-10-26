# Definite integrals beyond antiderivatives

`integrate(f, x, a, b)` first tries the Gaussian and elliptic routes, then the methods of
`wolfsymb.definite` described here, then the antiderivative and its limits, and after that the
parametric methods. Every value from these methods is compared with the numerical integral before it is
returned: certified Arb quadrature where it applies, otherwise mpmath (for oscillatory tails and
logarithmic endpoint singularities). Parameters get sample values first, from `assume` when it is given.
`wolfsymb.definite.lastMethod()` reports which method produced the last result and how far to trust it.

## Contour integration (`wolfsymb.residues`)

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

Roots must be expressible in radicals: factors over Q(i) of degree ≤ 2, binomials and biquadratics.
When a root depends on parameters, its half plane (or its side of the unit circle) is decided at the
sample point. Without `assume`, the result is `piecewise(value, conditions, integral(...))`.

If the integrand has simple poles on the real axis, the integral diverges. The result is then its Cauchy
principal value, with the message `W_PRINCIPAL`, for example ∫ cos x/(x − 1) = −π sin 1. A pole of order
two or more on the axis is refused.

## Hyperlogarithms (`wolfsymb.hyperint`)

This route handles rational functions times logarithms, polylogarithms (`hpl`, `mpl`, `PolyLog`), `atan`
and `asin`, on [0, 1], on [a, b] and on [0, ∞). The integrand is written as a sum of terms R(x) G(w; x),
where the G(w; x) are hyperlogarithms. The primitive is computed in the shuffle algebra. The result is
the regularised value at 1 minus the regularised value at 0.

The constants that come out are:
- multiple zeta values and alternating sums, reduced to the Data Mine basis with `zeta_reduce`;
- Dirichlet β values, so Catalan's constant G (the constant `Catalan`);
- dilogarithms at points of Q(i) such as (1 ± i)/2;
- otherwise `mpl(1, …)`.

In the last case, if an integer relation over the basis of constants holds to 80 digits, the simpler form
is returned with `W_IDENTIFIED`, and the exact form is kept in the message data.

```python
integrate(log(x)*log(1 - x)/x, x, 0, 1)          # zeta(3)
integrate(hpl(x, 0, 1)**2/x, x, 0, 1)             # pi^2 zeta(3)/3 - 3 zeta(5)
integrate(log(1 + x)/(1 + x**2), x, 0, 1)         # pi log(2)/8
from wolfsymb.hyperint import iteratedIntegral
iteratedIntegral(1/(1 - x*y*z), [(z, 0, 1), (y, 0, 1), (x, 0, 1)])   # zeta(3)
```

Square roots are removed when they are perfect squares, or by a substitution in four cases: √(1 − t²),
√t, √(1 − t) and √(t(1 − t)). An integrand that needs a letter outside the radicals is not linearly
reducible here (`NotReducible`); an example is an irreducible cubic denominator.

## Parametric integrals (`wolfsymb.telescoping`)

- **Creative telescoping** (Almkvist–Zeilberger) applies to hyperexponential integrands. It finds an
  operator L in d/dt and a certificate G with L f = ∂ₓG. The ODE L F = [G] is solved with `dsolve`. The
  constants come from values of F at a point t₀ inside the region (F and its derivatives), or at a
  boundary point (F only, and bounded solutions at ∞). Example: ∫₀^∞ e^(−x²) cos(tx) dx = √π e^(−t²/4)/2.
  `parametricODE(f, x, a, b, t)` returns the equation when it cannot be solved.
- **Differentiation under the integral sign**: F′(t) = ∫ ∂ₜf dx, then F = ∫F′ dt + F(t₀). Example:
  ∫₀^∞ e^(−tx) sin x/x dx = π/2 − atan t.
- **Moments of K and E** (G&R 6.14x) use K(m) = ∫₀¹ dt/√((1 − t²)(1 − mt²)). The inner integral is
  elementary and the outer one is done by hyperlogarithms: ∫₀¹ K(k²) dk = 2G, ∫₀¹ k K(k²) dk = 1,
  ∫₀¹ E(k²) dk = 1/2 + G.
- **Holonomic integrands** (Chyzak's algorithm, in the form of Koutschan's ansatz; `telescoping.holonomicTelescoping`):
  products of a hyperexponential factor and Bessel J, Y, I, K, Airy, complete elliptic K, E or 0F1/1F1/2F1
  functions of rational arguments (integer powers up to 3). The integrand is the first component of a vector F
  with a Pfaffian system ∂ₓF = A F, ∂ₜF = B F (the vector (g(u), g′(u)) of each special factor, products by
  Kronecker sums). A telescoper Σ cⱼ(t) Dₜʲ and a certificate Q = q·F with Σ cⱼ vⱼ = ∂ₓq + q A (vⱼ the
  coordinates of Dₜʲ f) are found by exact linear algebra over Q(t, parameters); the ODE Σ cⱼ Y⁽ʲ⁾ = [Q]ₐᵇ is
  solved by `dsolve`, and its constants come from values of the integral at a point, or from limits there (the
  Laurent coefficients of the basis must reproduce the value; basis functions singular at the point are
  excluded). Examples (G&R 6.611.1, 6.611.4, 6.618.1, 6.631.4, 6.612.3):
  ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), ∫₀^∞ e^(−ax) J₁(bx) dx = (1 − a/√(a² + b²))/b,
  ∫₀^∞ e^(−ax²) J₀(bx) dx = √π e^(−b²/8a) I₀(b²/8a)/(2√a), ∫₀^∞ e^(−ax) J₀(bx)² dx = 2K(−4b²/a²)/(πa).
  `holonomicODE(f, x, a, b, t)` returns the equation when it is not solved.
- **Euler integrals** come last: x^s e^(−cx) and x^s e^(−cx²) on (0, ∞) give Γ values, and polynomials
  times e^(quadratic) on the real line are done by shifting the contour.

## When no method applies

The error then names the most specific refusal of a method instead of "no antiderivative found": a divergence
shown by a route (∫₀^∞ e^(−x)/x: "the integral diverges at 0: the integrand behaves like x^(−1) …
(Euler integrals)"; a pole of order ≥ 2 on the real axis, which has no principal value; a pole inside a finite
interval), then failed conditions. Every refusal is listed in `err.data["refusals"]`.

## Numerical identification (last resort)

This step runs only for a parameter-free integral that no other method closes. The integral is computed
to about 100 digits. PSLQ then looks, at 50 digits, for an integer relation over small bases built from π,
log 2, ζ(3), ζ(5), G, γ, log π, √2, √3, log(1 + √2) and Γ(1/4)²/√π. The candidate is kept only if it
agrees with the integral to 80 digits. The result carries `W_IDENTIFIED`, and its trust is "identified
(numerical)": it is not a proof.

```python
integrate(log(sin(x)), x, 0, pi/2)                # -pi log(2)/2  (W_IDENTIFIED)
```
