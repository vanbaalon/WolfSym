# Integration, summation and elliptic integrals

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

## Integration

- [`integrate`](integrate.md) — an antiderivative of f in x (no constant).
- [`integration.integrate_numeric`](integration.integrate_numeric.md) — the definite integral as a `Ball`, certified by Arb where possible.
- [`root_sum`](root_sum.md) — the sum of form over the roots t of the polynomial p, with multiplicity (t is bound).
- [`root_sum_explicit`](root_sum_explicit.md) — expr with its rootSum terms written explicitly where possible.

## Elementary and special-function antiderivatives

- [`risch.decide`](risch.decide.md) — an antiderivative of f, None when nothing is found and nothing decided; raises NonElementaryError with a proof.
- [`risch.risch_integrate`](risch.risch_integrate.md) — ("elementary", F), ("nonelementary", proof) or ("undecided", reason).
- [`risch.risch_norman`](risch.risch_norman.md) — an antiderivative from the Risch-Norman ansatz, or None (unverified).
- [`realform.real_continuous`](realform.real_continuous.md) — the antiderivative F of a real integrand f, made real and continuous where f is.

## Elliptic integrals

- [`ellipticK`](ellipticK.md) — the complete elliptic integral of the first kind, parameter m.
- [`ellipticF`](ellipticF.md) — the incomplete elliptic integral of the first kind ∫₀^φ dθ/√(1 − m sin²θ).
- [`ellipticPi`](ellipticPi.md) — the complete elliptic integral of the third kind Π(n|m).
- [`carlsonRF`](carlsonRF.md) — Carlson's R_F = ½∫₀^∞ dt/√((t+x)(t+y)(t+z)).

## Elliptic functions

- [`jacobiSN`](jacobiSN.md) — the Jacobi elliptic function sn(u|m).
- [`weierstrassP`](weierstrassP.md) — Weierstrass's ℘(u; g2, g3).

## Reduction and conversion

- [`elliptic.definite`](elliptic.definite.md) — ∫_lo^hi f dx for f = R(x)/√(cubic or quartic), in Carlson or Legendre form, or None.
- [`elliptic.to_carlson`](elliptic.to_carlson.md) — e with K, E, Π and F, E, Π written in R_F, R_D, R_J.
- [`elliptic.GR`](elliptic.GR.md) — Gradshteyn-Ryzhik's elliptic integrals (modulus k) as WolfSymb expressions (parameter k²).
- [`algint.integrate_algebraic`](algint.integrate_algebraic.md) — an antiderivative of a sum of R(x)·√P terms (deg P ≤ 4), valid around the sample.
- [`algint.integrate_trig`](algint.integrate_trig.md) — an antiderivative of an algebraic function of sin, cos (tan, …) of c·x.
- [`algint.pseudoelliptic`](algint.pseudoelliptic.md) — the pseudo-elliptic decision for ∫ R(x, √P) dx, deg P = 3 or 4: elementary or not, the torsion orders, an antiderivative.
- [`hyperelliptic.reduce`](hyperelliptic.reduce.md) — (G, B, extras): R/√s = d(G√s) + Σ B[i] x^i/√s + Σ A_j/q_j/√s, deg s ≥ 5.
- [`hyperelliptic.numeric_value`](hyperelliptic.numeric_value.md) — (value, radius): F with `integral` nodes at a real point.

## Definite integrals: residues and hyperlogarithms

- [`residues.residueIntegral`](residues.residueIntegral.md) — the value of ∫_a^b f dx by contour integration, or None when the method does not apply.
- [`residues.fourierParts`](residues.fourierParts.md) — {k: R_k} with f = Σ R_k(x) e^{ikx} (R_k rational in x, k free of x), or None.
- [`hyperint.hyperlogIntegrate`](hyperint.hyperlogIntegrate.md) — ∫₀¹ f dx by hyperlogarithms.
- [`hyperint.iteratedIntegral`](hyperint.iteratedIntegral.md) — the multiple integral, innermost variable first (each range a pair of numbers or oo).
- [`hyperint.toHyperlogs`](hyperint.toHyperlogs.md) — f on (0, 1) as {word: rational coefficient} meaning Σ R(x) G(word; x).
- [`hyperint.hyperlogValue`](hyperint.hyperlogValue.md) — the shuffle-regularised value G(word; 1) as an exact expression.

## Definite integrals: parametric methods

- [`telescoping.creativeTelescoping`](telescoping.creativeTelescoping.md) — (coefficients [c_0, ..., c_r], certificate G) with Σ c_j(t) D_tʲ f = D_x G for a hyperexponential f(x, t), or None.
- [`telescoping.parametricODE`](telescoping.parametricODE.md) — the linear ODE Σ c_j F⁽ʲ⁾(t) = h(t) satisfied by F(t) = ∫_a^b f dx, or None.
- [`telescoping.holonomicSystem`](telescoping.holonomicSystem.md) — (F, A, B): a vector F with F[0] = f, ∂ₓF = A F, ∂ₜF = B F, or None.
- [`telescoping.holonomicTelescoping`](telescoping.holonomicTelescoping.md) — (coefficients [c_0, ..., c_r], certificate Q) with Σ c_j D_tʲ f = D_x Q for a holonomic f(x, t), or None.
- [`telescoping.holonomicODE`](telescoping.holonomicODE.md) — the ODE of F(t) = ∫_a^b f dx for a holonomic integrand, or None.
- [`telescoping.ellipticMoment`](telescoping.ellipticMoment.md) — ∫₀¹ g(x) K(x²) dx (or E with kind="E") for a polynomial g, exactly.
- [`besselint.holonomicAntiderivative`](besselint.holonomicAntiderivative.md) — an antiderivative of P(x) g(x) in the module of the special factor g and its derivative, or None.
- [`besselint.mellinIntegral`](besselint.mellinIntegral.md) — ∫₀^∞ f dx for c x^s B(a x), B = K, J, Y, or a product of two equal-argument K or J, by the Mellin table.

## Identification and diagnostics

- [`definite.identifyIntegral`](definite.identifyIntegral.md) — a closed form of a parameter-free definite integral found by an integer relation, or None.
- [`definite.lastMethod`](definite.lastMethod.md) — how the last definite integral of the definite routes was obtained: method, trust, principal value, conditions.
- [`definite.dirichletBeta`](definite.dirichletBeta.md) — Dirichlet's β(n) = Σ_{k≥0} (−1)^k/(2k + 1)ⁿ for an integer n ≥ 1, exactly.

## Sums and products

- [`sum`](sum.md) — the sum of e for k = a, ..., b.
- [`product`](product.md) — the product of e for k = a, ..., b.
- [`summation.closed_sum`](summation.closed_sum.md) — Σ_{k=a}^{b} f in closed form, with symbolic a, b or b = oo.
- [`summation.closed_product`](summation.closed_product.md) — Π_{k=a}^{b} f with a symbolic upper bound, as factorials and Pochhammer symbols.

## Tutorial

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
