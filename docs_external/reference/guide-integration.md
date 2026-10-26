# Integration and elliptic integrals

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

## Integration

- [`integrate`](integrate.md) — an antiderivative of f in x (no constant).
- [`integration.integrate_numeric`](integration.integrate_numeric.md) — the definite integral as a `Ball`, certified by Arb where possible.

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
```
