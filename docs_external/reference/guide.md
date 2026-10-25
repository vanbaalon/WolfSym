# guide

> `guide()`  
> the list of guides.
>
> `guide(name)`  
> one guide: its sections and functions.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
print(guide())
```
```text
algebras: Commutative quotients and noncommutative algebras
calculus: Calculus, series, limits and numerics
core: Expressions, syntax and contexts
derivations: Integration, differential equations and variational calculus
eta-zeta: η-functions, zeta values and polylogarithms
geometry: Metrics in components
integration: Integration and elliptic integrals
polynomials: Polynomials, rational functions, linear systems and code generation
script-language: Scripts: the language
script-lists: Scripts: lists and structure
script-math: Scripts: mathematics, matrices and geometry
scripts: Scripts (.ws): derivations in FacetIR syntax
tensors: Indexed tensors
trigonometry: Trigonometric identities
```

```python
print(guide('integration'))
```
```text
Integration and elliptic integrals

Antiderivatives and definite integrals, exact where possible and always checked: an antiderivative is
differentiated (or compared with certified quadrature), a definite result is compared with the numerical
integral at sample values of the parameters. Integrands R(x, sqrt(P)) with P of degree 3 or 4 are reduced by
Carlson's method to R_F, R_D, R_J and written in Legendre's F, E, Pi; trigonometric forms such as
1/sqrt(1 - k^2 sin^2 x) give G&R's F(x, k), E(x, k), Pi(x, n, k). On Gradshteyn-Ryzhik 3.13-3.18 (583 definite
entries) 575 are solved, all correct, in a median 6 ms; on 2.58-2.62 (298 indefinite entries) 290.
Conventions: Mathematica's parameter m = k^2 (ellipticF(phi, m)); wolfsymb.elliptic.GR converts from G&R's
modulus k.

Integration
  integrate                Antiderivative or definite integral of f in x, every result checked.
  integration.integrate_numeric Numerical definite integral: certified ball arithmetic, else a double-exponential estimate.

Elliptic integrals
  ellipticK                the complete elliptic integral of the first kind, parameter m.
  ellipticF                The incomplete elliptic integrals F(φ|m) and E(φ|m), parameter m = k².
  ellipticPi               The elliptic integral of the third kind Π(n; φ|m).
  carlsonRF                Carlson's symmetric elliptic integrals R_F, R_D, R_J, R_C, R_G.

Elliptic functions
  jacobiSN                 Jacobi's elliptic functions sn, cn, dn and the amplitude am, parameter m.
  weierstrassP             Weierstrass's elliptic functions ℘, ℘', ζ, σ for invariants g2, g3.

Reduction and conversion
  elliptic.definite        Definite elliptic integrals by Carlson's reduction (the engine behind integrate's elliptic route).
  elliptic.to_carlson      Legendre's elliptic integrals rewritten in Carlson's symmetric forms.
  elliptic.GR              Gradshteyn-Ryzhik's modulus conventions: F(φ, k) = ellipticF(φ, k²), Π(φ, n, k) = ellipticPi(n, φ, k²).
  algint.integrate_algebraic Indefinite integrals of algebraic functions R(x, √P): elementary, or with elliptic integrals.
  algint.integrate_trig    Trigonometric-algebraic integrands by t = sin, cos, tan or tan(x/2), back in G&R's F(x, k), E(x, k).
```

## Related functions

[`help`](help.md) · [`names`](names.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
