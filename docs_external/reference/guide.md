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
hypergeometric: Hypergeometric functions
hypergeometric-continuation: Hypergeometric continuation, monodromy and asymptotics
hypergeometric-multivariate: Multivariate hypergeometric functions (Appell, Lauricella, Horn)
hypergeometric-symbolic: Hypergeometric shifts, poles and limits
hypergeometric-visual: Hypergeometric functions: fast batches, plots and visual analysis
integration: Integration and elliptic integrals
polynomials: Polynomials, rational functions, linear systems and code generation
script-language: Scripts: the language
script-lists: Scripts: lists and structure
script-math: Scripts: mathematics, matrices and geometry
scripts: Scripts (.ws): derivations in FacetIR syntax
tensors: Indexed tensors
trigonometry: Trigonometric identities
visualization: Plotting: scripts and wolfsymb.viz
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
1/sqrt(1 - k^2 sin^2 x) give G&R's F(x, k), E(x, k), Pi(x, n, k). Pseudo-elliptic integrals are decided by the
torsion test: an elementary answer (logarithms of algebraic functions) when the residue divisor is torsion on the
elliptic curve, else "not elementary" (`algint.pseudoelliptic`). On Gradshteyn-Ryzhik 3.13-3.18 (583 definite
entries) all are solved, all correct, in a median 6 ms; on 2.58-2.62 (298 indefinite entries) all.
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
  algint.pseudoelliptic    Decides whether an integral of R(x, √P) (deg P = 3, 4, rational coefficients) is elementary.
```

### Scripts

```ws
guide("scripts")
```
```text
Scripts (.ws): derivations in FacetIR syntax

A WolfSymb script is a derivation written in the FacetIR Surface syntax, one statement per line, and run
with `wolfsymb run file.ws` (or `python -m wolfsymb file.ws`). Statements bind values (`name := expr`),
define functions (`f(x) := ...`), print narration (`"text"`) and results (bare expressions), and verify claims
(`check(lhs = rhs)`: the difference must simplify to zero, and a failure makes the run fail). The
vocabulary covers algebra, calculus (`integrate`, `dsolve`, `eulerLagrange`, `powerRecurrence`), metrics in
components (`metric`, `ricci`, `einstein`, `laplacian`, `geodesics`), abstract-index tensors (`indexSpace`,
`riemannTensor`, `nabla`, `tensorReduce`), noncommutative algebras (`algebra`, `comm`) and trigonometry.

Ten worked derivations in examples/physics:
01 Einstein's equations from the Einstein-Hilbert action (Jacobi's formula, the Palatini identity proved in
components, the variation in abstract indices, the contracted Bianchi identity, Gauss-Bonnet trivial in 4D);
02 Schwarzschild from the reduced action and from G_ab = 0; 03 Reissner-Nordström from the Einstein-Maxwell
equations; 04 Friedmann cosmology (equations, continuity, dust, radiation, de Sitter, the closed cycloid);
05 geodesics: perihelion precession (Mercury, 43″ per century), light bending (4M/b) and the ISCO at 6M;
06 hydrogen from the Schrödinger equation (separation, Frobenius recurrence, quantisation, Laguerre
functions, <r>, virial theorem); 07 hydrogen from so(4) (Runge-Lenz commutators as differential operators,
su(2)⊕su(2), Pauli's spectrum); 08 the harmonic oscillator (ladder algebra, position representation,
Hermite series); 09 angular momentum (su(2), spherical harmonics, Legendre polynomials); 10 Maxwell's
equations from the action (gauge invariance, charge conservation, waves, Poynting's theorem).

Running scripts
  run_script               runs a .ws file and returns the interpreter (`passed`, `failed`, `env`).

Objects
  class                    a class of immutable objects (in scripts).
```

## Related functions

[`help`](help.md) · [`names`](names.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
