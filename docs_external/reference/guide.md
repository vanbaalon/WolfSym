# guide

> `guide()`  
> the list of guides.
>
> `guide(name)`  
> one guide: its sections and functions.

*Module:* `wolfsymb`

## Details

- `guide()` returns one line per guide, `name: title`; `guide(name)` returns the guide's title, summary and sections with every function and its summary, as text.
- The guides are the same as the reference's guide pages (docs_external/reference/guide-*.md). An unknown name raises `KeyError` listing the guides.

## Examples

### Basic examples

```python
print(guide())
```
```text
algebraic-numbers: Algebraic numbers and root objects
algebras: Commutative quotients and noncommutative algebras
assumptions: Assumptions and conditional calculation
calculus: Calculus, series, limits and numerics
constraints-optimization: Admissibility and local optimization
core: Expressions, syntax and contexts
data-io: Data import and export: JSON, CBOR, MessagePack, CSV, NPY, Matrix Market, WXF
derivations: Integration, differential equations and variational calculus
dirac: Dirac traces in D dimensions
eta-zeta: η-functions, zeta values and polylogarithms
exact-matrices: Exact matrices and sparse coefficient systems
geometry: Metrics in components
hypergeometric: Hypergeometric functions
hypergeometric-continuation: Hypergeometric continuation, monodromy and asymptotics
hypergeometric-multivariate: Multivariate hypergeometric functions (Appell, Lauricella, Horn)
hypergeometric-symbolic: Hypergeometric shifts, poles and limits
hypergeometric-visual: Hypergeometric functions: fast batches, plots and visual analysis
integration: Integration, summation and elliptic integrals
jobs: Jobs, handles and derivation checks
legendre: Legendre functions
live-output: Live calculation output
manybody: Coupled-cluster equations (Wick's theorem)
mathematica-compatibility: Mathematica compatibility
multiloop: Multiloop Feynman integrals
number-fields: Number fields and factoring over extensions
number-theory: Integers and number theory
numeric-bvp: Boundary-value collocation
numeric-continuation: Boundary-value continuation
numeric-fitting: Numerical fitting and least squares
numeric-odes: Numerical ODEs, events and shooting
numeric-quadrature: Numerical integration and observables
numeric-spectra: Numerical spectra and matrix functions
numeric-workflows: Numerical functions, local roots and interpolation
parallel: Parallel tables, sums and maps
physics-special-functions: Physics special functions
polynomials: Polynomials, rational functions, linear systems and code generation
polytools: Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation
rational-systems: Rational differential systems
recurrences: Recurrences and generating functions
rewriting: Rules and rewriting
script-language: Scripts: the language
script-lists: Scripts: lists and structure
script-math: Scripts: mathematics, matrices and geometry
script-notebook-compat: Scripts: associations, modular linear algebra, notebook compatibility
scripts: Scripts (.ws): derivations in FacetIR syntax
simplification-modulo-zero: Simplification modulo equations and zero recognition
simplification-radicals-gamma: Radicals and Gamma ratios in simplify
special-values: Special values
tensors: Indexed tensors
transcendental-solve: Transcendental and radical equations
transforms: Integral transforms
trigonometry: Trigonometric identities
visualization: Plotting: scripts and wolfsymb.viz
worldsheet-saddle: Perturbative world-sheet saddles
```

```python
print(guide('integration'))
```
```text
Integration, summation and elliptic integrals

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

Integration
  integrate                Antiderivative or definite integral of f in x; every result is checked before it is returned.
  integration.integrate_numeric Numerical definite integral: certified ball arithmetic, else a double-exponential estimate.
  root_sum                 Sum over the roots of a polynomial (Mathematica's RootSum).
  root_sum_explicit        rootSum terms as explicit logarithms and arctangents (real form) or root values.

Elementary and special-function antiderivatives
  risch.decide             Elementary integration as a decision procedure (Risch-Norman, transcendental Risch, special functions).
  risch.risch_integrate    The transcendental Risch algorithm alone, with its verdict and proof.
  risch.risch_norman       The Risch-Norman (parallel integration) ansatz, optionally with special-function kernels.
  realform.real_continuous Rewrites an antiderivative into a real form without spurious jumps (applied by integrate).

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
  hyperelliptic.reduce     Hermite reduction in the hyperelliptic function field y² = s(x) (genus ≥ 2) over Q(parameters).
  hyperelliptic.numeric_value The value of an antiderivative with unevaluated `integral` nodes, by certified quadrature.

Definite integrals: residues and hyperlogarithms
  residues.residueIntegral Definite integrals by residues: real line, Fourier type, keyhole and periodic integrands.
  residues.fourierParts    Splits an integrand into rational functions times exponentials e^{ikx} (the Fourier parts).
  hyperint.hyperlogIntegrate Definite integrals of rational functions times logarithms and polylogarithms, in MZVs and related constants.
  hyperint.iteratedIntegral Multiple (iterated) integrals, one variable at a time, with hyperlogarithms for the parametric steps.
  hyperint.toHyperlogs     An integrand written in hyperlogarithms G(w; x) with rational coefficients.
  hyperint.hyperlogValue   The regularised value of a hyperlogarithm at 1 (G(0; 1) = G(1; 1) = 0) in MZVs and related constants.

Definite integrals: parametric methods
  telescoping.creativeTelescoping Almkvist-Zeilberger creative telescoping for hyperexponential integrands.
  telescoping.parametricODE The differential equation in a parameter satisfied by a definite integral (creative telescoping).
  telescoping.holonomicSystem The Pfaffian system of a holonomic integrand (hyperexponential factor times special functions).
  telescoping.holonomicTelescoping Creative telescoping for holonomic integrands (Chyzak's algorithm in Koutschan's ansatz form).
  telescoping.holonomicODE The parameter ODE of a definite integral of a holonomic integrand (Bessel, Airy, K, E, pFq kernels).
  telescoping.ellipticMoment Moments of the complete elliptic integrals over the modulus (G&R 6.14x), exactly.
  besselint.holonomicAntiderivative Antiderivatives of Bessel, Airy, elliptic K/E, Legendre and pFq kernels that stay in their own module.
  besselint.mellinIntegral Mellin transforms of Bessel functions over (0, ∞) with their convergence conditions.

Identification and diagnostics
  definite.identifyIntegral Numerical identification of a definite integral by PSLQ over small bases of constants (not a proof).
  definite.lastMethod      The method and trust level of the last definite integral computed by the definite routes.
  definite.dirichletBeta   Dirichlet's beta function at positive integers: π powers for odd n, Catalan and polygamma for even n.

Sums and products
  sum                      the sum of e for k = a, ..., b.
  product                  the product of e for k = a, ..., b.
  summation.closed_sum     Closed forms of sums with symbolic or infinite bounds (the engine of script `sum` and Mathematica's Sum).
  summation.closed_product Closed forms of products whose factor splits into linear factors over Q (script `product`).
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
