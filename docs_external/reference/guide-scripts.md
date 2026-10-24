# Scripts (.ws): derivations in FacetIR syntax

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

## Running scripts

- [`run_script`](run_script.md) — runs a .ws file and returns the interpreter (`passed`, `failed`, `env`).

## Tutorial

```
# kepler.ws
"Orbit equation u'' + u = M/l^2 (Newtonian):"
u0 := dsolve(diff[ph, ph](u(ph)) + u(ph) - M/l^2, u(ph))
u0
check(diff[ph, ph](u0) + u0 = M/l^2)
```

`wolfsymb run kepler.ws` prints the narration, the result and `✓ check(...)`, then `== kepler.ws: 1 checks passed`.

Syntax notes:
- FacetIR `@` is the loosest operator; `e @ subst(x -> 1)` applies to the expression next to it, also in
  `a := e @ subst(...)` and `check(e @ subst(...) = 0)`.
- Unary minus binds to a primary: `-x^2` is `(-x)^2`; write `-(x^2)` (e.g. `exp(-(x^2)/2)`).
- Identifiers have no underscores (FacetIR subscripts), so built-ins are camel case: `eulerLagrange`, `ricciScalar`.
- Indices start at 0: `G[0, 0]`; `table[k : 0 .. 3](...)`, `sum[k : 1 .. n](...)` need integer bounds.
- `A(r) -> expr` in `subst` replaces the function and its derivatives; `diff[r](A(r)) -> expr` replaces one derivative.
- Decimal numbers are rejected (exactness): write fractions.
