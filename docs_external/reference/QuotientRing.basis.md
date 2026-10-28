# QuotientRing.basis

> `R.basis`  
> the reduced Gröbner basis of the ideal over K = ℚ(i)(parameters).
>
> `R.relations`  
> the relations as given (after parsing).

*Module:* `wolfsymb`

## Details

- Basis elements are primitive polynomials in the generators and parameters with real leading coefficients, leading terms first; they agree with Mathematica's `GroebnerBasis[rels, gens, CoefficientDomain -> RationalFunctions]` up to factors in K.
- Built-in engine: fraction-free Buchberger with the product and chain criteria and the normal selection strategy. It is meant for triangular and small systems; large bases go to msolve or Singular (`backend=`).
- `R.order` is the monomial order and `R.backend` the engine used.

## Examples

### Basic examples

```python
R.basis
```
```text
= [2 * g * xp^2 - 2 * u * xp + 2 * g - I * xp, 2 * g * xm^2 - 2 * u * xm + 2 * g + I * xm]
```

```python
quotient_ring([x, y], [x**2 + y**2 - 1, x - y]).basis
```
```text
= [x - y, 2 * y^2 - 1]
```

### Scope

Gaussian coefficients: leading coefficients are made real


```python
quotient_ring([x], [(1 + I)*x**2 + 1]).basis
```
```text
= [2 * x^2 + (1 - I)]
```

### Options

```python
quotient_ring([x, y], [x**2 + y**2 - 1, x - y], order='degrevlex').basis
```
```text
= [2 * y^2 - 1, x - y]
```

Five or more generators go to msolve (degrevlex, numeric) or Singular when installed:


```python
z = symbols('z1 z2 z3 z4 z5')
P = quotient_ring(z, [zi**2 - 2 for zi in z], order='degrevlex')
P.backend, P.dimension
```
```text
= ('buchberger', 32)
```

### Properties and relations

The relations reduce to zero modulo the basis:


```python
[R.is_zero(r) for r in R.relations]
```
```text
= [True, True]
```

## Algorithms and credits

- Gröbner bases and Buchberger's algorithm: B. Buchberger, *Ein Algorithmus zum Auffinden der
  Basiselemente des Restklassenringes nach einem nulldimensionalen Polynomideal*, PhD thesis,
  Innsbruck (1965); English translation in J. Symbolic Comput. 41 (2006) 475–511,
  [doi:10.1016/j.jsc.2005.09.007](https://doi.org/10.1016/j.jsc.2005.09.007).
- Criteria used to skip S-pairs: the product criterion (coprime leading monomials) and the chain
  criterion, B. Buchberger, *A criterion for detecting unnecessary reductions in the construction of
  Gröbner bases*, EUROSAM 1979, LNCS 72, [doi:10.1007/3-540-09519-5_52](https://doi.org/10.1007/3-540-09519-5_52).
  Pairs are taken in the normal selection strategy (smallest lcm first), B. Buchberger, *Gröbner bases:
  an algorithmic method in polynomial ideal theory*, in N. K. Bose (ed.), Multidimensional Systems
  Theory, Reidel (1985).
- Coefficients in K = ℚ(i)(parameters) are handled fraction-free: the S-polynomials and reductions use
  pseudo-division (multiplying by leading coefficients in ℚ[parameters, i], never dividing), the
  polynomials are kept primitive with real leading coefficients, and the polynomial arithmetic is
  FLINT's `fmpq_mpoly` ([flintlib.org](https://flintlib.org)).
- Background (normal forms, standard monomials, finiteness theorem): D. Cox, J. Little, D. O'Shea,
  *Ideals, Varieties, and Algorithms*, Springer, 4th ed. (2015),
  [doi:10.1007/978-3-319-16721-3](https://doi.org/10.1007/978-3-319-16721-3).

- msolve (F4 algorithm, rational coefficients, degrevlex): J. Berthomieu, C. Eder, M. Safey El Din,
  *msolve: a library for solving polynomial systems*, ISSAC 2021,
  [doi:10.1145/3452143.3465545](https://doi.org/10.1145/3452143.3465545), [arXiv:2104.03572](https://arxiv.org/abs/2104.03572);
  F4: J.-C. Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*, J. Pure Appl.
  Algebra 139 (1999) 61–88, [doi:10.1016/S0022-4049(99)00005-5](https://doi.org/10.1016/S0022-4049(99)00005-5).
- Singular (`std` with `option(redSB)`, coefficient field ℚ(parameters)): W. Decker, G.-M. Greuel,
  G. Pfister, H. Schönemann, *Singular — a computer algebra system for polynomial computations*,
  [singular.uni-kl.de](https://www.singular.uni-kl.de).
- An external basis is trusted to generate no more than the relations; WolfSymb interreduces it and
  checks that every relation reduces to zero modulo it.

## Related functions

[`quotient_ring`](quotient_ring.md) · [`QuotientRing.dimension`](QuotientRing.dimension.md) · [`QuotientRing.standard_monomials`](QuotientRing.standard_monomials.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
