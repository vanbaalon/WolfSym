# QuotientRing.dimension

> `R.dimension`  
> the dimension of R as a vector space over K = ℚ(i)(parameters), or None when it is infinite.

*Module:* `wolfsymb`

## Details

- A property, read from the leading monomials of the basis: the number of standard monomials when finitely many exist (a zero-dimensional ideal, finitely many solutions counted with multiplicity).
- The zero ring has dimension 0.

## Examples

### Basic examples

```python
R.dimension
```
```text
= 4
```

```python
Q.dimension
```
```text
= 2
```

```python
quotient_ring([x, y], [x**2 + y**2 - 1]).dimension
```

### Scope

```python
quotient_ring([x, y], [x*y - 1, x]).dimension
```
```text
= 0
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

## Related functions

[`QuotientRing.standard_monomials`](QuotientRing.standard_monomials.md) · [`QuotientRing.basis`](QuotientRing.basis.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
