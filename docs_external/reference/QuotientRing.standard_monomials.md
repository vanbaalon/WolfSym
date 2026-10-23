# QuotientRing.standard_monomials

> `R.standard_monomials()`  
> the monomials not divisible by any leading monomial of the basis: a K-basis of R.

*Module:* `wolfsymb`

## Details

- Raises when the quotient is not zero-dimensional (infinitely many standard monomials).
- Normal forms (`reduce`) are K-linear combinations of these monomials.

## Examples

### Basic examples

```python
R.standard_monomials()
```
```text
= [1, xp, xm, xm * xp]
```

```python
quotient_ring([x, y], [x**2 - y, y**2 - x]).standard_monomials()
```
```text
= [1, y, y^2, y^3]
```

### Possible issues

```python
# raises: infinitely many standard monomials
quotient_ring([x, y], [x**2 + y**2 - 1]).standard_monomials()
```
```text
! UnsupportedDomainError: quotient ring is not zero-dimensional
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

[`QuotientRing.dimension`](QuotientRing.dimension.md) · [`QuotientRing.reduce`](QuotientRing.reduce.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
