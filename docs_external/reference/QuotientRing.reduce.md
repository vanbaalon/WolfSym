# QuotientRing.reduce

> `R.reduce(e)`  
> the canonical normal form of e in the quotient ring R (also `R(e)`).

*Module:* `wolfsymb`

## Details

- The numerator is reduced modulo the Gröbner basis and placed over a denominator in the parameters only, which is real, primitive and has a positive leading coefficient. Two elements are equal in R exactly when their normal forms are identical.
- Denominators containing generators are inverted in the ring when the quotient is zero-dimensional (fraction-free linear algebra on the standard monomials) or the basis is of elimination type (each element c·xᵢ − tail, the tail free of leading generators). A zero divisor in the denominator raises `DivisionByZeroError`.
- In any other quotient the result is the reduced numerator over the reduced denominator, which is not canonical; use `is_zero` or `equal` to decide equality there.
- Mathematica: `PolynomialReduce[e, GroebnerBasis[rels, gens], gens][[2]]` for polynomial e.

## Examples

### Basic examples

```python
R.reduce(xp + 1/xp)
```
```text
= (u + 1/2 * I) / g
```

```python
R.reduce(xp**3)
```
```text
= (xp * u^2 - xp * g^2 - g * u + I * xp * u - 1/2 * I * g - xp / 4) / g^2
```

```python
Q(x**3 + x**2)
```
```text
= 2 * x + 2
```

### Scope

Denominators with generators are inverted:


```python
Q.reduce(1/(1 + x))
```
```text
= x - 1
```

Strings use the generator names:


```python
R.reduce('xp*xm - xm*xp')
```
```text
= 0
```

### Properties and relations

The result is a canonical expression, so == compares ring elements:


```python
Q.reduce((x + 1)**2) == Q.reduce(2*x + 3)
```
```text
= True
```

### Possible issues

```python
# raises: x^2 - 2 is zero in the ring
Q.reduce(1/(x**2 - 2))
```
```text
! DivisionByZeroError: denominator is zero in the quotient ring
```

In a positive-dimensional quotient a fraction is not inverted (not canonical):


```python
C = quotient_ring([x, y], [x**2 + y**2 - 1])
C.reduce(1/x)
```
```text
= 1 / x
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

- Inverses: the multiplication-by-f matrix on the standard monomials is solved by fraction-free
  Gauss–Jordan elimination, E. H. Bareiss, *Sylvester's identity and multistep integer-preserving
  Gaussian elimination*, Math. Comp. 22 (1968) 565–578,
  [doi:10.1090/S0025-5718-1968-0226829-0](https://doi.org/10.1090/S0025-5718-1968-0226829-0).
  Every division is exact; the last pivot is the determinant.
- Elimination-type bases (each element c·xᵢ − tail) with numeric leading coefficients reduce by one
  substitution (FLINT `fmpq_mpoly_compose_fmpq_mpoly`).

## Related functions

[`QuotientRing.is_zero`](QuotientRing.is_zero.md) · [`QuotientRing.inverse`](QuotientRing.inverse.md) · [`QuotientRing.basis`](QuotientRing.basis.md) · [`quotient_ring`](quotient_ring.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
