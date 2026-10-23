# QuotientRing.is_zero

> `R.is_zero(e)`  
> True when e is zero in the quotient ring R.

*Module:* `wolfsymb`

## Details

- Decided by the normal form. In quotients that are neither zero-dimensional nor of elimination type, a fraction a/b is zero exactly when its numerator a lies in the ideal (b is assumed not to be a zero divisor).
- A trivial ring (1 = 0) answers True for every element.

## Examples

### Basic examples

```python
R.is_zero(g*xp + g/xp - u*xp/xp - I/2)
```
```text
= True
```

```python
Q.is_zero(x**4 - 4)
```
```text
= True
```

```python
Q.is_zero(x - 2)
```
```text
= False
```

### Scope

```python
C = quotient_ring([x, y], [x**2 + y**2 - 1])
C.is_zero(x**4 - (1 - y**2)**2)
```
```text
= True
```

```python
C.is_zero(x/(1 - y) - (1 + y)/x)
```
```text
= True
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

[`QuotientRing.equal`](QuotientRing.equal.md) · [`QuotientRing.reduce`](QuotientRing.reduce.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
