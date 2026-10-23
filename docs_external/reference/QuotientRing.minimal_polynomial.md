# QuotientRing.minimal_polynomial

> `R.minimal_polynomial(e)`  
> the minimal polynomial of e over K = ℚ(i)(parameters), in the variable t.
>
> `R.minimal_polynomial(e, t)`  
> uses the symbol (or name) t, which must not be a generator.

*Module:* `wolfsymb`

## Details

- Requires a zero-dimensional quotient. The powers 1, e, e², … are reduced to coordinates on the standard monomials until they become linearly dependent; the first dependency is the minimal polynomial.
- Parameter denominators are cleared, so the result is a polynomial in t and the parameters (monic only when no parameter denominators occur).
- With numeric coefficients the elimination is exact ℚ(i) arithmetic with an incremental echelon form; with parameters it is Gaussian elimination over ℚ(i)(parameters).
- A trivial ring gives 1.
- Mathematica: `MinimalPolynomial[s, t]` for algebraic numbers; for an ideal, eliminate with `GroebnerBasis[{t - e, rels...}, {gens..., t}]`.

## Examples

### Basic examples

```python
Q.minimal_polynomial(1 + x)
```
```text
= t^2 - 2 * t - 1
```

```python
R.minimal_polynomial(xp + 1/xp)
```
```text
= 2 * g * t - 2 * u - I
```

### Scope

```python
R.minimal_polynomial(xp*xm, 's')
```
```text
= 4 * g^2 * s^4 - 4 * s^3 * u^2 - 8 * g^2 * s^2 + 8 * s^2 * u^2 - s^3 - 4 * s * u^2 + 4 * g^2 - 2 * s^2 - s
```

```python
quotient_ring([x, y], [x**2 - 2, y**2 - 3]).minimal_polynomial(x + y)
```
```text
= t^4 - 10 * t^2 + 1
```

### Possible issues

```python
# raises: the circle is not zero-dimensional
quotient_ring([x, y], [x**2 + y**2 - 1]).minimal_polynomial(x)
```
```text
! UnsupportedDomainError: minimal_polynomial: the quotient is not zero-dimensional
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

[`QuotientRing.dimension`](QuotientRing.dimension.md) · [`QuotientRing.inverse`](QuotientRing.inverse.md) · [`QuotientRing.branch`](QuotientRing.branch.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
