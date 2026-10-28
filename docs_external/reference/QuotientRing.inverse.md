# QuotientRing.inverse

> `R.inverse(e)`  
> the inverse of e in the quotient ring R, in normal form.

*Module:* `wolfsymb`

## Details

- Equivalent to `R.reduce(1/e)`.
- In a zero-dimensional quotient the inverse comes from the matrix of multiplication by e on the standard monomials, solved by fraction-free (Bareiss) Gauss–Jordan elimination over ℚ[parameters, i]; the answer is canonical.
- A zero divisor raises `DivisionByZeroError`. In a positive-dimensional quotient that is not of elimination type the result is the formal fraction 1/e.
- Mathematica: `PolynomialExtendedGCD` for one generator, or an ansatz on the standard monomials solved with `Solve`.

## Examples

### Basic examples

```python
Q.inverse(1 + x)
```
```text
= x - 1
```

```python
R.inverse(xp)
```
```text
= (u - g * xp + 1/2 * I) / g
```

```python
R.inverse(xp - xm)
```
```text
= (I * g^2 * xm * xp - I * g * u * xm - I * g * u * xp - I * g^2 + g * xm / 2 - g * xp / 2 + I * u^2 + 1/4 * I) / g
```

### Properties and relations

```python
R.reduce(R.inverse(xp - xm) * (xp - xm))
```
```text
= 1
```

### Possible issues

```python
# raises: x - 1 is a zero divisor modulo x^2 - 1
quotient_ring([x], [x**2 - 1]).inverse(x - 1)
```
```text
! DivisionByZeroError: element is not invertible in the quotient ring (zero divisor)
```

## Algorithms and credits

- Inverses: the multiplication-by-f matrix on the standard monomials is solved by fraction-free
  Gauss–Jordan elimination, E. H. Bareiss, *Sylvester's identity and multistep integer-preserving
  Gaussian elimination*, Math. Comp. 22 (1968) 565–578,
  [doi:10.1090/S0025-5718-1968-0226829-0](https://doi.org/10.1090/S0025-5718-1968-0226829-0).
  Every division is exact; the last pivot is the determinant.
- Elimination-type bases (each element c·xᵢ − tail) with numeric leading coefficients reduce by one
  substitution (FLINT `fmpq_mpoly_compose_fmpq_mpoly`).

## Related functions

[`QuotientRing.reduce`](QuotientRing.reduce.md) · [`QuotientRing.minimal_polynomial`](QuotientRing.minimal_polynomial.md) · [`QuotientRing.standard_monomials`](QuotientRing.standard_monomials.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
