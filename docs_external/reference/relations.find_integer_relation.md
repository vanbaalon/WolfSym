# relations.find_integer_relation

> `find_integer_relation(values, digits=100, max_coeff=10**12)`  
> a candidate integer relation Σ aᵢxᵢ = 0 among numerical constants (LLL).
>
> `find_integer_relation(values, method="pslq", gaussian=True)`  
> uses PSLQ (real values), or allows coefficients in ℤ[i].

*Module:* `wolfsymb.relations`

## Details

- Statuses: "candidate" (consistent with zero when re-checked at about 1.5× the precision; not a proof), "not_found", "insufficient_precision" (precision below n × digits of max_coeff).
- A `Relation` has no truth value, to keep candidates from being used as facts.

## Examples

### Basic examples

```python
find_integer_relation([zeta(2, 1), zeta(3)], digits=50)
```
```text
= Relation(status='candidate', coefficients=[1, -1], digits=50, check_digits=80, residual_log10=-98.43680858212186, method='lll')
```

### Options

```python
find_integer_relation([zeta(2, 1), zeta(3)], digits=50, method='pslq')
```
```text
= Relation(status='candidate', coefficients=[1, -1], digits=50, check_digits=80, residual_log10=-90.2956347352831, method='pslq')
```

```python
find_integer_relation([parse('eta(I, 3, 2)'), zeta(3, 2)], digits=40, gaussian=True)
```
```text
= Relation(status='candidate', coefficients=[-I, 1], digits=40, check_digits=70, residual_log10=-89.40590871220242, method='lll')
```

### Possible issues

```python
find_integer_relation([zeta(w) for w in range(2, 14)], digits=20).status
```
```text
= insufficient_precision
```

## Algorithms and credits

- PSLQ: H. R. P. Ferguson, D. H. Bailey, S. Arno, Math. Comp. 68 (1999); D. H. Bailey, J. M. Borwein,
  *PSLQ: an algorithm to discover integer relations* (2009). Implementation: mpmath.
- LLL: A. K. Lenstra, H. W. Lenstra, L. Lovász, Math. Ann. 261 (1982); implementation: FLINT `fmpz_lll`.
- Trust levels follow the WolfSymb MZV/LLL/HPL algorithms survey (2026): a candidate is never a proof;
  a ball excluding zero is a disproof.

## Related functions

[`relations.prove_relation`](relations.prove_relation.md) · [`relations.check_relation`](relations.check_relation.md) · [`relations.identify`](relations.identify.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
