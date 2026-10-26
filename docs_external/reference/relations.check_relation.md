# relations.check_relation

> `check_relation(values, coefficients, digits=100)`  
> "rejected" if the ball of Σ aᵢxᵢ excludes zero (a proof the relation is false), else "consistent".

*Module:* `wolfsymb.relations`

## Details

- The values are evaluated as balls at `digits` digits; "rejected" means the ball of Σ aᵢxᵢ excludes 0, which proves the relation false.
- "consistent" is not a proof: use `prove_relation` for an exact proof.

## Examples

### Basic examples

```python
check_relation([zeta(2, 1), zeta(3)], [1, -2])
```
```text
= Check(status='rejected', check_digits=100, residual_log10=0.07992502685413992)
```

```python
check_relation([zeta(2, 1), zeta(3)], [1, -1])
```
```text
= Check(status='consistent', check_digits=100, residual_log10=-110.4646328989971)
```

### Options

```python
check_relation([zeta(2, 1), zeta(3)], [1, -1], digits=40)
```
```text
= Check(status='consistent', check_digits=40, residual_log10=-50.25864531197361)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `100` | correct significant digits of numerical results |

## Algorithms and credits

- PSLQ: H. R. P. Ferguson, D. H. Bailey, S. Arno, Math. Comp. 68 (1999); D. H. Bailey, J. M. Borwein,
  *PSLQ: an algorithm to discover integer relations* (2009). Implementation: mpmath.
- LLL: A. K. Lenstra, H. W. Lenstra, L. Lovász, Math. Ann. 261 (1982); implementation: FLINT `fmpz_lll`.
- Trust levels follow the WolfSymb MZV/LLL/HPL algorithms survey (2026): a candidate is never a proof;
  a ball excluding zero is a disproof.

## Related functions

[`relations.find_integer_relation`](relations.find_integer_relation.md) · [`relations.prove_relation`](relations.prove_relation.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
