# hypergeom.hyper_formal_series

> `hypergeom.hyper_formal_series(F)`  
> the formal (divergent) series of a pFq with p > q + 1: exact coefficients, optimal truncation and Stokes lines, but no value.

*Module:* `wolfsymb.hypergeom`

## Details

- `coefficient(n)` exact; `optimal_terms(z)` the index of the smallest term (classical optimal truncation); `stokes_lines` the directions ph z of the Borel singularity (ph z = 0 for p = q + 2).
- A value needs a stated summation: hyper_divergent or hyper_eval(..., summation='mb' | 'borel').

## Examples

### Basic examples

```python
fs = hyper_formal_series(hypergeometricPFQ([r(1, 3), r(1, 2)], [], z))
fs.coefficient(3), fs.optimal_terms(r(1, 10)), fs.stokes_lines
```
```text
= (35/108, 11, [0.0])
```

## Related functions

[`hypergeom.hyper_divergent`](hypergeom.hyper_divergent.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
