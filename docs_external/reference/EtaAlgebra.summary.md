# EtaAlgebra.summary

> `E.summary(f)`  
> a size report: terms, distinct words, maximal weight and depth, shift classes.

*Module:* `wolfsymb`

## Details

- A cheap size report of the canonical form (a dict): number of terms, distinct words, the largest weight and depth, and the shift classes that occur.
- Nothing is expanded beyond the canonical form.

## Examples

### Basic examples

```python
E.summary(E.canonical(eta(u, 1, 2, 3) * eta(u, 2, 2)))
```
```text
= {'terms': 19, 'words': 19, 'max_weight': 10, 'max_depth': 5, 'shift_classes': ['0']}
```

## Related functions

[`EtaAlgebra.terms`](EtaAlgebra.terms.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
