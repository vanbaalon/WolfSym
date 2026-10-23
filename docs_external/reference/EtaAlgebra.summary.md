# EtaAlgebra.summary

> `E.summary(f)`  
> a size report: terms, distinct words, maximal weight and depth, shift classes.

*Module:* `wolfsymb`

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
