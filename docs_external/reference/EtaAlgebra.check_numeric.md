# EtaAlgebra.check_numeric

> `E.check_numeric(lhs, rhs=0, points=3, digits=30)`  
> the largest relative difference of lhs and rhs at random complex points (ball arithmetic).

*Module:* `wolfsymb`

## Details

- Numerical evidence, not a proof: deeper η-words are evaluated from asymptotic series with an estimated tail.

## Examples

### Basic examples

```python
E.check_numeric(eta(u, 2) * eta(u, 3), E.canonical(eta(u, 2) * eta(u, 3)))
```
```text
= 0.0
```

## Related functions

[`evaluate`](evaluate.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
