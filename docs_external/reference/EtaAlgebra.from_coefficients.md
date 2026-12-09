# EtaAlgebra.from_coefficients

> `E.from_coefficients(v, [c0, c1, ...])`  
> the EtaSeries c0 u^v + c1 u^(v+1) + … , exact modulo u^(v + len).

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
s = E.from_coefficients(0, [1, zeta(3), 0])
(s * s).coefficients()
```
```text
= [1, 2 * zeta(3), zeta(3)^2]
```

## Related functions

[`eta.EtaSeries`](eta.EtaSeries.md) · [`EtaAlgebra.zhukovsky`](EtaAlgebra.zhukovsky.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
