# PolyElement.to_expr

> `p.to_expr()`  
> the underlying expression (expanded), for use with every other WolfSymb function.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
p = (u - v)*(u + v)
p.to_expr(), factor(p.to_expr())
```
```text
= (u^2 - v^2, (u - v) * (u + v))
```

## Related functions

[`PolyElement`](PolyElement.md) · [`PolynomialRing`](PolynomialRing.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
