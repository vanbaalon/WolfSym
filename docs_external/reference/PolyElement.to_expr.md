# PolyElement.to_expr

> `p.to_expr()`  
> the underlying expression (expanded), for use with every other WolfSymb function.

*Module:* `wolfsymb`

## Details

- A `PolyElement` is a native polynomial of its ring; `to_expr()` converts it to an ordinary expanded `Expr` (the inverse is `R(expr)`).
- Arithmetic between elements stays native and fast; convert only to call functions that take expressions (factor, series, substitute, ...).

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
