# PolyElement.degree

> `p.degree(g)`  
> the degree of p in the generator g (an element or a symbol); −1 for 0.

*Module:* `wolfsymb`

## Details

- The generator must be given; `p.degree()` raises `UnsupportedDomainError`. Same as `degree(p.to_expr(), g)`.

## Examples

### Basic examples

```python
((u + v)**3 * v).degree(u), ((u + v)**3 * v).degree(v)
```
```text
= (3, 4)
```

## Related functions

[`degree`](degree.md) · [`PolyElement`](PolyElement.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
