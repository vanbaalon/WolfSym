# polynomial_ring

> `R, (u, v) = polynomial_ring("u v")`  
> a polynomial ring over Q with named generators, and its generators.

*Module:* `wolfsymb`

## Details

- Names are separated by spaces or commas. Same as `PolynomialRing(names)` followed by `R.gens`.
- Options `coefficients="QQ"` (the only supported domain), `order` (recorded, see `PolynomialRing`) and `context`.

## Examples

### Basic examples

```python
R, (u, v) = polynomial_ring('u v')
(u + v)**2
```
```text
= u^2 + 2 * u * v + v^2
```

```python
R, (p, q) = polynomial_ring('p, q')
R
```
```text
= PolynomialRing(QQ, [p, q])
```

## Related functions

[`PolynomialRing`](PolynomialRing.md) · [`PolyElement`](PolyElement.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
