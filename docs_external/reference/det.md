# det

> `det(m)`  
> the determinant of a square matrix (a list of rows) or of a metric.
>
> `det(g)`  
> for g = metric(...), det g of the components.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Det[m]`. Cofactor expansion along the first row skipping zeros, so sparse and symbolic matrices are fine; entries are exact expressions.
- A scalar argument is an error.

## Examples

### Basic examples

```ws
det({{1, 2}, {3, 4}})
det({{a, b}, {c, d}})
```
```text
-2
a * d - b * c
```

### Scope

```ws
det({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}})
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
det(g)
```
```text
-3
r^4 * sin(th)^2
```

## Related functions

[`inverse`](inverse.md) · [`trace`](trace.md) · [`sqrtDet`](sqrtDet.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
