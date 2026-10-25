# inverse

> `inverse(m)`  
> the inverse of a square matrix of expressions (a list of rows).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Inverse[m]`. Gauss-Jordan elimination with the entries brought to canonical rational form; diagonal matrices are inverted entry by entry. A singular matrix is an error.
- For a `metric` object it gives the inverse metric g^ab (the same as `inverse(components(g))`).

## Examples

### Basic examples

```ws
inverse({{1, 2}, {3, 4}})
inverse({{a, b}, {c, d}})
```
```text
{{-2, 1}, {3/2, -1/2}}
{{d / (a * d - b * c), -b / (a * d - b * c)}, {-c / (a * d - b * c), a / (a * d - b * c)}}
```

### Scope

```ws
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
inverse(g)
inverse(components(g))
```
```text
{{1 / r^2, 0}, {0, 1 / (r^2 * sin(th)^2)}}
{{1 / r^2, 0}, {0, 1 / (r^2 * sin(th)^2)}}
```

## Related functions

[`det`](det.md) · [`dot`](dot.md) · [`components`](components.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
