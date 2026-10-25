# trace

> `trace(m)`  
> the sum of the diagonal entries of a square matrix.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Tr[m]`. An empty list gives 0. A `metric` object is read as its component matrix.

## Examples

### Basic examples

```ws
trace({{1, 2}, {3, 4}})
trace({{a, b}, {c, d}})
```
```text
5
a + d
```

### Scope

```ws
trace(diag(1, 2, 3))
trace(dot({{0, 1}, {1, 0}}, {{0, 1}, {1, 0}}))
g := metric({{r^2, 0}, {0, r^2 sin(th)^2}}, {th, ph})
trace(g)
```
```text
6
2
r^2 * sin(th)^2 + r^2
```

## Related functions

[`det`](det.md) · [`dot`](dot.md) · [`transpose`](transpose.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
