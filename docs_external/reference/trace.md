# trace

> `trace(m)`  
> the sum of the diagonal entries of a square matrix.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Tr[m]`. An empty list gives 0.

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
```
```text
6
2
```

## Related functions

[`det`](det.md) · [`dot`](dot.md) · [`transpose`](transpose.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
