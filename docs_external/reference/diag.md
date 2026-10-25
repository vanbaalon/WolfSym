# diag

> `diag(a1, a2, ...)`  
> the diagonal matrix with the given entries.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `DiagonalMatrix[{a1, a2, ...}]`, but the entries are separate arguments. Used for diagonal metrics: `metric(diag(-1, 1, 1), {t, x, y})`. See `diagonalMatrix` for a list argument.

## Examples

### Basic examples

```ws
diag(1, 2, 3)
det(diag(a, b, c))
```
```text
{{1, 0, 0}, {0, 2, 0}, {0, 0, 3}}
a * b * c
```

### Scope

```ws
metric(diag(r^2, r^2 sin(th)^2), {th, ph})
```
```text
Metric([[r^2, 0], [0, r^2 * sin(th)^2]], [th, ph])
```

## Related functions

[`diagonalMatrix`](diagonalMatrix.md) · [`matrix`](matrix.md) · [`geometry.diag`](geometry.diag.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
