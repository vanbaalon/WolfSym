# matrixExp

> `matrixExp(m)`  
> the matrix exponential, for diagonal or nilpotent matrices (exact).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `MatrixExp[m]`. Supported: diagonal matrices (entrywise exp) and nilpotent matrices (the exponential series terminates and is summed exactly). Any other matrix, e.g. a rotation generator {{0, t}, {-t, 0}}, raises `matrixExp: only nilpotent and diagonal matrices are supported`; diagonalise by hand first.

## Examples

### Basic examples

```ws
matrixExp({{0, 1}, {0, 0}})
matrixExp({{a, 0}, {0, b}})
```
```text
{{1, 1}, {0, 1}}
{{exp(a), 0}, {0, exp(b)}}
```

### Scope

```ws
matrixExp({{0, t, 0}, {0, 0, t}, {0, 0, 0}})
```
```text
{{1, t, t^2 / 2}, {0, 1, t}, {0, 0, 1}}
```

## Related functions

[`dot`](dot.md) · [`exp`](exp.md) · [`det`](det.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
