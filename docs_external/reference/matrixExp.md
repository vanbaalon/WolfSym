# matrixExp

> `matrixExp(m)`  
> the exact matrix exponential of a square matrix whose characteristic polynomial factors into linear and quadratic factors.

*Module:* `wolfsymb.script`

## Details

- For numerical input or an explicit digits argument, the script dispatches to the numerical matrix exponential; see numerical_matrix_exp. Exact inputs retain the algorithm below.
- Mathematica: `MatrixExp[m]`. Works for any square matrix whose characteristic polynomial (entries may contain parameters) factors over the rationals into linear and quadratic factors, by Putzer's formula. Real eigenvalues give exponentials, complex-conjugate pairs cos and sin: the rotation generator {{0, 1}, {-1, 0}} gives {{cos(1), sin(1)}, {-sin(1), cos(1)}}. Diagonal and nilpotent matrices are special cases.
- With symbolic parameters the result may contain unsimplified radicals such as `sqrt(t^2)` (`matrixExp({{0, t}, {-t, 0}})`).
- An irreducible cubic or higher factor of the characteristic polynomial is an error that names the factor.

## Examples

### Basic examples

```ws
matrixExp({{0, 1}, {0, 0}})
matrixExp({{a, 0}, {0, b}})
matrixExp({{0, 1}, {-1, 0}})
```
```text
{{1, 1}, {0, 1}}
{{exp(a), 0}, {0, exp(b)}}
{{cos(1), sin(1)}, {-sin(1), cos(1)}}
```

### Scope

```ws
matrixExp({{0, t, 0}, {0, 0, t}, {0, 0, 0}})
matrixExp({{0, t}, {-t, 0}})
matrixExp({{1, 1}, {0, 1}})
```
```text
{{1, t, t^2 / 2}, {0, 1, t}, {0, 0, 1}}
{{cos(t), sin(t)}, {-sin(t), cos(t)}}
{{exp(1), exp(1)}, {0, exp(1)}}
```

## Related functions

[`numerical_matrix_exp`](numerical_matrix_exp.md) · [`eigensystem`](eigensystem.md) · [`dot`](dot.md) · [`exp`](exp.md) · [`det`](det.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
