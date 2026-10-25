# matrix

> `matrix(row1, row2, ...)`  
> a matrix from rows given as separate list arguments.
>
> `matrix({row1, row2, ...})`  
> the same from one list of rows.

*Module:* `wolfsymb.script`

## Details

- Matrices in scripts are plain lists of rows, `{{1, 2}, {3, 4}}`, so `matrix` is rarely needed. It takes the rows as separate arguments, `matrix({1, 2}, {3, 4})`, or as one list of rows, `matrix({{1, 2}, {3, 4}})`; both give the same matrix.

## Examples

### Basic examples

```ws
matrix({1, 2}, {3, 4})
det(matrix({a, b}, {c, d}))
```
```text
{{1, 2}, {3, 4}}
a * d - b * c
```

### Scope

```ws
matrix({1, 0}, {0, 1}) = identity(2)
matrix({{1, 2}, {3, 4}})
```
```text
[[1, 0], [0, 1]] = [[1, 0], [0, 1]]
{{1, 2}, {3, 4}}
```

## Related functions

[`diag`](diag.md) · [`diagonalMatrix`](diagonalMatrix.md) · [`det`](det.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
