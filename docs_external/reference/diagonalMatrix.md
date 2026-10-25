# diagonalMatrix

> `diagonalMatrix({a1, a2, ...})`  
> the diagonal matrix whose diagonal is the given list.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `DiagonalMatrix[list]`; only the main diagonal (no offset argument).

## Examples

### Basic examples

```ws
diagonalMatrix({a, b})
inverse(diagonalMatrix({2, 4}))
```
```text
{{a, 0}, {0, b}}
{{1/2, 0}, {0, 1/4}}
```

### Scope

```ws
dot(diagonalMatrix({1, 2}), {{1, 1}, {1, 1}})
```
```text
{{1, 1}, {2, 2}}
```

## Related functions

[`diag`](diag.md) · [`matrix`](matrix.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
