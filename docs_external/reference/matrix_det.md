# matrix_det

> `matrix_det(matrix, assumptions=None, report=False)`  
> an exact square determinant.

*Module:* `wolfsymb`

## Details

- Dense rational inputs use native FLINT determinant algorithms. Matrices over Q(symbols) (polynomial or rational-function entries, no assumptions) use native fraction-free Bareiss elimination on FLINT multivariate polynomials after clearing each row's denominators (every division exact, intermediate entries are minors); Gaussian, radical or function entries use sparse Bareiss elimination with exact rational simplification. The empty (0,0) determinant is one. Input denominators remain domain conditions; intermediate pivots do not impose exclusions on the final determinant identity.

## Examples

### Basic examples

```python
matrix_det([[a,1],[1,a]], assumptions=None, report=True)
```
```text
= {'value': a^2 - 1, 'conditions': [], 'assumptions': [], 'domain': 'Q(i)(parameters)'}
```

```ws
det({{a,1},{1,a}})
```
```text
a^2 - 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |

## Related functions

[`matrix_inverse`](matrix_inverse.md) · [`matrix_rank`](matrix_rank.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
