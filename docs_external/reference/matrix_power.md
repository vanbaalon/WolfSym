# matrix_power

> `matrix_power(matrix, exponent, assumptions=None, report=False)`  
> exact integer powers by repeated squaring.

*Module:* `wolfsymb`

## Details

- Square matrices only. Exponent is an exact integer of absolute value at most 1000000. Zero returns identity. Negative powers require a nonsingular inverse and preserve its conditions. Native dense rational powers use the native matrix bounds; other inputs retain sparse fill and contraction budgets.

## Examples

### Basic examples

```python
matrix_power([[1,1],[0,1]], -5, assumptions=None, report=True)
```
```text
= {'value': [[1, -5], [0, 1]], 'conditions': [], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'method': 'flint_rational'}
```

```ws
matrixPower({{1,1},{0,1}}, 7)
```
```text
{{1, 7}, {0, 1}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `report` |  | `False` |  |

## Related functions

[`matrix_inverse`](matrix_inverse.md) · [`matrix_dot`](matrix_dot.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
