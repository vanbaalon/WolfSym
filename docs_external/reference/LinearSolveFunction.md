# LinearSolveFunction

> `LinearSolveFunction(matrix, assumptions=None, method='auto')`  
> a bounded reusable exact inverse operator.
>
> `f(rhs, report=False)`  
> applies the inverse and checks the captured validity conditions.

*Module:* `wolfsymb`

## Details

- Prefer linear_solve(A). Construction uses existing exact solves to form an inverse, not a numerical LU factorization. Subsequent dense rational calls use native exact multiplication; sparse or symbolic calls use sparse exact contraction.
- conditions and assumptions preserve the construction domain. Calls under incompatible facts reject; unresolved conditions remain in reports or W_REGION diagnostics.
- Bridge serialization is an explicit Function of Dot with the inverse, with ConditionalExpression when needed. No Python cache or interpreter environment is serialized.

## Examples

### Basic examples

```python
f = LinearSolveFunction(A, assumptions=None, method='auto')
f([1,0], report=True)
```
```text
= {'value': [2/3, -1/3], 'conditions': [], 'assumptions': [], 'domain': 'Q(i)(parameters)', 'method': 'cached_inverse'}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assumptions` |  | `None` |  |
| `method` |  | `'auto'` |  |

## Related functions

[`linear_solve`](linear_solve.md) · [`matrix_inverse`](matrix_inverse.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
