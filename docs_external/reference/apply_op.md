# apply_op

> `apply_op(e, op)`  
> applies a named operation: `expand`, `together`, `cancel`, `factor`, `factor_terms`, `numerator`, `denominator`.
>
> `apply_op(e, op, v)`  
> for `apart` and `collect`, which need a variable.

*Module:* `wolfsymb`

## Details

- A dispatcher by name for search code and interchange; unlike `apply_action` it also accepts `numerator` and `denominator`.
- Unknown names, or `apart`/`collect` without a variable, raise `UnsupportedDomainError`.
- `budget=Budget(seconds=s)` sets a cooperative time limit.

## Examples

### Basic examples

```python
apply_op(1/(x**2 - 1), 'apart', x)
```
```text
= 1 / (2 * (x - 1)) - 1 / (2 * (x + 1))
```

```python
apply_op(x/2 + 1/y, 'denominator')
```
```text
= 2 * y
```

### Options

```python
apply_op(1/(x**2 - 1), 'apart', variable=x)
```
```text
= 1 / (2 * (x - 1)) - 1 / (2 * (x + 1))
```

### Possible issues

```python
# raises: apart needs a variable
apply_op(1/(x**2 - 1), 'apart')
```
```text
! UnsupportedDomainError: apart needs a variable
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` | Expr \| None | `None` | the variable the operation acts in |
| `budget` | Budget \| None | `None` | a `Budget` (terms, seconds, nodes) limiting the work; exceeding it raises `BudgetExceeded` with `.partial` |

## Related functions

[`apply_action`](apply_action.md) · [`merge_terms`](merge_terms.md) · [`simplify`](simplify.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
