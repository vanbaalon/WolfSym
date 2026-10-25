# budget

> `budget(terms=None, seconds=None, nodes=None)`  
> an immutable `Budget` (None means unlimited).

*Module:* `wolfsymb`

## Details

- A convenience constructor for `Budget(...)`.
- `terms` limits the output size of `expand` (it estimates the size first and raises `ExpansionBudgetExceeded` before allocating); `seconds` runs the operation under `time_limit`. `nodes` bounds the size of the result: more distinct DAG nodes raise `NodeBudgetExceeded`, whose `.partial` is that result.
- Accepted by `expand`, `together`, `cancel`, `factor`, `gcd_poly`, `numerator`, `denominator`, `factor_terms`, `collect`, `apart`, `apply_op` and `equivalent`.

## Examples

### Basic examples

```python
budget(terms=100)
```
```text
= Budget(terms=100, seconds=None, nodes=None)
```

```python
# raises
expand((x + y + z)**20, budget=budget(terms=100))
```
```text
! ExpansionBudgetExceeded: expansion would produce up to 231 terms, above the budget of 100
```

### Scope

```python
expand((x + y)**3, budget=budget(terms=100, seconds=1.0))
```
```text
= x^3 + 3 * x^2 * y + 3 * x * y^2 + y^3
```

### Options

```python
budget(nodes=1000)
```
```text
= Budget(terms=None, seconds=None, nodes=1000)
```

```python
budget(terms=50, seconds=2.0, nodes=10**6)
```
```text
= Budget(terms=50, seconds=2.0, nodes=1000000)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `terms` | int \| None | `None` | budget(terms=None, seconds=None, nodes=None) an immutable `Budget` (None means unlimited). Options: nodes=None, seconds=None, terms=None Example: budget(terms=100) = Budget(terms=100, seconds=None, nodes=None) More: help('budget', full=True) |
| `seconds` | float \| None | `None` | budget(terms=None, seconds=None, nodes=None) an immutable `Budget` (None means unlimited). Options: nodes=None, seconds=None, terms=None Example: budget(terms=100) = Budget(terms=100, seconds=None, nodes=None) More: help('budget', full=True) |
| `nodes` | int \| None | `None` | budget(terms=None, seconds=None, nodes=None) an immutable `Budget` (None means unlimited). Options: nodes=None, seconds=None, terms=None Example: budget(terms=100) = Budget(terms=100, seconds=None, nodes=None) More: help('budget', full=True) |

## Related functions

[`time_limit`](time_limit.md) · [`Budget`](Budget-class.md) · [`expand`](expand.md) · [`errors`](errors.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
