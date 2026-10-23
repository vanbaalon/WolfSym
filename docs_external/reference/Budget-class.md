# Budget

> `Budget(terms=None, seconds=None, nodes=None)`  
> an immutable resource budget for one operation.

*Module:* `wolfsymb`

## Details

- A frozen dataclass with fields `terms`, `seconds` and `nodes` (`None` = unlimited). See `budget` for which operations read which field.
- On a term budget, `ExpansionBudgetExceeded.partial` holds the unexpanded input (a valid expression).
- Mathematica: `TimeConstrained`, `MemoryConstrained` play the same role.

## Examples

### Basic examples

```python
Budget(seconds=0.5)
```
```text
= Budget(terms=None, seconds=0.5, nodes=None)
```

```python
try:
    expand((x + y + z)**20, budget=Budget(terms=100))
except ws.errors.ExpansionBudgetExceeded as err:
    out = (err.code, err.partial)
out
```
```text
= ('E_BUDGET_EXPANSION', (x + y + z)^20)
```

## Related functions

[`budget`](budget.md) · [`time_limit`](time_limit.md) · [`errors`](errors.md) · [`expand`](expand.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
