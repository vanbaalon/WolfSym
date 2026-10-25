# Budget

> `Budget(terms=None, seconds=None, nodes=None)`  
> an immutable resource budget for one operation.

*Module:* `wolfsymb`

## Details

- A frozen dataclass with fields `terms`, `seconds` and `nodes` (`None` = unlimited). See `budget` for which operations read which field.
- On a term budget, `ExpansionBudgetExceeded.partial` holds the unexpanded input (a valid expression). On a node budget, `NodeBudgetExceeded.partial` holds the computed result, which is valid but larger than allowed.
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
    expand((x + y)**6, budget=Budget(nodes=10))
except ws.errors.NodeBudgetExceeded as err:
    out = (err.code, err.partial is not None)
out
```
```text
= ('E_BUDGET_NODES', True)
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

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `terms` | int \| None | `None` | a number of terms |
| `seconds` | float \| None | `None` | Wall-clock limit in seconds for the call that receives the budget (float); exceeding it raises TimeBudgetExceeded, and None (default) means no time limit. |
| `nodes` | int \| None | `None` | Cap on the number of distinct DAG nodes of the result of a budgeted call; a larger result raises NodeBudgetExceeded (code E_BUDGET_NODES, a BudgetExceeded) with the result in its partial attribute. None (default) means unlimited. |

## Related functions

[`budget`](budget.md) · [`time_limit`](time_limit.md) · [`errors`](errors.md) · [`expand`](expand.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
