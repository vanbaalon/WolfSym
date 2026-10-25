# E_BUDGET_NODES

**Class:** `NodeBudgetExceeded` (`BudgetExceeded`, `WolfSymbError`, `Exception`)

A result has more distinct DAG nodes than `Budget.nodes` (checked on the result).

## Causes

- `budget=Budget(nodes=n)` smaller than the result.

## Fixes

- Raise the bound; `err.partial` is the result.

## Example

```python
w.expand((w.symbol("x") + w.symbol("y"))**10, budget=w.Budget(nodes=5))
```

```text
NodeBudgetExceeded (E_BUDGET_NODES): the result has 39 distinct nodes (budget 5)
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
