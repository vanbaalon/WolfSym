# E_BUDGET_TIME

**Class:** `TimeBudgetExceeded` (`BudgetExceeded`, `WolfSymbError`, `Exception`)

A computation ran out of its time budget (cooperative checkpoints).

## Causes

- `budget=Budget(seconds=s)` or `time_limit(s)` shorter than the computation.

## Fixes

- Raise the limit, simplify the input, or use a numerical method.

## Example

```python
with w.time_limit(1e-6):
    w.expand((w.symbol("x") + w.symbol("y") + w.symbol("z") + 1)**60)
```

```text
TimeBudgetExceeded (E_BUDGET_TIME): time budget exceeded
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
