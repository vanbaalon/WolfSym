# E_BUDGET

**Class:** `BudgetExceeded` (`WolfSymbError`, `Exception`)

The base code of the budget errors; not raised directly.

## Causes

- Catch `BudgetExceeded` to handle every budget.

## Fixes

- `err.partial` holds a valid, incompletely reduced result when there is one.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
