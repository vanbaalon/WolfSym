# E_BUDGET_EXPANSION

**Class:** `ExpansionBudgetExceeded` (`BudgetExceeded`, `WolfSymbError`, `Exception`)

An expansion would exceed its term budget; it stops before allocating.

## Causes

- `expand(e, max_terms=n)` or `budget=Budget(terms=n)` with a larger result.

## Fixes

- Raise the bound, or work with the factored form; `err.partial` is the unexpanded input.

## Example

```python
w.expand((w.symbol("x") + w.symbol("y") + 1)**20, max_terms=10)
```

```text
ExpansionBudgetExceeded (E_BUDGET_EXPANSION): expansion would produce up to 231 terms, above the budget of 10
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
