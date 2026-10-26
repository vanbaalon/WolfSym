# E_ASSUMPTION

**Class:** `AssumptionError` (`WolfSymbError`, `ValueError`, `Exception`)

An invalid symbol declaration or inconsistent scoped assumption set.

## Causes

- A misspelt assumption keyword.
- A negated declaration (`positive=False`).
- Contradictory sign, rational-interval, integer or exclusion facts in a nested scope.

## Fixes

- Native flags: positive, negative, nonnegative, nonzero, real, integer.
- Check interval endpoints: x>=0 includes zero; x>0 excludes it. Nested scopes intersect rather than override.
- Use Assumptions.ask for three-valued inference; residual constraints do not imply general satisfiability.

## Example

```python
w.symbol("x", happy=True)
```

```text
AssumptionError (E_ASSUMPTION): unknown assumption 'happy'; known: integer, negative, nonnegative, nonzero, positive, real
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
