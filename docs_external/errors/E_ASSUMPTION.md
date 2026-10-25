# E_ASSUMPTION

**Class:** `AssumptionError` (`WolfSymbError`, `ValueError`, `Exception`)

An unknown or unsupported assumption on a symbol.

## Causes

- A misspelt assumption keyword.
- A negated assumption (`positive=False`).

## Fixes

- Known: positive, negative, nonnegative, nonzero, real, integer (the message lists them).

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
