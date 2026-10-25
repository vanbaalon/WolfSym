# E_UNDEFINED

**Class:** `UndefinedValueError` (`WolfSymbError`, `ArithmeticError`, `Exception`)

The value is undefined at that point (never silently 0).

## Causes

- `arg(0)`, `atan2(0, 0)`.

## Fixes

- Avoid the point, or take a limit.

## Example

```python
w.evaluate(w.parse("arg(0)"), backend="arb")
```

```text
UndefinedValueError (E_UNDEFINED): evaluate: arg(0) is undefined
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
