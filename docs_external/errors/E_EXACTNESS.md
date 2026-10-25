# E_EXACTNESS

**Class:** `ExactnessError` (`WolfSymbError`, `TypeError`, `Exception`)

A Python float or complex was given where an exact number is needed.

## Causes

- `x + 0.5`: floats are never converted silently (0.1 is not 1/10).

## Fixes

- Write `rational(1, 2)` or `"1/2"`; numerical work uses `evaluate(..., backend="arb")`.

## Example

```python
w.symbol("x") + 0.5
```

```text
ExactnessError (E_EXACTNESS): Python floats and complex numbers are not converted to exact numbers; use rational(p, q) or I
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
