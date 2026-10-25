# E_DIVISION_BY_ZERO

**Class:** `DivisionByZeroError` (`WolfSymbError`, `ZeroDivisionError`, `ArithmeticError`, `Exception`)

An exact division by zero.

## Causes

- A denominator that is exactly 0 after L0 simplification.

## Fixes

- Check the denominator; limits (`limit`) handle removable singularities.

## Example

```python
w.symbol("x") / 0
```

```text
DivisionByZeroError (E_DIVISION_BY_ZERO): division by zero
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
