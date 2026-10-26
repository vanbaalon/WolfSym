# E_SINGULAR_SHIFT

**Class:** `SingularShiftOperator` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

A parameter-shift step crosses a singular divisor of the contiguity operators.

## Causes

- Shifting through a parameter value where the inverse shift does not exist.

## Fixes

- Let the planner choose another path, or evaluate by continuation instead of shifts.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
