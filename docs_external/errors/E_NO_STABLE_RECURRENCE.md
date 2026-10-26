# E_NO_STABLE_RECURRENCE

**Class:** `NoStableRecurrence` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

No numerically stable direction for the parameter recurrence was found.

## Causes

- The wanted solution is dominant in both directions' analysis, or the analysis is inconclusive.

## Fixes

- Use method='auto' or 'flint'; the planner falls back to direct evaluation or continuation.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
