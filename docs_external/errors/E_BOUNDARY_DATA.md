# E_BOUNDARY_DATA

**Class:** `InsufficientBoundaryData` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

Too few anchor values for the order of the recurrence or ODE.

## Causes

- A second-order recurrence with one anchor (and no declared minimal solution).

## Fixes

- Give as many independent anchors as the order, e.g. y(n0) and y(n0 + 1), declare `solution="minimal"` with one anchor, or let the planner compute them (`hyper_eval`).

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
