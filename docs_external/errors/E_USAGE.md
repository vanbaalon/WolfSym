# E_USAGE

**Class:** `UsageError` (`WolfSymbError`, `TypeError`, `Exception`)

A Python call does not match the function's signature (unknown option, missing or extra argument).

## Causes

- A misspelt keyword option.
- A Mathematica-style option name (`Assumptions`) instead of the WolfSymb one (`assume`).

## Fixes

- The hint lists the valid options and the nearest one; `options(name)` describes them.

## Example

```python
w.integrate(w.symbol("x"), w.symbol("x"), asume=None)
```

```text
UsageError (E_USAGE): integrate: unknown option 'asume'; did you mean assume?
  hint: integrate accepts: f, x, a, b, backend, digits, assume, special, real, rational_forms, assumptions, report
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
