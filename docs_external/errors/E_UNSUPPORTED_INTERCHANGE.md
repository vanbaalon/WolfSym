# E_UNSUPPORTED_INTERCHANGE

**Class:** `UnsupportedInterchangeError` (`WolfSymbError`, `ValueError`, `Exception`)

A format or projection cannot represent the value, or is unknown.

## Causes

- An unknown FacetIR projection name.
- A node kind with no serialised form.

## Fixes

- Projections: surface, strict, core, object, latex.

## Example

```python
w.to_text(w.symbol("x"), "bogus")
```

```text
UnsupportedInterchangeError (E_UNSUPPORTED_INTERCHANGE): unknown projection 'bogus'
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
