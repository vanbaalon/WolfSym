# E_CONVENTION_REQUIRED

**Class:** `ConventionRequiredError` (`WolfSymbError`, `ValueError`, `Exception`)

A result depends on a convention that must be stated (no silent defaults, PLAN-V4 §3.6).

## Causes

- `levi_civita` without the metric signature.

## Fixes

- Pass the convention named in the message (for example `signature=-1`).

## Example

```python
w.tensor.levi_civita(w.tensor.index_space("L", 3))
```

```text
ConventionRequiredError (E_CONVENTION_REQUIRED): levi_civita: signature=+1 (Euclidean) or -1 (Lorentzian) is required
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
