# E_UNSUPPORTED_DOMAIN

**Class:** `UnsupportedDomainError` (`WolfSymbError`, `ValueError`, `Exception`)

The operation is not supported for this input or option value.

## Causes

- An option value outside the supported set (`serialize(format="json")`).
- A problem class the algorithm does not cover (the message says which).

## Fixes

- The message names what is supported; a numerical alternative is often `backend="arb"`.

## Example

```python
w.serialize(w.symbol("x"), format="json")
```

```text
UnsupportedDomainError (E_UNSUPPORTED_DOMAIN): only format='cbor', schema_version=1 is supported
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
