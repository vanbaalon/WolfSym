# E_DESERIALIZATION

**Class:** `DeserializationError` (`WolfSymbError`, `ValueError`, `Exception`)

The bytes are not WolfSymb CBOR data, or exceed the size bound.

## Causes

- Data from another program or a truncated file.
- Input larger than `max_bytes`.

## Fixes

- Serialise with `serialize(expr)`; raise `max_bytes` for large trusted data.

## Example

```python
w.deserialize(b"not cbor")
```

```text
DeserializationError (E_DESERIALIZATION): invalid WolfSymb data: string length exceeds input
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
