# E_CONTEXT_MISMATCH

**Class:** `ContextMismatchError` (`WolfSymbError`, `ValueError`, `Exception`)

Expressions from different contexts (characteristic, conventions) were combined.

## Causes

- A symbol made in `context(characteristic=7)` added to one of the default context.

## Fixes

- Bring one side over with `import_(expr, context)`.

## Example

```python
w.symbol("x") + w.symbol("x", context=w.context(characteristic=7))
```

```text
ContextMismatchError (E_CONTEXT_MISMATCH): expressions from different contexts cannot be combined; use wolfsymb.import_
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
