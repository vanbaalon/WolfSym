# E_ABORTED

**Class:** `OperationAborted` (`KeyboardInterrupt`)

The calculation was aborted on purpose (an AbortController, `abort()` in a script, a host's stop button). A KeyboardInterrupt, not an Exception.

## Causes

- `controller.abort()` while the computation runs, or before a checkpoint.

## Fixes

- Bindings and expressions stay usable; run the next statement.

## Example

```python
c = w.AbortController()
c.abort()
with w.abort_scope(c):
    w.check_abort()
```

```text
OperationAborted (E_ABORTED): calculation aborted; session context retained
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
