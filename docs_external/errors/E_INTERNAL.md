# E_INTERNAL

**Class:** `InternalError` (`WolfSymbError`, `Exception`)

An internal invariant failed: a bug in WolfSymb.

## Causes

- Not expected from any input.

## Fixes

- Please report it with the input that triggers it.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
