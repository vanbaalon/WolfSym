# E_UNKNOWN

**Class:** `WolfSymbError` (`Exception`)

The base code of WolfSymbError; not raised directly.

## Causes

- Code catching `WolfSymbError` sees the specific code of the subclass instead.

## Fixes

- Catch `WolfSymbError` to handle every WolfSymb error; read `err.code` for the kind.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
