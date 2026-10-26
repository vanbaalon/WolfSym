# E_NO_CERTIFIED_METHOD

**Class:** `NoCertifiedMethod` (`UnsupportedDomainError`, `WolfSymbError`, `ValueError`, `Exception`)

No method certifies an enclosure here.

## Causes

- A regime outside Arb's coverage and without a bounded continuation.

## Fixes

- Ask for certified=False to get a heuristic value marked W_HEURISTIC.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
