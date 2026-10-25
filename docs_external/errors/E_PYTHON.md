# E_PYTHON

**Class:** any exception that is not a WolfSymb error (the payload names its class)

A Python exception that is not a WolfSymb error (reported with its class).

## Causes

- A wrong value type passed through to Python code.

## Fixes

- The class and message say what Python rejected; `help(name)` shows the expected arguments.

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
