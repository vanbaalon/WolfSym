# E_ARITY

**Class:** `ArityError` (`WolfSymbError`, `TypeError`, `Exception`)

A function was called with a number of arguments it does not accept.

## Causes

- A declared function (`function("f", 2)`) called with another count.
- A script built-in or user function called with the wrong number of arguments.

## Fixes

- The hint lists the accepted forms (`help(name)` shows them with meanings).

## Example

```python
w.function("f", 2)(w.symbol("x"))
```

```text
ArityError (E_ARITY): 'f' takes 2 argument(s), got 1
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
