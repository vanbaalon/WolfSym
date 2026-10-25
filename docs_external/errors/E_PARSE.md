# E_PARSE

**Class:** `ParseError` (`WolfSymbError`, `ValueError`, `Exception`)

The text is not a valid expression in the requested dialect.

## Causes

- An unbalanced bracket or a dangling operator.
- Mathematica syntax given to the native dialect (use `dialect="mathematica"` or `from_mathematica`).

## Fixes

- The message gives the offset; scripts show a caret under it.
- Write `x^2` or `x**2`, calls with ().

## Example

```python
w.parse("x +")
```

```text
ParseError (E_PARSE): unexpected end of input at offset 3
  hint: 
    x +
       ^
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
