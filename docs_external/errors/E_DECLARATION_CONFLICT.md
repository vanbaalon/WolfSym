# E_DECLARATION_CONFLICT

**Class:** `DeclarationConflictError` (`WolfSymbError`, `ValueError`, `Exception`)

A declaration conflicts with an existing one or with the naming rules.

## Causes

- A symbol name with `_` (FacetIR reads `a_b` as a subscript).
- The same function declared with another arity or derivative rule.

## Fixes

- Use letters and digits (`ab`, `a1`); declare a function once.

## Example

```python
w.symbol("a_b")
```

```text
DeclarationConflictError (E_DECLARATION_CONFLICT): invalid symbol name 'a_b': use letters and digits, starting with a letter ('_' marks an index in FacetIR)
```

## Payload

Every error carries `code`, `message`, `where` (function, argument, file, line, column, statement), `hint`, `did_you_mean`, `doc` and `data`: `err.to_dict()` in Python, `wolfsymb run --json` for scripts.

[All error codes](index.md)
